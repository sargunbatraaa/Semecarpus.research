#!/usr/bin/env python3
"""
Step 6.1: Generate native mode='L' 300-DPI print-safe monochrome figures in figures/bw/.
All 8 color originals in figures/ (Fig0 through Fig7) remain completely untouched.

Quantitative charts (Fig1-Fig7 bars/scatter/curves) are re-rendered directly from
raw instrument exports and verified CSV/JSON files using distinct black/gray/white
fills, hatching patterns, line styles, and marker shapes so no series collide in B&W print.
Photographic collages (Fig0 and plate panels in Fig5) use high-contrast native grayscale.

Authors:
  Sargunsingh Jasmeetsingh Batra (ORCID: 0009-0002-8314-6947)
  Yash Chandrakant Hirap
Affiliation:
  Institute of Biosciences and Technology (IBT), MGM University,
  Chhatrapati Sambhajinagar, Maharashtra, India
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd
from PIL import Image, ImageEnhance, ImageOps
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "raw"
PHOTOS_DIR = RAW_DIR / "photos"
RESULTS_DIR = ROOT / "results"
CURATED_DIR = ROOT / "data" / "curated"
BW_DIR = ROOT / "figures" / "bw"
BW_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.2,
    "axes.titlesize": 11.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.0,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "hatch.linewidth": 0.7,
    "axes.edgecolor": "#000000",
    "text.color": "#000000",
    "axes.labelcolor": "#000000",
    "xtick.color": "#000000",
    "ytick.color": "#000000",
})


def save_native_bw(fig: plt.Figure, out_path: Path, dpi: int = 300) -> None:
    tmp = out_path.with_suffix(".tmp.png")
    fig.savefig(tmp, dpi=dpi, facecolor="white")
    plt.close(fig)
    with Image.open(tmp) as im:
        gray = im.convert("L")
        gray.save(out_path, format="PNG", dpi=(dpi, dpi))
    tmp.unlink(missing_ok=True)
    with Image.open(out_path) as check:
        assert check.mode == "L", f"Expected mode='L', got {check.mode} for {out_path}"
    print(f"Saved native mode='L' {out_path.name} ({out_path.stat().st_size:,} bytes)")


def enhance_photo_bw(path: Path, contrast: float = 1.28, sharpness: float = 1.15) -> np.ndarray:
    with Image.open(path) as im:
        g = im.convert("L")
        g = ImageOps.autocontrast(g, cutoff=1)
        g = ImageEnhance.Contrast(g).enhance(contrast)
        g = ImageEnhance.Sharpness(g).enhance(sharpness)
        return np.asarray(g)


def load_uvvis(path: Path) -> tuple[np.ndarray, np.ndarray]:
    xs, ys = [], []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s:
            continue
        parts = s.split()
        if len(parts) < 2:
            continue
        try:
            xs.append(float(parts[0]))
            ys.append(float(parts[1]))
        except ValueError:
            continue
    x, y = np.asarray(xs, dtype=float), np.asarray(ys, dtype=float)
    idx = np.argsort(x)
    return x[idx], y[idx]


def load_ftir(path: Path) -> tuple[np.ndarray, np.ndarray]:
    xs, ys = [], []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s or s.startswith("##"):
            continue
        parts = s.split()
        if len(parts) < 2:
            continue
        try:
            xs.append(float(parts[0]))
            ys.append(float(parts[1]))
        except ValueError:
            continue
    x, y = np.asarray(xs, dtype=float), np.asarray(ys, dtype=float)
    idx = np.argsort(x)
    return x[idx], y[idx]


def two_gaussian(x: np.ndarray, a1: float, mu1: float, s1: float, a2: float, mu2: float, s2: float) -> np.ndarray:
    return a1 * np.exp(-0.5 * ((x - mu1) / s1) ** 2) + a2 * np.exp(-0.5 * ((x - mu2) / s2) ** 2)


def make_fig0_bw() -> None:
    fig = plt.figure(figsize=(12.2, 7.2), facecolor="white")
    gs = fig.add_gridspec(2, 6, height_ratios=[1.0, 1.0], hspace=0.28, wspace=0.22, left=0.03, right=0.97, top=0.88, bottom=0.04)

    panels = [
        (gs[0, 0:2], "01_semecarpus_seed_powder.jpg", "A. Shade-Dried Seed Powder"),
        (gs[0, 2:4], "02_aqueous_seed_extract_prep.jpg", "B. Aqueous Extract Prep (60-70 C)"),
        (gs[0, 4:6], "03_agno3_cuso4_precursors.jpg", "C. 1 mM AgNO3 & CuSO4 Precursors"),
        (gs[1, 0:2], "04_extract_water_control_1to9.jpg", "D. 1:9 Extract : Water Control"),
        (gs[1, 2:6], "05_ag_cu_reaction_mixtures.jpg", "E. 1:9 Ag (Left, Dark) & Cu (Right, Reddish-Brown) (<5 min)"),
    ]
    for spec, fname, title in panels:
        ax = fig.add_subplot(spec)
        arr = enhance_photo_bw(PHOTOS_DIR / fname, contrast=1.30, sharpness=1.18)
        ax.imshow(arr, cmap="gray", vmin=0, vmax=255)
        ax.set_title(title, fontsize=9.8, fontweight="bold", pad=6)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#000000")
            sp.set_linewidth(1.1)

    fig.suptitle(
        "Experimental Wet-Lab Workflow: Semecarpus anacardium Seed Extraction & Metal Salt Reactions",
        fontsize=12.4, fontweight="bold", y=0.955,
    )
    save_native_bw(fig, BW_DIR / "Fig0_WetLab_Workflow_bw.png")


def make_fig1_bw() -> None:
    wl, y_ext = load_uvvis(RAW_DIR / "Extract.txt")
    _, y_ag = load_uvvis(RAW_DIR / "Ag.txt")
    _, y_cu = load_uvvis(RAW_DIR / "Cu.txt")
    m = (wl >= 250.0) & (wl <= 800.0)
    w, ext, ag, cu = wl[m], y_ext[m], y_ag[m], y_cu[m]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.2), facecolor="white")

    # Panel A
    ax1.axvspan(380, 500, facecolor="#EEEEEE", edgecolor="#AAAAAA", hatch="///", linewidth=0.5, alpha=0.65,
                label="Ag SPR / Cu Band Window (380-500 nm)", zorder=0)
    ax1.plot(w, cu, color="#000000", linestyle="-", linewidth=2.0, label="Cu Mixture (1:9, 1 mM CuSO4)", zorder=3)
    ax1.plot(w, ag, color="#444444", linestyle="--", linewidth=1.8, label="Ag Mixture (1:9, 1 mM AgNO3)", zorder=3)
    ax1.plot(w, ext, color="#777777", linestyle=":", linewidth=2.0, label="Aqueous Seed Extract", zorder=3)

    # Distinct marker annotations
    ax1.scatter([269.6, 432.6], [0.477707, 0.864615], s=42, c="#000000", marker="o", zorder=5)
    ax1.scatter([287.8], [0.250174], s=42, facecolor="white", edgecolor="#000000", marker="s", linewidths=1.3, zorder=5)
    ax1.scatter([288.0], [0.208265], s=46, c="#555555", edgecolor="#000000", marker="^", linewidths=0.8, zorder=5)

    ax1.annotate("269.6 nm (0.478)", xy=(269.6, 0.478), xytext=(258, 0.61), fontsize=8.0, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color="#000000", lw=0.9))
    ax1.annotate("432.6 nm (A = 0.865)\nFWHM = 30.83 nm", xy=(432.6, 0.865), xytext=(512, 0.72),
                 fontsize=8.2, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#000000", lw=0.9),
                 arrowprops=dict(arrowstyle="->", color="#000000", lw=1.0))
    ax1.annotate("287.8 nm (0.250)", xy=(287.8, 0.250), xytext=(305, 0.305), fontsize=7.9, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color="#333333", lw=0.9))
    ax1.annotate("288.0 nm (0.208)", xy=(288.0, 0.208), xytext=(306, 0.11), fontsize=7.9, fontweight="bold", color="#333333",
                 arrowprops=dict(arrowstyle="->", color="#555555", lw=0.9))

    ax1.set_xlim(250, 800)
    ax1.set_ylim(0.0, 1.12)
    ax1.set_xlabel("Wavelength (nm)")
    ax1.set_ylabel("Absorbance (a.u.)")
    ax1.set_title("A. Raw UV-Vis Absorption Spectra (250-800 nm)", pad=9)
    ax1.grid(True, linestyle=":", color="#BBBBBB", linewidth=0.7)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#666666")

    # Panel B
    da_cu = cu - ext
    da_ag = ag - ext
    ax2.axvspan(400, 450, facecolor="#E6E6E6", edgecolor="#999999", hatch="...", linewidth=0.5, alpha=0.8,
                label="Expected Ag SPR Window (400-450 nm)", zorder=0)
    ax2.axhline(0.0, color="#666666", linestyle="--", linewidth=0.9, zorder=1)
    ax2.plot(w, da_cu, color="#000000", linestyle="-", linewidth=2.0, label="Delta-A (Cu - Extract)", zorder=3)
    ax2.plot(w, da_ag, color="#444444", linestyle="--", linewidth=1.9, label="Delta-A (Ag - Extract)", zorder=3)
    ax2.scatter([432.6], [0.672389], s=44, c="#000000", marker="o", zorder=5)

    ax2.annotate("Discrete Cu Species\n432.6 nm (Delta-A = +0.672)", xy=(432.6, 0.672), xytext=(510, 0.56),
                 fontsize=8.2, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#000000", lw=0.9),
                 arrowprops=dict(arrowstyle="->", color="#000000", lw=1.0))
    ax2.annotate("Flat Ag Offset Only\n(mean Delta-A = +0.0438; no SPR)", xy=(425, 0.044), xytext=(485, 0.145),
                 fontsize=8.1, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#444444", lw=0.9, ls="--"),
                 arrowprops=dict(arrowstyle="->", color="#444444", lw=1.0))

    ax2.set_xlim(250, 800)
    ax2.set_ylim(-0.02, 0.84)
    ax2.set_xlabel("Wavelength (nm)")
    ax2.set_ylabel("Difference Absorbance Delta-A (a.u.)")
    ax2.set_title("B. Extract-Subtracted Difference Spectra (Delta-A)", pad=9)
    ax2.grid(True, linestyle=":", color="#BBBBBB", linewidth=0.7)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#666666")

    fig.tight_layout(w_pad=2.2)
    save_native_bw(fig, BW_DIR / "Fig1_UVVis_Overlay_and_Difference_bw.png")


def make_fig2_bw() -> None:
    wl, y_cu = load_uvvis(RAW_DIR / "Cu.txt")
    # Linear baseline between 360 and 480 nm (exact match to verified script)
    am = ((wl >= 359.9) & (wl <= 360.1)) | ((wl >= 479.9) & (wl <= 480.1))
    cf = np.polyfit(wl[am], y_cu[am], 1)
    y_corr = y_cu - np.polyval(cf, wl)

    fit_m = (wl >= 380.0) & (wl <= 465.0)
    xf, yf = wl[fit_m], y_corr[fit_m]
    p0 = [0.36, 422.0, 13.7, 0.21, 434.4, 4.7]
    bounds = ([0.0, 405.0, 1.0, 0.0, 425.0, 1.0], [1.0, 435.0, 40.0, 1.0, 450.0, 20.0])
    popt, _ = curve_fit(two_gaussian, xf, yf, p0=p0, bounds=bounds, maxfev=20000)
    comps = sorted([(popt[1], popt[0], abs(popt[2])), (popt[4], popt[3], abs(popt[5]))], key=lambda t: t[0])
    (m1, a1, s1), (m2, a2, s2) = comps
    f1, f2 = s1 * 2.35482, s2 * 2.35482
    x_plot = np.linspace(380, 470, 450)
    g1 = a1 * np.exp(-0.5 * ((x_plot - m1) / s1) ** 2)
    g2 = a2 * np.exp(-0.5 * ((x_plot - m2) / s2) ** 2)
    g_sum = g1 + g2
    y_hat = two_gaussian(xf, *popt)
    r2_g = 1.0 - np.sum((yf - y_hat) ** 2) / np.sum((yf - np.mean(yf)) ** 2)

    m_win = (wl >= 380.0) & (wl <= 470.0)
    wp, yp = wl[m_win], y_corr[m_win]
    pk_i = int(np.argmax(yp))
    half = 0.5 * yp[pk_i]
    xl = np.interp(half, [yp[np.where(yp[:pk_i] <= half)[0][-1]], yp[np.where(yp[:pk_i] <= half)[0][-1] + 1]],
                   [wp[np.where(yp[:pk_i] <= half)[0][-1]], wp[np.where(yp[:pk_i] <= half)[0][-1] + 1]])
    ri = pk_i + np.where(yp[pk_i:] <= half)[0][0]
    xr = np.interp(half, [yp[ri], yp[ri - 1]], [wp[ri], wp[ri - 1]])
    fwhm_obs = xr - xl

    # Tauc plot
    hv = 1239.84193 / wl
    tauc = (y_corr * hv) ** 2
    tm = (wl >= 435.0) & (wl <= 439.0)
    sl, ic = np.polyfit(hv[tm], tauc[tm], 1)
    eg = -ic / sl
    r2_t = 1.0 - np.sum((tauc[tm] - (sl * hv[tm] + ic)) ** 2) / np.sum((tauc[tm] - np.mean(tauc[tm])) ** 2)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.2), facecolor="white")

    ax1.fill_between(x_plot, 0, g1, facecolor="#E5E5E5", edgecolor="#555555", hatch="///", linewidth=0.9,
                     alpha=0.85, label=f"Comp. 1 Shoulder: {m1:.1f} nm (FWHM {f1:.1f} nm)", zorder=1)
    ax1.fill_between(x_plot, 0, g2, facecolor="#B8B8B8", edgecolor="#000000", hatch="xxx", linewidth=0.9,
                     alpha=0.80, label=f"Comp. 2 Main Peak: {m2:.1f} nm (FWHM {f2:.1f} nm)", zorder=2)
    ax1.plot(wp, yp, color="#000000", linestyle="-", linewidth=2.1, label="Baseline-Corrected Cu Band", zorder=4)
    ax1.plot(x_plot, g_sum, color="#333333", linestyle="--", linewidth=1.7, dashes=(5, 3),
             label=f"2-Gaussian Sum Fit (R^2 = {r2_g:.4f})", zorder=5)

    ax1.annotate("", xy=(xr, half), xytext=(xl, half), arrowprops=dict(arrowstyle="<->", color="#000000", lw=1.2), zorder=6)
    ax1.text(0.5 * (xl + xr), half - 0.045, f"Observed FWHM = {fwhm_obs:.2f} nm",
             ha="center", va="top", fontsize=8.0, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#000000", lw=0.8), zorder=6)

    ax1.set_xlim(380, 470)
    ax1.set_ylim(0, 0.64)
    ax1.set_xlabel("Wavelength (nm)")
    ax1.set_ylabel("Baseline-Corrected Absorbance (a.u.)")
    ax1.set_title("A. Two-Gaussian Deconvolution of Cu Reaction Band", pad=9)
    ax1.grid(True, linestyle=":", color="#BBBBBB", linewidth=0.7)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper left", fontsize=7.5, frameon=True, facecolor="white", edgecolor="#666666")

    # Panel B: Tauc
    pm = (hv >= 2.60) & (hv <= 3.05)
    ord_i = np.argsort(hv[pm])
    ax2.plot(hv[pm][ord_i], tauc[pm][ord_i], color="#222222", linestyle="-", linewidth=2.1,
             label="Baseline-Corrected Cu Spectrum", zorder=3)
    hv_line = np.linspace(eg, float(hv[tm].max()) + 0.008, 60)
    ax2.plot(hv_line, sl * hv_line + ic, color="#000000", linestyle="--", linewidth=1.9,
             label=f"Linear Edge Fit (435-439 nm, R^2 = {r2_t:.4f})", zorder=4)
    ax2.axvline(eg, color="#666666", linestyle=":", linewidth=1.1, zorder=1)
    ax2.scatter([eg], [0.0], s=64, c="#000000", marker="o", zorder=6)

    ax2.annotate(
        f"Exploratory Eg = {eg:.3f} eV\nBulk Cu2O ~2.1-2.2 eV\nCu(II)-Flavonoid LMCT\n~2.8-3.0 eV",
        xy=(eg, 0.04), xytext=(2.615, 0.78), fontsize=7.9, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#000000", lw=0.9),
        arrowprops=dict(arrowstyle="->", color="#000000", lw=1.0),
    )

    ax2.set_xlim(2.60, 3.05)
    ax2.set_ylim(-0.06, 2.25)
    ax2.set_xlabel("Photon Energy hv (eV)")
    ax2.set_ylabel("(A_corr * hv)^2  (a.u. * eV)^2")
    ax2.set_title("B. Exploratory Direct-Allowed Tauc Plot (Cu Species)", pad=9)
    ax2.grid(True, linestyle=":", color="#BBBBBB", linewidth=0.7)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#666666")

    fig.tight_layout(w_pad=2.2)
    save_native_bw(fig, BW_DIR / "Fig2_Cu_Deconvolution_and_Tauc_bw.png")


def make_fig3_bw() -> None:
    wn, t_ag = load_ftir(RAW_DIR / "Batra-Ag 6 OCT 2026 1.txt")
    _, t_cu = load_ftir(RAW_DIR / "Batra-Cu 6 OCT 2026 1.txt")
    a_ag = -np.log10(np.clip(t_ag, 1e-6, None) / 100.0)
    a_cu = -np.log10(np.clip(t_cu, 1e-6, None) / 100.0)
    da = a_cu - a_ag

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.2), facecolor="white")

    ax1.plot(wn, t_ag, color="#000000", linestyle="-", linewidth=1.8, label="Ag Mixture (Unwashed Aqueous)")
    ax1.plot(wn, t_cu, color="#555555", linestyle="--", linewidth=1.7, dashes=(5, 2.5), label="Cu Mixture (Unwashed Aqueous)")
    ax1.annotate("3325 / 3323\n(O-H water)", xy=(3324, 49.0), xytext=(3324, 24), ha="center", fontsize=7.6, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color="#000000", lw=0.85))
    ax1.annotate("2110 / 2112\n(H2O comb.)", xy=(2111, 95.5), xytext=(2111, 78), ha="center", fontsize=7.5, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color="#000000", lw=0.85))
    ax1.annotate("1636\n(H-O-H / C=O)", xy=(1635.6, 70.7), xytext=(1635.6, 46), ha="center", fontsize=7.5, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color="#000000", lw=0.85))
    ax1.annotate("1387\n(C-H / C-N)", xy=(1386.8, 90.2), xytext=(1260, 76), ha="center", fontsize=7.5, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color="#000000", lw=0.85))
    ax1.text(460, 11, "<500\n(Limit)", ha="center", fontsize=7.4, fontweight="bold")

    ax1.set_xlim(4000, 399)
    ax1.set_ylim(5, 106)
    ax1.set_xlabel("Wavenumber (cm^-1)")
    ax1.set_ylabel("Transmittance (%T)")
    ax1.set_title("A. Raw Aqueous FTIR Overlay (Ag vs. Cu Mixtures)", pad=9)
    ax1.grid(True, linestyle=":", color="#BBBBBB", linewidth=0.7)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower left", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#666666")

    # Panel B: Water-cancelled fingerprint difference 1800-900 cm^-1
    fm = (wn >= 900) & (wn <= 1800)
    wf, daf = wn[fm], da[fm]
    da_smooth = savgol_filter(daf, 11, 3)

    ax2.axvspan(1240, 1280, facecolor="#E8E8E8", edgecolor="#888888", hatch="///", linewidth=0.6, alpha=0.8, zorder=0)
    ax2.axvspan(1120, 1170, facecolor="#DCDCDC", edgecolor="#666666", hatch="...", linewidth=0.6, alpha=0.8, zorder=0)
    ax2.axhline(0.0, color="#666666", linestyle="--", linewidth=0.9, zorder=1)
    ax2.plot(wf, daf, color="#999999", linestyle="-", linewidth=1.0, alpha=0.85, label="Raw Delta-A (A_Cu - A_Ag)", zorder=2)
    ax2.plot(wf, da_smooth, color="#000000", linestyle="-", linewidth=2.0, label="Smoothed Delta-A (Water-Cancelled)", zorder=3)

    y1387 = float(da_smooth[np.argmin(np.abs(wf - 1386.8))])
    y1260 = float(da_smooth[np.argmin(np.abs(wf - 1259.5))])
    y1144 = float(da_smooth[np.argmin(np.abs(wf - 1143.8))])
    ax2.annotate("1386.8 cm^-1\n(Matrix C-H)", xy=(1386.8, y1387), xytext=(1520, 0.0057), ha="center",
                 fontsize=7.6, fontweight="bold", arrowprops=dict(arrowstyle="->", color="#444444", lw=0.9))
    ax2.annotate("1259.5 cm^-1\n(Cu-only C-O)", xy=(1259.5, y1260), xytext=(1295, 0.0067), ha="center",
                 fontsize=7.7, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#000000", lw=0.8),
                 arrowprops=dict(arrowstyle="->", color="#000000", lw=0.95))
    ax2.annotate("1143.8 cm^-1\n(C-O-C / SO4^2-)", xy=(1143.8, y1144), xytext=(1055, 0.0069), ha="center",
                 fontsize=7.7, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#000000", lw=0.8),
                 arrowprops=dict(arrowstyle="->", color="#000000", lw=0.95))

    ax2.set_xlim(1800, 900)
    ax2.set_ylim(-0.0008, 0.0082)
    ax2.set_xlabel("Wavenumber (cm^-1)")
    ax2.set_ylabel("Absorbance Difference Delta-A (A_Cu - A_Ag)")
    ax2.set_title("B. Water-Cancelled Fingerprint Difference (1800-900 cm^-1)", pad=9)
    ax2.grid(True, linestyle=":", color="#BBBBBB", linewidth=0.7)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="lower right", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#666666")

    fig.tight_layout(w_pad=2.2)
    save_native_bw(fig, BW_DIR / "Fig3_FTIR_Overlay_and_Difference_bw.png")


def make_fig4_bw() -> None:
    df = pd.read_csv(RESULTS_DIR / "Table1_phytochemical_screening.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.8), gridspec_kw={"width_ratios": [1.75, 1.0]}, facecolor="white")

    # Panel A: Monochrome matrix
    n = len(df)
    ax1.set_xlim(-0.05, 2.08)
    ax1.set_ylim(-0.55, n - 0.35)
    ax1.invert_yaxis()

    for i, row in df.iterrows():
        # Column 0: Present Study
        res = str(row["Seed_Extract_Result"]).strip()
        obs = str(row["Experimental_Observation"]).strip()
        if res == "Positive":
            box = FancyBboxPatch((0.02, i - 0.37), 0.92, 0.74, boxstyle="round,pad=0.02,rounding_size=0.06",
                                 facecolor="#FFFFFF", edgecolor="#000000", linewidth=1.6)
            ax1.add_patch(box)
            ax1.text(0.48, i, f"POSITIVE\n({obs})", ha="center", va="center", fontsize=7.9, fontweight="bold", color="#000000")
        else:
            box = FancyBboxPatch((0.02, i - 0.37), 0.92, 0.74, boxstyle="round,pad=0.02,rounding_size=0.06",
                                 facecolor="#D8D8D8", edgecolor="#444444", linewidth=1.1, linestyle="--")
            ax1.add_patch(box)
            ax1.text(0.48, i, f"NEGATIVE\n({obs})", ha="center", va="center", fontsize=7.9, fontweight="bold", color="#222222")

        # Column 1: Mohanta 2020 leaf
        leaf = str(row["Leaf_Extract_Mohanta_2020"]).strip()
        if leaf.startswith("Positive"):
            box2 = FancyBboxPatch((1.06, i - 0.37), 0.92, 0.74, boxstyle="round,pad=0.02,rounding_size=0.06",
                                  facecolor="#FFFFFF", edgecolor="#000000", linewidth=1.6)
            ax1.add_patch(box2)
            ax1.text(1.52, i, "POSITIVE", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#000000")
        elif leaf.startswith("Negative"):
            box2 = FancyBboxPatch((1.06, i - 0.37), 0.92, 0.74, boxstyle="round,pad=0.02,rounding_size=0.06",
                                  facecolor="#D8D8D8", edgecolor="#444444", linewidth=1.1, linestyle="--")
            ax1.add_patch(box2)
            ax1.text(1.52, i, "NEGATIVE", ha="center", va="center", fontsize=8.0, fontweight="bold", color="#222222")
        else:
            box2 = FancyBboxPatch((1.06, i - 0.37), 0.92, 0.74, boxstyle="round,pad=0.02,rounding_size=0.06",
                                  facecolor="#F4F4F4", edgecolor="#777777", linewidth=0.9, linestyle=":")
            ax1.add_patch(box2)
            ax1.text(1.52, i, "Not Reported", ha="center", va="center", fontsize=7.9, style="italic", color="#444444")

    ax1.set_yticks(range(n))
    ax1.set_yticklabels(df["Phytochemical_Class"].tolist(), fontsize=9.1, fontweight="bold")
    ax1.set_xticks([0.48, 1.52])
    ax1.set_xticklabels(["Present Study\nAqueous Seed Extract", "Mohanta et al. (2020)\nAqueous Leaf Extract"],
                        fontsize=8.9, fontweight="bold")
    ax1.tick_params(length=0)
    for sp in ax1.spines.values():
        sp.set_visible(False)
    ax1.set_title("A. Qualitative Phytochemical Profile (Seed vs. Leaf Inversion)", pad=10)

    # Panel B: Counts with distinct fills & hatches
    n_pos = int((df["Seed_Extract_Result"] == "Positive").sum())
    n_neg = int((df["Seed_Extract_Result"] == "Negative").sum())
    n_inv = int(df["Seed_vs_Leaf_Comparison"].str.contains("Inverted", case=False, na=False).sum())

    cats = ["Detected\nin Seed", "Not Detected\nin Seed", "Inverted vs.\nLeaf Profile"]
    vals = [n_pos, n_neg, n_inv]
    bars = ax2.bar(cats, vals, width=0.58, edgecolor="#000000", linewidth=1.1,
                   color=["#262626", "#E0E0E0", "#999999"], zorder=3)
    bars[1].set_hatch("///")
    bars[2].set_hatch("xxx")

    for b, v in zip(bars, vals):
        ax2.text(b.get_x() + b.get_width() / 2, v + 0.16, f"{v} / {n}", ha="center", va="bottom",
                 fontsize=9.3, fontweight="bold", color="#000000")

    ax2.set_ylim(0, 7.2)
    ax2.set_ylabel(f"Number of Phytochemical Classes (out of {n})")
    ax2.set_title("B. Aqueous Seed Extract Class Distribution", pad=10)
    ax2.grid(True, axis="y", linestyle=":", color="#BBBBBB", linewidth=0.7, zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.tick_params(axis="x", labelsize=8.6)
    for lbl in ax2.get_xticklabels():
        lbl.set_fontweight("bold")

    fig.text(
        0.52, 0.015,
        "Note: Solid-border white = POSITIVE; dashed-border gray = NEGATIVE; dotted light box = Not Reported. "
        "Negative phenolic/tannin result in water reflects poor solubility of oil-associated bhilawanols/anacardic lipids.",
        fontsize=7.3, style="italic", color="#333333", ha="center",
    )
    fig.tight_layout(rect=[0, 0.04, 1, 1], w_pad=2.0)
    save_native_bw(fig, BW_DIR / "Fig4_Phytochemical_Screening_Matrix_bw.png")


def make_fig5_bw() -> None:
    df = pd.read_csv(RESULTS_DIR / "Table5_antibacterial_zoi.csv")
    fig = plt.figure(figsize=(12.8, 8.6), facecolor="white")
    gs = fig.add_gridspec(2, 4, height_ratios=[1.05, 1.0], hspace=0.34, wspace=0.22,
                          left=0.06, right=0.97, top=0.90, bottom=0.10)

    plates = [
        (0, "06_plate_B_subtilis_test.jpg", "A. B. subtilis (Extract, Ag, Cu)"),
        (1, "07_plate_B_subtilis_controls.jpg", "B. B. subtilis Controls (+ve / -ve)"),
        (2, "08_plate_E_coli_test.jpg", "C. E. coli (Extract, Ag, Cu)"),
        (3, "09_plate_E_coli_controls.jpg", "D. E. coli Controls (+ve / -ve)"),
    ]
    for col, fname, title in plates:
        ax = fig.add_subplot(gs[0, col])
        arr = enhance_photo_bw(PHOTOS_DIR / fname, contrast=1.35, sharpness=1.18)
        ax.imshow(arr, cmap="gray", vmin=0, vmax=255)
        ax.set_title(title, fontsize=9.0, fontweight="bold", pad=6)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#000000")
            sp.set_linewidth(1.0)

    # Panel E: ZOI grouped bars
    ax_e = fig.add_subplot(gs[1, 0:3])
    labels = [
        "Aqueous Seed\nExtract", "AgNPs Mix\n(1:9)", "CuNPs Mix\n(1:9)",
        "Streptomycin\n(+ve Control)", "Distilled Water\n(-ve Control)", "Ethanol\n(-ve Control)",
    ]
    x = np.arange(len(labels))
    w = 0.36
    bs = df["B_subtilis_ZOI_mm"].values
    ec = df["E_coli_ZOI_mm"].values

    b1 = ax_e.bar(x - w / 2, bs, width=w, color="#262626", edgecolor="#000000", linewidth=0.9,
                  label="Bacillus subtilis (Gram +)", zorder=3)
    b2 = ax_e.bar(x + w / 2, ec, width=w, color="#D9D9D9", edgecolor="#000000", linewidth=0.9, hatch="///",
                  label="Escherichia coli (Gram -)", zorder=3)

    for i, (vb, ve) in enumerate(zip(bs, ec)):
        ax_e.text(i - w / 2, vb + 0.5, f"{vb:.0f} mm" if vb > 0 else "0", ha="center", va="bottom",
                  fontsize=7.6, fontweight="bold", color="#000000" if vb > 0 else "#555555")
        ax_e.text(i + w / 2, ve + 0.5, f"{ve:.0f} mm" if ve > 0 else "0", ha="center", va="bottom",
                  fontsize=7.6, fontweight="bold", color="#000000" if ve > 0 else "#555555")

    ax_e.set_xticks(x)
    ax_e.set_xticklabels(labels, fontsize=8.0, fontweight="bold")
    ax_e.set_ylim(0, 35.5)
    ax_e.set_ylabel("Zone of Inhibition Diameter (mm)")
    ax_e.set_title("E. Agar Well Diffusion Zones of Inhibition (MHA, 37 C, 24 h)", pad=8)
    ax_e.grid(True, axis="y", linestyle=":", color="#BBBBBB", linewidth=0.7, zorder=0)
    ax_e.spines["top"].set_visible(False)
    ax_e.spines["right"].set_visible(False)
    ax_e.legend(loc="upper right", fontsize=8.2, frameon=True, facecolor="white", edgecolor="#666666")

    # Panel F: Relative activity index vs Streptomycin
    ax_f = fig.add_subplot(gs[1, 3])
    rel_bs = float(df.loc[0, "Rel_Activity_B_subtilis_pct"])
    rel_ec = float(df.loc[0, "Rel_Activity_E_coli_pct"])
    fb = ax_f.bar([0, 1], [rel_bs, rel_ec], width=0.58, color=["#262626", "#D9D9D9"],
                  edgecolor="#000000", linewidth=1.0, zorder=3)
    fb[1].set_hatch("///")
    ax_f.axhline(100.0, color="#000000", linestyle="--", linewidth=1.3, label="Streptomycin (100%)", zorder=4)
    ax_f.text(0, rel_bs - 14, f"{rel_bs:.1f}%", ha="center", va="center", fontsize=8.8, fontweight="bold", color="white")
    ax_f.text(1, rel_ec + 6, f"{rel_ec:.1f}%", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#000000")
    ax_f.set_xticks([0, 1])
    ax_f.set_xticklabels(["B. subtilis\n(Gram +)", "E. coli\n(Gram -)"], fontsize=8.5, fontweight="bold")
    ax_f.set_ylim(0, 232)
    ax_f.set_ylabel("Relative Activity vs. Streptomycin (%)")
    ax_f.set_title("F. Extract Potency Index", pad=8)
    ax_f.grid(True, axis="y", linestyle=":", color="#BBBBBB", linewidth=0.7, zorder=0)
    ax_f.spines["top"].set_visible(False)
    ax_f.spines["right"].set_visible(False)
    ax_f.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#666666")

    fig.suptitle("Antibacterial Evaluation of Semecarpus anacardium Seed Extract and Metal Salt Reaction Mixtures",
                 fontsize=12.4, fontweight="bold", y=0.96)
    fig.text(0.06, 0.02,
             "Note: ZOI diameters are single-plate photographic estimates; Ag and Cu 1:9 mixtures showed no measurable inhibition zone.",
             fontsize=7.6, style="italic", color="#333333")
    save_native_bw(fig, BW_DIR / "Fig5_Antibacterial_Plates_and_ZOI_bw.png")


def make_fig6_bw() -> None:
    df = pd.read_csv(RESULTS_DIR / "Table6_phytochemical_descriptors.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.8), gridspec_kw={"width_ratios": [1.22, 1.0]}, facecolor="white")

    xmin, xmax = -9.2, 9.6
    ymin, ymax = -8.4, 3.2
    ax1.set_xlim(xmin, xmax)
    ax1.set_ylim(ymin, ymax)

    # Distinct hatched/shaded monochrome zones
    ax1.axvspan(xmin, 2.5, ymin=(-3.5 - ymin) / (ymax - ymin), ymax=1.0,
                facecolor="#F2F2F2", edgecolor="#AAAAAA", hatch="...", linewidth=0.4, alpha=0.85, zorder=0)
    ax1.axvspan(4.5, xmax, ymin=0.0, ymax=1.0,
                facecolor="#E4E4E4", edgecolor="#AAAAAA", hatch="///", linewidth=0.4, alpha=0.75, zorder=0)
    ax1.axhspan(ymin, -5.0, xmin=0.0, xmax=(4.5 - xmin) / (xmax - xmin),
                facecolor="#E4E4E4", edgecolor="#AAAAAA", hatch="///", linewidth=0.4, alpha=0.75, zorder=0)

    ax1.axvline(2.5, color="#000000", linestyle="--", linewidth=1.1, zorder=1)
    ax1.axhline(-3.5, color="#000000", linestyle="--", linewidth=1.1, zorder=1)
    ax1.axvline(4.5, color="#333333", linestyle=":", linewidth=1.3, zorder=1)
    ax1.axhline(-5.0, color="#333333", linestyle=":", linewidth=1.3, zorder=1)

    ax1.text(-8.85, 0.25, "Aqueous-Extractable Zone\n(cLogP <= 2.5, ESOL LogS >= -3.5)",
             fontsize=7.8, fontweight="bold", bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#000000", lw=1.0))
    ax1.text(4.8, 1.95, "Lipid-Trapped Zone\n(cLogP > 4.5 or LogS < -5.0)",
             fontsize=7.8, fontweight="bold", bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#000000", lw=1.0, ls=":"))

    style_map = {
        "Aqueous-Extractable": dict(c="#000000", marker="o", s=78, edgecolors="#000000", linewidths=0.8),
        "Borderline": dict(c="#808080", marker="^", s=92, edgecolors="#000000", linewidths=0.9),
        "Lipid-Trapped": dict(c="#FFFFFF", marker="s", s=76, edgecolors="#000000", linewidths=1.3),
        "Control (+ve)": dict(c="#000000", marker="*", s=220, edgecolors="#000000", linewidths=0.8),
    }
    for _, row in df.iterrows():
        st = style_map[row["Partition_Class"]]
        ax1.scatter(row["cLogP"], row["ESOL_LogS"], zorder=4, **st)

    label_offsets = {
        "Streptomycin": (0.55, -0.18),
        "Gallic acid": (-0.15, 0.72),
        "Rutin": (-2.55, -0.78),
        "Isoquercetin": (-1.95, 0.85),
        "Catechin": (-2.45, 0.12),
        "Taxifolin": (-2.65, -0.58),
        "Quercetin": (-1.35, -1.25),
        "Ellagic acid": (-3.55, -1.18),
        "Kaempferol": (0.28, -1.28),
        "Naringenin": (0.55, 0.08),
        "Butein": (0.55, 0.85),
        "Tetrahydroamentoflavone": (-3.95, 0.42),
        "Amentoflavone": (-3.15, -0.85),
        "Bhilawanol A (C15:1)": (-3.15, -0.58),
        "Anacardic acid (C15:0)": (0.25, 0.72),
        "Cardanol (C15:3)": (-1.05, 1.55),
        "Beta-sitosterol": (-1.95, -0.82),
        "Stigmasterol": (-1.65, 0.78),
    }
    for name, (dx, dy) in label_offsets.items():
        sub = df[df["Compound"] == name]
        if sub.empty:
            continue
        x, y = float(sub["cLogP"].iloc[0]), float(sub["ESOL_LogS"].iloc[0])
        short = name.replace(" (C15:1)", "").replace(" (C15:0)", "").replace(" (C15:3)", "")
        if short == "Tetrahydroamentoflavone":
            short = "Tetrahydro-\namentoflavone"
        ax1.annotate(short, xy=(x, y), xytext=(x + dx, y + dy), fontsize=7.1, fontweight="bold",
                     arrowprops=dict(arrowstyle="-", color="#333333", lw=0.65), zorder=5)

    ax1.set_title("A. Aqueous vs. Lipid Partitioning of S. anacardium Constituents", pad=10)
    ax1.set_xlabel("Calculated Lipophilicity (RDKit cLogP)")
    ax1.set_ylabel("Predicted Aqueous Solubility (ESOL LogS, log10 mol/L)")
    ax1.grid(True, linestyle=":", color="#BBBBBB", linewidth=0.7, zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#000000", markeredgecolor="#000000", markersize=7.5,
                   label=f"Aqueous-Extractable (n={int((df['Partition_Class']=='Aqueous-Extractable').sum())})"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#808080", markeredgecolor="#000000", markersize=8.0,
                   label=f"Borderline (n={int((df['Partition_Class']=='Borderline').sum())})"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#FFFFFF", markeredgecolor="#000000", markeredgewidth=1.2, markersize=7.5,
                   label=f"Lipid-Trapped (n={int((df['Partition_Class']=='Lipid-Trapped').sum())})"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#000000", markeredgecolor="#000000", markersize=11,
                   label="Streptomycin (+ve control)"),
    ]
    ax1.legend(handles=handles, loc="lower left", fontsize=7.7, frameon=True, facecolor="white", edgecolor="#666666")

    # Panel B: Monochrome hatched grouped bars
    fracs = ["Aqueous-Extractable", "Borderline", "Lipid-Trapped"]
    short_labels, cu_means, pains_means, brenk_means = [], [], [], []
    cu_pct_ge1 = []
    for f in fracs:
        sub = df[df["Partition_Class"] == f]
        short_labels.append(f"{f.replace('-', chr(10))}\n(n={len(sub)})")
        cu_means.append(float(sub["Cu_chelation_motifs"].mean()))
        pains_means.append(float(sub["PAINS_alerts"].mean()))
        brenk_means.append(float(sub["Brenk_alerts"].mean()))
        cu_pct_ge1.append(100.0 * float((sub["Cu_chelation_motifs"] >= 1).mean()))

    x = np.arange(len(fracs))
    w = 0.25
    b1 = ax2.bar(x - w, cu_means, width=w, color="#1F1F1F", edgecolor="#000000", linewidth=0.9, label="Cu(II)-chelation motifs (mean)", zorder=3)
    b2 = ax2.bar(x, pains_means, width=w, color="#E8E8E8", edgecolor="#000000", linewidth=0.9, hatch="///", label="PAINS alerts (mean)", zorder=3)
    b3 = ax2.bar(x + w, brenk_means, width=w, color="#9E9E9E", edgecolor="#000000", linewidth=0.9, hatch="xxx", label="Brenk structural alerts (mean)", zorder=3)

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2.0, h + 0.04, f"{h:.2f}",
                     ha="center", va="bottom", fontsize=7.9, fontweight="bold")

    ax2.set_xticks(x)
    ax2.set_xticklabels(short_labels, fontweight="bold", fontsize=8.6)
    ax2.set_ylabel("Mean Count per Compound")
    ax2.set_ylim(0, max(max(cu_means), max(pains_means), max(brenk_means)) + 0.90)
    ax2.set_title("B. Cu(II)-Chelation Motifs & Safety Alerts by Fraction", pad=10)
    ax2.grid(True, axis="y", linestyle=":", color="#BBBBBB", linewidth=0.7, zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white", edgecolor="#666666")

    callout = (
        "Key Partitioning Insight:\n"
        f"- Aqueous fraction: {cu_pct_ge1[0]:.0f}% carry >=1 Cu(II) site\n"
        "- Lipid-Trapped: bhilawanols/urushiols\n"
        "  & anacardic lipids stay insoluble\n"
        f"  (mean Brenk = {brenk_means[2]:.2f} vs. {brenk_means[0]:.2f} aqueous)"
    )
    ax2.text(0.03, 0.96, callout, transform=ax2.transAxes, va="top", ha="left", fontsize=7.5,
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#000000", lw=0.85))

    fig.suptitle("In-Silico Aqueous Partitioning, Cu(II)-Chelation Capacity, and Safety Alert Triage",
                 fontsize=12.6, fontweight="bold", y=0.985)
    fig.text(0.01, 0.012,
             "Note: All structures verified live via PubChem REST API (n = 24 S. anacardium constituents + Streptomycin control); "
             "descriptors computed with RDKit. Unverified biflavonoid names excluded.",
             fontsize=7.5, style="italic", color="#333333")
    fig.tight_layout(rect=[0, 0.03, 1, 0.945])
    save_native_bw(fig, BW_DIR / "Fig6_Aqueous_Partitioning_and_Safety_bw.png")


def make_fig7_bw() -> None:
    df = pd.read_csv(RESULTS_DIR / "Table7_docking_results.csv")
    val_summary = json.loads((CURATED_DIR / "docking_summary.json").read_text(encoding="utf-8"))["validation"]

    piv = df.pivot(index="Compound", columns="PDB_ID", values="Vina_Affinity_kcal_mol")
    meta = df.drop_duplicates("Compound").set_index("Compound")[["Partition_Class", "eNTRy_polar_proxy_3"]]
    piv = piv.join(meta)
    piv["Mean_Aff"] = piv[["4KFG", "3OIG"]].mean(axis=1)
    piv = piv.sort_values("Mean_Aff", ascending=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 6.9), gridspec_kw={"width_ratios": [1.36, 1.0]}, facecolor="white")

    y = np.arange(len(piv))
    h = 0.37
    short_names = [
        n.replace(" (decoy)", " [decoy]") + (" [+ve]" if piv.loc[n, "Partition_Class"] == "Control (+ve)" else "")
        for n in piv.index
    ]
    vals_ec = piv["4KFG"].values
    vals_bs = piv["3OIG"].values

    for i, name in enumerate(piv.index):
        pcls = piv.loc[name, "Partition_Class"]
        if pcls == "Negative decoy":
            ax1.axhspan(i - 0.48, i + 0.48, facecolor="#EBEBEB", edgecolor="none", zorder=0)
        elif pcls == "Control (+ve)":
            ax1.axhspan(i - 0.48, i + 0.48, facecolor="#F5F5F5", edgecolor="#999999", hatch="...", linewidth=0.3, zorder=0)

    ax1.barh(y - h / 2, vals_ec, height=h, color="#222222", edgecolor="#000000", linewidth=0.75,
             label=f"E. coli GyrB (4KFG, 1.60 A; RMSD={val_summary['4KFG']['mode1_rmsd_a']:.2f} A)", zorder=3)
    ax1.barh(y + h / 2, vals_bs, height=h, color="#DCDCDC", edgecolor="#000000", linewidth=0.75, hatch="///",
             label=f"B. subtilis FabI (3OIG, 1.25 A; RMSD={val_summary['3OIG']['mode1_rmsd_a']:.2f} A)", zorder=3)

    sa_only = piv[piv["Partition_Class"].isin(["Aqueous-Extractable", "Borderline"])]
    best_ec = float(sa_only["4KFG"].min())
    ax1.axvspan(best_ec - 0.5, best_ec + 0.5, facecolor="#E8E8E8", edgecolor="#888888", alpha=0.55, zorder=1,
                label="Vina noise band (+/-0.5 kcal/mol vs. best E. coli hit)")
    ax1.axvline(best_ec, color="#000000", linestyle="--", linewidth=1.1, zorder=2)

    for i, (ve, vb) in enumerate(zip(vals_ec, vals_bs)):
        ax1.text(ve - 0.09, i - h / 2, f"{ve:.2f}", va="center", ha="left", fontsize=6.6, fontweight="bold",
                 bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.85), zorder=5)
        ax1.text(vb - 0.09, i + h / 2, f"{vb:.2f}", va="center", ha="left", fontsize=6.6, fontweight="bold",
                 bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.85), zorder=5)

    ax1.set_yticks(y)
    ax1.set_yticklabels(short_names, fontsize=8.4, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(0.0, float(min(vals_ec.min(), vals_bs.min())) - 1.55)
    ax1.set_xlabel("AutoDock Vina Binding Affinity (kcal/mol, more negative = stronger)")
    ax1.set_title("A. Redocking-Validated Binding Affinities (Aqueous/Borderline + Controls)", pad=10)
    ax1.grid(True, axis="x", linestyle=":", color="#BBBBBB", linewidth=0.7, zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.115), ncol=2, fontsize=7.3,
               frameon=True, facecolor="white", edgecolor="#666666")

    # Panel B
    piv["Delta_EC_minus_BS"] = piv["4KFG"] - piv["3OIG"]
    rng_y = np.zeros(len(piv))
    counts_seen: dict[int, int] = {}
    for i, name in enumerate(piv.index):
        ep = int(piv.loc[name, "eNTRy_polar_proxy_3"])
        c = counts_seen.get(ep, 0)
        counts_seen[ep] = c + 1
        rng_y[i] = ep + (c % 3 - 1) * 0.14 + (c // 3) * 0.16 - 0.14

    d_lim = max(2.2, float(np.max(np.abs(piv["Delta_EC_minus_BS"]))) + 0.65)
    ax2.axvline(0.0, color="#000000", linestyle="--", linewidth=1.1, zorder=1)
    ax2.axvspan(-d_lim, 0.0, facecolor="#FAFAFA", edgecolor="none", zorder=0)
    ax2.axvspan(0.0, d_lim, facecolor="#EBEBEB", edgecolor="none", zorder=0)

    p_style = {
        "Aqueous-Extractable": dict(c="#000000", marker="o", s=78, edgecolors="#000000", linewidths=0.8),
        "Borderline": dict(c="#808080", marker="^", s=92, edgecolors="#000000", linewidths=0.9),
        "Control (+ve)": dict(c="#000000", marker="*", s=220, edgecolors="#000000", linewidths=0.8),
        "Negative decoy": dict(c="#FFFFFF", marker="s", s=74, edgecolors="#000000", linewidths=1.3),
    }
    b_offsets = {
        "D-Glucose": (-0.05, -0.26),
        "myo-Inositol": (-0.62, 0.16),
        "Gallic acid": (-0.52, -0.22),
        "Protocatechuic acid": (-0.12, 0.22),
        "Butein": (0.28, 0.22),
        "Quercetin": (-0.42, -0.34),
        "Catechin": (-0.28, -0.55),
        "Luteolin": (0.55, 0.22),
        "Kaempferol": (0.35, -0.62),
        "Taxifolin": (0.52, 0.16),
        "Ellagic acid": (0.48, -0.24),
        "Sucrose": (0.0, -0.26),
        "Naringenin": (-0.48, 0.22),
        "Isoquercetin": (0.12, -0.28),
        "Streptomycin": (-0.52, -0.28),
        "Rutin": (-0.36, 0.24),
    }

    for i, name in enumerate(piv.index):
        pcls = piv.loc[name, "Partition_Class"]
        dx = float(piv.loc[name, "Delta_EC_minus_BS"])
        dy = float(rng_y[i])
        ax2.scatter(dx, dy, zorder=4, **p_style[pcls])
        short = name.replace(" (decoy)", "")
        if short in b_offsets:
            ox, oy = b_offsets[short]
            ax2.annotate(short, xy=(dx, dy), xytext=(dx + ox, dy + oy),
                         ha="center", va="center", fontsize=6.5, fontweight="bold",
                         arrowprops=dict(arrowstyle="-", color="#444444", lw=0.6), zorder=5)

    ax2.set_xlim(-d_lim, d_lim + 0.30)
    ax2.set_ylim(-0.35, 3.72)
    ax2.set_yticks([0, 1, 2, 3])
    ax2.set_yticklabels(["0/3", "1/3", "2/3", "3/3"], fontweight="bold")
    ax2.set_xlabel("Affinity Delta: E. coli GyrB - B. subtilis FabI (kcal/mol)")
    ax2.set_ylabel("Gram-Negative eNTRy Polar Proxy Score (out of 3)")
    ax2.set_title("B. Target Selectivity, eNTRy Proxy & Wet-Lab ZOI", pad=10)
    ax2.grid(True, linestyle=":", color="#CCCCCC", linewidth=0.7, zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.text(-d_lim + 0.08, 3.50, "<- Stronger on E. coli GyrB", fontsize=7.3, fontweight="bold")
    ax2.text(d_lim + 0.22, 3.50, "Stronger on B. subtilis FabI ->", fontsize=7.3, fontweight="bold", ha="right")

    lhandles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#000000", markeredgecolor="#000000", markersize=7.2, label="Aqueous-Extractable"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#808080", markeredgecolor="#000000", markersize=7.8, label="Borderline"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#000000", markeredgecolor="#000000", markersize=10.5, label="Streptomycin (+ve)*"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#FFFFFF", markeredgecolor="#000000", markeredgewidth=1.2, markersize=7.2, label="Negative decoy (sugars)"),
    ]
    ax2.legend(handles=lhandles, loc="lower left", fontsize=7.0, frameon=True, facecolor="white", edgecolor="#666666")

    # White backdrop rectangle behind inset including ticks & title
    bg_rect = mpatches.FancyBboxPatch(
        (0.55, 0.015), 0.435, 0.39, boxstyle="square,pad=0",
        transform=ax2.transAxes, facecolor="white", edgecolor="#999999", linewidth=0.7, zorder=6,
    )
    ax2.add_patch(bg_rect)
    inset = ax2.inset_axes([0.615, 0.115, 0.35, 0.235], zorder=7)
    inset.set_facecolor("white")
    ib = inset.bar([0, 1], [29.0, 25.0], color=["#222222", "#DCDCDC"], edgecolor="#000000", linewidth=0.8, width=0.56)
    ib[1].set_hatch("///")
    inset.set_xticks([0, 1])
    inset.set_xticklabels(["E. coli\n(Gram -)", "B. subtilis\n(Gram +)"])
    inset.axhline(15.0, color="#000000", linestyle=":", linewidth=0.9)
    inset.axhline(27.0, color="#444444", linestyle="--", linewidth=0.9)
    inset.text(0, 29.8, "29 mm\n(193%)", ha="center", va="bottom", fontsize=6.2, fontweight="bold")
    inset.text(1, 25.8, "25 mm\n(93%)", ha="center", va="bottom", fontsize=6.2, fontweight="bold")
    inset.set_ylim(0, 44.0)
    inset.set_title("Wet-Lab ZOI (vs. Strep %)", fontsize=6.9, fontweight="bold", pad=3)
    inset.tick_params(axis="both", labelsize=6.2)
    inset.spines["top"].set_visible(False)
    inset.spines["right"].set_visible(False)

    fig.suptitle("Redocking-Validated Molecular Docking & Antibacterial Selectivity Context",
                 fontsize=12.6, fontweight="bold", y=0.985)
    fig.text(0.01, 0.010,
             "*Note: Streptomycin targets the 30S ribosome (shown as a chemical comparator, not a native GyrB/FabI inhibitor). "
             "Vina v1.2.5 scores (exhaustiveness=12, 9 poses) estimate single-target binding enthalpy; crude extract ZOI reflects uptake, efflux, and synergy.",
             fontsize=7.2, style="italic", color="#333333")
    fig.tight_layout(rect=[0, 0.028, 1, 0.945])
    save_native_bw(fig, BW_DIR / "Fig7_Docking_and_Selectivity_bw.png")


def main() -> None:
    make_fig0_bw()
    make_fig1_bw()
    make_fig2_bw()
    make_fig3_bw()
    make_fig4_bw()
    make_fig5_bw()
    make_fig6_bw()
    make_fig7_bw()
    print(f"\nAll 8 native mode='L' B&W figures generated in {BW_DIR}")


if __name__ == "__main__":
    main()
