#!/usr/bin/env python3
"""
Generate polished, publication-grade full-color 300-DPI figures (Fig0-Fig7) in figures/.
Source raw instrument files and photographs remain untouched.

Palette:
  Deep forest green : #1B7837 (Cu / E. coli / Aqueous-Extractable / Positive)
  Steel blue        : #2166AC (Ag / B. subtilis / GyrB 4KFG / Borderline)
  Crimson           : #B2182B (Tauc edge / Comp. 2 / Streptomycin ref / Lipid-Trapped)
  Muted orange      : #D95F02 (Comp. 1 / Brenk / Streptomycin marker)
  Slate gray        : #4D4D4D (Seed extract / Neutral / Decoys)

All titles, axis labels, legends, and callouts use proper Unicode/mathtext
notation (cm⁻¹, ΔA, R², hν, Cu²⁺, Cu⁰, SO₄²⁻, NO₃⁻, Å, °C, ±, ≤, ≥) with
zero literal underscores or ASCII caret operators.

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
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageEnhance
from scipy import ndimage
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "raw"
PHOTOS_DIR = RAW_DIR / "photos"
RESULTS_DIR = ROOT / "results"
CURATED_DIR = ROOT / "data" / "curated"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Cohesive publication palette
C_GREEN = "#1B7837"
C_BLUE = "#2166AC"
C_RED = "#B2182B"
C_ORANGE = "#D95F02"
C_SLATE = "#4D4D4D"
C_LIGHT_SLATE = "#8C96A0"
C_BORDER = "#CBD5E1"
C_BG_GREEN = "#EAF4EC"
C_BG_BLUE = "#EBF2F8"
C_BG_RED = "#FAEBEE"
C_BG_GRAY = "#F3F4F6"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "mathtext.fontset": "dejavusans",
    "font.size": 9.2,
    "axes.titlesize": 11.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.8,
    "axes.labelweight": "bold",
    "xtick.labelsize": 8.6,
    "ytick.labelsize": 8.6,
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "text.color": "#1A1A1A",
    "axes.labelcolor": "#1A1A1A",
    "xtick.color": "#1A1A1A",
    "ytick.color": "#1A1A1A",
})


def save_color(fig: plt.Figure, out_path: Path, dpi: int = 300) -> None:
    fig.savefig(out_path, dpi=dpi, facecolor="white")
    plt.close(fig)
    with Image.open(out_path) as im:
        if im.mode != "RGB":
            im.convert("RGB").save(out_path, format="PNG", dpi=(dpi, dpi))
    print(f"Saved RGB {out_path.name} ({out_path.stat().st_size:,} bytes)")


def gentle_white_balance(img: Image.Image, target_pct: float = 82.0, target_val: float = 205.0,
                         strength: float = 0.45, contrast: float = 1.06, sharpness: float = 1.08) -> Image.Image:
    """Apply mild global gain balance without distorting local features or halos."""
    arr = np.asarray(img.convert("RGB"), dtype=np.float32)
    ch_pct = np.percentile(arr.reshape(-1, 3), target_pct, axis=0)
    mean_pct = float(np.mean(ch_pct))
    if mean_pct > 25.0:
        # Neutralize color cast gently + align brightness slightly
        wb_gain = mean_pct / np.maximum(ch_pct, 20.0)
        wb_gain = 1.0 + strength * (wb_gain - 1.0)
        bright_gain = np.clip(target_val / max(mean_pct, 1.0), 0.90, 1.20)
        gain = wb_gain * (1.0 + 0.55 * (bright_gain - 1.0))
        arr = np.clip(arr * gain[None, None, :], 0, 255)
    out = Image.fromarray(arr.astype(np.uint8), mode="RGB")
    out = ImageEnhance.Contrast(out).enhance(contrast)
    out = ImageEnhance.Sharpness(out).enhance(sharpness)
    return out


def crop_to_aspect(img: Image.Image, target_ratio: float, v_bias: float = 0.5) -> Image.Image:
    """Center-crop image cleanly to target width/height aspect ratio."""
    w, h = img.size
    cur = w / h
    if cur > target_ratio:
        nw = int(round(h * target_ratio))
        x0 = (w - nw) // 2
        return img.crop((x0, 0, x0 + nw, h))
    else:
        nh = int(round(w / target_ratio))
        y0 = int(round((h - nh) * v_bias))
        y0 = max(0, min(h - nh, y0))
        return img.crop((0, y0, w, y0 + nh))


def load_uvvis(path: Path) -> tuple[np.ndarray, np.ndarray]:
    xs, ys = [], []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        parts = line.strip().split()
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


def make_fig0() -> None:
    fig = plt.figure(figsize=(12.6, 7.2), facecolor="white")
    gs = fig.add_gridspec(2, 6, height_ratios=[1.0, 1.0], hspace=0.28, wspace=0.22,
                          left=0.03, right=0.97, top=0.87, bottom=0.04)

    # Uniform clean aspect ratios per row: top row 3x 1.05:1, bottom row D 0.90:1 + E 1.88:1
    specs = [
        (gs[0, 0:2], "01_semecarpus_seed_powder.jpg", "A. Shade-Dried Seed Powder", 1.06, 0.50, 75.0, 198.0),
        (gs[0, 2:4], "02_aqueous_seed_extract_prep.jpg", "B. Aqueous Extraction (60–70 °C)", 1.06, 0.45, 85.0, 210.0),
        (gs[0, 4:6], "03_agno3_cuso4_precursors.jpg", r"C. 1 mM AgNO$_3$ and CuSO$_4$ Precursors", 1.06, 0.55, 80.0, 202.0),
        (gs[1, 0:2], "04_extract_water_control_1to9.jpg", "D. 1:9 Extract : Water Control", 0.92, 0.55, 80.0, 208.0),
        (gs[1, 2:6], "05_ag_cu_reaction_mixtures.jpg", "E. 1:9 Ag (Left) and Cu (Right) Mixtures (<5 min)", 1.88, 0.50, 82.0, 205.0),
    ]
    for spec, fname, title, ratio, vbias, tpct, tval in specs:
        ax = fig.add_subplot(spec)
        with Image.open(PHOTOS_DIR / fname) as im:
            im = crop_to_aspect(im.convert("RGB"), ratio, v_bias=vbias)
            im = gentle_white_balance(im, target_pct=tpct, target_val=tval, strength=0.35, contrast=1.06, sharpness=1.10)
            arr = np.asarray(im)
        ax.imshow(arr)
        ax.set_title(title, fontsize=9.8, fontweight="bold", pad=8)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_edgecolor("#B0BAC5")
            sp.set_linewidth(1.1)

    fig.suptitle(
        "Wet-Lab Workflow: Semecarpus anacardium Seed Extraction and Metal Salt Reactions",
        fontsize=12.6, fontweight="bold", y=0.955,
    )
    save_color(fig, FIG_DIR / "Fig0_WetLab_Workflow.png")


def make_fig1() -> None:
    wl, y_ext = load_uvvis(RAW_DIR / "Extract.txt")
    _, y_ag = load_uvvis(RAW_DIR / "Ag.txt")
    _, y_cu = load_uvvis(RAW_DIR / "Cu.txt")
    m = (wl >= 250.0) & (wl <= 800.0)
    w, ext, ag, cu = wl[m], y_ext[m], y_ag[m], y_cu[m]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.1), facecolor="white")

    ax1.axvspan(380, 500, color=C_BG_GREEN, alpha=0.85, zorder=0, label="380–500 nm spectral window")
    ax1.plot(w, cu, color=C_GREEN, linewidth=2.1, label=r"Cu mixture (1:9, 1 mM CuSO$_4$)", zorder=3)
    ax1.plot(w, ag, color=C_BLUE, linestyle="--", linewidth=1.8, label=r"Ag mixture (1:9, 1 mM AgNO$_3$)", zorder=3)
    ax1.plot(w, ext, color=C_SLATE, linestyle=":", linewidth=2.0, label="Aqueous seed extract", zorder=3)

    ax1.scatter([269.6, 432.6], [0.477707, 0.864615], s=42, color=C_GREEN, edgecolor="white", linewidth=0.6, zorder=5)
    ax1.scatter([287.8], [0.250174], s=40, color=C_BLUE, marker="s", edgecolor="white", linewidth=0.6, zorder=5)
    ax1.scatter([288.0], [0.208265], s=44, color=C_SLATE, marker="^", edgecolor="white", linewidth=0.6, zorder=5)

    ax1.annotate("269.6 nm (0.478)", xy=(269.6, 0.478), xytext=(258, 0.62), fontsize=8.0, fontweight="bold",
                 color=C_GREEN, arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=0.95))
    ax1.annotate("432.6 nm (A = 0.865)\nFWHM = 30.83 nm", xy=(432.6, 0.865), xytext=(512, 0.72),
                 fontsize=8.1, fontweight="bold", color=C_GREEN,
                 bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=C_GREEN, lw=0.95),
                 arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.0))
    ax1.annotate("287.8 nm (0.250)", xy=(287.8, 0.250), xytext=(307, 0.31), fontsize=7.9, fontweight="bold",
                 color=C_BLUE, arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.9))
    ax1.annotate("288.0 nm (0.208)", xy=(288.0, 0.208), xytext=(307, 0.11), fontsize=7.9, fontweight="bold",
                 color=C_SLATE, arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.9))

    ax1.set_xlim(250, 800)
    ax1.set_ylim(0.0, 1.12)
    ax1.set_xlabel("Wavelength (nm)")
    ax1.set_ylabel("Absorbance (a.u.)")
    ax1.set_title("A. Raw UV-Vis Absorption Spectra (250–800 nm)", pad=9)
    ax1.grid(True, linestyle=":", color="#CBD5E1", linewidth=0.7)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#B0BAC5")

    da_cu = cu - ext
    da_ag = ag - ext
    ax2.axvspan(400, 450, color=C_BG_BLUE, alpha=0.85, zorder=0, label="Expected Ag SPR window (400–450 nm)")
    ax2.axhline(0.0, color="#8C96A0", linestyle="--", linewidth=0.9, zorder=1)
    ax2.plot(w, da_cu, color=C_GREEN, linewidth=2.1, label="ΔA (Cu − extract)", zorder=3)
    ax2.plot(w, da_ag, color=C_BLUE, linestyle="--", linewidth=1.9, label="ΔA (Ag − extract)", zorder=3)
    ax2.scatter([432.6], [0.672389], s=44, color=C_GREEN, edgecolor="white", linewidth=0.6, zorder=5)

    ax2.annotate("Discrete Cu species\n432.6 nm (ΔA = +0.672)", xy=(432.6, 0.672), xytext=(510, 0.56),
                 fontsize=8.1, fontweight="bold", color=C_GREEN,
                 bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=C_GREEN, lw=0.95),
                 arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.0))
    ax2.annotate("Flat Ag offset only\n(mean ΔA = +0.0438; no SPR)", xy=(425, 0.044), xytext=(485, 0.15),
                 fontsize=8.0, fontweight="bold", color=C_BLUE,
                 bbox=dict(boxstyle="round,pad=0.32", fc="white", ec=C_BLUE, lw=0.95),
                 arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.0))

    ax2.set_xlim(250, 800)
    ax2.set_ylim(-0.02, 0.84)
    ax2.set_xlabel("Wavelength (nm)")
    ax2.set_ylabel("Difference Absorbance ΔA (a.u.)")
    ax2.set_title("B. Extract-Subtracted Difference Spectra (ΔA)", pad=9)
    ax2.grid(True, linestyle=":", color="#CBD5E1", linewidth=0.7)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#B0BAC5")

    fig.tight_layout(w_pad=2.4)
    save_color(fig, FIG_DIR / "Fig1_UVVis_Overlay_and_Difference.png")


def make_fig2() -> None:
    wl, y_cu = load_uvvis(RAW_DIR / "Cu.txt")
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
    li = np.where(yp[:pk_i] <= half)[0][-1]
    xl = np.interp(half, [yp[li], yp[li + 1]], [wp[li], wp[li + 1]])
    ri = pk_i + np.where(yp[pk_i:] <= half)[0][0]
    xr = np.interp(half, [yp[ri], yp[ri - 1]], [wp[ri], wp[ri - 1]])
    fwhm_obs = xr - xl

    hv = 1239.84193 / wl
    tauc = (y_corr * hv) ** 2
    tm = (wl >= 435.0) & (wl <= 439.0)
    sl, ic = np.polyfit(hv[tm], tauc[tm], 1)
    eg = -ic / sl
    r2_t = 1.0 - np.sum((tauc[tm] - (sl * hv[tm] + ic)) ** 2) / np.sum((tauc[tm] - np.mean(tauc[tm])) ** 2)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.1), facecolor="white")

    ax1.fill_between(x_plot, 0, g1, color=C_ORANGE, alpha=0.25, label=f"Component 1: {m1:.1f} nm (FWHM {f1:.1f} nm)", zorder=1)
    ax1.plot(x_plot, g1, color=C_ORANGE, linewidth=1.1, alpha=0.9, zorder=2)
    ax1.fill_between(x_plot, 0, g2, color=C_RED, alpha=0.25, label=f"Component 2: {m2:.1f} nm (FWHM {f2:.1f} nm)", zorder=1)
    ax1.plot(x_plot, g2, color=C_RED, linewidth=1.1, alpha=0.9, zorder=2)
    ax1.plot(wp, yp, color=C_GREEN, linewidth=2.2, label="Baseline-corrected Cu band", zorder=4)
    ax1.plot(x_plot, g_sum, color="#1A1A1A", linestyle="--", linewidth=1.6,
             label=f"Two-Gaussian sum fit (R² = {r2_g:.5f})", zorder=5)

    ax1.annotate("", xy=(xr, half), xytext=(xl, half), arrowprops=dict(arrowstyle="<->", color=C_SLATE, lw=1.2), zorder=6)
    ax1.text(0.5 * (xl + xr), half - 0.044, f"Observed FWHM = {fwhm_obs:.2f} nm",
             ha="center", va="top", fontsize=8.0, fontweight="bold", color="#1A1A1A",
             bbox=dict(boxstyle="round,pad=0.26", fc="white", ec=C_SLATE, lw=0.85), zorder=6)

    ax1.set_xlim(380, 470)
    ax1.set_ylim(0, 0.64)
    ax1.set_xlabel("Wavelength (nm)")
    ax1.set_ylabel(r"Baseline-Corrected Absorbance $A_{\mathrm{corr}}$ (a.u.)")
    ax1.set_title("A. Two-Gaussian Deconvolution of Cu Reaction Band", pad=9)
    ax1.grid(True, linestyle=":", color="#CBD5E1", linewidth=0.7)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper left", fontsize=7.5, frameon=True, facecolor="white", edgecolor="#B0BAC5")

    pm = (hv >= 2.60) & (hv <= 3.05)
    ord_i = np.argsort(hv[pm])
    ax2.plot(hv[pm][ord_i], tauc[pm][ord_i], color=C_GREEN, linewidth=2.1, label="Baseline-corrected Cu spectrum", zorder=3)
    hv_line = np.linspace(eg, float(hv[tm].max()) + 0.008, 60)
    ax2.plot(hv_line, sl * hv_line + ic, color=C_RED, linestyle="--", linewidth=1.9,
             label=f"Linear edge fit (435–439 nm, R² = {r2_t:.5f})", zorder=4)
    ax2.axvline(eg, color=C_RED, linestyle=":", linewidth=1.0, alpha=0.8, zorder=1)
    ax2.scatter([eg], [0.0], s=60, color=C_RED, edgecolor="white", linewidth=0.7, zorder=6)

    ax2.annotate(
        f"Exploratory E$_g$ = {eg:.3f} eV\nBulk Cu$_2$O: ~2.1–2.2 eV\nCu(II)–flavonoid LMCT:\n~2.8–3.0 eV",
        xy=(eg, 0.04), xytext=(2.615, 0.78), fontsize=7.9, fontweight="bold", color="#1A1A1A",
        bbox=dict(boxstyle="round,pad=0.34", fc="white", ec=C_RED, lw=0.95),
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.0),
    )

    ax2.set_xlim(2.60, 3.05)
    ax2.set_ylim(-0.06, 2.25)
    ax2.set_xlabel(r"Photon Energy $h\nu$ (eV)")
    ax2.set_ylabel(r"$(A_{\mathrm{corr}} \cdot h\nu)^2$ (a.u.$^2\cdot$eV$^2$)")
    ax2.set_title("B. Exploratory Direct-Allowed Tauc Plot (Cu Species)", pad=9)
    ax2.grid(True, linestyle=":", color="#CBD5E1", linewidth=0.7)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper left", fontsize=7.5, frameon=True, facecolor="white", edgecolor="#B0BAC5")

    fig.tight_layout(w_pad=2.4)
    save_color(fig, FIG_DIR / "Fig2_Cu_Deconvolution_and_Tauc.png")


def make_fig3() -> None:
    wn, t_ag = load_ftir(RAW_DIR / "Batra-Ag 6 OCT 2026 1.txt")
    _, t_cu = load_ftir(RAW_DIR / "Batra-Cu 6 OCT 2026 1.txt")
    a_ag = -np.log10(np.clip(t_ag, 1e-6, None) / 100.0)
    a_cu = -np.log10(np.clip(t_cu, 1e-6, None) / 100.0)
    da = a_cu - a_ag

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.1), facecolor="white")

    ax1.plot(wn, t_ag, color=C_BLUE, linewidth=1.8, label="Ag mixture (unwashed aqueous)")
    ax1.plot(wn, t_cu, color=C_GREEN, linestyle="--", linewidth=1.7, label="Cu mixture (unwashed aqueous)")
    ax1.annotate("3325 / 3323\n(O-H water)", xy=(3324, 49.0), xytext=(3324, 24), ha="center",
                 fontsize=7.6, fontweight="bold", arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.85))
    ax1.annotate("2110 / 2112\n(H$_2$O comb.)", xy=(2111, 95.5), xytext=(2111, 78), ha="center",
                 fontsize=7.5, fontweight="bold", arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.85))
    ax1.annotate("1636\n(H-O-H / C=O)", xy=(1635.6, 70.7), xytext=(1635.6, 46), ha="center",
                 fontsize=7.5, fontweight="bold", arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.85))
    ax1.annotate("1387\n(C-H / C-N)", xy=(1386.8, 90.2), xytext=(1260, 76), ha="center",
                 fontsize=7.5, fontweight="bold", arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.85))
    ax1.text(470, 11, "<500\n(Limit)", ha="center", fontsize=7.3, fontweight="bold", color=C_SLATE)

    ax1.set_xlim(4000, 399)
    ax1.set_ylim(5, 106)
    ax1.set_xlabel(r"Wavenumber (cm$^{-1}$)")
    ax1.set_ylabel("Transmittance (%T)")
    ax1.set_title("A. Raw Aqueous FTIR Overlay (Ag vs. Cu Mixtures)", pad=9)
    ax1.grid(True, linestyle=":", color="#CBD5E1", linewidth=0.7)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="lower left", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#B0BAC5")

    fm = (wn >= 900) & (wn <= 1800)
    wf, daf = wn[fm], da[fm]
    da_smooth = savgol_filter(daf, 11, 3)

    ax2.axvspan(1240, 1280, color=C_BG_GREEN, alpha=0.95, zorder=0)
    ax2.axvspan(1120, 1170, color="#FDF0E6", alpha=0.95, zorder=0)
    ax2.axhline(0.0, color="#8C96A0", linestyle="--", linewidth=0.9, zorder=1)
    ax2.plot(wf, daf, color=C_LIGHT_SLATE, linewidth=0.95, alpha=0.8, label=r"Raw $\Delta A$ ($A_{\mathrm{Cu}} - A_{\mathrm{Ag}}$)", zorder=2)
    ax2.plot(wf, da_smooth, color=C_GREEN, linewidth=2.05, label=r"Smoothed $\Delta A$ (water cancelled)", zorder=3)

    y1387 = float(da_smooth[np.argmin(np.abs(wf - 1386.8))])
    y1260 = float(da_smooth[np.argmin(np.abs(wf - 1259.5))])
    y1144 = float(da_smooth[np.argmin(np.abs(wf - 1143.8))])
    ax2.annotate("1386.8 cm$^{-1}$\n(Matrix C-H)", xy=(1386.8, y1387), xytext=(1525, 0.0057), ha="center",
                 fontsize=7.6, fontweight="bold", color=C_SLATE,
                 arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.9))
    ax2.annotate("1259.5 cm$^{-1}$\n(Cu-only C-O)", xy=(1259.5, y1260), xytext=(1295, 0.0067), ha="center",
                 fontsize=7.6, fontweight="bold", color=C_GREEN,
                 bbox=dict(boxstyle="round,pad=0.24", fc="white", ec=C_GREEN, lw=0.85),
                 arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=0.95))
    ax2.annotate("1143.8 cm$^{-1}$\n(C-O-C / SO$_4^{2-}$)", xy=(1143.8, y1144), xytext=(1050, 0.0069), ha="center",
                 fontsize=7.6, fontweight="bold", color=C_ORANGE,
                 bbox=dict(boxstyle="round,pad=0.24", fc="white", ec=C_ORANGE, lw=0.85),
                 arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=0.95))

    ax2.set_xlim(1800, 900)
    ax2.set_ylim(-0.0008, 0.0082)
    ax2.set_xlabel(r"Wavenumber (cm$^{-1}$)")
    ax2.set_ylabel(r"Absorbance Difference $\Delta A$ ($A_{\mathrm{Cu}} - A_{\mathrm{Ag}}$)")
    ax2.set_title("B. Water-Cancelled Fingerprint Difference (1800–900 cm$^{-1}$)", pad=9)
    ax2.grid(True, linestyle=":", color="#CBD5E1", linewidth=0.7)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="lower right", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#B0BAC5")

    fig.tight_layout(w_pad=2.4)
    save_color(fig, FIG_DIR / "Fig3_FTIR_Overlay_and_Difference.png")


def make_fig4() -> None:
    df = pd.read_csv(RESULTS_DIR / "Table1_phytochemical_screening.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.7), gridspec_kw={"width_ratios": [1.75, 1.0]}, facecolor="white")

    n = len(df)
    ax1.set_xlim(-0.05, 2.08)
    ax1.set_ylim(-0.55, n - 0.35)
    ax1.invert_yaxis()

    for i, row in df.iterrows():
        res = str(row["Seed_Extract_Result"]).strip()
        obs = str(row["Experimental_Observation"]).strip()
        if res == "Positive":
            box = FancyBboxPatch((0.02, i - 0.37), 0.92, 0.74, boxstyle="round,pad=0.02,rounding_size=0.06",
                                 facecolor=C_BG_GREEN, edgecolor=C_GREEN, linewidth=1.3)
            ax1.add_patch(box)
            ax1.text(0.48, i, f"POSITIVE\n({obs})", ha="center", va="center", fontsize=7.9, fontweight="bold", color=C_GREEN)
        else:
            box = FancyBboxPatch((0.02, i - 0.37), 0.92, 0.74, boxstyle="round,pad=0.02,rounding_size=0.06",
                                 facecolor=C_BG_RED, edgecolor=C_RED, linewidth=1.1, linestyle="--")
            ax1.add_patch(box)
            ax1.text(0.48, i, f"NEGATIVE\n({obs})", ha="center", va="center", fontsize=7.9, fontweight="bold", color=C_RED)

        leaf = str(row["Leaf_Extract_Mohanta_2020"]).strip()
        if leaf.startswith("Positive"):
            box2 = FancyBboxPatch((1.06, i - 0.37), 0.92, 0.74, boxstyle="round,pad=0.02,rounding_size=0.06",
                                  facecolor=C_BG_GREEN, edgecolor=C_GREEN, linewidth=1.3)
            ax1.add_patch(box2)
            ax1.text(1.52, i, "POSITIVE", ha="center", va="center", fontsize=8.0, fontweight="bold", color=C_GREEN)
        elif leaf.startswith("Negative"):
            box2 = FancyBboxPatch((1.06, i - 0.37), 0.92, 0.74, boxstyle="round,pad=0.02,rounding_size=0.06",
                                  facecolor=C_BG_RED, edgecolor=C_RED, linewidth=1.1, linestyle="--")
            ax1.add_patch(box2)
            ax1.text(1.52, i, "NEGATIVE", ha="center", va="center", fontsize=8.0, fontweight="bold", color=C_RED)
        else:
            box2 = FancyBboxPatch((1.06, i - 0.37), 0.92, 0.74, boxstyle="round,pad=0.02,rounding_size=0.06",
                                  facecolor=C_BG_GRAY, edgecolor="#94A3B8", linewidth=0.9, linestyle=":")
            ax1.add_patch(box2)
            ax1.text(1.52, i, "Not Reported", ha="center", va="center", fontsize=7.9, style="italic", color=C_SLATE)

    ax1.set_yticks(range(n))
    ax1.set_yticklabels(df["Phytochemical_Class"].tolist(), fontsize=9.1, fontweight="bold")
    ax1.set_xticks([0.48, 1.52])
    ax1.set_xticklabels(["Present Study\nAqueous Seed Extract", "Mohanta et al. (2020)\nAqueous Leaf Extract"],
                        fontsize=8.9, fontweight="bold")
    ax1.tick_params(length=0)
    for sp in ax1.spines.values():
        sp.set_visible(False)
    ax1.set_title("A. Qualitative Phytochemical Profile (Seed vs. Leaf)", pad=10)

    n_pos = int((df["Seed_Extract_Result"] == "Positive").sum())
    n_neg = int((df["Seed_Extract_Result"] == "Negative").sum())
    n_inv = int(df["Seed_vs_Leaf_Comparison"].str.contains("Inverted", case=False, na=False).sum())

    cats = ["Detected\nin Seed", "Not Detected\nin Seed", "Inverted vs.\nLeaf Profile"]
    vals = [n_pos, n_neg, n_inv]
    bars = ax2.bar(cats, vals, width=0.58, edgecolor="#1A1A1A", linewidth=0.8,
                   color=[C_GREEN, C_RED, C_BLUE], zorder=3)
    for b, v in zip(bars, vals):
        ax2.text(b.get_x() + b.get_width() / 2, v + 0.16, f"{v} / {n}", ha="center", va="bottom",
                 fontsize=9.2, fontweight="bold", color="#1A1A1A")

    ax2.set_ylim(0, 7.2)
    ax2.set_ylabel(f"Number of Phytochemical Classes (out of {n})")
    ax2.set_title("B. Aqueous Seed Extract Class Summary", pad=10)
    ax2.grid(True, axis="y", linestyle=":", color="#CBD5E1", linewidth=0.7, zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    for lbl in ax2.get_xticklabels():
        lbl.set_fontweight("bold")

    fig.text(
        0.50, 0.015,
        "Note: Green = positive; red dashed = negative; gray dotted = not reported. "
        "Absence of aqueous phenolics and tannins reflects low water solubility of oil-associated bhilawanols and anacardic lipids.",
        fontsize=7.3, style="italic", color=C_SLATE, ha="center",
    )
    fig.tight_layout(rect=[0, 0.04, 1, 1], w_pad=2.2)
    save_color(fig, FIG_DIR / "Fig4_Phytochemical_Screening_Matrix.png")


def extract_circular_dish(photo_path: Path, rotate_cw: int = 0, out_size: int = 640,
                          inner_trim: float = 0.965, target_bg_val: float = 196.0) -> Image.Image:
    """Detect circular Petri dish on dark bench, mask cleanly on pure white, normalize globally."""
    with Image.open(photo_path) as im:
        rgb = im.convert("RGB")
    if rotate_cw == 90:
        rgb = rgb.transpose(Image.Transpose.ROTATE_270)
    elif rotate_cw == 180:
        rgb = rgb.transpose(Image.Transpose.ROTATE_180)
    elif rotate_cw == 270:
        rgb = rgb.transpose(Image.Transpose.ROTATE_90)

    arr = np.asarray(rgb, dtype=np.float32)
    h, w, _ = arr.shape
    lum = 0.299 * arr[:, :, 0] + 0.587 * arr[:, :, 1] + 0.114 * arr[:, :, 2]

    # Adaptive dark-bench threshold: dishes are bright vs dark countertop (<= ~65)
    p25 = float(np.percentile(lum, 25))
    p75 = float(np.percentile(lum, 75))
    thresh = max(72.0, min(115.0, p25 + 0.42 * (p75 - p25)))
    mask = lum > thresh
    mask = ndimage.binary_opening(mask, iterations=2)
    mask = ndimage.binary_closing(mask, iterations=3)
    mask = ndimage.binary_fill_holes(mask)

    lbl, nlab = ndimage.label(mask)
    if nlab == 0:
        cx, cy, r = w / 2.0, h / 2.0, min(w, h) * 0.46
        dish_mask = np.ones((h, w), dtype=bool)
    else:
        sizes = ndimage.sum(mask, lbl, range(1, nlab + 1))
        main_lbl = int(np.argmax(sizes)) + 1
        dish_mask = lbl == main_lbl
        ys, xs = np.where(dish_mask)
        x0, x1 = float(xs.min()), float(xs.max())
        y0, y1 = float(ys.min()), float(ys.max())
        cx = 0.5 * (x0 + x1)
        cy = 0.5 * (y0 + y1)
        # Fit circle radius using bounding box min-half-span (handles slight edge clipping gracefully)
        rx = 0.5 * (x1 - x0)
        ry = 0.5 * (y1 - y0)
        r = 0.5 * (rx + ry) * inner_trim

    # Gentle global white-balance & brightness alignment using ONLY agar lawn interior (r < 0.80)
    yy, xx = np.ogrid[:h, :w]
    lawn_mask = ((xx - cx) ** 2 + (yy - cy) ** 2) <= (0.78 * r) ** 2
    lawn_px = arr[lawn_mask & (lum > 90.0)]
    if lawn_px.shape[0] > 100:
        p65 = np.percentile(lawn_px, 65, axis=0)
        mean_p = float(np.mean(p65))
        if mean_p > 30.0:
            # Mild neutral correction preserving natural agar tone & untouched halos
            wb = mean_p / np.maximum(p65, 25.0)
            wb = 1.0 + 0.52 * (wb - 1.0)
            br = np.clip(target_bg_val / mean_p, 0.92, 1.25)
            gain = wb * (1.0 + 0.65 * (br - 1.0))
            arr = np.clip(arr * gain[None, None, :], 0, 255)

    # Mild global contrast & sharpness without altering halo geometry
    norm_img = Image.fromarray(arr.astype(np.uint8), mode="RGB")
    norm_img = ImageEnhance.Contrast(norm_img).enhance(1.06)
    norm_img = ImageEnhance.Sharpness(norm_img).enhance(1.10)

    # Place centered onto pure white square canvas with slight breathing room for outer ring
    pad_frac = 1.06
    side = int(round(2.0 * r * pad_frac))
    canvas = Image.new("RGB", (side, side), (255, 255, 255))
    paste_x = int(round(side / 2.0 - cx))
    paste_y = int(round(side / 2.0 - cy))
    canvas.paste(norm_img, (paste_x, paste_y))

    # Supersampled 2x anti-aliased circular mask centered on the square canvas
    ss = 2
    m_im = Image.new("L", (side * ss, side * ss), 0)
    md = ImageDraw.Draw(m_im)
    cr = r * ss
    cxy = (side * ss) / 2.0
    md.ellipse((cxy - cr, cxy - cr, cxy + cr, cxy + cr), fill=255)
    alpha = m_im.resize((side, side), Image.Resampling.LANCZOS)

    white = Image.new("RGB", (side, side), (255, 255, 255))
    framed = Image.composite(canvas, white, alpha)
    framed = framed.resize((out_size, out_size), Image.Resampling.LANCZOS)

    # Crisp subtle circular border around dish rim
    draw = ImageDraw.Draw(framed)
    br = (out_size / 2.0) / pad_frac
    bc = out_size / 2.0
    draw.ellipse((bc - br, bc - br, bc + br, bc + br), outline=(85, 95, 108), width=3)
    return framed


def add_plate_callouts(ax: plt.Axes, callouts: list[tuple[tuple[float, float], tuple[float, float], str, str]]) -> None:
    """Place crisp horizontal vector callouts outside the dish pointing cleanly to wells."""
    for (wx, wy), (tx, ty), text, color in callouts:
        ha = "left" if tx >= wx + 0.05 else ("right" if tx <= wx - 0.05 else "center")
        ax.annotate(
            text, xy=(wx, wy), xytext=(tx, ty),
            xycoords="axes fraction", textcoords="axes fraction",
            ha=ha, va="center", fontsize=6.7, fontweight="bold", color=color,
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=color, lw=0.65, alpha=0.96),
            arrowprops=dict(arrowstyle="-", color=color, lw=0.7, shrinkA=1, shrinkB=2),
            annotation_clip=False, zorder=10,
        )


def make_fig5() -> None:
    df = pd.read_csv(RESULTS_DIR / "Table5_antibacterial_zoi.csv")
    fig = plt.figure(figsize=(13.4, 8.8), facecolor="white")
    gs = fig.add_gridspec(2, 4, height_ratios=[1.12, 1.0], hspace=0.40, wspace=0.34,
                          left=0.06, right=0.97, top=0.89, bottom=0.105)

    # Exact dish extraction & orientation (plate C rotated 90° CW so well labels read upright)
    plates = [
        (0, "06_plate_B_subtilis_test.jpg", 0, "A. B. subtilis (Test)", [
            ((0.64, 0.59), (0.76, 0.90), "Extract\n(25 mm)", C_GREEN),
            ((0.25, 0.53), (-0.02, 0.62), "Ag\n(1:9)", C_BLUE),
            ((0.50, 0.25), (0.50, -0.06), "Cu (1:9)", C_SLATE),
        ]),
        (1, "07_plate_B_subtilis_controls.jpg", 0, "B. B. subtilis (Controls)", [
            ((0.33, 0.56), (-0.02, 0.78), "Strep\n(27 mm)", C_RED),
            ((0.69, 0.50), (0.98, 0.60), "EtOH", C_SLATE),
            ((0.51, 0.27), (0.50, -0.06), "Water", C_SLATE),
        ]),
        (2, "08_plate_E_coli_test.jpg", 90, "C. E. coli (Test)", [
            ((0.46, 0.70), (0.14, 0.90), "Extract\n(29 mm)", C_GREEN),
            ((0.68, 0.44), (0.98, 0.34), "Cu\n(1:9)", C_SLATE),
            ((0.29, 0.45), (-0.02, 0.32), "Ag\n(1:9)", C_BLUE),
        ]),
        (3, "09_plate_E_coli_controls.jpg", 0, "D. E. coli (Controls)", [
            ((0.34, 0.56), (-0.02, 0.78), "Strep\n(15 mm)", C_RED),
            ((0.68, 0.52), (0.98, 0.60), "EtOH", C_SLATE),
            ((0.51, 0.28), (0.50, -0.06), "Water", C_SLATE),
        ]),
    ]
    for col, fname, rot, title, callouts in plates:
        ax = fig.add_subplot(gs[0, col])
        ax.set_facecolor("white")
        dish = extract_circular_dish(PHOTOS_DIR / fname, rotate_cw=rot, out_size=640, inner_trim=0.96, target_bg_val=198.0)
        ax.imshow(np.asarray(dish))
        ax.set_title(title, fontsize=9.2, fontweight="bold", pad=16)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        add_plate_callouts(ax, callouts)

    # Panel E: ZOI grouped bars
    ax_e = fig.add_subplot(gs[1, 0:3])
    labels = [
        "Aqueous Seed\nExtract", "Ag Mixture\n(1:9)", "Cu Mixture\n(1:9)",
        "Streptomycin\n(+ve Control)", "Distilled Water\n(−ve Control)", "Ethanol\n(−ve Control)",
    ]
    x = np.arange(len(labels))
    w = 0.36
    bs = df["B_subtilis_ZOI_mm"].values
    ec = df["E_coli_ZOI_mm"].values

    ax_e.bar(x - w / 2, bs, width=w, color=C_BLUE, edgecolor="#1A1A1A", linewidth=0.75,
             label="Bacillus subtilis (Gram-positive)", zorder=3)
    ax_e.bar(x + w / 2, ec, width=w, color=C_GREEN, edgecolor="#1A1A1A", linewidth=0.75,
             label="Escherichia coli (Gram-negative)", zorder=3)

    for i, (vb, ve) in enumerate(zip(bs, ec)):
        ax_e.text(i - w / 2, vb + 0.55, f"{vb:.0f} mm" if vb > 0 else "0", ha="center", va="bottom",
                  fontsize=7.7, fontweight="bold", color="#1A1A1A" if vb > 0 else "#6B7280")
        ax_e.text(i + w / 2, ve + 0.55, f"{ve:.0f} mm" if ve > 0 else "0", ha="center", va="bottom",
                  fontsize=7.7, fontweight="bold", color="#1A1A1A" if ve > 0 else "#6B7280")

    ax_e.set_xticks(x)
    ax_e.set_xticklabels(labels, fontsize=8.1, fontweight="bold")
    ax_e.set_ylim(0, 35.8)
    ax_e.set_ylabel("Zone of Inhibition Diameter (mm)")
    ax_e.set_title("E. Agar Well Diffusion Zones of Inhibition (MHA, 37 °C, 24 h)", pad=9)
    ax_e.grid(True, axis="y", linestyle=":", color="#CBD5E1", linewidth=0.7, zorder=0)
    ax_e.spines["top"].set_visible(False)
    ax_e.spines["right"].set_visible(False)
    ax_e.legend(loc="upper right", fontsize=8.1, frameon=True, facecolor="white", edgecolor="#B0BAC5")

    # Panel F: Relative activity index vs Streptomycin
    ax_f = fig.add_subplot(gs[1, 3])
    rel_bs = float(df.loc[0, "Rel_Activity_B_subtilis_pct"])
    rel_ec = float(df.loc[0, "Rel_Activity_E_coli_pct"])
    ax_f.bar([0, 1], [rel_bs, rel_ec], width=0.58, color=[C_BLUE, C_GREEN],
             edgecolor="#1A1A1A", linewidth=0.8, zorder=3)
    ax_f.axhline(100.0, color=C_RED, linestyle="--", linewidth=1.4, label="Streptomycin (100%)", zorder=4)
    ax_f.text(0, rel_bs - 16, f"{rel_bs:.1f}%", ha="center", va="center", fontsize=8.8, fontweight="bold", color="white")
    ax_f.text(1, rel_ec + 6, f"{rel_ec:.1f}%", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color=C_GREEN)
    ax_f.set_xticks([0, 1])
    ax_f.set_xticklabels(["B. subtilis\n(Gram+)", "E. coli\n(Gram−)"], fontsize=8.5, fontweight="bold")
    ax_f.set_ylim(0, 232)
    ax_f.set_ylabel("Relative Activity vs. Streptomycin (%)")
    ax_f.set_title("F. Extract Potency Index", pad=9)
    ax_f.grid(True, axis="y", linestyle=":", color="#CBD5E1", linewidth=0.7, zorder=0)
    ax_f.spines["top"].set_visible(False)
    ax_f.spines["right"].set_visible(False)
    ax_f.legend(loc="upper left", fontsize=7.6, frameon=True, facecolor="white", edgecolor="#B0BAC5")

    fig.suptitle("Antibacterial Evaluation of Semecarpus anacardium Seed Extract and Metal Salt Mixtures",
                 fontsize=12.6, fontweight="bold", y=0.962)
    fig.text(0.06, 0.022,
             "Note: Plate images are globally normalized onto uniform circular frames without altering inhibition halos. "
             "Zone diameters are single-plate photographic estimates; 1:9 Ag and Cu mixtures showed no measurable inhibition.",
             fontsize=7.5, style="italic", color=C_SLATE)
    save_color(fig, FIG_DIR / "Fig5_Antibacterial_Plates_and_ZOI.png")


def make_fig6() -> None:
    df = pd.read_csv(RESULTS_DIR / "Table6_phytochemical_descriptors.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.7), gridspec_kw={"width_ratios": [1.22, 1.0]}, facecolor="white")

    xmin, xmax = -9.2, 9.6
    ymin, ymax = -8.4, 3.2
    ax1.set_xlim(xmin, xmax)
    ax1.set_ylim(ymin, ymax)

    ax1.axvspan(xmin, 2.5, ymin=(-3.5 - ymin) / (ymax - ymin), ymax=1.0,
                color=C_BG_GREEN, alpha=0.75, zorder=0)
    ax1.axvspan(4.5, xmax, ymin=0.0, ymax=1.0, color=C_BG_RED, alpha=0.70, zorder=0)
    ax1.axhspan(ymin, -5.0, xmin=0.0, xmax=(4.5 - xmin) / (xmax - xmin), color=C_BG_RED, alpha=0.70, zorder=0)

    ax1.axvline(2.5, color=C_GREEN, linestyle="--", linewidth=1.1, zorder=1)
    ax1.axhline(-3.5, color=C_GREEN, linestyle="--", linewidth=1.1, zorder=1)
    ax1.axvline(4.5, color=C_RED, linestyle=":", linewidth=1.25, zorder=1)
    ax1.axhline(-5.0, color=C_RED, linestyle=":", linewidth=1.25, zorder=1)

    ax1.text(-8.85, 0.28, "Aqueous-Extractable Zone\n(cLogP ≤ 2.5, ESOL log S ≥ −3.5)",
             fontsize=7.8, fontweight="bold", color=C_GREEN,
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=C_GREEN, lw=0.95))
    ax1.text(4.78, 1.92, "Lipid-Trapped Zone\n(cLogP > 4.5 or log S < −5.0)",
             fontsize=7.8, fontweight="bold", color=C_RED,
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=C_RED, lw=0.95))

    style_map = {
        "Aqueous-Extractable": dict(c=C_GREEN, marker="o", s=78, edgecolors="white", linewidths=0.7),
        "Borderline": dict(c=C_BLUE, marker="^", s=92, edgecolors="white", linewidths=0.7),
        "Lipid-Trapped": dict(c=C_RED, marker="s", s=74, edgecolors="white", linewidths=0.7),
        "Control (+ve)": dict(c=C_ORANGE, marker="*", s=230, edgecolors="#1A1A1A", linewidths=0.6),
    }
    for _, row in df.iterrows():
        ax1.scatter(row["cLogP"], row["ESOL_LogS"], zorder=4, **style_map[row["Partition_Class"]])

    label_offsets = {
        "Streptomycin": (0.55, -0.18, "left"),
        "Gallic acid": (-0.15, 0.72, "center"),
        "Rutin": (-2.55, -0.78, "center"),
        "Isoquercetin": (-1.95, 0.85, "center"),
        "Catechin": (-2.45, 0.12, "center"),
        "Taxifolin": (-2.65, -0.58, "center"),
        "Quercetin": (-0.65, -1.22, "right"),
        "Ellagic acid": (-3.55, -1.18, "center"),
        "Kaempferol": (1.18, -0.96, "center"),
        "Naringenin": (0.28, 0.42, "left"),
        "Butein": (0.55, 0.85, "left"),
        "Tetrahydroamentoflavone": (-0.68, 0.65, "right"),
        "Amentoflavone": (-0.82, -0.70, "right"),
        "Bhilawanol A (C15:1)": (-0.18, 0.90, "center"),
        "Anacardic acid (C15:0)": (0.28, 0.82, "left"),
        "Cardanol (C15:3)": (-0.10, 2.55, "center"),
        "Beta-sitosterol": (-1.95, -0.82, "center"),
        "Stigmasterol": (-1.65, 0.78, "center"),
    }
    for name, (dx, dy, ha) in label_offsets.items():
        sub = df[df["Compound"] == name]
        if sub.empty:
            continue
        x, y = float(sub["cLogP"].iloc[0]), float(sub["ESOL_LogS"].iloc[0])
        short = name.replace(" (C15:1)", "").replace(" (C15:0)", "").replace(" (C15:3)", "")
        if short == "Tetrahydroamentoflavone":
            short = "Tetrahydro-\namentoflavone"
        ax1.annotate(short, xy=(x, y), xytext=(x + dx, y + dy), ha=ha, va="center", fontsize=6.9, fontweight="bold",
                     color="#1A1A1A", arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.6), zorder=5)

    ax1.set_title("A. Aqueous vs. Lipid Partitioning of S. anacardium Constituents", pad=10)
    ax1.set_xlabel("Calculated Lipophilicity (RDKit cLogP)")
    ax1.set_ylabel(r"Predicted Aqueous Solubility (ESOL log $S$, log$_{10}$ mol/L)")
    ax1.grid(True, linestyle=":", color="#CBD5E1", linewidth=0.7, zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_GREEN, markeredgecolor="white", markersize=7.8,
                   label=f"Aqueous-extractable (n={int((df['Partition_Class']=='Aqueous-Extractable').sum())})"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor=C_BLUE, markeredgecolor="white", markersize=8.3,
                   label=f"Borderline (n={int((df['Partition_Class']=='Borderline').sum())})"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor=C_RED, markeredgecolor="white", markersize=7.6,
                   label=f"Lipid-trapped (n={int((df['Partition_Class']=='Lipid-Trapped').sum())})"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor=C_ORANGE, markeredgecolor="#1A1A1A", markersize=11,
                   label="Streptomycin (+ve control)"),
    ]
    ax1.legend(handles=handles, loc="lower left", fontsize=7.7, frameon=True, facecolor="white", edgecolor="#B0BAC5")

    fracs = ["Aqueous-Extractable", "Borderline", "Lipid-Trapped"]
    short_labels, cu_means, pains_means, brenk_means, cu_pct_ge1 = [], [], [], [], []
    for f in fracs:
        sub = df[df["Partition_Class"] == f]
        short_labels.append(f"{f.replace('-', chr(10))}\n(n={len(sub)})")
        cu_means.append(float(sub["Cu_chelation_motifs"].mean()))
        pains_means.append(float(sub["PAINS_alerts"].mean()))
        brenk_means.append(float(sub["Brenk_alerts"].mean()))
        cu_pct_ge1.append(100.0 * float((sub["Cu_chelation_motifs"] >= 1).mean()))

    x = np.arange(len(fracs))
    w = 0.25
    b1 = ax2.bar(x - w, cu_means, width=w, color=C_GREEN, edgecolor="#1A1A1A", linewidth=0.75, label="Cu(II)-chelation motifs (mean)", zorder=3)
    b2 = ax2.bar(x, pains_means, width=w, color=C_BLUE, edgecolor="#1A1A1A", linewidth=0.75, label="PAINS alerts (mean)", zorder=3)
    b3 = ax2.bar(x + w, brenk_means, width=w, color=C_ORANGE, edgecolor="#1A1A1A", linewidth=0.75, label="Brenk alerts (mean)", zorder=3)

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax2.text(bar.get_x() + bar.get_width() / 2.0, h + 0.04, f"{h:.2f}",
                     ha="center", va="bottom", fontsize=7.9, fontweight="bold")

    ax2.set_xticks(x)
    ax2.set_xticklabels(short_labels, fontweight="bold", fontsize=8.5)
    ax2.set_ylabel("Mean Count per Compound")
    ax2.set_ylim(0, max(max(cu_means), max(pains_means), max(brenk_means)) + 0.92)
    ax2.set_title("B. Cu(II)-Chelation Motifs and Safety Alerts by Fraction", pad=10)
    ax2.grid(True, axis="y", linestyle=":", color="#CBD5E1", linewidth=0.7, zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper right", fontsize=7.7, frameon=True, facecolor="white", edgecolor="#B0BAC5")

    callout = (
        "Partitioning Summary:\n"
        f"• Aqueous: {cu_pct_ge1[0]:.0f}% carry ≥1 Cu(II) site\n"
        "• Lipid-trapped: bhilawanols, urushiols,\n"
        "  and anacardic lipids stay insoluble\n"
        f"  (mean Brenk {brenk_means[2]:.2f} vs. {brenk_means[0]:.2f} aqueous)"
    )
    ax2.text(0.03, 0.96, callout, transform=ax2.transAxes, va="top", ha="left", fontsize=7.5,
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#64748B", lw=0.85))

    fig.suptitle("In-Silico Aqueous Partitioning, Cu(II)-Chelation Capacity, and Safety Alerts",
                 fontsize=12.6, fontweight="bold", y=0.978)
    fig.text(0.02, 0.015,
             "Note: All structures verified via PubChem (n = 24 S. anacardium constituents plus streptomycin control); "
             "descriptors calculated with RDKit. Five unverified biflavonoid names excluded.",
             fontsize=7.4, style="italic", color=C_SLATE)
    fig.tight_layout(rect=[0, 0.036, 1, 0.94])
    save_color(fig, FIG_DIR / "Fig6_Aqueous_Partitioning_and_Safety.png")


def make_fig7() -> None:
    df = pd.read_csv(RESULTS_DIR / "Table7_docking_results.csv")
    val_summary = json.loads((CURATED_DIR / "docking_summary.json").read_text(encoding="utf-8"))["validation"]

    piv = df.pivot(index="Compound", columns="PDB_ID", values="Vina_Affinity_kcal_mol")
    meta = df.drop_duplicates("Compound").set_index("Compound")[["Partition_Class", "eNTRy_polar_proxy_3"]]
    piv = piv.join(meta)
    piv["Mean_Aff"] = piv[["4KFG", "3OIG"]].mean(axis=1)
    piv = piv.sort_values("Mean_Aff", ascending=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 7.0), gridspec_kw={"width_ratios": [1.36, 1.0]}, facecolor="white")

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
            ax1.axhspan(i - 0.48, i + 0.48, facecolor="#F1F5F9", edgecolor="none", zorder=0)
        elif pcls == "Control (+ve)":
            ax1.axhspan(i - 0.48, i + 0.48, facecolor="#FEF3E6", edgecolor="none", zorder=0)

    ax1.barh(y - h / 2, vals_ec, height=h, color=C_BLUE, edgecolor="#1A1A1A", linewidth=0.65,
             label=f"E. coli GyrB (4KFG, 1.60 Å; RMSD = {val_summary['4KFG']['mode1_rmsd_a']:.2f} Å)", zorder=3)
    ax1.barh(y + h / 2, vals_bs, height=h, color=C_GREEN, edgecolor="#1A1A1A", linewidth=0.65,
             label=f"B. subtilis FabI (3OIG, 1.25 Å; RMSD = {val_summary['3OIG']['mode1_rmsd_a']:.2f} Å)", zorder=3)

    sa_only = piv[piv["Partition_Class"].isin(["Aqueous-Extractable", "Borderline"])]
    best_ec = float(sa_only["4KFG"].min())
    ax1.axvspan(best_ec - 0.5, best_ec + 0.5, facecolor=C_RED, edgecolor="none", alpha=0.10, zorder=1,
                label="Vina noise band (±0.5 kcal/mol vs. best E. coli hit)")
    ax1.axvline(best_ec, color=C_RED, linestyle="--", linewidth=1.1, zorder=2)

    for i, (ve, vb) in enumerate(zip(vals_ec, vals_bs)):
        ax1.text(ve - 0.09, i - h / 2, f"{ve:.2f}", va="center", ha="left", fontsize=6.6, fontweight="bold",
                 color="#1A1A1A", bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.88), zorder=5)
        ax1.text(vb - 0.09, i + h / 2, f"{vb:.2f}", va="center", ha="left", fontsize=6.6, fontweight="bold",
                 color="#1A1A1A", bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none", alpha=0.88), zorder=5)

    ax1.set_yticks(y)
    ax1.set_yticklabels(short_names, fontsize=8.4, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(0.0, float(min(vals_ec.min(), vals_bs.min())) - 1.55)
    ax1.set_xlabel("AutoDock Vina Binding Affinity (kcal/mol, more negative = stronger)")
    ax1.set_title("A. Binding Affinities on 4KFG and 3OIG (Candidates and Controls)", pad=10)
    ax1.grid(True, axis="x", linestyle=":", color="#CBD5E1", linewidth=0.7, zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.11), ncol=2, fontsize=7.3,
               frameon=True, facecolor="white", edgecolor="#B0BAC5")

    piv["Delta_EC_minus_BS"] = piv["4KFG"] - piv["3OIG"]
    rng_y = np.zeros(len(piv))
    counts_seen: dict[int, int] = {}
    for i, name in enumerate(piv.index):
        ep = int(piv.loc[name, "eNTRy_polar_proxy_3"])
        c = counts_seen.get(ep, 0)
        counts_seen[ep] = c + 1
        rng_y[i] = ep + (c % 3 - 1) * 0.14 + (c // 3) * 0.16 - 0.14

    d_lim = max(2.2, float(np.max(np.abs(piv["Delta_EC_minus_BS"]))) + 0.65)
    ax2.axvline(0.0, color=C_SLATE, linestyle="--", linewidth=1.1, zorder=1)
    ax2.axvspan(-d_lim, 0.0, facecolor=C_BG_BLUE, alpha=0.55, edgecolor="none", zorder=0)
    ax2.axvspan(0.0, d_lim + 0.30, facecolor=C_BG_GREEN, alpha=0.55, edgecolor="none", zorder=0)

    p_style = {
        "Aqueous-Extractable": dict(c=C_GREEN, marker="o", s=80, edgecolors="white", linewidths=0.7),
        "Borderline": dict(c=C_BLUE, marker="^", s=94, edgecolors="white", linewidths=0.7),
        "Control (+ve)": dict(c=C_ORANGE, marker="*", s=230, edgecolors="#1A1A1A", linewidths=0.6),
        "Negative decoy": dict(c=C_SLATE, marker="s", s=74, edgecolors="white", linewidths=0.7),
    }
    b_offsets = {
        "D-Glucose": (-0.05, -0.26, "center"),
        "myo-Inositol": (-0.62, 0.16, "center"),
        "Gallic acid": (-0.52, -0.22, "center"),
        "Protocatechuic acid": (-0.12, 0.22, "center"),
        "Butein": (0.28, 0.22, "center"),
        "Quercetin": (-0.42, -0.26, "right"),
        "Catechin": (-0.28, -0.54, "left"),
        "Luteolin": (0.55, 0.22, "center"),
        "Kaempferol": (0.34, -0.60, "center"),
        "Taxifolin": (0.52, 0.16, "center"),
        "Ellagic acid": (0.48, -0.18, "left"),
        "Sucrose": (0.04, -0.26, "left"),
        "Naringenin": (-0.48, 0.22, "center"),
        "Isoquercetin": (0.12, -0.28, "center"),
        "Streptomycin": (-0.52, -0.28, "center"),
        "Rutin": (0.0, 0.34, "left"),
    }

    for i, name in enumerate(piv.index):
        pcls = piv.loc[name, "Partition_Class"]
        dx = float(piv.loc[name, "Delta_EC_minus_BS"])
        dy = float(rng_y[i])
        ax2.scatter(dx, dy, zorder=4, **p_style[pcls])
        short = name.replace(" (decoy)", "")
        if short in b_offsets:
            ox, oy, ha = b_offsets[short]
            ax2.annotate(short, xy=(dx, dy), xytext=(dx + ox, dy + oy),
                         ha=ha, va="center", fontsize=6.5, fontweight="bold", color="#1A1A1A",
                         arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.6), zorder=5)

    ax2.set_xlim(-d_lim, d_lim + 0.30)
    ax2.set_ylim(-0.35, 3.72)
    ax2.set_yticks([0, 1, 2, 3])
    ax2.set_yticklabels(["0/3", "1/3", "2/3", "3/3"], fontweight="bold")
    ax2.set_xlabel("Affinity Delta: E. coli GyrB − B. subtilis FabI (kcal/mol)")
    ax2.set_ylabel("Gram-Negative eNTRy Polar Proxy (out of 3)")
    ax2.set_title("B. Target Selectivity, eNTRy Proxy, and Wet-Lab ZOI", pad=10)
    ax2.grid(True, linestyle=":", color="#CBD5E1", linewidth=0.7, zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.text(-d_lim + 0.08, 3.50, "← Stronger on E. coli GyrB", fontsize=7.3, fontweight="bold", color=C_BLUE)
    ax2.text(d_lim + 0.22, 3.50, "Stronger on B. subtilis FabI →", fontsize=7.3, fontweight="bold", ha="right", color=C_GREEN)

    lhandles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_GREEN, markersize=7.4, label="Aqueous-extractable"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor=C_BLUE, markersize=8.0, label="Borderline"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor=C_ORANGE, markeredgecolor="#1A1A1A", markersize=10.5, label="Streptomycin (+ve)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor=C_SLATE, markersize=7.2, label="Negative decoy (sugars)"),
    ]
    ax2.legend(handles=lhandles, loc="lower left", fontsize=7.0, frameon=True, facecolor="white", edgecolor="#B0BAC5")

    bg_rect = FancyBboxPatch(
        (0.57, 0.015), 0.415, 0.39, boxstyle="square,pad=0",
        transform=ax2.transAxes, facecolor="white", edgecolor="#94A3B8", linewidth=0.75, zorder=6,
    )
    ax2.add_patch(bg_rect)
    inset = ax2.inset_axes([0.630, 0.115, 0.335, 0.235], zorder=7)
    inset.set_facecolor("white")
    inset.bar([0, 1], [29.0, 25.0], color=[C_GREEN, C_BLUE], edgecolor="#1A1A1A", linewidth=0.7, width=0.56)
    inset.set_xticks([0, 1])
    inset.set_xticklabels(["E. coli\n(Gram−)", "B. subtilis\n(Gram+)"])
    inset.axhline(15.0, color=C_RED, linestyle=":", linewidth=1.0)
    inset.axhline(27.0, color=C_SLATE, linestyle="--", linewidth=0.95)
    inset.text(0, 30.2, "29 mm\n(193%)", ha="center", va="bottom", fontsize=6.1, fontweight="bold", color=C_GREEN,
               bbox=dict(boxstyle="square,pad=0.06", fc="white", ec="none", alpha=0.92), zorder=8)
    inset.text(1, 28.0, "25 mm\n(93%)", ha="center", va="bottom", fontsize=6.1, fontweight="bold", color=C_BLUE,
               bbox=dict(boxstyle="square,pad=0.06", fc="white", ec="none", alpha=0.92), zorder=8)
    inset.set_ylim(0, 44.0)
    inset.set_title("Wet-Lab ZOI (vs. Strep %)", fontsize=6.9, fontweight="bold", pad=3)
    inset.tick_params(axis="both", labelsize=6.2)
    inset.spines["top"].set_visible(False)
    inset.spines["right"].set_visible(False)

    fig.suptitle("Molecular Docking and Antibacterial Selectivity Context",
                 fontsize=12.6, fontweight="bold", y=0.978)
    fig.text(0.02, 0.014,
             "Note: Streptomycin targets the 30S ribosome and is included as a wet-lab comparator, not a native GyrB or FabI inhibitor. "
             "AutoDock Vina 1.2.5 scores (exhaustiveness 12, 9 poses) estimate single-target binding; crude extract ZOI reflects uptake, efflux, and synergy.",
             fontsize=7.2, style="italic", color=C_SLATE)
    fig.tight_layout(rect=[0, 0.036, 1, 0.94])
    save_color(fig, FIG_DIR / "Fig7_Docking_and_Selectivity.png")


def main() -> None:
    make_fig0()
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    make_fig7()
    print(f"\nAll 8 polished full-color RGB figures saved in {FIG_DIR}")


if __name__ == "__main__":
    main()
