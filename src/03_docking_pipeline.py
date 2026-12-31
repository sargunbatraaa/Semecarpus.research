#!/usr/bin/env python3
"""
Step 4: Dry-lab Module 2 - Redocking-validated molecular docking against two
ultra-high-resolution bacterial crystal structures (<= 2.2 A) using AutoDock Vina,
Meeko ligand preparation, and OpenBabel receptor preparation.

Targets (exact wet-lab organism matches; both pass Mode 1 redocking RMSD < 2.0 A):
  1. E. coli DNA Gyrase B ATPase domain (PDB: 4KFG, 1.60 A, native ligand: DOO)
     (Note: 4DUH [1.50 A] yielded Mode 1 RMSD = 7.18 A [Mode 5 = 0.42 A] and
      6F86 [1.90 A] yielded Mode 1 RMSD = 2.84 A; both were strictly rejected
      by the Mode 1 < 2.0 A gate in favor of 4KFG, Mode 1 RMSD = 1.220 A.)
  2. B. subtilis Enoyl-ACP Reductase I / FabI (PDB: 3OIG, 1.25 A, native ligand: IMJ, cofactor: NAD)
     (Mode 1 RMSD = 0.437 A.)

Authors:
  Sargunsingh Jasmeetsingh Batra (ORCID: 0009-0002-8314-6947)
  Yash Chandrakant Hirap
Affiliation:
  Institute of Biosciences and Technology (IBT), MGM University,
  Chhatrapati Sambhajinagar, Maharashtra, India
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from meeko import MoleculePreparation, PDBQTWriterLegacy, PDBQTMolecule, RDKitMolCreate
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
STRUCT_DIR = ROOT / "data" / "structures"
WORK_DIR = STRUCT_DIR / "docking_work"
RESULTS_DIR = ROOT / "results"
CURATED_DIR = ROOT / "data" / "curated"
FIGURES_DIR = ROOT / "figures"
WORK_DIR.mkdir(parents=True, exist_ok=True)

TARGETS = [
    {
        "target_name": "E. coli DNA Gyrase B",
        "short_name": "E. coli GyrB (4KFG)",
        "pdb_id": "4KFG",
        "resolution_a": 1.60,
        "chain": "A",
        "native_lig": "DOO",
        "keep_cofactors": [],
        "organism": "Escherichia coli",
        "wetlab_zoi_mm": 29.0,
        "wetlab_rel_pct": 193.3,
    },
    {
        "target_name": "B. subtilis FabI (Enoyl-ACP Reductase)",
        "short_name": "B. subtilis FabI (3OIG)",
        "pdb_id": "3OIG",
        "resolution_a": 1.25,
        "chain": "A",
        "native_lig": "IMJ",
        "keep_cofactors": ["NAD"],
        "organism": "Bacillus subtilis",
        "wetlab_zoi_mm": 25.0,
        "wetlab_rel_pct": 92.6,
    },
]

# PubChem-verified inert aqueous primary-metabolite negative decoys (Table 1 detected reducing sugars)
DECOYS = [
    {
        "Compound": "D-Glucose (decoy)",
        "Compound_Class": "Negative decoy",
        "Partition_Class": "Negative decoy",
        "PubChem_CID": 5793,
        "Canonical_SMILES": "C(C1C(C(C(C(O1)O)O)O)O)O",
        "eNTRy_polar_proxy_3": 3,
    },
    {
        "Compound": "myo-Inositol (decoy)",
        "Compound_Class": "Negative decoy",
        "Partition_Class": "Negative decoy",
        "PubChem_CID": 892,
        "Canonical_SMILES": "C1(C(C(C(C(C1O)O)O)O)O)O",
        "eNTRy_polar_proxy_3": 3,
    },
    {
        "Compound": "Sucrose (decoy)",
        "Compound_Class": "Negative decoy",
        "Partition_Class": "Negative decoy",
        "PubChem_CID": 5988,
        "Canonical_SMILES": "C(C1C(C(C(C(O1)OC2(C(C(C(O2)CO)O)O)CO)O)O)O)O",
        "eNTRy_polar_proxy_3": 2,
    },
]


def extract_receptor_and_ligand(tgt: dict) -> tuple[Path, Path, np.ndarray, np.ndarray]:
    pdb_path = STRUCT_DIR / f"{tgt['pdb_id']}.pdb"
    rec_pdb = WORK_DIR / f"{tgt['pdb_id']}_rec_clean.pdb"
    lig_pdb = WORK_DIR / f"{tgt['pdb_id']}_{tgt['native_lig']}_cryst.pdb"

    rec_lines: list[str] = []
    lig_lines: list[str] = []
    lig_coords: list[list[float]] = []

    with pdb_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ATOM  "):
                chain = line[21]
                alt = line[16]
                if chain == tgt["chain"] and alt in (" ", "A"):
                    rec_lines.append(line[:16] + " " + line[17:])
            elif line.startswith("HETATM"):
                resname = line[17:20].strip()
                chain = line[21]
                alt = line[16]
                if chain == tgt["chain"] and alt in (" ", "A"):
                    if resname == tgt["native_lig"]:
                        lig_lines.append(line[:16] + " " + line[17:])
                        x = float(line[30:38])
                        y = float(line[38:46])
                        z = float(line[46:54])
                        lig_coords.append([x, y, z])
                    elif resname in tgt["keep_cofactors"]:
                        rec_lines.append(line[:16] + " " + line[17:])

    rec_lines.append("END\n")
    lig_lines.append("END\n")
    rec_pdb.write_text("".join(rec_lines), encoding="utf-8")
    lig_pdb.write_text("".join(lig_lines), encoding="utf-8")

    coords = np.asarray(lig_coords, dtype=float)
    center = coords.mean(axis=0)
    span = coords.max(axis=0) - coords.min(axis=0)
    # Fixed spacious box (>=24 A) used identically for BOTH redocking and production runs
    box_size = np.maximum(24.0, np.ceil(span + 12.0))
    return rec_pdb, lig_pdb, center, box_size


def prep_receptor_pdbqt(rec_pdb: Path, out_pdbqt: Path) -> None:
    cmd = ["obabel", "-ipdb", str(rec_pdb), "-opdbqt", "-O", str(out_pdbqt), "-xr", "-p", "7.4"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not out_pdbqt.exists() or out_pdbqt.stat().st_size == 0:
        raise RuntimeError(f"obabel receptor prep failed for {rec_pdb}: {res.stderr}")
    cleaned = []
    for line in out_pdbqt.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF", "MODEL", "ENDMDL")):
            continue
        cleaned.append(line)
    out_pdbqt.write_text("\n".join(cleaned) + "\n", encoding="utf-8")


def smiles_to_pdbqt_meeko(smiles: str, out_pdbqt: Path, seed: int = 42) -> int:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.maxIterations = 300
    cid = AllChem.EmbedMolecule(mol, params)
    if cid != 0:
        cid = AllChem.EmbedMolecule(mol, randomSeed=seed, useRandomCoords=True)
    if cid != 0:
        raise RuntimeError(f"3D embedding failed for {smiles}")
    try:
        if AllChem.MMFFHasAllMoleculeParams(mol):
            AllChem.MMFFOptimizeMolecule(mol, maxIters=500)
        else:
            AllChem.UFFOptimizeMolecule(mol, maxIters=500)
    except Exception:
        pass
    preparator = MoleculePreparation()
    setups = preparator.prepare(mol)
    pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not is_ok:
        raise RuntimeError(f"Meeko PDBQT write failed: {err}")
    out_pdbqt.write_text(pdbqt_str, encoding="utf-8")
    return Chem.RemoveHs(mol).GetNumHeavyAtoms()


def parse_vina_scores(pdbqt_out: Path) -> list[float]:
    scores = []
    for line in pdbqt_out.read_text(encoding="utf-8").splitlines():
        if line.startswith("REMARK VINA RESULT:"):
            parts = line.split()
            if len(parts) >= 4:
                scores.append(float(parts[3]))
    return scores


def run_vina(
    rec_pdbqt: Path,
    lig_pdbqt: Path,
    out_pdbqt: Path,
    center: np.ndarray,
    box_size: np.ndarray,
    exhaustiveness: int = 12,
    num_modes: int = 9,
    seed: int = 42,
    cpu: int = 4,
    reuse_existing: bool = False,
) -> list[float]:
    if reuse_existing and out_pdbqt.exists() and out_pdbqt.stat().st_size > 200:
        sc = parse_vina_scores(out_pdbqt)
        if sc:
            return sc
    cmd = [
        "vina",
        "--receptor", str(rec_pdbqt),
        "--ligand", str(lig_pdbqt),
        "--center_x", f"{center[0]:.3f}",
        "--center_y", f"{center[1]:.3f}",
        "--center_z", f"{center[2]:.3f}",
        "--size_x", f"{box_size[0]:.1f}",
        "--size_y", f"{box_size[1]:.1f}",
        "--size_z", f"{box_size[2]:.1f}",
        "--exhaustiveness", str(exhaustiveness),
        "--num_modes", str(num_modes),
        "--seed", str(seed),
        "--cpu", str(cpu),
        "--out", str(out_pdbqt),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not out_pdbqt.exists():
        raise RuntimeError(f"Vina failed ({lig_pdbqt.name}): {res.stderr}\n{res.stdout}")
    return parse_vina_scores(out_pdbqt)


def compute_inplace_sym_rmsd(cryst_pdb: Path, ideal_sdf: Path, vina_out_pdbqt: Path) -> list[float]:
    """
    Compute exact in-place (NO superposition) symmetry-corrected heavy-atom RMSD
    between every Vina pose and the co-crystallized native ligand coordinates.
    """
    tmpl = Chem.SDMolSupplier(str(ideal_sdf), removeHs=True)[0]
    ref_raw = Chem.MolFromPDBFile(str(cryst_pdb), removeHs=True, sanitize=False)
    ref_mol = AllChem.AssignBondOrdersFromTemplate(tmpl, ref_raw)
    ref_conf = ref_mol.GetConformer()
    ref_xyz = np.array([list(ref_conf.GetAtomPosition(i)) for i in range(ref_mol.GetNumAtoms())])

    pdbqt_mol = PDBQTMolecule.from_file(str(vina_out_pdbqt), skip_typing=True)
    rd_mols = RDKitMolCreate.from_pdbqt_mol(pdbqt_mol)
    prb_noh = Chem.RemoveHs(rd_mols[0])

    matches = ref_mol.GetSubstructMatches(prb_noh, uniquify=False, useChirality=False)
    if not matches:
        ref_b = Chem.RWMol(ref_mol)
        prb_b = Chem.RWMol(prb_noh)
        for b in ref_b.GetBonds():
            b.SetBondType(Chem.BondType.SINGLE)
            b.SetIsAromatic(False)
        for b in prb_b.GetBonds():
            b.SetBondType(Chem.BondType.SINGLE)
            b.SetIsAromatic(False)
        for a in ref_b.GetAtoms():
            a.SetIsAromatic(False)
        for a in prb_b.GetAtoms():
            a.SetIsAromatic(False)
        matches = ref_b.GetSubstructMatches(prb_b, uniquify=False, useChirality=False)

    if not matches:
        raise RuntimeError(f"Could not match docked pose graph to crystal ligand {cryst_pdb.name}")

    rmsds: list[float] = []
    n_atoms = prb_noh.GetNumAtoms()
    for conf in prb_noh.GetConformers():
        prb_xyz = np.array([list(conf.GetAtomPosition(i)) for i in range(n_atoms)])
        best = float("inf")
        for m in matches:
            ref_perm = ref_xyz[list(m)]
            diff = prb_xyz - ref_perm
            val = float(np.sqrt(np.mean(np.sum(diff ** 2, axis=1))))
            if val < best:
                best = val
        rmsds.append(best)
    return rmsds


def score_flag(delta_vs_top: float) -> str:
    d = abs(delta_vs_top)
    if d < 0.5:
        return "Within Vina noise (<0.5)"
    if d < 1.0:
        return "Marginal (0.5-1.0)"
    return "Resolved (>=1.0)"


def build_fig7(df: pd.DataFrame, val_summary: dict) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.2,
        "axes.titlesize": 11.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.2,
        "axes.labelweight": "bold",
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.6,
    })

    C_ECOLI = "#1C7C3C"     # forest green (E. coli, matches Fig5)
    C_BSUB = "#1F5D99"      # steel navy blue (B. subtilis, matches Fig5)
    C_DECOY = "#94A3B8"     # light muted slate
    C_RED = "#A31D24"       # deep crimson accent

    piv = df.pivot(index="Compound", columns="PDB_ID", values="Vina_Affinity_kcal_mol")
    meta = df.drop_duplicates("Compound").set_index("Compound")[["Partition_Class", "eNTRy_polar_proxy_3"]]
    piv = piv.join(meta)
    piv["Mean_Aff"] = piv[["4KFG", "3OIG"]].mean(axis=1)
    piv = piv.sort_values("Mean_Aff", ascending=True)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 6.8), gridspec_kw={"width_ratios": [1.36, 1.0]})
    fig.patch.set_facecolor("white")

    y = np.arange(len(piv))
    h = 0.37

    short_names = [
        n.replace(" (decoy)", " [decoy]") + (" [+ve]" if piv.loc[n, "Partition_Class"] == "Control (+ve)" else "")
        for n in piv.index
    ]

    vals_ec = piv["4KFG"].values
    vals_bs = piv["3OIG"].values

    ax1.barh(
        y - h / 2, vals_ec, height=h, color=C_ECOLI, edgecolor="#1E293B", linewidth=0.65,
        label=f"E. coli GyrB (4KFG, 1.60 A; RMSD={val_summary['4KFG']['mode1_rmsd_a']:.2f} A)", zorder=3,
    )
    ax1.barh(
        y + h / 2, vals_bs, height=h, color=C_BSUB, edgecolor="#1E293B", linewidth=0.65,
        label=f"B. subtilis FabI (3OIG, 1.25 A; RMSD={val_summary['3OIG']['mode1_rmsd_a']:.2f} A)", zorder=3,
    )

    for i, name in enumerate(piv.index):
        pcls = piv.loc[name, "Partition_Class"]
        if pcls == "Negative decoy":
            ax1.axhspan(i - 0.48, i + 0.48, color="#F1F5F9", alpha=0.85, zorder=0)
        elif pcls == "Control (+ve)":
            ax1.axhspan(i - 0.48, i + 0.48, color="#FEF3C7", alpha=0.65, zorder=0)

    sa_only = piv[piv["Partition_Class"].isin(["Aqueous-Extractable", "Borderline"])]
    best_ec = float(sa_only["4KFG"].min())
    ax1.axvspan(
        best_ec - 0.5, best_ec + 0.5, color="#FDECEC", alpha=0.5, zorder=1,
        label="Vina noise band (+/-0.5 kcal/mol vs. best E. coli hit)",
    )
    ax1.axvline(best_ec, color=C_RED, linestyle="--", linewidth=0.95, alpha=0.8, zorder=2)

    for i, (ve, vb) in enumerate(zip(vals_ec, vals_bs)):
        ax1.text(ve - 0.09, i - h / 2, f"{ve:.2f}", va="center", ha="left", fontsize=6.6, fontweight="bold", color="#1E293B", zorder=4)
        ax1.text(vb - 0.09, i + h / 2, f"{vb:.2f}", va="center", ha="left", fontsize=6.6, fontweight="bold", color="#1E293B", zorder=4)

    ax1.set_yticks(y)
    ax1.set_yticklabels(short_names, fontsize=8.4, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(0.0, float(min(vals_ec.min(), vals_bs.min())) - 1.55)
    ax1.set_xlabel("AutoDock Vina Binding Affinity (kcal/mol, more negative = stronger)")
    ax1.set_title("A. Redocking-Validated Binding Affinities (Aqueous/Borderline + Controls)", pad=10)
    ax1.grid(True, axis="x", linestyle=":", color="#CBD5E1", linewidth=0.8, zorder=0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(
        loc="upper center", bbox_to_anchor=(0.48, -0.115), ncol=2,
        fontsize=7.3, frameon=True, facecolor="white", edgecolor="#CBD5E1",
    )

    # Panel B: Affinity delta (E. coli GyrB - B. subtilis FabI) vs eNTRy Polar Proxy + Wet-Lab ZOI inset
    piv["Delta_EC_minus_BS"] = piv["4KFG"] - piv["3OIG"]
    rng_y = np.zeros(len(piv))
    counts_seen: dict[int, int] = {}
    for i, name in enumerate(piv.index):
        ep = int(piv.loc[name, "eNTRy_polar_proxy_3"])
        c = counts_seen.get(ep, 0)
        counts_seen[ep] = c + 1
        rng_y[i] = ep + (c % 3 - 1) * 0.14 + (c // 3) * 0.16 - 0.14

    part_col = {
        "Aqueous-Extractable": C_ECOLI,
        "Borderline": C_BSUB,
        "Control (+ve)": "#B45309",
        "Negative decoy": C_DECOY,
    }

    d_lim = max(2.2, float(np.max(np.abs(piv["Delta_EC_minus_BS"]))) + 0.65)
    ax2.axvline(0.0, color="#475569", linestyle="--", linewidth=1.0, zorder=1)
    ax2.axvspan(-d_lim, 0.0, color="#E8F5E9", alpha=0.42, zorder=0)
    ax2.axvspan(0.0, d_lim, color="#EAF2FA", alpha=0.42, zorder=0)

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
        "Rutin": (-0.02, 0.26),
    }

    for i, name in enumerate(piv.index):
        pcls = piv.loc[name, "Partition_Class"]
        dx = float(piv.loc[name, "Delta_EC_minus_BS"])
        dy = float(rng_y[i])
        mk = "*" if pcls == "Control (+ve)" else ("s" if pcls == "Negative decoy" else "o")
        sz = 195 if pcls == "Control (+ve)" else 84
        ax2.scatter(dx, dy, s=sz, c=part_col[pcls], marker=mk, edgecolors="#1E293B", linewidths=0.7, zorder=4)
        short = name.replace(" (decoy)", "")
        if short in b_offsets:
            ox, oy = b_offsets[short]
            ax2.annotate(
                short, xy=(dx, dy), xytext=(dx + ox, dy + oy),
                ha="center", va="center", fontsize=6.5, fontweight="bold", color="#1E293B",
                arrowprops=dict(arrowstyle="-", color="#64748B", lw=0.6, alpha=0.75),
                zorder=5,
            )

    ax2.set_xlim(-d_lim, d_lim)
    ax2.set_ylim(-0.35, 3.72)
    ax2.set_yticks([0, 1, 2, 3])
    ax2.set_yticklabels(["0/3", "1/3", "2/3", "3/3"], fontweight="bold")
    ax2.set_xlabel("Affinity Delta: E. coli GyrB - B. subtilis FabI (kcal/mol)")
    ax2.set_ylabel("Gram-Negative eNTRy Polar Proxy Score (out of 3)")
    ax2.set_title("B. Target Selectivity, eNTRy Proxy & Wet-Lab ZOI", pad=10)
    ax2.grid(True, linestyle=":", color="#CBD5E1", linewidth=0.8, zorder=0)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.text(-d_lim + 0.08, 3.50, "<- Stronger on E. coli GyrB", fontsize=7.4, fontweight="bold", color=C_ECOLI)
    ax2.text(d_lim - 0.08, 3.50, "Stronger on B. subtilis FabI ->", fontsize=7.4, fontweight="bold", color=C_BSUB, ha="right")

    lhandles = [
        mpatches.Patch(color=C_ECOLI, label="Aqueous-Extractable"),
        mpatches.Patch(color=C_BSUB, label="Borderline"),
        plt.Line2D([0], [0], marker="*", color="w", markerfacecolor="#B45309", markeredgecolor="#1E293B", markersize=10, label="Streptomycin (+ve)*"),
        mpatches.Patch(color=C_DECOY, label="Negative decoy (sugars)"),
    ]
    ax2.legend(handles=lhandles, loc="lower left", fontsize=7.1, frameon=True, facecolor="white", edgecolor="#CBD5E1")

    # Inset bar chart: wet-lab ZOI selectivity
    inset = ax2.inset_axes([0.58, 0.095, 0.39, 0.27])
    inset.set_facecolor("white")
    inset.bar([0, 1], [29.0, 25.0], color=[C_ECOLI, C_BSUB], edgecolor="#1E293B", linewidth=0.7, width=0.56)
    inset.set_xticks([0, 1])
    inset.set_xticklabels(["E. coli\n(Gram -)", "B. subtilis\n(Gram +)"])
    inset.axhline(15.0, color=C_ECOLI, linestyle=":", linewidth=0.9)
    inset.axhline(27.0, color=C_BSUB, linestyle=":", linewidth=0.9)
    inset.text(0, 29.8, "29 mm\n(193%)", ha="center", va="bottom", fontsize=6.4, fontweight="bold", color=C_ECOLI)
    inset.text(1, 25.8, "25 mm\n(93%)", ha="center", va="bottom", fontsize=6.4, fontweight="bold", color=C_BSUB)
    inset.set_ylim(0, 42.5)
    inset.set_title("Wet-Lab ZOI (vs. Strep %)", fontsize=7.1, fontweight="bold", pad=3)
    inset.tick_params(axis="both", labelsize=6.4)
    inset.spines["top"].set_visible(False)
    inset.spines["right"].set_visible(False)

    fig.suptitle(
        "Redocking-Validated Molecular Docking & Antibacterial Selectivity Context",
        fontsize=12.8, fontweight="bold", y=0.985, color="#0F172A",
    )
    fig.text(
        0.01, 0.010,
        "*Note: Streptomycin targets the 30S ribosome (shown as a chemical comparator, not a native GyrB/FabI inhibitor). "
        "Vina v1.2.5 scores (exhaustiveness=12, 9 poses) estimate single-target binding enthalpy; crude extract ZOI reflects uptake, efflux, and synergy.",
        fontsize=7.3, style="italic", color="#475569",
    )
    plt.tight_layout(rect=[0, 0.028, 1, 0.945])
    out_png = FIGURES_DIR / "Fig7_Docking_and_Selectivity.png"
    fig.savefig(out_png, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"Saved {out_png}", flush=True)


def main() -> int:
    if not shutil.which("vina") or not shutil.which("obabel"):
        print("MISSING dependency: vina or obabel unavailable. Skipping Step 4 cleanly.")
        return 0

    df_phyto = pd.read_csv(RESULTS_DIR / "Table6_phytochemical_descriptors.csv")
    candidates_df = df_phyto[df_phyto["Partition_Class"].isin(["Aqueous-Extractable", "Borderline", "Control (+ve)"])].copy()
    decoys_df = pd.DataFrame(DECOYS)

    dock_list = []
    for _, r in candidates_df.iterrows():
        dock_list.append({
            "Compound": r["Compound"],
            "Compound_Class": r["Compound_Class"],
            "Partition_Class": r["Partition_Class"],
            "PubChem_CID": int(r["PubChem_CID"]),
            "Canonical_SMILES": r["Canonical_SMILES"],
            "eNTRy_polar_proxy_3": int(r["eNTRy_polar_proxy_3"]),
        })
    for _, r in decoys_df.iterrows():
        dock_list.append(dict(r))

    print(f"Preparing {len(dock_list)} docking ligands via Meeko (ETKDGv3 + MMFF94)...", flush=True)
    lig_pdbqts: dict[str, tuple[Path, int]] = {}
    for item in dock_list:
        safe = re.sub(r"[^A-Za-z0-9_]+", "_", item["Compound"]).strip("_")
        out_p = WORK_DIR / f"lig_{safe}.pdbqt"
        if out_p.exists() and out_p.stat().st_size > 200:
            n_heavy = Chem.MolFromSmiles(item["Canonical_SMILES"]).GetNumHeavyAtoms()
        else:
            n_heavy = smiles_to_pdbqt_meeko(item["Canonical_SMILES"], out_p, seed=42)
        lig_pdbqts[item["Compound"]] = (out_p, n_heavy)

    val_summary = {}
    all_rows = []

    for tgt in TARGETS:
        pid = tgt["pdb_id"]
        print(f"\n=== Target: {tgt['target_name']} (PDB {pid}, {tgt['resolution_a']} A) ===", flush=True)
        rec_pdb, lig_pdb, center, box_size = extract_receptor_and_ligand(tgt)
        rec_pdbqt = WORK_DIR / f"{pid}_receptor.pdbqt"
        if not rec_pdbqt.exists():
            prep_receptor_pdbqt(rec_pdb, rec_pdbqt)
        print(f"  Grid center: ({center[0]:.2f}, {center[1]:.2f}, {center[2]:.2f}), box: ({box_size[0]:.0f}, {box_size[1]:.0f}, {box_size[2]:.0f}) A", flush=True)

        ideal_sdf = STRUCT_DIR / f"{tgt['native_lig']}_ideal.sdf"
        tmpl = Chem.SDMolSupplier(str(ideal_sdf), removeHs=True)[0]
        native_smi = Chem.MolToSmiles(tmpl)
        nat_pdbqt = WORK_DIR / f"{pid}_{tgt['native_lig']}_fresh.pdbqt"
        if not nat_pdbqt.exists():
            smiles_to_pdbqt_meeko(native_smi, nat_pdbqt, seed=42)
        nat_out = WORK_DIR / f"{pid}_{tgt['native_lig']}_redock.pdbqt"
        nat_scores = run_vina(rec_pdbqt, nat_pdbqt, nat_out, center, box_size, exhaustiveness=16, num_modes=9, seed=42, cpu=4, reuse_existing=True)
        rmsds = compute_inplace_sym_rmsd(lig_pdb, ideal_sdf, nat_out)
        mode1_rmsd = rmsds[0]
        best_rmsd = min(rmsds)
        best_rmsd_mode = rmsds.index(best_rmsd) + 1
        passed = mode1_rmsd < 2.0
        val_summary[pid] = {
            "target_name": tgt["target_name"],
            "resolution_a": tgt["resolution_a"],
            "native_ligand": tgt["native_lig"],
            "grid_center": [round(float(x), 3) for x in center],
            "grid_size_a": [float(x) for x in box_size],
            "mode1_score_kcal_mol": round(float(nat_scores[0]), 3),
            "mode1_rmsd_a": round(float(mode1_rmsd), 3),
            "best_of_9_rmsd_a": round(float(best_rmsd), 3),
            "best_rmsd_mode": int(best_rmsd_mode),
            "gate_passed": bool(passed),
        }
        print(f"  REDOCKING {tgt['native_lig']}: Mode 1 score={nat_scores[0]:.2f} kcal/mol, RMSD={mode1_rmsd:.3f} A | Best-of-9 RMSD={best_rmsd:.3f} A (mode {best_rmsd_mode}) -> {'PASS' if passed else 'FAIL'}", flush=True)

        if not passed:
            print(f"  [GATE FAILED] Skipping candidate docking on {pid}", flush=True)
            continue

        tgt_rows = []
        for item in dock_list:
            safe = re.sub(r"[^A-Za-z0-9_]+", "_", item["Compound"]).strip("_")
            lig_p, n_heavy = lig_pdbqts[item["Compound"]]
            out_p = WORK_DIR / f"{pid}_{safe}_out.pdbqt"
            scores = run_vina(rec_pdbqt, lig_p, out_p, center, box_size, exhaustiveness=12, num_modes=9, seed=42, cpu=4, reuse_existing=True)
            top = float(scores[0])
            le = -top / n_heavy if n_heavy > 0 else 0.0
            print(f"    {item['Compound']:25s} [{item['Partition_Class']:19s}]: {top:6.2f} kcal/mol  (LE={le:.3f})", flush=True)
            tgt_rows.append({
                "Target": tgt["target_name"],
                "PDB_ID": pid,
                "Resolution_A": tgt["resolution_a"],
                "Native_Ligand": tgt["native_lig"],
                "Redocking_RMSD_A": round(float(mode1_rmsd), 3),
                "Compound": item["Compound"],
                "Compound_Class": item["Compound_Class"],
                "Partition_Class": item["Partition_Class"],
                "PubChem_CID": int(item["PubChem_CID"]),
                "Heavy_Atoms": n_heavy,
                "Vina_Affinity_kcal_mol": round(top, 2),
                "Ligand_Efficiency": round(le, 3),
                "eNTRy_polar_proxy_3": int(item["eNTRy_polar_proxy_3"]),
                "WetLab_ZOI_mm": tgt["wetlab_zoi_mm"],
                "Pose_Count": len(scores),
            })

        tdf = pd.DataFrame(tgt_rows)
        strep_score = float(tdf.loc[tdf["Compound"] == "Streptomycin", "Vina_Affinity_kcal_mol"].iloc[0])
        sa_best = float(tdf.loc[tdf["Partition_Class"].isin(["Aqueous-Extractable", "Borderline"]), "Vina_Affinity_kcal_mol"].min())
        tdf["Delta_vs_Streptomycin"] = (tdf["Vina_Affinity_kcal_mol"] - strep_score).round(2)
        tdf["Delta_vs_Top_SA_Hit"] = (tdf["Vina_Affinity_kcal_mol"] - sa_best).round(2)
        tdf["Score_Resolution_Flag"] = tdf["Delta_vs_Top_SA_Hit"].apply(score_flag)
        tdf = tdf.sort_values("Vina_Affinity_kcal_mol", ascending=True)
        all_rows.extend(tdf.to_dict(orient="records"))

    out_json = CURATED_DIR / "docking_summary.json"
    out_json.write_text(
        json.dumps(
            {
                "rejected_ecoli_gyrb_structures": [
                    {"pdb_id": "4DUH", "resolution_a": 1.50, "native_lig": "RLI", "mode1_rmsd_a": 7.183, "best_of_9_rmsd_a": 0.424, "reason": "Mode 1 flipped pose >= 2.0 A"},
                    {"pdb_id": "6F86", "resolution_a": 1.90, "native_lig": "CWW", "mode1_rmsd_a": 2.836, "best_of_9_rmsd_a": 2.114, "reason": "Mode 1 >= 2.0 A"},
                ],
                "validation": val_summary,
                "n_rows": len(all_rows),
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    res_df = pd.DataFrame(all_rows)
    out_csv = RESULTS_DIR / "Table7_docking_results.csv"
    res_df.to_csv(out_csv, index=False)
    print(f"\nSaved {out_csv} ({len(res_df)} rows)", flush=True)

    if all(v["gate_passed"] for v in val_summary.values()):
        build_fig7(res_df, val_summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
