#!/usr/bin/env python3
"""
Step 5: Build reports/Supplementary_Tables.xlsx styled in the matching navy/slate
academic theme of reports/Semecarpus_WetLab_Results_Workbook.xlsx.

Combines:
  - Overview_Dashboard (study metadata, live cross-sheet formulas, embedded charts)
  - Table1_Phytochemicals through Table5_Antibacterial_ZOI (wet-lab CSVs)
  - Table6_Descriptors_Safety (PubChem/RDKit dry-lab module 1)
  - Table7_Docking_Results (included only if Step 4 produced Table7_docking_results.csv)
  - Data_Manifest (byte sizes and SHA-256 prefixes for reproducibility)

Authors:
  Sargunsingh Jasmeetsingh Batra (ORCID: 0009-0002-8314-6947)
  Yash Chandrakant Hirap
Affiliation:
  Institute of Biosciences and Technology (IBT), MGM University,
  Chhatrapati Sambhajinagar, Maharashtra, India
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import openpyxl
from openpyxl.chart import BarChart, Reference
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RESULTS_DIR = ROOT / "results"
REPORTS_DIR = ROOT / "reports"
CURATED_DIR = ROOT / "data" / "curated"
REPORTS_DIR.mkdir(parents=True, exist_ok=True)

NAVY = "1F3864"
SLATE_NAVY = "2F5496"
ZEBRA = "F4F7FA"
WHITE = "FFFFFF"
INK = "1A1A1A"
MUTED = "475569"
BORDER_CLR = "CBD5E1"
GREEN_BG = "E8F5E9"
GREEN_TXT = "1C7C3C"
RED_BG = "FDECEC"
RED_TXT = "A31D24"
BLUE_BG = "EAF2FA"
BLUE_TXT = "1F5D99"
AMBER_BG = "FEF3C7"
AMBER_TXT = "92400E"

THIN = Side(border_style="thin", color=BORDER_CLR)
NAVY_MED = Side(border_style="medium", color=NAVY)
CELL_BORDER = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)
BOTTOM_NAVY = Border(bottom=NAVY_MED)

FILL_NAVY = PatternFill("solid", fgColor=NAVY)
FILL_SLATE = PatternFill("solid", fgColor=SLATE_NAVY)
FILL_ZEBRA = PatternFill("solid", fgColor=ZEBRA)
FILL_WHITE = PatternFill("solid", fgColor=WHITE)
FILL_GREEN = PatternFill("solid", fgColor=GREEN_BG)
FILL_RED = PatternFill("solid", fgColor=RED_BG)
FILL_BLUE = PatternFill("solid", fgColor=BLUE_BG)
FILL_AMBER = PatternFill("solid", fgColor=AMBER_BG)

FONT_TITLE = Font(name="Calibri", size=14, bold=True, color="FFFFFF")
FONT_SUB = Font(name="Calibri", size=10, italic=False, color="E6ECF5")
FONT_SEC = Font(name="Calibri", size=11, bold=True, color=NAVY)
FONT_HDR = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
FONT_BODY = Font(name="Calibri", size=10, color=INK)
FONT_BODY_B = Font(name="Calibri", size=10, bold=True, color=INK)
FONT_KPI_LBL = Font(name="Calibri", size=9, bold=True, color=MUTED)
FONT_KPI_VAL = Font(name="Calibri", size=13, bold=True, color=NAVY)


def sha256_prefix(path: Path, n: int = 16) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()[:n]


def add_banner(ws, ncols: int, title: str, subtitle: str) -> None:
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=ncols)
    ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=ncols)
    c1 = ws.cell(1, 1, title)
    c1.font = FONT_TITLE
    c1.fill = FILL_NAVY
    c1.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[1].height = 28

    c2 = ws.cell(2, 1, subtitle)
    c2.font = FONT_SUB
    c2.fill = FILL_SLATE
    c2.alignment = Alignment(horizontal="left", vertical="center", indent=1)
    ws.row_dimensions[2].height = 19
    for col in range(1, ncols + 1):
        ws.cell(1, col).fill = FILL_NAVY
        ws.cell(2, col).fill = FILL_SLATE
    ws.row_dimensions[3].height = 8


def autofit(ws, max_widths: dict[int, int] | None = None, default_cap: int = 44) -> None:
    for col_idx in range(1, ws.max_column + 1):
        max_len = 10
        for row_idx in range(4, ws.max_row + 1):
            val = ws.cell(row_idx, col_idx).value
            if val is None or (isinstance(val, str) and val.startswith("=")):
                continue
            max_len = max(max_len, len(str(val)))
        cap = max_widths.get(col_idx, default_cap) if max_widths else default_cap
        ws.column_dimensions[get_column_letter(col_idx)].width = min(max(max_len + 3, 12), cap)


def write_df_sheet(
    wb: openpyxl.Workbook,
    sheet_name: str,
    title: str,
    subtitle: str,
    df: pd.DataFrame,
    widths: dict[int, int] | None = None,
    badge_cols: dict[str, dict[str, tuple[PatternFill, str]]] | None = None,
    num_fmts: dict[str, str] | None = None,
) -> openpyxl.worksheet.worksheet.Worksheet:
    ws = wb.create_sheet(sheet_name)
    ws.views.sheetView[0].showGridLines = True
    ncols = len(df.columns)
    add_banner(ws, ncols, title, subtitle)

    headers = [c.replace("_", " ") for c in df.columns]
    for ci, h in enumerate(headers, start=1):
        cell = ws.cell(4, ci, h)
        cell.font = FONT_HDR
        cell.fill = FILL_NAVY
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = CELL_BORDER
    ws.row_dimensions[4].height = 28

    for ri, (_, row) in enumerate(df.iterrows(), start=5):
        base_fill = FILL_WHITE if ri % 2 == 1 else FILL_ZEBRA
        for ci, col_name in enumerate(df.columns, start=1):
            val = row[col_name]
            if pd.isna(val):
                val = None
            cell = ws.cell(ri, ci, val)
            cell.font = FONT_BODY_B if ci == 1 else FONT_BODY
            cell.fill = base_fill
            cell.border = CELL_BORDER
            cell.alignment = Alignment(
                horizontal="left" if isinstance(val, str) or ci == 1 else "center",
                vertical="center",
                wrap_text=True,
            )
            if num_fmts and col_name in num_fmts and val is not None and not isinstance(val, str):
                cell.number_format = num_fmts[col_name]
            if badge_cols and col_name in badge_cols and val in badge_cols[col_name]:
                bfill, btxt = badge_cols[col_name][val]
                cell.fill = bfill
                cell.font = Font(name="Calibri", size=10, bold=True, color=btxt)
                cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        ws.row_dimensions[ri].height = 22

    ws.freeze_panes = "A5"
    autofit(ws, max_widths=widths)
    ws.page_setup.orientation = ws.ORIENTATION_LANDSCAPE
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 0
    return ws


def main() -> None:
    wb = openpyxl.Workbook()
    # Remove default sheet after creating Overview_Dashboard
    default_ws = wb.active

    t1 = pd.read_csv(RESULTS_DIR / "Table1_phytochemical_screening.csv")
    t2 = pd.read_csv(RESULTS_DIR / "Table2_synthesis_conditions.csv")
    t3 = pd.read_csv(RESULTS_DIR / "Table3_uvvis_metrics.csv")
    t4 = pd.read_csv(RESULTS_DIR / "Table4_ftir_metrics.csv")
    t5 = pd.read_csv(RESULTS_DIR / "Table5_antibacterial_zoi.csv")
    t6 = pd.read_csv(RESULTS_DIR / "Table6_phytochemical_descriptors.csv")
    t7_path = RESULTS_DIR / "Table7_docking_results.csv"
    has_t7 = t7_path.exists() and t7_path.stat().st_size > 0
    t7 = pd.read_csv(t7_path) if has_t7 else None

    obs_json = json.loads((CURATED_DIR / "wetlab_observations.json").read_text(encoding="utf-8"))
    ver_pass = obs_json["verification_summary"]["n_passed"]
    ver_tot = obs_json["verification_summary"]["n_checks"]

    dock_meta = {}
    dock_json_path = CURATED_DIR / "docking_summary.json"
    if dock_json_path.exists():
        dock_meta = json.loads(dock_json_path.read_text(encoding="utf-8")).get("validation", {})

    # Create Overview_Dashboard first
    ws_ov = wb.create_sheet("Overview_Dashboard", 0)
    wb.remove(default_ws)
    add_banner(
        ws_ov,
        8,
        "Semecarpus anacardium Seed Extract - Wet-Lab & Dry-Lab Supplementary Workbook",
        "Authors: Sargunsingh Jasmeetsingh Batra (ORCID: 0009-0002-8314-6947) & Yash Chandrakant Hirap | IBT, MGM University",
    )

    # Study Metadata block
    ws_ov.cell(4, 1, "Study Metadata & Scope").font = FONT_SEC
    for c in range(1, 9):
        ws_ov.cell(4, c).border = BOTTOM_NAVY

    meta_rows = [
        ("Authors", "Sargunsingh Jasmeetsingh Batra (ORCID: 0009-0002-8314-6947, sargunbatraa@gmail.com); Yash Chandrakant Hirap"),
        ("Affiliation", "Institute of Biosciences and Technology (IBT), MGM University, Chhatrapati Sambhajinagar, Maharashtra, India"),
        ("Biological System", "Aqueous seed extract of Semecarpus anacardium Linn. (10 g / 100 mL, 60-70 C, 30 min) + 1:9 (v/v) AgNO3 and CuSO4 reactions"),
        ("Wet-Lab Verification", f"{ver_pass}/{ver_tot} raw UV-Vis and FTIR checks PASS (src/01_verify_wetlab_spectra.py)"),
        ("Dry-Lab Module 1", "Live PubChem REST API curation (n=24 S. anacardium constituents + Streptomycin control) + RDKit descriptors, Cu-chelation, safety alerts"),
        (
            "Dry-Lab Module 2",
            "AutoDock Vina v1.2.5 redocking-validated docking: E. coli GyrB (4KFG, 1.60 A) and B. subtilis FabI (3OIG, 1.25 A)"
            if has_t7
            else "Skipped (docking binary unavailable)",
        ),
        ("Data Integrity", "Zero fabricated peaks, compounds, or docking scores; unverified PubChem names strictly excluded."),
    ]
    for i, (k, v) in enumerate(meta_rows, start=5):
        ws_ov.cell(i, 1, k).font = FONT_BODY_B
        ws_ov.cell(i, 1).fill = FILL_ZEBRA
        ws_ov.cell(i, 1).border = CELL_BORDER
        ws_ov.merge_cells(start_row=i, start_column=2, end_row=i, end_column=8)
        row_fill = FILL_WHITE if i % 2 == 1 else FILL_ZEBRA
        cv = ws_ov.cell(i, 2, v)
        cv.font = FONT_BODY
        cv.fill = row_fill
        cv.alignment = Alignment(horizontal="left", vertical="center", wrap_text=True)
        for c in range(2, 9):
            ws_ov.cell(i, c).border = CELL_BORDER
            ws_ov.cell(i, c).fill = row_fill
        ws_ov.row_dimensions[i].height = 20

    # Sheet 1-5 wet-lab tables
    write_df_sheet(
        wb,
        "Table1_Phytochemicals",
        "Table 1 - Qualitative Phytochemical Screening (Seed Extract vs. Leaf Benchmark)",
        "Aqueous Semecarpus anacardium seed extract (8 assays) compared with published aqueous leaf extract (Mohanta et al., 2020)",
        t1,
        widths={1: 24, 2: 18, 3: 20, 4: 22, 5: 26, 6: 46},
        badge_cols={
            "Seed_Extract_Result": {"Positive": (FILL_GREEN, GREEN_TXT), "Negative": (FILL_RED, RED_TXT)},
        },
    )

    write_df_sheet(
        wb,
        "Table2_Synthesis",
        "Table 2 - Extraction & Metal Salt Reaction Conditions vs. Published Benchmarks",
        "Unoptimized room-temperature 1:9 (v/v) protocol contrasted with literature benchmarks",
        t2,
        widths={1: 24, 2: 52, 3: 52},
    )

    write_df_sheet(
        wb,
        "Table3_UVVis",
        "Table 3 - Quantitative UV-Vis Spectral Analysis, 2-Gaussian Deconvolution & Tauc Fit",
        "Verified directly against raw 0.2 nm ASCII files: data/raw/Extract.txt, Ag.txt, and Cu.txt (200-900 nm)",
        t3,
        widths={1: 24, 2: 30, 3: 18, 4: 20, 5: 18, 6: 12, 7: 56},
        num_fmts={"Position_nm_or_eV": "0.000", "Raw_Absorbance_or_Amp": "0.0000", "Delta_A_vs_Extract": "0.0000", "FWHM_nm": "0.00"},
    )

    ws4 = write_df_sheet(
        wb,
        "Table4_FTIR",
        "Table 4 - Aqueous FTIR Band Assignment & Water-Matrix Cancellation (A_Cu - A_Ag)",
        "Computed from Shimadzu LabSolutions exports: Batra-Ag 6 OCT 2026 1.txt & Batra-Cu 6 OCT 2026 1.txt",
        t4,
        widths={1: 14, 2: 18, 3: 14, 4: 14, 5: 18, 6: 14, 7: 14, 8: 16, 9: 36, 10: 36, 11: 26},
        num_fmts={"Ag_Transmittance_pct": "0.00", "Cu_Transmittance_pct": "0.00", "Ag_Absorbance": "0.0000", "Cu_Absorbance": "0.0000", "Delta_A_Cu_minus_Ag": "+0.0000;-0.0000;0.0000"},
    )
    # Inject live Beer-Lambert absorbance and Delta-A formulas into Table4
    for r in range(5, 5 + len(t4)):
        ws4.cell(r, 4, f"=-LOG10(C{r}/100)").number_format = "0.0000"
        ws4.cell(r, 7, f"=-LOG10(F{r}/100)").number_format = "0.0000"
        ws4.cell(r, 8, f"=G{r}-D{r}").number_format = "+0.0000;-0.0000;0.0000"

    ws5 = write_df_sheet(
        wb,
        "Table5_Antibacterial_ZOI",
        "Table 5 - Antibacterial Activity via Agar Well Diffusion (MHA, 37 C, 24 h)",
        "Single-plate photographic zone diameters (mm); Relative Activity Index computed dynamically vs. Streptomycin (+ve control)",
        t5,
        widths={1: 30, 2: 18, 3: 18, 4: 18, 5: 20, 6: 20, 7: 18, 8: 44},
        num_fmts={"B_subtilis_ZOI_mm": "0.0", "E_coli_ZOI_mm": "0.0", "Rel_Activity_B_subtilis_pct": "0.0", "Rel_Activity_E_coli_pct": "0.0", "Gram_Neg_to_Pos_Ratio": "0.00"},
    )
    # Inject live relative activity and Gram ratio formulas (Streptomycin is row 8)
    for r in range(5, 5 + len(t5)):
        ws5.cell(r, 5, f"=IF($C$8>0, C{r}/$C$8*100, 0)").number_format = "0.0"
        ws5.cell(r, 6, f"=IF($D$8>0, D{r}/$D$8*100, 0)").number_format = "0.0"
        ws5.cell(r, 7, f'=IF(C{r}>0, D{r}/C{r}, "")').number_format = "0.00"

    # Table 6: Dry-Lab Module 1
    t6_cols = [
        "Compound", "Compound_Class", "PubChem_CID", "Molecular_Formula",
        "MW", "cLogP", "TPSA", "HBD", "HBA", "RotBonds",
        "ESOL_LogS", "QED", "Globularity_PCA",
        "PAINS_alerts", "Brenk_alerts", "Cu_chelation_motifs", "Salicylate_site",
        "eNTRy_polar_proxy_3", "Partition_Class",
        "PAINS_details", "Brenk_details", "Canonical_SMILES",
    ]
    t6_view = t6[[c for c in t6_cols if c in t6.columns]]
    write_df_sheet(
        wb,
        "Table6_Descriptors_Safety",
        "Table 6 - PubChem-Verified Phytochemical Descriptors, Cu(II)-Chelation & Safety Triage",
        "24 S. anacardium seed/nut constituents + Streptomycin control; RDKit descriptors & ESOL LogS aqueous partitioning",
        t6_view,
        widths={1: 28, 2: 19, 3: 13, 4: 14, 19: 21, 20: 28, 21: 38, 22: 40},
        badge_cols={
            "Partition_Class": {
                "Aqueous-Extractable": (FILL_GREEN, GREEN_TXT),
                "Borderline": (FILL_BLUE, BLUE_TXT),
                "Lipid-Trapped": (FILL_RED, RED_TXT),
                "Control (+ve)": (FILL_AMBER, AMBER_TXT),
            }
        },
        num_fmts={"MW": "0.00", "cLogP": "0.00", "TPSA": "0.00", "ESOL_LogS": "0.00", "QED": "0.000", "Globularity_PCA": "0.000"},
    )

    # Table 7: Dry-Lab Module 2 (only if available)
    if has_t7 and t7 is not None:
        t7_cols = [
            "Target", "PDB_ID", "Resolution_A", "Native_Ligand", "Redocking_RMSD_A",
            "Compound", "Compound_Class", "Partition_Class", "PubChem_CID",
            "Heavy_Atoms", "Vina_Affinity_kcal_mol", "Ligand_Efficiency",
            "Delta_vs_Streptomycin", "Delta_vs_Top_SA_Hit", "Score_Resolution_Flag",
            "eNTRy_polar_proxy_3", "WetLab_ZOI_mm",
        ]
        t7_view = t7[[c for c in t7_cols if c in t7.columns]]
        ws7 = write_df_sheet(
            wb,
            "Table7_Docking_Results",
            "Table 7 - Redocking-Validated AutoDock Vina Docking Results (4KFG & 3OIG)",
            "Exhaustiveness=12, 9 poses; candidates docked only after native-ligand Mode 1 redocking RMSD < 2.0 A",
            t7_view,
            widths={1: 32, 6: 25, 8: 20, 15: 25},
            badge_cols={
                "Partition_Class": {
                    "Aqueous-Extractable": (FILL_GREEN, GREEN_TXT),
                    "Borderline": (FILL_BLUE, BLUE_TXT),
                    "Control (+ve)": (FILL_AMBER, AMBER_TXT),
                    "Negative decoy": (FILL_ZEBRA, MUTED),
                },
                "Score_Resolution_Flag": {
                    "Within Vina noise (<0.5)": (FILL_AMBER, AMBER_TXT),
                    "Marginal (0.5-1.0)": (FILL_BLUE, BLUE_TXT),
                    "Resolved (>=1.0)": (FILL_GREEN, GREEN_TXT),
                },
            },
            num_fmts={
                "Resolution_A": "0.00",
                "Redocking_RMSD_A": "0.000",
                "Vina_Affinity_kcal_mol": "0.00",
                "Ligand_Efficiency": "0.000",
                "Delta_vs_Streptomycin": "+0.00;-0.00;0.00",
                "Delta_vs_Top_SA_Hit": "+0.00;-0.00;0.00",
                "WetLab_ZOI_mm": "0.0",
            },
        )

    # Data_Manifest sheet
    manifest_rows = []
    for folder in ["data/raw", "data/raw/photos", "data/curated", "data/structures", "results", "figures", "reports"]:
        d = ROOT / folder
        if not d.exists():
            continue
        for p in sorted(d.iterdir()):
            if not p.is_file() or p.name == "Supplementary_Tables.xlsx":
                continue
            manifest_rows.append({
                "Folder": folder,
                "Filename": p.name,
                "Extension": p.suffix.lower(),
                "Size_Bytes": p.stat().st_size,
                "SHA256_16": sha256_prefix(p),
            })
    df_man = pd.DataFrame(manifest_rows)
    write_df_sheet(
        wb,
        "Data_Manifest",
        "Package Inventory & SHA-256 Integrity Manifest",
        "All raw spectra, lab photographs, curated JSONs, crystal structures, tables, and 300-DPI color figures",
        df_man,
        widths={1: 20, 2: 44, 3: 12, 4: 14, 5: 20},
        num_fmts={"Size_Bytes": "#,##0"},
    )

    # ---- Populate Overview_Dashboard Live KPI Block & Summary Table + Charts ----
    ws_ov.row_dimensions[12].height = 10
    ws_ov.cell(13, 1, "Live Key Performance Indicators (Cross-Sheet Formulas)").font = FONT_SEC
    for c in range(1, 9):
        ws_ov.cell(13, c).border = BOTTOM_NAVY

    last_t1 = 4 + len(t1)
    last_t6 = 4 + len(t6)
    kpi_cards = [
        (1, 2, "Phytochemicals Positive", f'=COUNTIF(Table1_Phytochemicals!B5:B{last_t1},"Positive")&" / "&COUNTA(Table1_Phytochemicals!A5:A{last_t1})'),
        (3, 4, "E. coli ZOI vs. Streptomycin", '=TEXT(Table5_Antibacterial_ZOI!F5,"0.0")&"% ("&Table5_Antibacterial_ZOI!D5&" mm)"'),
        (5, 6, "Cu 432.6 nm Band / Tauc Eg", '=TEXT(Table3_UVVis!C10,"0.0")&" nm / "&TEXT(Table3_UVVis!C13,"0.000")&" eV"'),
        (7, 8, "Aqueous vs. Lipid-Trapped", f'=COUNTIF(Table6_Descriptors_Safety!S5:S{last_t6},"Aqueous-Extractable")&" aq / "&COUNTIF(Table6_Descriptors_Safety!S5:S{last_t6},"Lipid-Trapped")&" lip"'),
    ]
    ws_ov.row_dimensions[14].height = 18
    ws_ov.row_dimensions[15].height = 24
    for c1, c2, lbl, formula in kpi_cards:
        ws_ov.merge_cells(start_row=14, start_column=c1, end_row=14, end_column=c2)
        ws_ov.merge_cells(start_row=15, start_column=c1, end_row=15, end_column=c2)
        lc = ws_ov.cell(14, c1, lbl)
        lc.font = FONT_KPI_LBL
        lc.fill = FILL_ZEBRA
        lc.alignment = Alignment(horizontal="center", vertical="center")
        vc = ws_ov.cell(15, c1, formula)
        vc.font = FONT_KPI_VAL
        vc.fill = FILL_BLUE
        vc.alignment = Alignment(horizontal="center", vertical="center")
        for c in (c1, c2):
            ws_ov.cell(14, c).border = CELL_BORDER
            ws_ov.cell(14, c).fill = FILL_ZEBRA
            ws_ov.cell(15, c).border = CELL_BORDER
            ws_ov.cell(15, c).fill = FILL_BLUE

    # Partition summary live-formula table on Dashboard (Rows 17-21)
    ws_ov.row_dimensions[16].height = 10
    ws_ov.cell(17, 1, "Fraction Summary (Live Formulas from Table6)").font = FONT_SEC
    for c in range(1, 6):
        ws_ov.cell(17, c).border = BOTTOM_NAVY

    sum_hdrs = ["Fraction", "Count", "Mean cLogP", "Mean Cu Motifs", "Mean Brenk Alerts"]
    for ci, h in enumerate(sum_hdrs, start=1):
        cell = ws_ov.cell(18, ci, h)
        cell.font = FONT_HDR
        cell.fill = FILL_NAVY
        cell.alignment = Alignment(horizontal="center", vertical="center")
        cell.border = CELL_BORDER
    ws_ov.row_dimensions[18].height = 22

    for idx, frac in enumerate(["Aqueous-Extractable", "Borderline", "Lipid-Trapped"], start=19):
        rf = FILL_WHITE if idx % 2 == 1 else FILL_ZEBRA
        ws_ov.cell(idx, 1, frac).font = FONT_BODY_B
        ws_ov.cell(idx, 2, f'=COUNTIF(Table6_Descriptors_Safety!S$5:S${last_t6},A{idx})').number_format = "0"
        ws_ov.cell(idx, 3, f'=AVERAGEIF(Table6_Descriptors_Safety!S$5:S${last_t6},A{idx},Table6_Descriptors_Safety!F$5:F${last_t6})').number_format = "0.00"
        ws_ov.cell(idx, 4, f'=AVERAGEIF(Table6_Descriptors_Safety!S$5:S${last_t6},A{idx},Table6_Descriptors_Safety!P$5:P${last_t6})').number_format = "0.00"
        ws_ov.cell(idx, 5, f'=AVERAGEIF(Table6_Descriptors_Safety!S$5:S${last_t6},A{idx},Table6_Descriptors_Safety!O$5:O${last_t6})').number_format = "0.00"
        for ci in range(1, 6):
            cc = ws_ov.cell(idx, ci)
            cc.fill = rf
            cc.border = CELL_BORDER
            if ci > 1:
                cc.font = FONT_BODY
                cc.alignment = Alignment(horizontal="center", vertical="center")
        ws_ov.row_dimensions[idx].height = 20

    # Docking validation summary box on Dashboard (if available)
    if dock_meta:
        ws_ov.cell(17, 6, "Docking Redocking Validation").font = FONT_SEC
        for c in range(6, 9):
            ws_ov.cell(17, c).border = BOTTOM_NAVY
        for ci, h in enumerate(["PDB ID (Res)", "Native Lig", "Mode 1 RMSD (A)"], start=6):
            cell = ws_ov.cell(18, ci, h)
            cell.font = FONT_HDR
            cell.fill = FILL_NAVY
            cell.alignment = Alignment(horizontal="center", vertical="center")
            cell.border = CELL_BORDER
        for offset, (pid, dinfo) in enumerate(dock_meta.items(), start=19):
            rf = FILL_WHITE if offset % 2 == 1 else FILL_ZEBRA
            ws_ov.cell(offset, 6, f"{pid} ({dinfo['resolution_a']:.2f} A)").font = FONT_BODY_B
            ws_ov.cell(offset, 7, dinfo["native_ligand"]).font = FONT_BODY
            rc = ws_ov.cell(offset, 8, dinfo["mode1_rmsd_a"])
            rc.number_format = "0.000"
            rc.font = Font(name="Calibri", size=10, bold=True, color=GREEN_TXT if dinfo["gate_passed"] else RED_TXT)
            for ci in range(6, 9):
                cc = ws_ov.cell(offset, ci)
                cc.fill = FILL_GREEN if (ci == 8 and dinfo["gate_passed"]) else rf
                cc.border = CELL_BORDER
                cc.alignment = Alignment(horizontal="center", vertical="center")

    # Embedded Native Excel Chart 1: Antibacterial ZOI (Table5)
    ch1 = BarChart()
    ch1.type = "col"
    ch1.title = "Agar Well Diffusion ZOI (mm)"
    ch1.y_axis.title = "Diameter (mm)"
    ch1.style = 10
    data1 = Reference(ws5, min_col=3, max_col=4, min_row=4, max_row=4 + len(t5))
    cats1 = Reference(ws5, min_col=1, min_row=5, max_row=4 + len(t5))
    ch1.add_data(data1, titles_from_data=True)
    ch1.set_categories(cats1)
    ch1.series[0].graphicalProperties.solidFill = "1F5D99"
    ch1.series[1].graphicalProperties.solidFill = "1C7C3C"
    ch1.legend.position = "b"
    ch1.width = 16.5
    ch1.height = 9.0
    ws_ov.add_chart(ch1, "A23")

    # Embedded Native Excel Chart 2: Cu-chelation & Brenk Alerts by Fraction
    ch2 = BarChart()
    ch2.type = "col"
    ch2.title = "Cu(II) Motifs vs. Brenk Alerts by Fraction"
    ch2.y_axis.title = "Mean Count / Compound"
    ch2.style = 10
    data2 = Reference(ws_ov, min_col=4, max_col=5, min_row=18, max_row=21)
    cats2 = Reference(ws_ov, min_col=1, min_row=19, max_row=21)
    ch2.add_data(data2, titles_from_data=True)
    ch2.set_categories(cats2)
    ch2.series[0].graphicalProperties.solidFill = "1C7C3C"
    ch2.series[1].graphicalProperties.solidFill = "A31D24"
    ch2.legend.position = "b"
    ch2.width = 14.5
    ch2.height = 9.0
    ws_ov.add_chart(ch2, "E23")

    # Dashboard column widths
    ov_widths = {1: 24, 2: 14, 3: 14, 4: 16, 5: 18, 6: 18, 7: 14, 8: 18}
    for ci, w in ov_widths.items():
        ws_ov.column_dimensions[get_column_letter(ci)].width = w
    ws_ov.page_setup.orientation = ws_ov.ORIENTATION_LANDSCAPE
    ws_ov.page_setup.fitToWidth = 1
    ws_ov.page_setup.fitToHeight = 1

    out_xlsx = REPORTS_DIR / "Supplementary_Tables.xlsx"
    wb.save(out_xlsx)
    print(f"Saved {out_xlsx} with sheets: {wb.sheetnames}")


if __name__ == "__main__":
    main()
