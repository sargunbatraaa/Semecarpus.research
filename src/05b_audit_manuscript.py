#!/usr/bin/env python3
"""
Automated strict manuscript + PDF/DOCX/XLSX audit script.
Verifies 0 errors and 0 warnings across:
  - Prohibited strings (placeholders, banned AI clichés, em-dashes, emojis, Acknowledgements)
  - Clean journal header (no superscript 1, no Authors:/Affiliation: prefixes, both author emails)
  - Human-prose compliance (zero automated-pipeline phrases)
  - Zero literal underscores (_) outside Section 6 (Data and Code Availability) and URLs
  - Zero ASCII operators (>=, <=, +/-, cm^-1, Delta-A, R^2) in prose or tables
  - Zero monospace backtick code spans anywhere before References
  - Abstract word count strictly 200-250 words
  - Sequential figure captions strictly Figure 1. through Figure 8.
  - 100% citation synchronization against paper/verified_references.json (no redundant (Author, Year) prefixes)
  - Headline numerical and table-cell fidelity vs. results/Table1-7 CSVs and data/curated/*.json
  - All 8 embedded figures verified as RGB color PNGs in figures/
  - PDF inspection with pypdf: ZERO /Helvetica fonts, exact font list, internal citation link count,
    and external URI link count (DOI, PMID, ORCID, GitHub, both author mailto: emails)
  - DOCX XML inspection: real w:bookmarkStart anchors, internal w:hyperlink anchors, external r:id links
  - SHA-256 sync between reports/Supplementary_Tables.xlsx and paper/Supplementary_Tables.xlsx

Authors:
  Sargunsingh Jasmeetsingh Batra (ORCID: 0009-0002-8314-6947, sargunbatraa@gmail.com)
  Yash Chandrakant Hirap (yashhirap7@gmail.com)
Affiliation:
  Institute of Biosciences and Technology (IBT), MGM University,
  Chhatrapati Sambhajinagar, Maharashtra, India
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
import zipfile
from pathlib import Path

import pandas as pd
import pypdf
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
PAPER_DIR = ROOT / "paper"
REPORTS_DIR = ROOT / "reports"
RESULTS_DIR = ROOT / "results"
CURATED_DIR = ROOT / "data" / "curated"

BANNED_CLICHES = [
    "delve",
    "tapestry",
    "underscore",
    "pivotal",
    "groundbreaking",
    "testament",
    "unravel",
    "in the realm of",
    "it is worth noting",
]
PIPELINE_PHRASES = [
    "29/29 checks pass",
    "during automated audit",
    "strictly private pending peer review",
    "raw 2.8045 ev",
    "checks pass",
]
PLACEHOLDER_PATTERNS = [
    r"\bTODO\b",
    r"\bTBD\b",
    r"\bFIXME\b",
    r"\bXXX\b",
    r"\[insert[^\]]*\]",
    r"\[citation needed\]",
    r"<placeholder>",
]
EMOJI_RE = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")


def sha256_hex(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    errors: list[str] = []
    warnings: list[str] = []

    md_path = PAPER_DIR / "manuscript_draft.md"
    md = md_path.read_text(encoding="utf-8")

    if "## 6. Data and Code Availability" not in md or "## References" not in md:
        print("[ERROR] Missing Section 6 or References heading")
        return 1

    before_sec6 = md.split("## 6. Data and Code Availability")[0]
    body_before_refs = md.split("## References")[0]
    refs_section = md.split("## References")[1]

    prose_no_imgs = re.sub(r"!\[[^\]]*\]\([^)]+\)", "", md)
    prose_no_imgs_urls = re.sub(r"https?://\S+", "", prose_no_imgs)
    before_sec6_no_imgs = re.sub(r"!\[[^\]]*\]\([^)]+\)", "", before_sec6)
    before_sec6_clean = re.sub(r"https?://\S+", "", before_sec6_no_imgs)

    FORMULAIC_PHRASES = [
        "two practical gaps remain",
        "here, we pair",
        "our emphasis is on",
        "offers a practical way",
        "the apparent paradox",
        "is readily explained by",
        "pronounced inhibition",
    ]

    # 1. Style, cliché, em-dash, emoji, placeholder, Acknowledgements, pipeline & formulaic wording
    if "\u2014" in md:
        errors.append("Found forbidden em-dash character (U+2014)")
    if EMOJI_RE.search(md):
        errors.append("Found emoji character in manuscript_draft.md")
    if re.search(r"acknowledg", md, re.I):
        errors.append("Found forbidden Acknowledgements mention in manuscript_draft.md")
    if "co-authored-by" in md.lower():
        errors.append("Found forbidden co-author trailer text")

    md_lower = md.lower()
    for term in BANNED_CLICHES:
        if re.search(r"\b" + re.escape(term) + r"\b", md_lower):
            errors.append(f"Found banned cliché: '{term}'")
    for phr in PIPELINE_PHRASES:
        if phr in md_lower:
            errors.append(f"Found automated-pipeline phrase: '{phr}'")
    for phr in FORMULAIC_PHRASES:
        if phr in md_lower:
            errors.append(f"Found formulaic LLM phrase: '{phr}'")
    for pat in PLACEHOLDER_PATTERNS:
        m = re.search(pat, md, re.I)
        if m:
            errors.append(f"Found placeholder pattern '{pat}': {m.group(0)}")

    # Check repetitive transition openers
    for opener in ["Conversely,", "By contrast,", "Moreover,", "In addition,", "Finally,"]:
        if re.search(r"(?:^|\.\s+)" + re.escape(opener), before_sec6_clean, re.M):
            warnings.append(f"Found repetitive opener transition: '{opener}'")

    # 2. Clean header & authorship checks (no asterisks, no superscript 1, both author emails)
    header_block = "\n".join(md.splitlines()[:10])
    if "\u00b9" in header_block or "^1" in header_block:
        errors.append("Found redundant superscript 1 in author/affiliation header")
    if "Authors:" in header_block or "Affiliation:" in header_block:
        errors.append("Found literal 'Authors:' or 'Affiliation:' prefix in header")
    header_no_italic_wrap = re.sub(r"\*([^*]+)\*", r"\1", header_block)
    if "*" in header_no_italic_wrap or "Correspondence:" not in header_block:
        errors.append("Header still contains asterisk or missing plain 'Correspondence:' label")
    for required in [
        "Sargunsingh Jasmeetsingh Batra",
        "0009-0002-8314-6947",
        "sargunbatraa@gmail.com",
        "yashhirap7@gmail.com",
        "Yash Chandrakant Hirap",
        "Institute of Biosciences and Technology (IBT), MGM University",
    ]:
        if required not in header_block:
            errors.append(f"Missing required authorship metadata in header: '{required}'")

    # 3. Zero literal underscores anywhere in manuscript (outside image paths & URLs), zero *.txt, zero backticks, zero ASCII operators
    if "_" in prose_no_imgs_urls:
        bad_us = [ln.strip()[:90] for ln in prose_no_imgs_urls.splitlines() if "_" in ln]
        errors.append(f"Found literal underscore(s) in manuscript text: {bad_us[:5]}")
    if "*.txt" in md:
        errors.append("Found wildcard '*.txt' in manuscript_draft.md")
    if "Streptomycin*" in md or "*\\*" in md:
        errors.append("Found literal asterisk in Table 4 Streptomycin or Note prefix")
    if "`" in body_before_refs:
        errors.append("Found monospace backtick code span before References")

    for label, pat in [
        (">=", r">="),
        ("<=", r"<="),
        ("+/-", r"\+/-"),
        ("cm^-1", r"cm\^-1"),
        ("Delta-A", r"Delta-A"),
        ("R^2", r"R\^2"),
    ]:
        if re.search(pat, before_sec6_clean):
            errors.append(f"Found ASCII operator '{label}' in prose or tables")

    # 4. Abstract word count strictly 200-250
    abs_m = re.search(r"## Abstract\s+(.*?)\s+\*\*Keywords:\*\*", md, re.S)
    if not abs_m:
        errors.append("Could not locate Abstract section bounded by **Keywords:**")
        abs_wc = 0
    else:
        abs_wc = len(re.findall(r"\S+", abs_m.group(1)))
        if not (200 <= abs_wc <= 250):
            errors.append(f"Abstract word count {abs_wc} outside required range [200, 250]")

    # 5. Sequential Figure captions Figure 1. .. Figure 8.
    fig_caps = re.findall(r"^\*Figure (\d+)\.", body_before_refs, re.M)
    if fig_caps != [str(i) for i in range(1, 9)]:
        errors.append(f"Figure captions not strictly sequential 1-8: {fig_caps}")

    # 6. Citation audit against paper/verified_references.json
    ref_data = json.loads((PAPER_DIR / "verified_references.json").read_text(encoding="utf-8"))["references"]
    ref_by_intext = {r["intext"]: r for r in ref_data}

    cited_labels: set[str] = set()
    unknown_labels: list[str] = []
    for group in re.findall(r"\(([^()]+?(?:19|20)\d{2}[^()]*)\)", body_before_refs):
        for chunk in [c.strip() for c in group.split(";")]:
            if re.fullmatch(r"[A-Za-z][A-Za-z .]+,\s*(?:19|20)\d{2}", chunk):
                if chunk in ref_by_intext:
                    cited_labels.add(chunk)
                else:
                    unknown_labels.append(chunk)

    uncited = sorted(set(ref_by_intext.keys()) - cited_labels)
    if unknown_labels:
        errors.append(f"Unknown in-text citations: {unknown_labels}")
    if uncited:
        errors.append(f"Uncited references in verified_references.json: {uncited}")

    # Check zero redundant (Author, Year) prefixes on reference entries
    prefix_hits = [ln[:60] for ln in refs_section.splitlines() if re.match(r"^- \([^)]+(?:19|20)\d{2}\)\s+", ln)]
    if prefix_hits:
        errors.append(f"Found redundant (Author, Year) prefix in References: {prefix_hits[:3]}")

    for r in ref_data:
        if r.get("doi") and f"doi:{r['doi']}" not in refs_section:
            errors.append(f"DOI missing in References for {r['cite_key']}: {r['doi']}")
        if r.get("pmid") and f"PMID:{r['pmid']}" not in refs_section:
            errors.append(f"PMID missing in References for {r['cite_key']}: {r['pmid']}")

    for bad_ref in ["*ajc*", "*ejmhr*", "Rao Da", "S L N", "Jeediflavanone-a"]:
        if bad_ref in refs_section:
            errors.append(f"Uncorrected reference text remaining: '{bad_ref}'")
    refs_plain = refs_section.replace("*", "")
    for req_ref_tok in ["Jeediflavanone, a biflavonoid", "J. Chem. Phys.", "Spectrochim. Acta A Mol. Biomol. Spectrosc.", "Pharmacogn. Rev."]:
        if req_ref_tok not in refs_plain:
            errors.append(f"Standardized reference text missing: '{req_ref_tok}'")

    # 7. Numerical & table-cell verification against CSV/JSON files
    obs = json.loads((CURATED_DIR / "wetlab_observations.json").read_text(encoding="utf-8"))
    uv = obs["uvvis_verified"]
    t5 = pd.read_csv(RESULTS_DIR / "Table5_antibacterial_zoi.csv")
    t6 = pd.read_csv(RESULTS_DIR / "Table6_phytochemical_descriptors.csv")
    t7 = pd.read_csv(RESULTS_DIR / "Table7_docking_results.csv")
    dock_meta = json.loads((CURATED_DIR / "docking_summary.json").read_text(encoding="utf-8"))["validation"]

    required_tokens = [
        f"{uv['extract_uv_peak_nm']:.1f} nm",
        f"{uv['ag_uv_peak_nm']:.1f} nm",
        f"{uv['ag_400_450_mean_delta_abs']:.4f}",
        f"{uv['cu_main_band_nm']:.1f} nm",
        f"{uv['cu_main_band_fwhm_nm']:.2f} nm",
        f"{uv['cu_2gaussian_fit']['comp1_center_nm']:.2f}",
        f"{uv['cu_2gaussian_fit']['comp2_center_nm']:.2f}",
        f"{uv['cu_2gaussian_fit']['r_squared']:.5f}",
        "2.805 eV",
        f"{uv['cu_tauc_direct_allowed']['r_squared']:.5f}",
        "1259.52",
        "1143.79",
        f"{float(t5.loc[0, 'B_subtilis_ZOI_mm']):.1f} mm",
        f"{float(t5.loc[0, 'E_coli_ZOI_mm']):.1f} mm",
        f"{float(t5.loc[0, 'Rel_Activity_E_coli_pct']):.1f}%",
        f"{float(t5.loc[0, 'Rel_Activity_B_subtilis_pct']):.1f}%",
        f"{dock_meta['4KFG']['mode1_rmsd_a']:.3f} Å",
        f"{dock_meta['3OIG']['mode1_rmsd_a']:.3f} Å",
        f"{dock_meta['4KFG']['mode1_score_kcal_mol']:.2f}".replace("-", "\u2212"),
        f"{dock_meta['3OIG']['mode1_score_kcal_mol']:.2f}".replace("-", "\u2212"),
    ]
    for tok in required_tokens:
        if tok not in md:
            errors.append(f"Expected numerical token missing: '{tok}'")

    def parse_num(s: str) -> float:
        return float(s.replace("*", "").replace("\u2212", "-").strip())

    t6_idx = t6.set_index("Compound")
    qed_pairs = {
        "Quercetin (Aqueous)": "Quercetin",
        "Ellagic acid (Aqueous)": "Ellagic acid",
        "Rutin (Aqueous)": "Rutin",
        "Luteolin (Borderline)": "Luteolin",
        "Kaempferol (Borderline)": "Kaempferol",
        "Tetrahydroamentoflavone (Lipid)": "Tetrahydroamentoflavone",
        "Bhilawanol A C15:1 (Lipid)": "Bhilawanol A (C15:1)",
        "Urushiol IV C15:3 (Lipid)": "Urushiol IV (C15:3)",
        "Anacardic acid C15:0 (Lipid)": "Anacardic acid (C15:0)",
        "Streptomycin (+ve control)": "Streptomycin",
    }
    for ln in md.splitlines():
        for lbl, key in qed_pairs.items():
            if ln.startswith(f"| {lbl} |"):
                parts = [p.strip() for p in ln.split("|")[1:-1]]
                got_qed = parse_num(parts[-1])
                exp_qed = float(t6_idx.loc[key, "QED"])
                if abs(got_qed - exp_qed) > 0.001:
                    errors.append(f"Table 3 QED mismatch for {lbl}: md={got_qed} csv={exp_qed}")

    t7_idx = {(row["Compound"].replace(" (decoy)", ""), row["PDB_ID"]): float(row["Vina_Affinity_kcal_mol"]) for _, row in t7.iterrows()}
    for ln in md.splitlines():
        if ln.startswith("| ") and ("4KFG" not in ln) and ("DOO" not in ln) and ("IMJ" not in ln) and ("---" not in ln):
            parts = [p.strip() for p in ln.split("|")[1:-1]]
            if len(parts) == 9 and parts[1] in {"Aqueous-Extractable", "Borderline", "Off-target comparator", "Negative decoy"}:
                cname = parts[0].replace("*", "")
                for pid, col_i in [("4KFG", 2), ("3OIG", 5)]:
                    if (cname, pid) not in t7_idx:
                        errors.append(f"Table 4 row missing from Table7 CSV: ({cname}, {pid})")
                    elif abs(parse_num(parts[col_i]) - t7_idx[(cname, pid)]) > 0.005:
                        errors.append(f"Table 4 affinity mismatch ({cname}, {pid})")

    if "D00" in md:
        errors.append("Found ligand ID typo 'D00' instead of 'DOO'")

    # 8. Check 8 RGB PNGs in figures/
    img_paths = re.findall(r"!\[[^\]]*\]\((figures/[^)]+)\)", md)
    if len(img_paths) != 8:
        warnings.append(f"Expected 8 embedded figures, found {len(img_paths)}")
    for rel in img_paths:
        if "figures/bw/" in rel:
            errors.append(f"Manuscript still references grayscale figure: {rel}")
        p = ROOT / rel
        if not p.exists():
            errors.append(f"Missing color figure: {rel}")
        else:
            with Image.open(p) as im:
                if im.mode != "RGB":
                    errors.append(f"Figure {rel} is mode='{im.mode}', expected 'RGB'")

    # 9. Programmatic PDF font + hyperlink audit with pypdf
    pdf_path = PAPER_DIR / "sargunsingh.semecarpus.research.pdf"
    pdf_fonts: set[str] = set()
    internal_links = 0
    external_uris: list[str] = []
    pdf_pages = 0
    pdf_links_to_refs = 0
    pdf_links_to_p1 = 0
    pdf_links_to_other = 0
    pdf_ast_hits = 0
    pdf_us_hits = 0
    if not pdf_path.exists():
        errors.append(f"Missing PDF: {pdf_path}")
    else:
        reader = pypdf.PdfReader(str(pdf_path))
        pdf_pages = len(reader.pages)
        page1_id = reader.pages[0].indirect_reference.idnum
        refs_page_id = reader.pages[-1].indirect_reference.idnum
        internal_targets: list[str] = []
        for pidx, pg in enumerate(reader.pages, start=1):
            ptxt = pg.extract_text() or ""
            if "*" in ptxt:
                pdf_ast_hits += ptxt.count("*")
                errors.append(f"PDF page {pidx} contains literal '*' ({ptxt.count('*')} hit(s))")
            if "_" in ptxt:
                pdf_us_hits += ptxt.count("_")
                errors.append(f"PDF page {pidx} contains literal '_' ({ptxt.count('_')} hit(s))")
            res = pg.get("/Resources")
            if res and "/Font" in res:
                fonts_dict = res["/Font"].get_object()
                for fval in fonts_dict.values():
                    fobj = fval.get_object()
                    bf = str(fobj.get("/BaseFont", ""))
                    pdf_fonts.add(bf)
                    if "Helvetica" in bf:
                        errors.append(f"Forbidden /Helvetica font detected in PDF: {bf}")
            annots = pg.get("/Annots")
            if annots:
                for aref in annots:
                    aobj = aref.get_object()
                    if aobj.get("/Subtype") == "/Link":
                        dest_obj = None
                        if "/Dest" in aobj:
                            internal_links += 1
                            dest_obj = aobj["/Dest"]
                            internal_targets.append(str(dest_obj).lstrip("/"))
                        elif "/A" in aobj:
                            act = aobj["/A"].get_object()
                            if act.get("/S") == "/URI":
                                external_uris.append(str(act.get("/URI", "")))
                            elif act.get("/S") == "/GoTo" and "/D" in act:
                                internal_links += 1
                                dest_obj = act["/D"]
                                internal_targets.append(str(dest_obj[0] if isinstance(dest_obj, list) else dest_obj).lstrip("/"))
                        if dest_obj is not None:
                            if isinstance(dest_obj, list) and dest_obj and hasattr(dest_obj[0], "idnum"):
                                tid = dest_obj[0].idnum
                                if tid == refs_page_id:
                                    pdf_links_to_refs += 1
                                elif tid == page1_id:
                                    pdf_links_to_p1 += 1
                                else:
                                    pdf_links_to_other += 1
                            else:
                                pdf_links_to_other += 1

        if internal_links == 0:
            errors.append("PDF has 0 internal citation link annotations")
        elif pdf_links_to_refs != internal_links or pdf_links_to_p1 != 0 or pdf_links_to_other != 0:
            errors.append(
                f"PDF internal link target mismatch: {pdf_links_to_refs}/{internal_links} -> Page {pdf_pages}, "
                f"{pdf_links_to_p1} -> Page 1, {pdf_links_to_other} -> other"
            )
        if len(external_uris) == 0:
            errors.append("PDF has 0 external URI link annotations")
        for req_uri in [
            "https://orcid.org/0009-0002-8314-6947",
            "mailto:sargunbatraa@gmail.com",
            "mailto:yashhirap7@gmail.com",
            "https://github.com/sargunbatraaa/Semecarpus.research",
        ]:
            if req_uri not in external_uris:
                errors.append(f"Missing required external URI in PDF: {req_uri}")
        for r in ref_data:
            if r.get("doi"):
                exp = f"https://doi.org/{r['doi']}"
                if exp not in external_uris:
                    errors.append(f"Missing DOI link in PDF: {exp}")
            if r.get("pmid"):
                exp = f"https://pubmed.ncbi.nlm.nih.gov/{r['pmid']}/"
                if exp not in external_uris:
                    errors.append(f"Missing PMID link in PDF: {exp}")

    # 10. DOCX hyperlink & bookmark verification
    docx_path = PAPER_DIR / "sargunsingh.semecarpus.research.docx"
    docx_bm = docx_int = docx_ext = docx_dangling = 0
    if not docx_path.exists():
        errors.append(f"Missing DOCX: {docx_path}")
    else:
        with zipfile.ZipFile(docx_path) as zf:
            xml = zf.read("word/document.xml").decode("utf-8")
            bm_names = re.findall(r'<w:bookmarkStart [^>]*w:name="(ref_[^"]+)"', xml)
            anchor_names = re.findall(r'<w:hyperlink [^>]*w:anchor="(ref_[^"]+)"', xml)
            bm_set = set(bm_names)
            docx_bm = len(bm_names)
            docx_int = len(anchor_names)
            docx_dangling = sum(1 for a in anchor_names if a not in bm_set)
            docx_ext = len(re.findall(r'<w:hyperlink [^>]*r:id="', xml))
            if docx_bm != len(ref_data):
                errors.append(f"DOCX reference bookmarks {docx_bm} != {len(ref_data)}")
            if docx_int == 0:
                errors.append("DOCX has 0 internal citation hyperlinks")
            if docx_dangling != 0:
                errors.append(f"DOCX has {docx_dangling} internal hyperlink(s) missing matching w:bookmarkStart")
            if docx_ext == 0:
                errors.append("DOCX has 0 external hyperlinks")

    # 11. SHA-256 workbook sync
    x1 = REPORTS_DIR / "Supplementary_Tables.xlsx"
    x2 = PAPER_DIR / "Supplementary_Tables.xlsx"
    h1, h2 = sha256_hex(x1), sha256_hex(x2)
    if h1 != h2:
        errors.append(f"SHA-256 mismatch: reports vs paper Supplementary_Tables.xlsx ({h1} vs {h2})")

    print("=== MANUSCRIPT & DELIVERABLES AUDIT REPORT ===")
    print(f"Abstract word count : {abs_wc} (target 200-250)")
    print(f"Figure sequence     : {fig_caps} (sequential 1-8)")
    print(f"References verified : {len(cited_labels)}/{len(ref_data)} cited (unknown={len(unknown_labels)}, uncited={len(uncited)})")
    print(f"Color figures check : {len(img_paths)}/8 RGB PNGs")
    print(f"PDF pages / size    : {pdf_pages} pages / {pdf_path.stat().st_size:,} bytes ({pdf_path.stat().st_size/1024/1024:.2f} MiB)")
    print(f"PDF text cleanliness: *={pdf_ast_hits}, _={pdf_us_hits}")
    print(f"PDF fonts           : {sorted(pdf_fonts)}")
    print(f"PDF links           : {internal_links} internal ({pdf_links_to_refs}/{internal_links} -> Page {pdf_pages}, {pdf_links_to_p1} -> Page 1, {pdf_links_to_other} -> other), {len(external_uris)} external URIs")
    print(f"DOCX links          : {docx_bm} bookmarks, {docx_int} internal citations ({docx_dangling} dangling), {docx_ext} external URIs")
    print(f"XLSX SHA-256 sync   : {h1} (MATCH={h1 == h2})")
    print(f"Errors              : {len(errors)}")
    print(f"Warnings            : {len(warnings)}")
    for e in errors:
        print(f"  [ERROR] {e}")
    for w in warnings:
        print(f"  [WARN]  {w}")

    if not errors and not warnings:
        print("OVERALL AUDIT STATUS: PASS (0 errors, 0 warnings)")
        return 0
    return 1


if __name__ == "__main__":
    sys.exit(main())
