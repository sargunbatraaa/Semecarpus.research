#!/usr/bin/env python3
"""
Build classic-journal full-color deliverables in paper/:
  - paper/sargunsingh.semecarpus.research.pdf  (ReportLab, 100% Liberation Serif, zero /Helvetica)
  - paper/sargunsingh.semecarpus.research.docx (python-docx, 100% Times New Roman)
  - paper/Supplementary_Tables.xlsx               (SHA-256 verified copy of reports/Supplementary_Tables.xlsx)

Formatting highlights:
  - 1.5 line spacing and justified alignment on body, Abstract, Limitations, and Data Availability.
  - Full-grid plain black-and-white Word-style tables (solid box + vertical sidelines + horizontal
    gridlines, white backgrounds, bold headers with 1.0 pt bottom rule, centered/middle-aligned).
  - Sequential Figure 1 to Figure 8 full-color RGB images embedded inline with optimized
    JPEG/PNG streams (pageCompression=1, useA85=0) targeting ~1.8-2.5 MB PDF.
  - Academic hyperlink blue (#1155CC) clickable links in BOTH PDF and DOCX:
      * Internal: every in-text citation linked to its anchor in References (incl. multi-citations).
      * External: ORCID, author emails (mailto:), GitHub URL, DOIs, and PMIDs.
  - References formatted without redundant (Author, Year) prefixes, hanging indent,
    two balanced columns with KeepTogether on every entry so zero references split.

Authors:
  Sargunsingh Jasmeetsingh Batra (ORCID: 0009-0002-8314-6947, sargunbatraa@gmail.com)
  Yash Chandrakant Hirap (yashhirap7@gmail.com)
Affiliation:
  Institute of Biosciences and Technology (IBT), MGM University,
  Chhatrapati Sambhajinagar, Maharashtra, India
"""

from __future__ import annotations

import argparse
import hashlib
import html
import io
import json
import re
import shutil
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor
from PIL import Image
from reportlab import rl_config
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

# Register Liberation Serif (exact Times New Roman metric equivalent) and set canvas_basefontname
# BEFORE importing reportlab.lib.styles / platypus.tables so ZERO /Helvetica fonts enter the PDF.
FONT_DIR = Path("/usr/share/fonts/truetype/liberation")
pdfmetrics.registerFont(TTFont("LibSerif", str(FONT_DIR / "LiberationSerif-Regular.ttf")))
pdfmetrics.registerFont(TTFont("LibSerif-Bold", str(FONT_DIR / "LiberationSerif-Bold.ttf")))
pdfmetrics.registerFont(TTFont("LibSerif-Italic", str(FONT_DIR / "LiberationSerif-Italic.ttf")))
pdfmetrics.registerFont(TTFont("LibSerif-BoldItalic", str(FONT_DIR / "LiberationSerif-BoldItalic.ttf")))
pdfmetrics.registerFontFamily(
    "LibSerif",
    normal="LibSerif",
    bold="LibSerif-Bold",
    italic="LibSerif-Italic",
    boldItalic="LibSerif-BoldItalic",
)
rl_config.canvas_basefontname = "LibSerif"
rl_config.defaultGraphicsFontName = "LibSerif"
rl_config.useA85 = 0

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfgen import canvas
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    FrameBreak,
    HRFlowable,
    Image as RLImage,
    KeepTogether,
    NextPageTemplate,
    PageBreak,
    PageTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)

ROOT = Path(__file__).resolve().parent.parent
PAPER_DIR = ROOT / "paper"
REPORTS_DIR = ROOT / "reports"

HEADER_TEXT = "S. Batra & Y. Hirap (2026) | Semecarpus anacardium Seed Extract Study"
LINK_HEX = "#1155CC"
LINK_RGB = RGBColor(0x11, 0x55, 0xCC)
BLACK = colors.HexColor("#000000")
DARK_GRAY = colors.HexColor("#222222")
SCOPE_BG = colors.HexColor("#F7F7F7")

PAGE_W, PAGE_H = letter
MARGIN = 0.75 * inch
USABLE_W = PAGE_W - 2 * MARGIN
USABLE_H = PAGE_H - 2 * MARGIN

# Optimized in-memory embedding settings (crisp color figures at ~1.8-2.4 MiB PDF)
PHOTO_FIGURES = ("Fig0", "Fig5")
PHOTO_EMBED_DPI = 250
PHOTO_JPEG_QUALITY = 88
CHART_EMBED_DPI = 235

SUP_MAP = str.maketrans({"⁰": "0", "¹": "1", "²": "2", "³": "3", "⁴": "4", "⁻": "−"})
SUB_MAP = str.maketrans({"₀": "0", "₁": "1", "₂": "2", "₃": "3", "₄": "4"})

EXTERNAL_PATTERNS = [
    ("orcid", re.compile(r"\b(0009-0002-8314-6947)\b")),
    ("email", re.compile(r"\b(sargunbatraa@gmail\.com|yashhirap7@gmail\.com)\b")),
    ("github", re.compile(r"(https://github\.com/sargunbatraaa/Semecarpus\.research)")),
    ("doi", re.compile(r"\b(doi:(10\.\d{4,9}/[^\s,;]+?))(?=\.(?:\s|$)|[\s,;]|$)")),
    ("pmid", re.compile(r"\b(PMID:(\d{6,9}))\b")),
]


def sha256_hex(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_references() -> tuple[list[dict], dict[str, str], dict[str, str]]:
    """Load verified_references.json and return (refs, intext_to_anchor, matcher_info)."""
    refs = json.loads((PAPER_DIR / "verified_references.json").read_text(encoding="utf-8"))["references"]
    intext_to_anchor = {r["intext"]: f"ref_{r['cite_key']}" for r in refs}
    doi_to_anchor = {r["doi"]: f"ref_{r['cite_key']}" for r in refs if r.get("doi")}
    return refs, intext_to_anchor, doi_to_anchor


def match_ref_anchor(ref_text: str, doi_to_anchor: dict[str, str]) -> str:
    m = re.search(r"doi:(10\.\d{4,9}/[^\s,;]+?)(?=\.(?:\s|$)|[\s,;]|$)", ref_text)
    if m and m.group(1) in doi_to_anchor:
        return doi_to_anchor[m.group(1)]
    raise ValueError(f"Could not match reference entry to verified DOI anchor: {ref_text[:80]}")


def inject_link_sentinels(text: str, intext_to_anchor: dict[str, str], allow_citations: bool = True) -> tuple[str, list[tuple[str, str, bool]]]:
    """
    Replace all external links (ORCID, emails, GitHub URL, DOI, PMID) and internal in-text citations
    with safe sentinels so markdown bold/italic parsing never breaks URLs or citations.
    Returns (transformed_text, links[(display_text, target_url_or_anchor, is_internal)]).
    """
    links: list[tuple[str, str, bool]] = []

    def add_link(display: str, target: str, is_internal: bool) -> str:
        idx = len(links)
        links.append((display, target, is_internal))
        return f"\x01L{idx}\x01"

    s = text

    # 1. External patterns first
    s = re.sub(
        r"\b(0009-0002-8314-6947)\b",
        lambda m: add_link(m.group(1), f"https://orcid.org/{m.group(1)}", False),
        s,
    )
    s = re.sub(
        r"\b(sargunbatraa@gmail\.com|yashhirap7@gmail\.com)\b",
        lambda m: add_link(m.group(1), f"mailto:{m.group(1)}", False),
        s,
    )
    s = re.sub(
        r"(https://github\.com/sargunbatraaa/Semecarpus\.research)",
        lambda m: add_link(m.group(1), m.group(1), False),
        s,
    )
    s = re.sub(
        r"\bdoi:(10\.\d{4,9}/[^\s,;]+?)(?=\.(?:\s|$)|[\s,;]|$)",
        lambda m: add_link(f"doi:{m.group(1)}", f"https://doi.org/{m.group(1)}", False),
        s,
    )
    s = re.sub(
        r"\bPMID:(\d{6,9})\b",
        lambda m: add_link(f"PMID:{m.group(1)}", f"https://pubmed.ncbi.nlm.nih.gov/{m.group(1)}/", False),
        s,
    )

    # 2. Internal in-text citations (longest match first inside parenthetical or standalone)
    if allow_citations:
        keys_sorted = sorted(intext_to_anchor.keys(), key=len, reverse=True)
        cit_re = re.compile("(" + "|".join(re.escape(k) for k in keys_sorted) + ")")
        s = cit_re.sub(lambda m: add_link(m.group(1), intext_to_anchor[m.group(1)], True), s)

    return s, links


def md_inline_to_rl(
    text: str,
    intext_to_anchor: dict[str, str],
    allow_citations: bool = True,
    anchor_prefix: str = "",
) -> str:
    """Convert markdown inline text, <sub>, Unicode super/subscripts, and clickable links to ReportLab XML."""
    sub_tokens: list[str] = []

    def _stash_sub(m: re.Match) -> str:
        idx = len(sub_tokens)
        sub_tokens.append(f"<sub>{html.escape(m.group(1), quote=False)}</sub>")
        return f"\x00SUB{idx}\x00"

    raw = re.sub(r"<sub>([^<]+)</sub>", _stash_sub, text)
    raw, links = inject_link_sentinels(raw, intext_to_anchor, allow_citations=allow_citations)
    s = html.escape(raw, quote=False)

    s = s.replace("\\*", "\x00AST\x00")
    s = re.sub(r"\*\*\*([^*]+)\*\*\*", r"<b><i>\1</i></b>", s)

    def _bold_repl(m: re.Match) -> str:
        inner = re.sub(r"\*([^*]+)\*", r"<i>\1</i>", m.group(1))
        return f"<b>{inner}</b>"

    s = re.sub(r"\*\*(.+?)\*\*", _bold_repl, s)
    s = re.sub(r"\*([^*]+)\*", r"<i>\1</i>", s)

    # Convert Unicode superscripts/subscripts to crisp Liberation Serif super/sub tags
    s = re.sub(r"[⁰¹²³⁴⁻]+", lambda m: f"<super>{m.group(0).translate(SUP_MAP)}</super>", s)
    s = re.sub(r"[₀₁₂₃₄]+", lambda m: f"<sub>{m.group(0).translate(SUB_MAP)}</sub>", s)

    # Restore links as ReportLab <a> tags in academic blue #1155CC
    for idx, (disp, target, is_internal) in enumerate(links):
        href = f"#{target}" if is_internal else target
        disp_esc = html.escape(disp, quote=False)
        href_esc = html.escape(href, quote=True)
        a_tag = f'<a href="{href_esc}" color="{LINK_HEX}">{disp_esc}</a>'
        s = s.replace(f"\x01L{idx}\x01", a_tag)

    s = s.replace("\x00AST\x00", "*")
    for idx, tok in enumerate(sub_tokens):
        s = s.replace(f"\x00SUB{idx}\x00", tok)

    if anchor_prefix:
        s = f'<a name="{html.escape(anchor_prefix, quote=True)}"/>{s}'
    return s


def md_strip_for_docx(
    text: str,
    intext_to_anchor: dict[str, str],
    allow_citations: bool = True,
) -> list[tuple[str, bool, bool, str, tuple[str, bool] | None]]:
    """
    Tokenize markdown inline text into tuples:
      (chunk, bold, italic, script, link_info)
    where script in {'', 'sup', 'sub'} and link_info is None or (target, is_internal).
    """
    s = re.sub(r"<sub>([^<]+)</sub>", lambda m: f"\x00BOPEN{m.group(1)}BCLOSE\x00", text)
    s, links = inject_link_sentinels(s, intext_to_anchor, allow_citations=allow_citations)
    s = s.replace("\\*", "\x00A\x00")

    def _emit_italics(seg: str, bold_flag: bool) -> list[tuple[str, bool, bool]]:
        res: list[tuple[str, bool, bool]] = []
        p = 0
        for mi in re.finditer(r"\*([^*]+)\*", seg):
            if mi.start() > p:
                res.append((seg[p:mi.start()], bold_flag, False))
            res.append((mi.group(1), bold_flag, True))
            p = mi.end()
        if p < len(seg):
            res.append((seg[p:], bold_flag, False))
        return res

    raw_out: list[tuple[str, bool, bool]] = []
    pos = 0
    for m in re.finditer(r"\*\*(.+?)\*\*", s):
        if m.start() > pos:
            raw_out.extend(_emit_italics(s[pos:m.start()], False))
        raw_out.extend(_emit_italics(m.group(1), True))
        pos = m.end()
    if pos < len(s):
        raw_out.extend(_emit_italics(s[pos:], False))

    final_out: list[tuple[str, bool, bool, str, tuple[str, bool] | None]] = []
    tok_re = re.compile(r"(\x01L\d+\x01|\x00BOPEN.*?BCLOSE\x00|[⁰¹²³⁴⁻]+|[₀₁₂₃₄]+)")
    for chunk, b, it in raw_out:
        chunk = chunk.replace("\x00A\x00", "*")
        p = 0
        for tm in tok_re.finditer(chunk):
            if tm.start() > p:
                final_out.append((chunk[p:tm.start()], b, it, "", None))
            val = tm.group(1)
            if val.startswith("\x01L"):
                lidx = int(val[2:-1])
                disp, target, is_internal = links[lidx]
                final_out.append((disp, b, it, "", (target, is_internal)))
            elif val.startswith("\x00BOPEN"):
                inner = val[len("\x00BOPEN"):-len("BCLOSE\x00")]
                final_out.append((inner, b, it, "sub", None))
            elif val[0] in "⁰¹²³⁴⁻":
                final_out.append((val.translate(SUP_MAP), b, it, "sup", None))
            else:
                final_out.append((val.translate(SUB_MAP), b, it, "sub", None))
            p = tm.end()
        if p < len(chunk):
            final_out.append((chunk[p:], b, it, "", None))
    return final_out


def draw_page_chrome(c: canvas.Canvas, total_pages: int) -> None:
    """Draw Liberation Serif running header (pages 2-N) and Page X of N footer (pages 1-N)."""
    pnum = c.getPageNumber()
    c.saveState()
    if pnum >= 2:
        c.setFont("LibSerif-Italic", 8.5)
        c.setFillColor(DARK_GRAY)
        y_hdr = PAGE_H - 0.50 * inch
        c.drawString(MARGIN, y_hdr, HEADER_TEXT)
        c.setStrokeColor(BLACK)
        c.setLineWidth(0.55)
        c.line(MARGIN, y_hdr - 3.5, PAGE_W - MARGIN, y_hdr - 3.5)

    y_ftr = 0.44 * inch
    c.setStrokeColor(BLACK)
    c.setLineWidth(0.55)
    c.line(MARGIN, y_ftr + 10.5, PAGE_W - MARGIN, y_ftr + 10.5)
    c.setFont("LibSerif", 8.5)
    c.setFillColor(DARK_GRAY)
    c.drawRightString(PAGE_W - MARGIN, y_ftr, f"Page {pnum} of {total_pages}")
    c.restoreState()


def parse_markdown_blocks(md_text: str) -> list[tuple]:
    blocks: list[tuple] = []
    lines = md_text.splitlines()
    i = 0
    n = len(lines)
    while i < n:
        ln = lines[i].rstrip()
        if not ln.strip():
            i += 1
            continue
        if ln.strip() == "---":
            blocks.append(("hr", ""))
            i += 1
            continue
        if ln.startswith("# "):
            blocks.append(("title", ln[2:].strip()))
            i += 1
            continue
        if ln.startswith("## "):
            blocks.append(("h2", ln[3:].strip()))
            i += 1
            continue
        if ln.startswith("### "):
            blocks.append(("h3", ln[4:].strip()))
            i += 1
            continue
        if ln.startswith("> "):
            q_lines = []
            while i < n and lines[i].startswith(">"):
                q_lines.append(re.sub(r"^>\s?", "", lines[i]).rstrip())
                i += 1
            blocks.append(("scope_box", q_lines))
            continue
        if ln.startswith("!["):
            m = re.match(r"!\[([^\]]*)\]\(([^)]+)\)", ln.strip())
            if m:
                alt, path = m.group(1), m.group(2)
                i += 1
                while i < n and not lines[i].strip():
                    i += 1
                cap = ""
                if i < n and lines[i].strip().startswith("*Figure "):
                    cap = lines[i].strip().strip("*")
                    i += 1
                blocks.append(("figure", (alt, path, cap)))
                continue
        if ln.startswith("|") and i + 1 < n and re.match(r"^\|[\s:\-|]+\|$", lines[i + 1].strip()):
            t_rows = []
            while i < n and lines[i].strip().startswith("|"):
                raw = lines[i].strip()
                if not re.match(r"^\|[\s:\-|]+\|$", raw):
                    cells = [c.strip() for c in raw.split("|")[1:-1]]
                    t_rows.append(cells)
                i += 1
            blocks.append(("table", t_rows))
            continue
        if ln.startswith("- "):
            items = []
            while i < n and lines[i].startswith("- "):
                items.append(lines[i][2:].strip())
                i += 1
            blocks.append(("ul", items))
            continue
        if re.match(r"^\d+\.\s", ln):
            items = []
            while i < n and re.match(r"^\d+\.\s", lines[i]):
                items.append(re.sub(r"^\d+\.\s+", "", lines[i]).strip())
                i += 1
            blocks.append(("ol", items))
            continue
        p_lines = [ln]
        i += 1
        while (
            i < n
            and lines[i].strip()
            and not lines[i].startswith(("#", ">", "|", "- ", "![", "---"))
            and not re.match(r"^\d+\.\s", lines[i])
        ):
            p_lines.append(lines[i].strip())
            i += 1
        blocks.append(("p", " ".join(p_lines)))
    return blocks


def compute_table_col_widths(rows: list[list[str]], total_w: float) -> list[float]:
    ncols = len(rows[0])
    if ncols == 9:
        # Table 4 docking table: widened Role column so Aqueous-Extractable stays on one line
        fracs = [0.145, 0.165, 0.088, 0.060, 0.135, 0.088, 0.060, 0.135, 0.064]
        s = sum(fracs)
        return [total_w * f / s for f in fracs]
    if ncols == 8:
        # Table 3 partitioning summary
        fracs = [0.270, 0.135, 0.088, 0.110, 0.107, 0.085, 0.085, 0.120]
        s = sum(fracs)
        return [total_w * f / s for f in fracs]
    if ncols == 6 and "Mechanistic Role" in rows[0][-1]:
        # Table 1 phytochemical screening
        fracs = [0.165, 0.105, 0.125, 0.140, 0.205, 0.260]
        return [total_w * f for f in fracs]
    if ncols == 6:
        # Table 2 UV-Vis & FTIR metrics
        fracs = [0.160, 0.175, 0.160, 0.135, 0.090, 0.280]
        return [total_w * f for f in fracs]
    max_lens = [max(7, min(max(len(re.sub(r"[*]", "", r[ci])) for r in rows), 36)) for ci in range(ncols)]
    tot = sum(max_lens)
    return [total_w * (ml / tot) for ml in max_lens]


def prepare_embedded_figure(img_file: Path, draw_w_in: float, draw_h_in: float) -> tuple[io.BytesIO, str]:
    is_photo = any(tag in img_file.name for tag in PHOTO_FIGURES)
    target_dpi = PHOTO_EMBED_DPI if is_photo else CHART_EMBED_DPI
    with Image.open(img_file) as im:
        rgb = im.convert("RGB") if im.mode != "RGB" else im.copy()
        iw, ih = rgb.size
    tw = min(iw, max(1, round(draw_w_in * target_dpi)))
    th = min(ih, max(1, round(draw_h_in * target_dpi)))
    if tw < iw or th < ih:
        rgb = rgb.resize((tw, th), Image.Resampling.LANCZOS)
    buf = io.BytesIO()
    if is_photo:
        rgb.save(buf, format="JPEG", quality=PHOTO_JPEG_QUALITY, optimize=True, subsampling=0)
        fmt = f"RGB JPEG q={PHOTO_JPEG_QUALITY} 4:4:4 {tw}x{th} ({target_dpi} dpi)"
    else:
        rgb.save(buf, format="PNG", optimize=True, compress_level=9)
        fmt = f"RGB PNG {tw}x{th} ({target_dpi} dpi)"
    buf.seek(0)
    return buf, fmt


def is_author_header_line(s: str) -> bool:
    return (
        s.startswith("Sargunsingh Jasmeetsingh Batra (ORCID:")
        or s.startswith("Institute of Biosciences and Technology (IBT), MGM University")
        or s.startswith("*Correspondence:")
        or s.startswith("Correspondence:")
    )


def build_pdf(
    blocks: list[tuple],
    out_pdf: Path,
    intext_to_anchor: dict[str, str],
    doi_to_anchor: dict[str, str],
) -> None:
    rl_config.canvas_basefontname = "LibSerif"
    rl_config.useA85 = 0

    gutter = 0.28 * inch
    col_w = (USABLE_W - gutter) / 2.0
    ref_hdr_h = 24.0
    ref_col_top_gap = 4.5
    ref_first_col_h = (USABLE_H - 0.04 * inch) - ref_hdr_h - ref_col_top_gap

    def make_doc(target, total_pages: int | None) -> BaseDocTemplate:
        f_body = Frame(
            MARGIN, MARGIN, USABLE_W, USABLE_H - 0.08 * inch, id="body",
            leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0,
        )
        f_ref_hdr = Frame(
            MARGIN, MARGIN + ref_first_col_h + ref_col_top_gap, USABLE_W, ref_hdr_h, id="ref_hdr",
            leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0,
        )
        f_r1_first = Frame(
            MARGIN, MARGIN, col_w, ref_first_col_h, id="ref1",
            leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0,
        )
        f_r2_first = Frame(
            MARGIN + col_w + gutter, MARGIN, col_w, ref_first_col_h, id="ref2",
            leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0,
        )
        f_r1_full = Frame(
            MARGIN, MARGIN, col_w, USABLE_H - 0.06 * inch, id="ref1c",
            leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0,
        )
        f_r2_full = Frame(
            MARGIN + col_w + gutter, MARGIN, col_w, USABLE_H - 0.06 * inch, id="ref2c",
            leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0,
        )
        on_page = (lambda c, _d: draw_page_chrome(c, total_pages)) if total_pages is not None else (lambda _c, _d: None)
        d = BaseDocTemplate(
            target,
            pagesize=letter,
            leftMargin=MARGIN,
            rightMargin=MARGIN,
            topMargin=MARGIN,
            bottomMargin=MARGIN,
            pageCompression=1,
            title="Aqueous Partitioning, Copper-Dominated Spectroscopy, and Molecular Docking of Semecarpus anacardium Seed Extract",
            author="Sargunsingh Jasmeetsingh Batra; Yash Chandrakant Hirap",
        )
        d.addPageTemplates([
            PageTemplate(id="main", frames=[f_body], onPage=on_page),
            PageTemplate(id="refs_first", frames=[f_ref_hdr, f_r1_first, f_r2_first], onPage=on_page, autoNextPageTemplate="refs_cont"),
            PageTemplate(id="refs_cont", frames=[f_r1_full, f_r2_full], onPage=on_page),
        ])
        return d

    img_cache: dict[str, tuple[bytes, float, float, str]] = {}

    st_title = ParagraphStyle("Title", fontName="LibSerif-Bold", fontSize=14.0, leading=17.4,
                              textColor=BLACK, alignment=TA_CENTER, spaceAfter=6)
    st_meta = ParagraphStyle("Meta", fontName="LibSerif", fontSize=9.4, leading=12.2,
                             textColor=BLACK, alignment=TA_CENTER, spaceAfter=1.8)
    st_meta_corr = ParagraphStyle("MetaCorr", fontName="LibSerif-Italic", fontSize=9.1, leading=11.8,
                                  textColor=BLACK, alignment=TA_CENTER, spaceAfter=3.0)
    st_h2 = ParagraphStyle("H2", fontName="LibSerif-Bold", fontSize=11.8, leading=14.8,
                           textColor=BLACK, spaceBefore=9, spaceAfter=2.5, keepWithNext=True)
    st_h3 = ParagraphStyle("H3", fontName="LibSerif-BoldItalic", fontSize=10.5, leading=13.8,
                           textColor=BLACK, spaceBefore=7.5, spaceAfter=2.5, keepWithNext=True)
    # 1.5 line spacing on 10.5 pt Liberation Serif -> leading = 15.75 pt
    st_body = ParagraphStyle("Body", fontName="LibSerif", fontSize=10.5, leading=15.75,
                             textColor=BLACK, alignment=TA_JUSTIFY, spaceAfter=5.0)
    st_bullet = ParagraphStyle("Bullet", fontName="LibSerif", fontSize=10.2, leading=15.0,
                               textColor=BLACK, alignment=TA_JUSTIFY, leftIndent=16, firstLineIndent=-9, spaceAfter=3.8)
    st_scope_hdr = ParagraphStyle("ScopeHdr", fontName="LibSerif-Bold", fontSize=9.4, leading=12.0,
                                  textColor=BLACK, spaceAfter=1.8)
    st_scope = ParagraphStyle("Scope", fontName="LibSerif", fontSize=8.8, leading=11.6,
                              textColor=BLACK, alignment=TA_JUSTIFY, leftIndent=10, firstLineIndent=-7, spaceAfter=1.4)
    st_tcap = ParagraphStyle("TCap", fontName="LibSerif-Bold", fontSize=9.2, leading=12.2,
                             textColor=BLACK, alignment=TA_JUSTIFY, spaceBefore=7, spaceAfter=3.5, keepWithNext=True)
    st_fcap = ParagraphStyle("FCap", fontName="LibSerif-Italic", fontSize=8.6, leading=11.5,
                             textColor=DARK_GRAY, alignment=TA_JUSTIFY, spaceBefore=3.0, spaceAfter=6.5)
    st_tnote = ParagraphStyle("TNote", fontName="LibSerif-Italic", fontSize=8.2, leading=11.0,
                              textColor=DARK_GRAY, alignment=TA_JUSTIFY, spaceBefore=2.5, spaceAfter=5.5)
    st_th = ParagraphStyle("TH", fontName="LibSerif-Bold", fontSize=7.3, leading=8.9,
                           textColor=BLACK, alignment=TA_CENTER)
    st_td = ParagraphStyle("TD", fontName="LibSerif", fontSize=7.2, leading=8.7,
                           textColor=BLACK, alignment=TA_CENTER)
    st_ref_hdr = ParagraphStyle("RefHdr", fontName="LibSerif-Bold", fontSize=12.0, leading=14.2,
                                textColor=BLACK, spaceBefore=0, spaceAfter=2.5, keepWithNext=True)
    # 7.0 pt / 9.6 pt keeps generous clearance above/below D₂O and cm⁻¹ while fitting all 35 refs on 1 balanced page
    st_ref = ParagraphStyle("Ref", fontName="LibSerif", fontSize=7.0, leading=9.6,
                            textColor=BLACK, alignment=TA_LEFT, leftIndent=10, firstLineIndent=-10, spaceAfter=1.5)

    def build_story(log_embeds: bool) -> list:
        story = []
        in_refs = False
        pending_head: list = []
        pending_tcap: list = []

        def flush_head(el) -> None:
            if pending_head:
                story.append(KeepTogether(pending_head + [el]))
                pending_head.clear()
            else:
                story.append(el)

        for btype, val in blocks:
            if btype == "title":
                story.append(Spacer(1, 0.02 * inch))
                story.append(Paragraph(md_inline_to_rl(val, intext_to_anchor, allow_citations=False), st_title))
            elif btype == "hr":
                if not in_refs:
                    story.append(Spacer(1, 1))
                    story.append(HRFlowable(width="100%", thickness=0.65, color=BLACK, spaceBefore=1.5, spaceAfter=2.5))
            elif btype == "scope_box":
                inner = []
                for ql in val:
                    qclean = ql.strip()
                    if not qclean:
                        continue
                    if qclean.startswith("**Document Scope"):
                        inner.append(Paragraph(md_inline_to_rl(qclean, intext_to_anchor, allow_citations=False), st_scope_hdr))
                    elif qclean.startswith("- "):
                        inner.append(Paragraph("• " + md_inline_to_rl(qclean[2:], intext_to_anchor, allow_citations=False), st_scope))
                    else:
                        inner.append(Paragraph(md_inline_to_rl(qclean, intext_to_anchor, allow_citations=False), st_scope))
                tbox = Table([[inner]], colWidths=[USABLE_W])
                tbox.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, -1), SCOPE_BG),
                    ("BOX", (0, 0), (-1, -1), 0.7, BLACK),
                    ("LINEBEFORE", (0, 0), (0, -1), 2.2, BLACK),
                    ("LEFTPADDING", (0, 0), (-1, -1), 9),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 9),
                    ("TOPPADDING", (0, 0), (-1, -1), 4.5),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 4.5),
                ]))
                story.append(Spacer(1, 2.5))
                story.append(tbox)
                story.append(Spacer(1, 4))
            elif btype == "h2":
                if val == "References":
                    if pending_head:
                        story.extend(pending_head)
                        pending_head.clear()
                    in_refs = True
                    story.append(NextPageTemplate("refs_first"))
                    story.append(PageBreak())
                    story.append(Paragraph("References", st_ref_hdr))
                    story.append(HRFlowable(width="100%", thickness=0.75, color=BLACK, spaceBefore=0, spaceAfter=2))
                    story.append(FrameBreak())
                else:
                    if pending_head:
                        story.extend(pending_head)
                        pending_head.clear()
                    if val == "5. Limitations":
                        story.append(PageBreak())
                    pending_head = [
                        Paragraph(md_inline_to_rl(val, intext_to_anchor, allow_citations=False), st_h2),
                        HRFlowable(width="100%", thickness=0.55, color=BLACK, spaceBefore=0, spaceAfter=3.5),
                    ]
            elif btype == "h3":
                h3_el = Paragraph(md_inline_to_rl(val, intext_to_anchor, allow_citations=False), st_h3)
                if pending_head:
                    pending_head.append(h3_el)
                else:
                    pending_head = [h3_el]
            elif btype == "p":
                s = val.strip()
                if s.startswith("*Correspondence:") or s.startswith("Correspondence:"):
                    story.append(Paragraph(md_inline_to_rl(s, intext_to_anchor, allow_citations=False), st_meta_corr))
                elif is_author_header_line(s):
                    story.append(Paragraph(md_inline_to_rl(s, intext_to_anchor, allow_citations=False), st_meta))
                elif s.startswith("**Table "):
                    pending_tcap = [Paragraph(md_inline_to_rl(s, intext_to_anchor, allow_citations=True), st_tcap)]
                elif s.startswith("*Note:") or s.startswith("Note:"):
                    story.append(Paragraph(md_inline_to_rl(s, intext_to_anchor, allow_citations=True), st_tnote))
                elif s.startswith("**Keywords:**"):
                    story.append(Paragraph(md_inline_to_rl(s, intext_to_anchor, allow_citations=False), ParagraphStyle(
                        "KW", fontName="LibSerif", fontSize=9.2, leading=12.6,
                        textColor=BLACK, alignment=TA_JUSTIFY, spaceBefore=2, spaceAfter=2,
                    )))
                elif s.endswith(":"):
                    # Keep lead-in line (e.g. Section 3.5 intro before bullets) glued to first bullet
                    p_lead = Paragraph(md_inline_to_rl(s, intext_to_anchor, allow_citations=True), st_body)
                    pending_head.append(p_lead)
                else:
                    flush_head(Paragraph(md_inline_to_rl(s, intext_to_anchor, allow_citations=True), st_body))
            elif btype == "ul":
                if in_refs:
                    for it in val:
                        anch = match_ref_anchor(it, doi_to_anchor)
                        p_ref = Paragraph(
                            md_inline_to_rl(it, intext_to_anchor, allow_citations=False, anchor_prefix=anch),
                            st_ref,
                        )
                        story.append(KeepTogether([p_ref]))
                else:
                    for idx_i, it in enumerate(val):
                        p_el = Paragraph("• " + md_inline_to_rl(it, intext_to_anchor, allow_citations=True), st_bullet)
                        if idx_i == 0:
                            flush_head(p_el)
                        else:
                            story.append(KeepTogether([p_el]))
            elif btype == "ol":
                for idx, it in enumerate(val, start=1):
                    p_el = Paragraph(f"{idx}. " + md_inline_to_rl(it, intext_to_anchor, allow_citations=True), st_bullet)
                    if idx == 1:
                        flush_head(p_el)
                    else:
                        story.append(KeepTogether([p_el]))
            elif btype == "table":
                rows = val
                col_ws = compute_table_col_widths(rows, USABLE_W)
                rl_rows = []
                for ri, r in enumerate(rows):
                    cells = []
                    for c in r:
                        st_use = st_th if ri == 0 else st_td
                        cells.append(Paragraph(md_inline_to_rl(c, intext_to_anchor, allow_citations=False), st_use))
                    rl_rows.append(cells)
                tbl = Table(rl_rows, colWidths=col_ws, repeatRows=1)
                # Plain black-and-white full-grid Word table: white fill, solid box + innergrid, bold header + 1.0 pt bottom rule
                lr_pad = 3.0 if len(rows[0]) == 9 else 4.0
                tbl.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, -1), colors.white),
                    ("BOX", (0, 0), (-1, -1), 0.75, BLACK),
                    ("INNERGRID", (0, 0), (-1, -1), 0.60, BLACK),
                    ("LINEBELOW", (0, 0), (-1, 0), 1.05, BLACK),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("ALIGN", (0, 0), (-1, -1), "CENTER"),
                    ("LEFTPADDING", (0, 0), (-1, -1), lr_pad),
                    ("RIGHTPADDING", (0, 0), (-1, -1), lr_pad),
                    ("TOPPADDING", (0, 0), (-1, -1), 4.0),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 4.0),
                ]))
                block_items = pending_tcap + [tbl, Spacer(1, 3)]
                pending_tcap = []
                story.append(KeepTogether(block_items))
            elif btype == "figure":
                _, rel_path, cap = val
                img_file = ROOT / rel_path
                if rel_path not in img_cache:
                    with Image.open(img_file) as im:
                        iw, ih = im.size
                    max_w = USABLE_W
                    max_h = 3.45 * inch if "Fig7" in rel_path else (3.55 * inch if any(t in rel_path for t in ("Fig0", "Fig5")) else 2.95 * inch)
                    ratio = min(max_w / iw, max_h / ih)
                    draw_w, draw_h = iw * ratio, ih * ratio
                    img_buf, fmt_desc = prepare_embedded_figure(img_file, draw_w / inch, draw_h / inch)
                    img_cache[rel_path] = (img_buf.getvalue(), draw_w, draw_h, fmt_desc)
                raw_bytes, draw_w, draw_h, fmt_desc = img_cache[rel_path]
                if log_embeds:
                    print(f"  Embed {img_file.name}: {fmt_desc} ({len(raw_bytes):,} bytes)")
                fig_img = RLImage(io.BytesIO(raw_bytes), width=draw_w, height=draw_h)
                fig_img.hAlign = "CENTER"
                cap_p = Paragraph(md_inline_to_rl(cap, intext_to_anchor, allow_citations=True), st_fcap)
                story.append(KeepTogether([Spacer(1, 4), fig_img, cap_p]))
        return story

    # Pass 1 on native Canvas to get exact total_pages without deferring super().showPage()
    probe_buf = io.BytesIO()
    probe_doc = make_doc(probe_buf, total_pages=None)
    probe_doc.build(build_story(log_embeds=False))
    total_pages = probe_doc.page

    # Pass 2 on native Canvas writes final PDF so every internal /Dest binds to its true page object
    final_doc = make_doc(str(out_pdf), total_pages=total_pages)
    final_doc.build(build_story(log_embeds=True))
    print(f"Saved PDF: {out_pdf} ({out_pdf.stat().st_size:,} bytes / {out_pdf.stat().st_size/1024/1024:.2f} MiB)")


def set_run_font_tnr(run, size_pt: float, bold: bool = False, italic: bool = False,
                     color_rgb: RGBColor = RGBColor(0, 0, 0), script: str = "") -> None:
    run.font.name = "Times New Roman"
    run.font.size = Pt(size_pt)
    run.font.color.rgb = color_rgb
    run.bold = bold
    run.italic = italic
    rPr = run._r.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    for attr in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rFonts.set(qn(attr), "Times New Roman")
    if script == "sup":
        run.font.superscript = True
    elif script == "sub":
        run.font.subscript = True


def add_docx_hyperlink(paragraph, text: str, target: str, is_internal: bool,
                       size_pt: float, bold: bool = False, italic: bool = False) -> None:
    hyperlink = OxmlElement("w:hyperlink")
    if is_internal:
        hyperlink.set(qn("w:anchor"), target)
    else:
        r_id = paragraph.part.relate_to(target, RT.HYPERLINK, is_external=True)
        hyperlink.set(qn("r:id"), r_id)
    hyperlink.set(qn("w:history"), "1")

    r_el = OxmlElement("w:r")
    rPr = OxmlElement("w:rPr")
    rFonts = OxmlElement("w:rFonts")
    for attr in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rFonts.set(qn(attr), "Times New Roman")
    rPr.append(rFonts)
    if bold:
        rPr.append(OxmlElement("w:b"))
    if italic:
        rPr.append(OxmlElement("w:i"))
    color = OxmlElement("w:color")
    color.set(qn("w:val"), "1155CC")
    rPr.append(color)
    sz = OxmlElement("w:sz")
    sz.set(qn("w:val"), str(int(round(size_pt * 2))))
    rPr.append(sz)
    szCs = OxmlElement("w:szCs")
    szCs.set(qn("w:val"), str(int(round(size_pt * 2))))
    rPr.append(szCs)
    r_el.append(rPr)

    t_el = OxmlElement("w:t")
    if text.startswith(" ") or text.endswith(" "):
        t_el.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
    t_el.text = text
    r_el.append(t_el)
    hyperlink.append(r_el)
    paragraph._p.append(hyperlink)


def add_docx_bookmark(paragraph, bm_id: int, bm_name: str, append_runs_fn) -> None:
    start = OxmlElement("w:bookmarkStart")
    start.set(qn("w:id"), str(bm_id))
    start.set(qn("w:name"), bm_name)
    paragraph._p.append(start)
    append_runs_fn()
    end = OxmlElement("w:bookmarkEnd")
    end.set(qn("w:id"), str(bm_id))
    paragraph._p.append(end)


def set_cell_margins(cell, top: int = 80, bottom: int = 80, left: int = 70, right: int = 70) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcPr.append(parse_xml(
        f'<w:tcMar {nsdecls("w")}>'
        f'<w:top w:w="{top}" w:type="dxa"/>'
        f'<w:bottom w:w="{bottom}" w:type="dxa"/>'
        f'<w:left w:w="{left}" w:type="dxa"/>'
        f'<w:right w:w="{right}" w:type="dxa"/>'
        '</w:tcMar>'
    ))


def set_full_grid_borders(table) -> None:
    tblPr = table._tbl.tblPr
    tblPr.append(parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
        '<w:left w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
        '<w:bottom w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
        '<w:right w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
        '<w:insideH w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
        '<w:insideV w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
        '</w:tblBorders>'
    ))


def set_header_bottom_border(row) -> None:
    for cell in row.cells:
        tcPr = cell._tc.get_or_add_tcPr()
        tcPr.append(parse_xml(
            f'<w:tcBorders {nsdecls("w")}>'
            '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="000000"/>'
            '</w:tcBorders>'
        ))


def add_p_border_bottom(p, sz: int = 4, color: str = "000000") -> None:
    p._p.get_or_add_pPr().append(parse_xml(
        f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="{sz}" w:space="2" w:color="{color}"/></w:pBdr>'
    ))


def add_p_border_top(p, sz: int = 4, color: str = "000000") -> None:
    p._p.get_or_add_pPr().append(parse_xml(
        f'<w:pBdr {nsdecls("w")}><w:top w:val="single" w:sz="{sz}" w:space="2" w:color="{color}"/></w:pBdr>'
    ))


def add_xml_field(p, field_name: str, size_pt: float = 8.5) -> None:
    r = p.add_run()
    set_run_font_tnr(r, size_pt, color_rgb=RGBColor(0x22, 0x22, 0x22))
    r._r.extend([
        parse_xml(f'<w:fldChar {nsdecls("w")} w:fldCharType="begin"/>'),
        parse_xml(f'<w:instrText {nsdecls("w")} xml:space="preserve"> {field_name} </w:instrText>'),
        parse_xml(f'<w:fldChar {nsdecls("w")} w:fldCharType="separate"/>'),
        parse_xml(f'<w:fldChar {nsdecls("w")} w:fldCharType="end"/>'),
    ])


def append_runs(
    p,
    text: str,
    intext_to_anchor: dict[str, str],
    size_pt: float = 11.0,
    force_bold: bool = False,
    force_italic: bool = False,
    color: RGBColor = RGBColor(0, 0, 0),
    allow_citations: bool = True,
) -> None:
    for chunk, b, it, script, link_info in md_strip_for_docx(text, intext_to_anchor, allow_citations=allow_citations):
        if link_info is not None:
            target, is_internal = link_info
            add_docx_hyperlink(p, chunk, target, is_internal, size_pt=size_pt, bold=(b or force_bold), italic=(it or force_italic))
        else:
            r = p.add_run(chunk)
            set_run_font_tnr(r, size_pt, bold=(b or force_bold), italic=(it or force_italic), color_rgb=color, script=script)


def set_section_columns(section, num_cols: int, space_twips: int = 380) -> None:
    sectPr = section._sectPr
    cols = sectPr.find(qn("w:cols"))
    if cols is None:
        cols = OxmlElement("w:cols")
        sectPr.append(cols)
    cols.set(qn("w:num"), str(num_cols))
    cols.set(qn("w:space"), str(space_twips))


def configure_chrome(section) -> None:
    section.page_width = Inches(8.5)
    section.page_height = Inches(11.0)
    section.top_margin = Inches(0.75)
    section.bottom_margin = Inches(0.75)
    section.left_margin = Inches(0.75)
    section.right_margin = Inches(0.75)
    section.different_first_page_header_footer = True

    hdr = section.header
    hdr.is_linked_to_previous = False
    hp = hdr.paragraphs[0]
    hp.text = ""
    hp.alignment = WD_ALIGN_PARAGRAPH.LEFT
    hr = hp.add_run(HEADER_TEXT)
    set_run_font_tnr(hr, 8.5, italic=True, color_rgb=RGBColor(0x22, 0x22, 0x22))
    add_p_border_bottom(hp, sz=4)

    section.first_page_header.is_linked_to_previous = False
    section.first_page_header.paragraphs[0].text = ""

    for ftr in (section.first_page_footer, section.footer):
        ftr.is_linked_to_previous = False
        fp = ftr.paragraphs[0]
        fp.text = ""
        fp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        add_p_border_top(fp, sz=4)
        rr = fp.add_run("Page ")
        set_run_font_tnr(rr, 8.5, color_rgb=RGBColor(0x22, 0x22, 0x22))
        add_xml_field(fp, "PAGE", size_pt=8.5)
        rr2 = fp.add_run(" of ")
        set_run_font_tnr(rr2, 8.5, color_rgb=RGBColor(0x22, 0x22, 0x22))
        add_xml_field(fp, "NUMPAGES", size_pt=8.5)


def build_docx(
    blocks: list[tuple],
    out_docx: Path,
    intext_to_anchor: dict[str, str],
    doi_to_anchor: dict[str, str],
) -> None:
    doc = Document()
    doc.core_properties.title = "Aqueous Partitioning, Copper-Dominated Spectroscopy, and Molecular Docking of Semecarpus anacardium Seed Extract"
    doc.core_properties.author = "Sargunsingh Jasmeetsingh Batra; Yash Chandrakant Hirap"

    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11.0)
    normal.font.color.rgb = RGBColor(0, 0, 0)
    normal.paragraph_format.line_spacing = 1.5
    rPr = normal.element.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    for attr in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rFonts.set(qn(attr), "Times New Roman")

    sec1 = doc.sections[0]
    configure_chrome(sec1)
    set_section_columns(sec1, 1)

    in_refs = False
    bm_id = 1
    for btype, val in blocks:
        if btype == "title":
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.space_after = Pt(8)
            p.paragraph_format.line_spacing = 1.25
            append_runs(p, val, intext_to_anchor, size_pt=14.6, force_bold=True, allow_citations=False)
        elif btype == "hr":
            if not in_refs:
                p = doc.add_paragraph()
                p.paragraph_format.space_before = Pt(2)
                p.paragraph_format.space_after = Pt(4)
                p.paragraph_format.line_spacing = 1.0
                add_p_border_bottom(p, sz=5)
        elif btype == "scope_box":
            tbl = doc.add_table(rows=1, cols=1)
            tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
            tbl.autofit = False
            tbl.columns[0].width = Inches(7.0)
            cell = tbl.cell(0, 0)
            cell.width = Inches(7.0)
            cell._tc.get_or_add_tcPr().append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="F7F7F7"/>'))
            set_cell_margins(cell, top=95, bottom=95, left=140, right=140)
            cell._tc.get_or_add_tcPr().append(parse_xml(
                f'<w:tcBorders {nsdecls("w")}>'
                '<w:top w:val="single" w:sz="6" w:color="000000"/>'
                '<w:bottom w:val="single" w:sz="6" w:color="000000"/>'
                '<w:right w:val="single" w:sz="6" w:color="000000"/>'
                '<w:left w:val="single" w:sz="18" w:color="000000"/>'
                '</w:tcBorders>'
            ))
            first = True
            for ql in val:
                qclean = ql.strip()
                if not qclean:
                    continue
                p = cell.paragraphs[0] if first else cell.add_paragraph()
                first = False
                p.paragraph_format.line_spacing = 1.35
                p.paragraph_format.space_after = Pt(2.5)
                if qclean.startswith("- "):
                    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                    p.paragraph_format.left_indent = Inches(0.14)
                    p.paragraph_format.first_line_indent = Inches(-0.10)
                    append_runs(p, "• " + qclean[2:], intext_to_anchor, size_pt=9.5, allow_citations=False)
                else:
                    append_runs(p, qclean, intext_to_anchor, size_pt=10.0, allow_citations=False)
            sp = doc.add_paragraph()
            sp.paragraph_format.space_after = Pt(2)
            sp.paragraph_format.line_spacing = 1.0
        elif btype == "h2":
            if val == "References":
                in_refs = True
                sec_ref_hdr = doc.add_section(WD_SECTION.NEW_PAGE)
                configure_chrome(sec_ref_hdr)
                sec_ref_hdr.different_first_page_header_footer = False
                set_section_columns(sec_ref_hdr, 1)
                p = doc.add_paragraph()
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(6)
                p.paragraph_format.line_spacing = 1.2
                p.paragraph_format.keep_with_next = True
                append_runs(p, "References", intext_to_anchor, size_pt=12.0, force_bold=True, allow_citations=False)
                add_p_border_bottom(p, sz=6)

                sec_ref_cols = doc.add_section(WD_SECTION.CONTINUOUS)
                configure_chrome(sec_ref_cols)
                sec_ref_cols.different_first_page_header_footer = False
                set_section_columns(sec_ref_cols, 2, space_twips=380)
                cols_el = sec_ref_cols._sectPr.find(qn("w:cols"))
                if cols_el is not None:
                    cols_el.set(qn("w:equalWidth"), "1")
            else:
                p = doc.add_paragraph()
                p.paragraph_format.space_before = Pt(10)
                p.paragraph_format.space_after = Pt(3.5)
                p.paragraph_format.line_spacing = 1.2
                p.paragraph_format.keep_with_next = True
                if val == "5. Limitations":
                    p.paragraph_format.page_break_before = True
                append_runs(p, val, intext_to_anchor, size_pt=12.0, force_bold=True, allow_citations=False)
                add_p_border_bottom(p, sz=4)
        elif btype == "h3":
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(8.5)
            p.paragraph_format.space_after = Pt(2.5)
            p.paragraph_format.line_spacing = 1.25
            p.paragraph_format.keep_with_next = True
            append_runs(p, val, intext_to_anchor, size_pt=11.0, force_bold=True, force_italic=True, allow_citations=False)
        elif btype == "p":
            s = val.strip()
            p = doc.add_paragraph()
            if s.startswith("*Correspondence:") or s.startswith("Correspondence:"):
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.paragraph_format.line_spacing = 1.25
                p.paragraph_format.space_after = Pt(3.5)
                append_runs(p, s, intext_to_anchor, size_pt=9.4, force_italic=True, allow_citations=False)
            elif is_author_header_line(s):
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.paragraph_format.line_spacing = 1.25
                p.paragraph_format.space_after = Pt(2.2)
                append_runs(p, s, intext_to_anchor, size_pt=9.8, allow_citations=False)
            elif s.startswith("**Table "):
                p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                p.paragraph_format.line_spacing = 1.25
                p.paragraph_format.space_before = Pt(7.5)
                p.paragraph_format.space_after = Pt(3.5)
                p.paragraph_format.keep_with_next = True
                append_runs(p, s, intext_to_anchor, size_pt=9.5, force_bold=True, allow_citations=True)
            elif s.startswith("*Note:") or s.startswith("Note:"):
                p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                p.paragraph_format.line_spacing = 1.25
                p.paragraph_format.space_after = Pt(5.5)
                append_runs(p, s, intext_to_anchor, size_pt=8.4, force_italic=True, color=RGBColor(0x22, 0x22, 0x22), allow_citations=True)
            elif s.startswith("**Keywords:**"):
                p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                p.paragraph_format.line_spacing = 1.32
                p.paragraph_format.space_after = Pt(3.5)
                append_runs(p, s, intext_to_anchor, size_pt=9.5, allow_citations=False)
            elif s.endswith(":"):
                p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                p.paragraph_format.line_spacing = 1.5
                p.paragraph_format.space_after = Pt(4.5)
                p.paragraph_format.keep_with_next = True
                append_runs(p, s, intext_to_anchor, size_pt=11.0, allow_citations=True)
            else:
                p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                p.paragraph_format.line_spacing = 1.5
                p.paragraph_format.space_after = Pt(5.0)
                append_runs(p, s, intext_to_anchor, size_pt=11.0, allow_citations=True)
        elif btype == "ul":
            for it in val:
                p = doc.add_paragraph()
                if in_refs:
                    anch = match_ref_anchor(it, doi_to_anchor)
                    p.paragraph_format.line_spacing = Pt(9.8)
                    p.paragraph_format.left_indent = Inches(0.15)
                    p.paragraph_format.first_line_indent = Inches(-0.15)
                    p.paragraph_format.space_after = Pt(1.6)
                    p.paragraph_format.keep_together = True
                    add_docx_bookmark(
                        p, bm_id, anch,
                        lambda item=it, para=p: append_runs(para, item, intext_to_anchor, size_pt=7.1, allow_citations=False),
                    )
                    bm_id += 1
                else:
                    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                    p.paragraph_format.line_spacing = 1.5
                    p.paragraph_format.left_indent = Inches(0.22)
                    p.paragraph_format.first_line_indent = Inches(-0.12)
                    p.paragraph_format.space_after = Pt(3.5)
                    p.paragraph_format.keep_together = True
                    append_runs(p, "• " + it, intext_to_anchor, size_pt=10.5, allow_citations=True)
        elif btype == "ol":
            for idx, it in enumerate(val, start=1):
                p = doc.add_paragraph()
                p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                p.paragraph_format.line_spacing = 1.5
                p.paragraph_format.left_indent = Inches(0.24)
                p.paragraph_format.first_line_indent = Inches(-0.15)
                p.paragraph_format.space_after = Pt(3.5)
                p.paragraph_format.keep_together = True
                append_runs(p, f"{idx}. " + it, intext_to_anchor, size_pt=10.5, allow_citations=True)
        elif btype == "table":
            rows = val
            nrows, ncols = len(rows), len(rows[0])
            col_ws = compute_table_col_widths(rows, 7.0)
            tbl = doc.add_table(rows=nrows, cols=ncols)
            tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
            tbl.autofit = False
            set_full_grid_borders(tbl)
            for ri, r in enumerate(rows):
                trPr = tbl.rows[ri]._tr.get_or_add_trPr()
                trPr.append(parse_xml(f'<w:cantSplit {nsdecls("w")}/>'))
                if ri == 0:
                    set_header_bottom_border(tbl.rows[0])
                    trPr.append(parse_xml(f'<w:tblHeader {nsdecls("w")}/>'))
                for ci, val_str in enumerate(r):
                    cell = tbl.cell(ri, ci)
                    cell.width = Inches(col_ws[ci])
                    cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
                    set_cell_margins(cell, top=55, bottom=55, left=60, right=60)
                    cp = cell.paragraphs[0]
                    cp.text = ""
                    cp.paragraph_format.space_after = Pt(0.5)
                    cp.paragraph_format.space_before = Pt(0.5)
                    cp.paragraph_format.line_spacing = 1.10
                    cp.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    append_runs(
                        cp, val_str, intext_to_anchor,
                        size_pt=7.3 if ri == 0 else 7.2,
                        force_bold=(ri == 0),
                        allow_citations=False,
                    )
            sp = doc.add_paragraph()
            sp.paragraph_format.space_after = Pt(2)
            sp.paragraph_format.line_spacing = 1.0
        elif btype == "figure":
            _, rel_path, cap = val
            img_file = ROOT / rel_path
            with Image.open(img_file) as im:
                iw, ih = im.size
            max_w_in = 6.90
            max_h_in = 3.20 if "Fig7" in rel_path else (3.60 if any(t in rel_path for t in ("Fig0", "Fig5")) else 3.05)
            ratio = min(max_w_in / iw, max_h_in / ih)
            p_img = doc.add_paragraph()
            p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p_img.paragraph_format.space_before = Pt(5)
            p_img.paragraph_format.space_after = Pt(2)
            p_img.paragraph_format.line_spacing = 1.0
            p_img.paragraph_format.keep_with_next = True
            p_img.add_run().add_picture(str(img_file), width=Inches(iw * ratio))

            p_cap = doc.add_paragraph()
            p_cap.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p_cap.paragraph_format.line_spacing = 1.25
            p_cap.paragraph_format.space_after = Pt(7)
            append_runs(p_cap, cap, intext_to_anchor, size_pt=8.7, force_italic=True, color=RGBColor(0x22, 0x22, 0x22), allow_citations=True)

    doc.save(str(out_docx))
    print(f"Saved DOCX: {out_docx} ({out_docx.stat().st_size:,} bytes / {out_docx.stat().st_size/1024/1024:.2f} MiB)")


def main() -> None:
    parser = argparse.ArgumentParser(description="Build full-color manuscript deliverables in paper/.")
    parser.add_argument("--pdf-only", action="store_true", help="Rebuild only the PDF deliverable.")
    args = parser.parse_args()

    _, intext_to_anchor, doi_to_anchor = load_references()
    md_text = (PAPER_DIR / "manuscript_draft.md").read_text(encoding="utf-8")
    blocks = parse_markdown_blocks(md_text)

    out_pdf = PAPER_DIR / "sargunsingh.semecarpus.research.pdf"
    build_pdf(blocks, out_pdf, intext_to_anchor, doi_to_anchor)

    if not args.pdf_only:
        out_docx = PAPER_DIR / "sargunsingh.semecarpus.research.docx"
        build_docx(blocks, out_docx, intext_to_anchor, doi_to_anchor)

        src_xlsx = REPORTS_DIR / "Supplementary_Tables.xlsx"
        dst_xlsx = PAPER_DIR / "Supplementary_Tables.xlsx"
        shutil.copy2(src_xlsx, dst_xlsx)
        h1, h2 = sha256_hex(src_xlsx), sha256_hex(dst_xlsx)
        assert h1 == h2, "SHA-256 mismatch copying Supplementary_Tables.xlsx"
        print(f"Synced XLSX: {dst_xlsx} ({dst_xlsx.stat().st_size:,} bytes, SHA-256={h1} MATCH)")


if __name__ == "__main__":
    main()
