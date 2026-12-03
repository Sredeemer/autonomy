#!/usr/bin/env python3
"""
University of Ghana (School of Graduate Studies, Appendix I) MSc Dissertation Compiler.

Compiles thesis/chapters/00..08 Markdown sources + 300 DPI figures into:
  1. thesis/output/Redeemer_Salami_Okekale_22495746_MSc_Dissertation.docx
  2. thesis/output/Redeemer_Salami_Okekale_22495746_Abstract_SoftCopy.docx

Features two-pass pagination synchronization (via LibreOffice headless + PyMuPDF when
available) so TABLE OF CONTENTS, LIST OF FIGURES, and LIST OF TABLES ship with 100%
exact, right-aligned dotted-leader Roman and Arabic page numbers out of the box.

Strictly enforces UG Appendix I (Sections 4.3 - 4.5):
  - Standard A4 paper (210 x 297 mm Portrait; 297 x 210 mm Landscape for wide >=10-col tables)
  - 2.54 cm (1.0 in) margins on all four sides across every section
  - Times New Roman 12 pt double-spaced body text; 14 pt Bold chapter headings
  - Times New Roman >= 10 pt tables, captions, notes, APA booktabs borders (zero vertical rules)
  - Centered bottom page numbers: unnumbered Title Page -> lower-case Roman prelims -> continuous Arabic body
  - Native OOXML OMML display equations (with <m:nor/> upright operators) + native sub/superscript math
  - Hanging-indent APA 7th Edition consolidated References
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from docx import Document
from docx.enum.section import WD_ORIENT, WD_SECTION
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_TAB_ALIGNMENT, WD_TAB_LEADER
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Cm, Inches, Pt, RGBColor
from PIL import Image

ROOT = Path(__file__).resolve().parent
CHAPTERS_DIR = ROOT / "chapters"
FIGURES_DIR = ROOT / "figures"
OUTPUT_DIR = ROOT / "output"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

MAIN_DOCX = OUTPUT_DIR / "Redeemer_Salami_Okekale_22495746_MSc_Dissertation.docx"
ABSTRACT_DOCX = OUTPUT_DIR / "Redeemer_Salami_Okekale_22495746_Abstract_SoftCopy.docx"
UG_LOGO = ROOT.parent / "University_of_Ghana.png"
SOFFICE = "/Applications/LibreOffice.app/Contents/MacOS/soffice"

WIDE_TABLE_MIN_COLS = 10

BLACK = RGBColor(0x00, 0x00, 0x00)
DARK_GRAY = RGBColor(0x22, 0x22, 0x22)
FONT_BODY = "Times New Roman"
FONT_MONO = "Courier New"

# Hand-tuned explicit column weights (summing proportionally to usable width) for dense tables
# to eliminate EVERY mid-word, mid-ID, and mid-coordinate line wrap at >= 10 pt Times New Roman.
EXPLICIT_TABLE_WEIGHTS: Dict[str, List[float]] = {
    # Table 4.1 (8 cols, Portrait 15.92 cm): zero broken headers (Similarity, BLOSUM62)
    "Table 4.1": [1.85, 1.35, 1.65, 1.90, 2.22, 1.72, 1.55, 3.68],
    # Table 4.2 (12 cols, Landscape 24.62 cm): fits HADDOCK Rank, Candidate ID, and CDR-H3 cleanly on 1 page
    "Table 4.2": [2.05, 1.30, 3.65, 4.10, 1.80, 1.45, 1.60, 2.85, 1.30, 1.55, 1.30, 1.67],
    # Table 4.3 (11 cols, Landscape 24.62 cm): fits 16-aa CDR-H3 sequences and 0 (CLEAN) without splits
    "Table 4.3": [1.55, 1.85, 4.55, 2.30, 1.95, 1.45, 1.45, 1.70, 1.35, 2.20, 4.27],
    # Table 4.4 (15 cols, Landscape 24.62 cm): zero mid-word headers, Variant IDs, CDR-H3 wraps, or wrapped Cluster Scores
    "Table 4.4": [2.10, 4.16, 1.24, 1.40, 1.15, 1.30, 1.28, 1.46, 1.34, 1.64, 1.64, 1.64, 1.20, 1.10, 1.97],
    # Table 4.5 (10 cols, Landscape 24.62 cm): Confirmatory N=1000 + Negative Controls + PRODIGY + Whole-Fv
    "Table 4.5": [3.35, 2.38, 5.15, 2.02, 1.22, 1.32, 1.46, 2.55, 2.45, 2.72],
    # Table 4.6 (10 cols, Landscape 24.62 cm): clean construct names without 1-letter wraps
    "Table 4.6": [2.15, 5.75, 1.65, 5.15, 1.40, 1.65, 1.20, 1.85, 1.65, 2.17],
    # Table A1.1 (10 cols, Landscape 24.62 cm)
    "Table A1.1": [2.60, 2.50, 2.35, 2.15, 2.15, 2.95, 2.35, 2.85, 2.20, 2.52],
    # Table A2.1 (11 cols, Landscape 24.62 cm): zero broken coordinate ranges
    "Table A2.1": [2.85, 1.65, 2.05, 2.10, 2.10, 2.40, 2.25, 2.65, 2.25, 2.18, 2.14],
}

# Figure max widths (inches) tuned so each figure + full caption stay harmoniously on a single page
FIGURE_MAX_WIDTH_IN: Dict[str, float] = {
    "fig4_1": 5.55,
    "fig4_2": 6.00,
    "fig4_3": 5.95,
    "fig4_4": 5.95,
    "fig4_5": 5.25,
}


# ---------------------------------------------------------------------------
# Low-level OOXML helpers
# ---------------------------------------------------------------------------

def set_a4_margins(section, landscape: bool = False) -> None:
    """Enforce strict UG A4 dimensions and 2.54 cm (1 inch) margins on all sides."""
    if landscape:
        section.orientation = WD_ORIENT.LANDSCAPE
        section.page_width = Cm(29.7)
        section.page_height = Cm(21.0)
    else:
        section.orientation = WD_ORIENT.PORTRAIT
        section.page_width = Cm(21.0)
        section.page_height = Cm(29.7)
    section.top_margin = Cm(2.54)
    section.bottom_margin = Cm(2.54)
    section.left_margin = Cm(2.54)
    section.right_margin = Cm(2.54)
    section.header_distance = Cm(1.27)
    section.footer_distance = Cm(1.27)


def set_page_number_format(section, fmt: str = "decimal", start: Optional[int] = None) -> None:
    """Configure section w:pgNumType (lowerRoman | decimal) and optional start page."""
    sectPr = section._sectPr
    for child in list(sectPr):
        if child.tag == qn("w:pgNumType"):
            sectPr.remove(child)
    pg = OxmlElement("w:pgNumType")
    pg.set(qn("w:fmt"), fmt)
    if start is not None:
        pg.set(qn("w:start"), str(start))
    sectPr.append(pg)


def add_centered_page_number_footer(section, suppress: bool = False) -> None:
    """Place a centered 12 pt Times New Roman PAGE field in the section bottom footer."""
    section.different_first_page_header_footer = False
    footer = section.footer
    footer.is_linked_to_previous = False
    for p in list(footer.paragraphs):
        p.clear()
    p = footer.paragraphs[0] if footer.paragraphs else footer.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(0)
    p.paragraph_format.line_spacing = 1.0
    if suppress:
        return
    add_word_field(p, "PAGE", font_size=12)


def add_word_field(paragraph, instruction: str, font_size: int = 12, placeholder: str = "") -> None:
    """Insert a native Word complex field (PAGE, etc.) styled in Times New Roman."""
    run_begin = paragraph.add_run()
    style_run(run_begin, size=font_size)
    fld_begin = OxmlElement("w:fldChar")
    fld_begin.set(qn("w:fldCharType"), "begin")
    run_begin._r.append(fld_begin)

    run_instr = paragraph.add_run()
    style_run(run_instr, size=font_size)
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = f" {instruction} "
    run_instr._r.append(instr)

    run_sep = paragraph.add_run()
    style_run(run_sep, size=font_size)
    fld_sep = OxmlElement("w:fldChar")
    fld_sep.set(qn("w:fldCharType"), "separate")
    run_sep._r.append(fld_sep)

    if placeholder:
        run_ph = paragraph.add_run(placeholder)
        style_run(run_ph, size=font_size)

    run_end = paragraph.add_run()
    style_run(run_end, size=font_size)
    fld_end = OxmlElement("w:fldChar")
    fld_end.set(qn("w:fldCharType"), "end")
    run_end._r.append(fld_end)


def enable_update_fields_on_open(doc: Document) -> None:
    settings = doc.settings.element
    for child in list(settings):
        if child.tag == qn("w:updateFields"):
            settings.remove(child)
    upd = OxmlElement("w:updateFields")
    upd.set(qn("w:val"), "true")
    settings.append(upd)


def style_run(
    run,
    font_name: str = FONT_BODY,
    size: float = 12,
    bold: bool = False,
    italic: bool = False,
    superscript: bool = False,
    subscript: bool = False,
    color: RGBColor = BLACK,
) -> None:
    run.font.name = font_name
    run.font.size = Pt(size)
    run.bold = bold
    run.italic = italic
    run.font.superscript = superscript
    run.font.subscript = subscript
    run.font.color.rgb = color
    rPr = run._r.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    rFonts.set(qn("w:ascii"), font_name)
    rFonts.set(qn("w:hAnsi"), font_name)
    rFonts.set(qn("w:cs"), font_name)
    rFonts.set(qn("w:eastAsia"), font_name)


def configure_base_styles(doc: Document) -> None:
    normal = doc.styles["Normal"]
    normal.font.name = FONT_BODY
    normal.font.size = Pt(12)
    normal.font.color.rgb = BLACK
    rPr = normal.element.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    for attr in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rFonts.set(qn(attr), FONT_BODY)
    normal.paragraph_format.line_spacing = 2.0
    normal.paragraph_format.space_before = Pt(0)
    normal.paragraph_format.space_after = Pt(6)
    normal.paragraph_format.widow_control = True

    for lvl, sz, align in [
        ("Heading 1", 14, WD_ALIGN_PARAGRAPH.CENTER),
        ("Heading 2", 12, WD_ALIGN_PARAGRAPH.LEFT),
        ("Heading 3", 12, WD_ALIGN_PARAGRAPH.LEFT),
    ]:
        st = doc.styles[lvl]
        st.font.name = FONT_BODY
        st.font.size = Pt(sz)
        st.font.bold = True
        st.font.color.rgb = BLACK
        rPr = st.element.get_or_add_rPr()
        rf = rPr.find(qn("w:rFonts"))
        if rf is None:
            rf = OxmlElement("w:rFonts")
            rPr.insert(0, rf)
        for attr in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
            rf.set(qn(attr), FONT_BODY)
        st.paragraph_format.alignment = align
        st.paragraph_format.line_spacing = 1.5
        st.paragraph_format.keep_with_next = True
        st.paragraph_format.space_before = Pt(12 if lvl != "Heading 1" else 0)
        st.paragraph_format.space_after = Pt(6)


def set_cell_margins(cell, top=45, bottom=45, left=50, right=50) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for side, val in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        node = OxmlElement(f"w:{side}")
        node.set(qn("w:w"), str(val))
        node.set(qn("w:type"), "dxa")
        tcMar.append(node)
    tcPr.append(tcMar)


def set_cell_shading(cell, fill_hex: str) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    tcPr.append(shd)


def set_booktabs_borders(table) -> None:
    tblPr = table._tbl.tblPr
    for child in list(tblPr):
        if child.tag == qn("w:tblBorders"):
            tblPr.remove(child)
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '  <w:top w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
        '  <w:bottom w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
        '  <w:left w:val="none"/>'
        '  <w:right w:val="none"/>'
        '  <w:insideV w:val="none"/>'
        '  <w:insideH w:val="single" w:sz="2" w:space="0" w:color="D9D9D9"/>'
        "</w:tblBorders>"
    )
    tblPr.append(borders)

    if table.rows:
        for cell in table.rows[0].cells:
            tcPr = cell._tc.get_or_add_tcPr()
            tcBorders = parse_xml(
                f'<w:tcBorders {nsdecls("w")}>'
                '  <w:bottom w:val="single" w:sz="8" w:space="0" w:color="000000"/>'
                "</w:tcBorders>"
            )
            tcPr.append(tcBorders)


def set_row_repeat_header(row) -> None:
    trPr = row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:tblHeader"))


def set_row_cant_split(row) -> None:
    trPr = row._tr.get_or_add_trPr()
    trPr.append(OxmlElement("w:cantSplit"))


def set_table_autofit_width(table, total_width_cm: float, col_weights: Optional[List[float]] = None) -> None:
    tblPr = table._tbl.tblPr
    for child in list(tblPr):
        if child.tag in (qn("w:tblW"), qn("w:tblLayout")):
            tblPr.remove(child)
    total_dxa = int(round(total_width_cm / 2.54 * 1440))
    tblW = OxmlElement("w:tblW")
    tblW.set(qn("w:w"), str(total_dxa))
    tblW.set(qn("w:type"), "dxa")
    tblPr.append(tblW)
    tblLayout = OxmlElement("w:tblLayout")
    tblLayout.set(qn("w:type"), "fixed")
    tblPr.append(tblLayout)

    ncols = len(table.columns)
    if col_weights is None or len(col_weights) != ncols:
        col_weights = [1.0] * ncols
    w_sum = sum(col_weights)
    col_dxas = [max(450, int(round(total_dxa * w / w_sum))) for w in col_weights]
    diff = total_dxa - sum(col_dxas)
    widest = max(range(ncols), key=lambda i: col_dxas[i])
    col_dxas[widest] += diff

    tblGrid = table._tbl.tblGrid
    if tblGrid is not None:
        for child in list(tblGrid):
            tblGrid.remove(child)
        for d in col_dxas:
            gc = OxmlElement("w:gridCol")
            gc.set(qn("w:w"), str(d))
            tblGrid.append(gc)

    for row in table.rows:
        for idx, cell in enumerate(row.cells):
            tcPr = cell._tc.get_or_add_tcPr()
            for child in list(tcPr):
                if child.tag == qn("w:tcW"):
                    tcPr.remove(child)
            tcW = OxmlElement("w:tcW")
            tcW.set(qn("w:w"), str(col_dxas[idx]))
            tcW.set(qn("w:type"), "dxa")
            tcPr.append(tcW)


# ---------------------------------------------------------------------------
# Rich inline Markdown + LaTeX math parser
# ---------------------------------------------------------------------------

LATEX_SYMBOLS = [
    (r"\\approx", "≈"),
    (r"\\times", "×"),
    (r"\\le\b", "≤"),
    (r"\\ge\b", "≥"),
    (r"\\pm\b", "±"),
    (r"\\in\b", "∈"),
    (r"\\mid\b", "|"),
    (r"\\alpha\b", "α"),
    (r"\\beta\b", "β"),
    (r"\\gamma\b", "γ"),
    (r"\\kappa\b", "κ"),
    (r"\\Delta\b", "Δ"),
    (r"\\Psi\b", "Ψ"),
    (r"\\psi\b", "ψ"),
    (r"\\max\b", "max"),
    (r"\\min\b", "min"),
    (r"\\AA\b", "Å"),
    (r"\\%", "%"),
    (r"\\\|", "‖"),
    (r"\\,", " "),
    (r"\\!", ""),
]

# Convert bare underscore math symbols in prose/captions into native inline math subscripts
# Note: use double backslash \\text so re.sub does NOT interpret \t as a tab character!
PROSE_SUBSCRIPT_MAP = [
    (r"\bF_nat\b", r"$F_{\\text{nat}}$"),
    (r"\bE_vdw\b", r"$E_{\\text{vdw}}$"),
    (r"\bE_elec\b", r"$E_{\\text{elec}}$"),
    (r"\bE_desolv\b", r"$E_{\\text{desolv}}$"),
]


def emit_inline_math(paragraph, expr: str, size: float = 12, bold: bool = False) -> None:
    s = expr.strip()
    for pat, repl in LATEX_SYMBOLS:
        s = re.sub(pat, repl, s)
    s = re.sub(r"\\text\{([^}]*)\}", lambda m: f"\x01{m.group(1)}\x02", s)
    s = re.sub(r"\\mathbf\{([^}]*)\}", lambda m: f"\x03{m.group(1)}\x04", s)

    i = 0
    n = len(s)
    while i < n:
        ch = s[i]
        if ch in ("^", "_"):
            is_sup = ch == "^"
            i += 1
            if i < n and s[i] == "{":
                depth = 1
                j = i + 1
                while j < n and depth > 0:
                    if s[j] == "{":
                        depth += 1
                    elif s[j] == "}":
                        depth -= 1
                    j += 1
                inner = s[i + 1 : j - 1]
                i = j
            elif i < n:
                inner = s[i]
                i += 1
            else:
                inner = ""
            upright = "\x01" in inner
            inner_clean = inner.replace("\x01", "").replace("\x02", "").replace("\x03", "").replace("\x04", "")
            it = (not upright) and bool(re.fullmatch(r"[A-Za-z]", inner_clean))
            r = paragraph.add_run(inner_clean)
            style_run(r, size=size, bold=bold, italic=it, superscript=is_sup, subscript=not is_sup)
        elif ch == "\x01":
            j = s.find("\x02", i + 1)
            if j == -1:
                j = n
            r = paragraph.add_run(s[i + 1 : j])
            style_run(r, size=size, bold=bold, italic=False)
            i = j + 1
        elif ch == "\x03":
            j = s.find("\x04", i + 1)
            if j == -1:
                j = n
            r = paragraph.add_run(s[i + 1 : j])
            style_run(r, size=size, bold=True, italic=False)
            i = j + 1
        else:
            j = i + 1
            while j < n and s[j] not in ("^", "_", "\x01", "\x03"):
                j += 1
            seg = s[i:j]
            for tok in re.split(r"([A-Za-z]+)", seg):
                if not tok:
                    continue
                is_var = len(tok) == 1 and tok.isalpha() and tok not in ("Å",)
                r = paragraph.add_run(tok)
                style_run(r, size=size, bold=bold, italic=is_var)
            i = j


def emit_rich_text(
    paragraph,
    text: str,
    size: float = 12,
    base_bold: bool = False,
    base_italic: bool = False,
    color: RGBColor = BLACK,
) -> None:
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r"\1", text)
    text = text.replace("&nbsp;", " ")
    # 1. Strip backtick spans FIRST while preserving literal asterisks inside code (`*`, `IGHG1*01`)
    text = re.sub(r"`([^`]+)`", lambda m: m.group(1).replace("*", "\x05"), text)
    text = text.replace("(*)", "(\x05)")
    # 2. Upgrade bare math subscript tokens into inline $math$ spans cleanly (zero stray backticks)
    for pat, repl in PROSE_SUBSCRIPT_MAP:
        text = re.sub(pat, repl, text)

    parts = re.split(r"(\$[^$\n]+\$)", text)
    # Persist bold & italic formatting state across inline $math$ spans (e.g. "**Human $\alpha$-Globin:**")
    bold = base_bold
    italic = base_italic

    for part in parts:
        if not part:
            continue
        if part.startswith("$") and part.endswith("$") and len(part) >= 2:
            emit_inline_math(paragraph, part[1:-1], size=size, bold=bold)
            continue

        clean = part

        buf: List[str] = []
        i = 0
        L = len(clean)

        def flush():
            if buf:
                r = paragraph.add_run("".join(buf).replace("\x05", "*"))
                style_run(r, size=size, bold=bold, italic=italic, color=color)
                buf.clear()

        while i < L:
            if clean[i : i + 3] == "***":
                flush()
                bold = not bold
                italic = not italic
                i += 3
            elif clean[i : i + 2] == "**":
                flush()
                bold = not bold
                i += 2
            elif clean[i] == "*" and not (i > 0 and clean[i - 1] == "\\"):
                if not italic:
                    has_close = False
                    if i + 1 < L and not clean[i + 1].isspace():
                        k = i + 1
                        while k < L:
                            if clean[k : k + 2] == "**":
                                k += 2
                                continue
                            if clean[k] == "*":
                                has_close = True
                                break
                            k += 1
                    if has_close:
                        flush()
                        italic = True
                    else:
                        buf.append("*")
                    i += 1
                else:
                    flush()
                    italic = False
                    i += 1
            elif clean[i] == "\\" and i + 1 < L and clean[i + 1] in ("_", "*", "$"):
                buf.append(clean[i + 1])
                i += 2
            else:
                buf.append(clean[i])
                i += 1
        flush()


def has_long_unbroken_token(text: str, threshold: int = 34) -> bool:
    """Detect long unbroken biological sequences/paths that would cause justification rivers."""
    plain = re.sub(r"[`*$]", "", text)
    return any(len(tok) >= threshold for tok in plain.split())


# ---------------------------------------------------------------------------
# Native OMML display equations (with <m:nor/> so operators stay upright in Word & LibreOffice)
# ---------------------------------------------------------------------------

OMML_NS = 'xmlns:m="http://schemas.openxmlformats.org/officeDocument/2006/math" xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"'


def _m_run(text: str, italic: bool = True, bold: bool = False) -> str:
    sty = "bi" if (bold and italic) else ("b" if bold else ("p" if not italic else "i"))
    nor = "<m:nor/>" if not italic else ""
    esc = text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    return (
        f'<m:r><m:rPr>{nor}<m:sty m:val="{sty}"/></m:rPr>'
        f'<w:rPr><w:rFonts w:ascii="Cambria Math" w:hAnsi="Cambria Math"/><w:sz w:val="24"/></w:rPr>'
        f'<m:t xml:space="preserve">{esc}</m:t></m:r>'
    )


def _m_sub(base: str, sub: str) -> str:
    return f"<m:sSub><m:e>{base}</m:e><m:sub>{sub}</m:sub></m:sSub>"


def _m_sup(base: str, sup: str) -> str:
    return f"<m:sSup><m:e>{base}</m:e><m:sup>{sup}</m:sup></m:sSup>"


def _m_frac(num: str, den: str) -> str:
    return f"<m:f><m:num>{num}</m:num><m:den>{den}</m:den></m:f>"


def _m_delim(inner: str, beg: str = "(", end: str = ")") -> str:
    return f'<m:d><m:dPr><m:begChr m:val="{beg}"/><m:endChr m:val="{end}"/></m:dPr><m:e>{inner}</m:e></m:d>'


def add_display_equation(doc: Document, latex_expr: str, eq_num: str) -> None:
    tbl = doc.add_table(rows=1, cols=2)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_autofit_width(tbl, 15.92, [8.8, 1.2])
    tbl._tbl.tblPr.append(
        parse_xml(
            f'<w:tblBorders {nsdecls("w")}>'
            '<w:top w:val="none"/><w:bottom w:val="none"/><w:left w:val="none"/>'
            '<w:right w:val="none"/><w:insideH w:val="none"/><w:insideV w:val="none"/>'
            "</w:tblBorders>"
        )
    )
    set_row_cant_split(tbl.rows[0])
    c_eq, c_num = tbl.rows[0].cells
    c_eq.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
    c_num.vertical_alignment = WD_ALIGN_VERTICAL.CENTER

    p_eq = c_eq.paragraphs[0]
    p_eq.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_eq.paragraph_format.space_before = Pt(4)
    p_eq.paragraph_format.space_after = Pt(4)
    p_eq.paragraph_format.line_spacing = 1.15

    if "DockQ" in latex_expr:
        term1 = _m_sub(_m_run("F", True), _m_run("nat", False))
        term2 = _m_frac(
            _m_run("1", False),
            _m_run("1 + ", False)
            + _m_sup(_m_delim(_m_frac(_m_run("I-RMSD", False), _m_run("1.5", False))), _m_run("2", False)),
        )
        term3 = _m_frac(
            _m_run("1", False),
            _m_run("1 + ", False)
            + _m_sup(_m_delim(_m_frac(_m_run("L-RMSD", False), _m_run("8.5", False))), _m_run("2", False)),
        )
        inner = (
            _m_run("DockQ", False)
            + _m_run(" = ", False)
            + _m_frac(_m_run("1", False), _m_run("3", False))
            + _m_delim(term1 + _m_run(" + ", False) + term2 + _m_run(" + ", False) + term3)
        )
    elif "d_{\\min}" in latex_expr:
        lhs = _m_sub(_m_run("d", True), _m_run("min", False)) + _m_delim(
            _m_sub(_m_run("r", True), _m_run("i", True)) + _m_run(", ", False) + _m_run("P", True)
        )
        min_op = f"<m:limLow><m:e>{_m_run('min', False)}</m:e><m:lim>{_m_run('a', True)}{_m_run(' ∈ ', False)}{_m_sub(_m_run('r', True), _m_run('i', True))}{_m_run(', ', False)}{_m_run('b', True)}{_m_run(' ∈ ', False)}{_m_run('P', True)}</m:lim></m:limLow>"
        norm = _m_sub(
            _m_delim(
                _m_sub(_m_run("x", False, True), _m_run("a", True))
                + _m_run(" − ", False)
                + _m_sub(_m_run("x", False, True), _m_run("b", True)),
                "‖",
                "‖",
            ),
            _m_run("2", False),
        )
        inner = lhs + _m_run(" = ", False) + min_op + _m_run(" ", False) + norm + _m_run(" ≤ 4.5 Å", False)
    elif "Perplexity" in latex_expr:
        lhs = _m_run("Perplexity", False) + _m_delim(_m_run("s", True))
        summ = (
            f"<m:nary><m:naryPr><m:chr m:val='∑'/><m:limLoc m:val='undOvr'/></m:naryPr>"
            f"<m:sub>{_m_run('t', True)}{_m_run(' = 1', False)}</m:sub><m:sup>{_m_run('L', True)}</m:sup>"
            f"<m:e>{_m_run('log ', False)}{_m_run('P', True)}"
            f"{_m_delim(_m_sub(_m_run('s', True), _m_run('t', True)) + _m_run(' | ', False) + _m_sub(_m_run('s', True), _m_run('<t', True)))}"
            f"</m:e></m:nary>"
        )
        inner = (
            lhs
            + _m_run(" = exp", False)
            + _m_delim(_m_run("−", False) + _m_frac(_m_run("1", False), _m_run("L", True)) + summ)
        )
    else:
        emit_inline_math(p_eq, latex_expr, size=12)
        inner = None

    if inner:
        omml = parse_xml(f"<m:oMath {OMML_NS}>{inner}</m:oMath>")
        p_eq._p.append(omml)

    p_num = c_num.paragraphs[0]
    p_num.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    p_num.paragraph_format.space_before = Pt(4)
    p_num.paragraph_format.space_after = Pt(4)
    p_num.paragraph_format.line_spacing = 1.0
    style_run(p_num.add_run(f"({eq_num})"), size=12)

    sp = doc.add_paragraph()
    sp.paragraph_format.space_before = Pt(0)
    sp.paragraph_format.space_after = Pt(2)
    sp.paragraph_format.line_spacing = 1.0


# ---------------------------------------------------------------------------
# Markdown table parser & APA booktabs builder
# ---------------------------------------------------------------------------

def parse_md_table(lines: List[str]) -> Tuple[List[str], List[str], List[List[str]]]:
    def split_row(row_str: str) -> List[str]:
        s = row_str.strip()
        if s.startswith("|"):
            s = s[1:]
        if s.endswith("|"):
            s = s[:-1]
        return [c.strip() for c in s.split("|")]

    headers = split_row(lines[0])
    align_raw = split_row(lines[1])
    aligns = []
    for a in align_raw:
        a = a.strip()
        if a.startswith(":") and a.endswith(":"):
            aligns.append("center")
        elif a.endswith(":"):
            aligns.append("right")
        else:
            aligns.append("left")
    rows = [split_row(l) for l in lines[2:] if l.strip()]
    return headers, aligns, rows


def compute_col_weights(caption_text: Optional[str], headers: List[str], rows: List[List[str]]) -> List[float]:
    """Use hand-tuned zero-wrap weights for dense tables; longest-word-aware weights otherwise."""
    if caption_text:
        m = re.search(r"(Table\s+[A0-9]+\.\d+)", caption_text)
        if m and m.group(1) in EXPLICIT_TABLE_WEIGHTS:
            w = EXPLICIT_TABLE_WEIGHTS[m.group(1)]
            if len(w) == len(headers):
                return w

    ncols = len(headers)
    weights = []
    for c in range(ncols):
        hdr_clean = re.sub(r"[`*_$]", "", headers[c])
        max_word = max((len(tok) for tok in hdr_clean.split()), default=4)
        lens = [len(hdr_clean)]
        for r in rows:
            if c < len(r):
                cell_clean = re.sub(r"[`*_$]", "", r[c])
                lens.append(len(cell_clean))
        lens.sort()
        p90 = lens[min(len(lens) - 1, int(0.9 * len(lens)))]
        weights.append(max(float(max_word) + 2.0, min(32.0, float(p90) + 3.0)))
    return weights


def add_apa_table(
    doc: Document,
    caption_text: Optional[str],
    table_lines: List[str],
    note_text: Optional[str],
    in_landscape: bool = False,
    font_size: float = 10.0,
) -> None:
    headers, aligns, rows = parse_md_table(table_lines)
    ncols = len(headers)
    compact_pad = 22 if ncols >= 14 else (30 if ncols >= 11 else (40 if ncols >= 8 else 60))

    if caption_text:
        p_cap = doc.add_paragraph()
        p_cap.alignment = WD_ALIGN_PARAGRAPH.LEFT
        p_cap.paragraph_format.line_spacing = 1.15
        p_cap.paragraph_format.space_before = Pt(4 if in_landscape else 8)
        p_cap.paragraph_format.space_after = Pt(4)
        p_cap.paragraph_format.keep_with_next = True
        cap_clean = caption_text.strip()
        if cap_clean.startswith("**") and cap_clean.endswith("**"):
            cap_clean = cap_clean[2:-2]
        emit_rich_text(p_cap, cap_clean, size=10.5, base_bold=True)

    tbl = doc.add_table(rows=1 + len(rows), cols=ncols)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    usable_cm = 24.62 if in_landscape else 15.92
    weights = compute_col_weights(caption_text, headers, rows)
    set_table_autofit_width(tbl, usable_cm, weights)

    align_map = {
        "left": WD_ALIGN_PARAGRAPH.LEFT,
        "center": WD_ALIGN_PARAGRAPH.CENTER,
        "right": WD_ALIGN_PARAGRAPH.RIGHT,
    }

    hdr_row = tbl.rows[0]
    set_row_repeat_header(hdr_row)
    set_row_cant_split(hdr_row)
    for c_idx, h_text in enumerate(headers):
        cell = hdr_row.cells[c_idx]
        cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
        set_cell_margins(cell, top=42, bottom=42, left=compact_pad, right=compact_pad)
        set_cell_shading(cell, "F0F3F7")
        p = cell.paragraphs[0]
        p.alignment = align_map.get(aligns[c_idx] if c_idx < len(aligns) else "left", WD_ALIGN_PARAGRAPH.LEFT)
        p.paragraph_format.line_spacing = 1.05
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(0)
        emit_rich_text(p, h_text, size=font_size, base_bold=True)

    for r_idx, r_data in enumerate(rows):
        row = tbl.rows[r_idx + 1]
        set_row_cant_split(row)
        for c_idx in range(ncols):
            val = r_data[c_idx] if c_idx < len(r_data) else ""
            cell = row.cells[c_idx]
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            set_cell_margins(cell, top=32, bottom=32, left=compact_pad, right=compact_pad)
            p = cell.paragraphs[0]
            p.alignment = align_map.get(aligns[c_idx] if c_idx < len(aligns) else "left", WD_ALIGN_PARAGRAPH.LEFT)
            p.paragraph_format.line_spacing = 1.05
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            emit_rich_text(p, val, size=font_size)

    set_booktabs_borders(tbl)

    if note_text:
        p_note = doc.add_paragraph()
        p_note.alignment = WD_ALIGN_PARAGRAPH.LEFT
        p_note.paragraph_format.line_spacing = 1.15
        p_note.paragraph_format.space_before = Pt(3)
        p_note.paragraph_format.space_after = Pt(8)
        emit_rich_text(p_note, note_text, size=10.0)
    else:
        sp = doc.add_paragraph()
        sp.paragraph_format.space_before = Pt(0)
        sp.paragraph_format.space_after = Pt(6)
        sp.paragraph_format.line_spacing = 1.0


def add_figure_block(doc: Document, img_rel_path: str, caption_text: Optional[str]) -> None:
    img_path = (CHAPTERS_DIR / img_rel_path).resolve()
    if not img_path.exists():
        raise FileNotFoundError(f"Missing thesis figure: {img_path}")

    with Image.open(img_path) as im:
        w_px, h_px = im.size
    ratio = w_px / h_px
    max_w_in = 6.00
    for key, lim in FIGURE_MAX_WIDTH_IN.items():
        if key in img_path.name:
            max_w_in = lim
            break
    max_h_in = 5.90
    disp_w = max_w_in
    disp_h = disp_w / ratio
    if disp_h > max_h_in:
        disp_h = max_h_in
        disp_w = disp_h * ratio

    p_img = doc.add_paragraph()
    p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_img.paragraph_format.space_before = Pt(6)
    p_img.paragraph_format.space_after = Pt(4)
    p_img.paragraph_format.line_spacing = 1.0
    p_img.paragraph_format.keep_with_next = True
    p_img.add_run().add_picture(str(img_path), width=Inches(disp_w))

    if caption_text:
        p_cap = doc.add_paragraph()
        p_cap.alignment = WD_ALIGN_PARAGRAPH.LEFT
        p_cap.paragraph_format.line_spacing = 1.15
        p_cap.paragraph_format.space_before = Pt(2)
        p_cap.paragraph_format.space_after = Pt(8)
        cap = caption_text.strip()
        if cap.startswith("*") and cap.endswith("*") and not cap.startswith("**"):
            cap = cap[1:-1]
        m = re.match(r"^(Figure\s+\d+\.\d+:)\s*(.*)$", cap)
        if m:
            r_lbl = p_cap.add_run(m.group(1) + " ")
            style_run(r_lbl, size=10.5, bold=True)
            emit_rich_text(p_cap, m.group(2), size=10.5)
        else:
            emit_rich_text(p_cap, cap, size=10.5)


def format_fasta_codeblock(code_lines: List[str], wrap_width: int = 60) -> str:
    """Wrap FASTA sequences cleanly at 60 bp/line (NCBI standard) so 10 pt Courier New never ragged-wraps."""
    out: List[str] = []
    cur_seq: List[str] = []

    def flush_seq():
        if cur_seq:
            full = "".join(cur_seq)
            for k in range(0, len(full), wrap_width):
                out.append(full[k : k + wrap_width])
            cur_seq.clear()

    first_rec = True
    for line in code_lines:
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            flush_seq()
            if not first_rec:
                out.append("")
            first_rec = False
            out.append(s)
        else:
            cur_seq.append(s)
    flush_seq()
    return "\n".join(out)


# ---------------------------------------------------------------------------
# Dotted-leader TOC / LOF / LOT entries
# ---------------------------------------------------------------------------

def add_leader_entry(
    doc: Document,
    label_md: str,
    page_str: str,
    indent_in: float = 0.0,
    bold: bool = False,
    size: float = 11.5,
    space_after: float = 3.0,
) -> None:
    """Render a clean publication entry with dotted leader tab stop at right margin (6.26 in)."""
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.LEFT
    p.paragraph_format.line_spacing = 1.25
    p.paragraph_format.space_before = Pt(2 if bold else 0)
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.left_indent = Inches(indent_in)
    p.paragraph_format.right_indent = Inches(0.45)
    p.paragraph_format.tab_stops.add_tab_stop(Inches(6.26), WD_TAB_ALIGNMENT.RIGHT, WD_TAB_LEADER.DOTS)

    emit_rich_text(p, label_md, size=size, base_bold=bold)
    r_tab = p.add_run("\t")
    style_run(r_tab, size=size, bold=bold)
    r_pg = p.add_run(page_str)
    style_run(r_pg, size=size, bold=bold)


# ---------------------------------------------------------------------------
# Front matter builders (Strict UG Appendix I, Section 4.3.1)
# ---------------------------------------------------------------------------

def build_title_page(doc: Document) -> None:
    sec = doc.sections[0]
    set_a4_margins(sec, landscape=False)
    add_centered_page_number_footer(sec, suppress=True)

    def add_centered(text: str, size: float = 12, bold: bool = False, space_before: float = 0, space_after: float = 6, ls: float = 1.5):
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(space_before)
        p.paragraph_format.space_after = Pt(space_after)
        p.paragraph_format.line_spacing = ls
        style_run(p.add_run(text), size=size, bold=bold)
        return p

    add_centered("UNIVERSITY OF GHANA", size=15, bold=True, space_before=6, space_after=4)
    add_centered("COLLEGE OF BASIC AND APPLIED SCIENCES", size=14, bold=True, space_before=0, space_after=4)
    add_centered("DEPARTMENT OF BIOCHEMISTRY, CELL AND MOLECULAR BIOLOGY", size=13, bold=True, space_before=0, space_after=18)

    if UG_LOGO.exists():
        p_logo = doc.add_paragraph()
        p_logo.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_logo.paragraph_format.space_before = Pt(4)
        p_logo.paragraph_format.space_after = Pt(22)
        p_logo.paragraph_format.line_spacing = 1.0
        p_logo.add_run().add_picture(str(UG_LOGO), width=Inches(1.30))

    add_centered(
        "MACHINE LEARNING–GUIDED ANTIBODY SEQUENCE DESIGN TARGETING THE PFRH5 SUBUNIT OF THE MALARIA PCRCR COMPLEX",
        size=14,
        bold=True,
        space_before=4,
        space_after=36,
        ls=1.6,
    )
    add_centered("BY", size=12, bold=True, space_before=0, space_after=16)
    add_centered("REDEEMER SALAMI OKEKALE", size=13, bold=True, space_before=0, space_after=4)
    add_centered("(22495746)", size=12, bold=True, space_before=0, space_after=38)
    add_centered(
        "THIS DISSERTATION IS SUBMITTED TO THE UNIVERSITY OF GHANA, LEGON IN PARTIAL FULFILLMENT OF THE REQUIREMENT FOR THE AWARD OF MASTER OF SCIENCE DEGREE IN BIOINFORMATICS",
        size=12,
        bold=False,
        space_before=6,
        space_after=40,
        ls=1.6,
    )
    add_centered("DECEMBER, 2026", size=12, bold=True, space_before=12, space_after=0)


def collect_toc_items() -> List[Tuple[int, str, str]]:
    """Return ordered list of (level, display_md, lookup_key) for TOC entries."""
    items: List[Tuple[int, str, str]] = [
        (1, "DECLARATION", "DECLARATION"),
        (1, "ABSTRACT", "ABSTRACT"),
        (1, "DEDICATION", "DEDICATION"),
        (1, "ACKNOWLEDGEMENT", "ACKNOWLEDGEMENT"),
        (1, "TABLE OF CONTENTS", "TABLE OF CONTENTS"),
        (1, "LIST OF FIGURES", "LIST OF FIGURES"),
        (1, "LIST OF TABLES", "LIST OF TABLES"),
        (1, "LIST OF ABBREVIATIONS", "LIST OF ABBREVIATIONS"),
    ]
    chapter_files = [
        ("01_chapter1_introduction.md", False),
        ("02_chapter2_literature_review.md", False),
        ("03_chapter3_materials_and_methods.md", False),
        ("04_chapter4_results.md", False),
        ("05_chapter5_discussion.md", False),
        ("06_chapter6_conclusions.md", False),
        ("07_references.md", False),
        ("08_appendices.md", True),
    ]
    for fname, is_app in chapter_files:
        lines = (CHAPTERS_DIR / fname).read_text(encoding="utf-8").splitlines()
        i = 0
        while i < len(lines):
            s = lines[i].strip()
            if s.startswith("# "):
                h1 = s[2:].strip()
                j = i + 1
                while j < len(lines) and not lines[j].strip():
                    j += 1
                if not is_app and fname != "07_references.md" and j < len(lines) and lines[j].strip().startswith("## "):
                    sub = re.sub(r"^\d+\.0\s+", "", lines[j].strip()[3:].strip())
                    full = f"{h1}: {sub}"
                    items.append((1, full, full))
                    i = j + 1
                    continue
                items.append((1, h1, h1))
            elif s.startswith("## "):
                h2 = s[3:].strip()
                items.append((2, h2, re.sub(r"[`*]", "", h2)))
            elif s.startswith("### "):
                h3 = s[4:].strip()
                lvl = 3 if is_app else 2
                items.append((lvl, h3, re.sub(r"[`*]", "", h3)))
            i += 1
    return items


def build_preliminary_pages(doc: Document, page_map: Optional[Dict[str, str]] = None) -> None:
    fm_text = (CHAPTERS_DIR / "00_front_matter.md").read_text(encoding="utf-8")
    pmap = page_map or {}

    sec = doc.add_section(WD_SECTION.NEW_PAGE)
    set_a4_margins(sec, landscape=False)
    set_page_number_format(sec, fmt="lowerRoman", start=1)
    add_centered_page_number_footer(sec, suppress=False)

    def add_prelim_heading(title: str, page_break: bool = True) -> None:
        if page_break:
            doc.add_page_break()
        p = doc.add_paragraph(style="Heading 1")
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(16)
        style_run(p.add_run(title), size=14, bold=True)

    # 1. DECLARATION (Roman Page i)
    add_prelim_heading("DECLARATION", page_break=False)
    decl_para = (
        'I, Redeemer Salami Okekale, hereby declare that this dissertation entitled '
        '"Machine Learning–Guided Antibody Sequence Design Targeting the PfRH5 Subunit '
        'of the Malaria PCRCR Complex" is the outcome of my own original research conducted '
        "under supervision at the Department of Biochemistry, Cell and Molecular Biology "
        "and the West African Centre for Cell Biology of Infectious Pathogens (WACCBIP), "
        "University of Ghana, Legon. This work has neither in part nor in whole been "
        "presented to this University or elsewhere for the award of another degree. All "
        "literature, datasets, and computational tools cited have been duly acknowledged."
    )
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    p.paragraph_format.line_spacing = 2.0
    p.paragraph_format.space_after = Pt(36)
    emit_rich_text(p, decl_para, size=12)

    signers = [
        ("Redeemer Salami Okekale", "(Candidate)"),
        ("Prof. Peter Kojo Quashie", "(Principal Supervisor)"),
        ("Dr. Henrietta Esi Mensah-Brown", "(Co-Supervisor)"),
    ]
    sig_tbl = doc.add_table(rows=len(signers) * 2, cols=3)
    sig_tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    set_table_autofit_width(sig_tbl, 15.92, [5.6, 1.4, 3.0])
    sig_tbl._tbl.tblPr.append(
        parse_xml(
            f'<w:tblBorders {nsdecls("w")}>'
            '<w:top w:val="none"/><w:bottom w:val="none"/><w:left w:val="none"/>'
            '<w:right w:val="none"/><w:insideH w:val="none"/><w:insideV w:val="none"/>'
            "</w:tblBorders>"
        )
    )
    for idx, (name, role) in enumerate(signers):
        r_line = sig_tbl.rows[idx * 2]
        r_lbl = sig_tbl.rows[idx * 2 + 1]
        set_row_cant_split(r_line)
        set_row_cant_split(r_lbl)
        for col_i in (0, 2):
            cell = r_line.cells[col_i]
            tcPr = cell._tc.get_or_add_tcPr()
            tcPr.append(
                parse_xml(
                    f'<w:tcBorders {nsdecls("w")}>'
                    '<w:bottom w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
                    "</w:tcBorders>"
                )
            )
            p_sp = cell.paragraphs[0]
            p_sp.paragraph_format.space_before = Pt(28)
            p_sp.paragraph_format.space_after = Pt(2)
            p_sp.paragraph_format.line_spacing = 1.0
        p_nm = r_lbl.cells[0].paragraphs[0]
        p_nm.paragraph_format.space_before = Pt(3)
        p_nm.paragraph_format.space_after = Pt(14)
        p_nm.paragraph_format.line_spacing = 1.15
        style_run(p_nm.add_run(name + "\n"), size=12, bold=True)
        style_run(p_nm.add_run(role), size=11, italic=True)

        p_dt = r_lbl.cells[2].paragraphs[0]
        p_dt.paragraph_format.space_before = Pt(3)
        p_dt.paragraph_format.space_after = Pt(14)
        p_dt.paragraph_format.line_spacing = 1.15
        style_run(p_dt.add_run("Date"), size=12, bold=True)

    # 2. ABSTRACT (Roman Pages ii-iii — strictly <= 2 pages double-spaced)
    add_prelim_heading("ABSTRACT", page_break=True)
    abs_block = re.search(r"# ABSTRACT\n\n(.*?)\n\n---", fm_text, re.S).group(1).strip()
    for para_txt in [b.strip() for b in abs_block.split("\n\n") if b.strip()]:
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        p.paragraph_format.line_spacing = 2.0
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(4)
        emit_rich_text(p, para_txt, size=12)

    # 3. DEDICATION
    add_prelim_heading("DEDICATION", page_break=True)
    ded_block = re.search(r"# DEDICATION\n\n(.*?)\n\n\*\(Note:", fm_text, re.S).group(1).strip()
    p_ded = doc.add_paragraph()
    p_ded.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_ded.paragraph_format.space_before = Pt(72)
    p_ded.paragraph_format.line_spacing = 2.0
    emit_rich_text(p_ded, ded_block, size=12)

    # 4. ACKNOWLEDGEMENT (<= 1 page double-spaced)
    add_prelim_heading("ACKNOWLEDGEMENT", page_break=True)
    ack_block = re.search(r"# ACKNOWLEDGEMENT\n\n(.*?)\n\n\*\(Note:", fm_text, re.S).group(1).strip()
    for para_txt in [b.strip() for b in ack_block.split("\n\n") if b.strip()]:
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        p.paragraph_format.line_spacing = 2.0
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(6)
        emit_rich_text(p, para_txt, size=12)

    # 5. TABLE OF CONTENTS (Exact dotted-leader Roman & Arabic page numbers!)
    add_prelim_heading("TABLE OF CONTENTS", page_break=True)
    for lvl, disp_md, lookup_key in collect_toc_items():
        pg = pmap.get(f"H:{lookup_key}", "—")
        indent = 0.0 if lvl == 1 else (0.28 if lvl == 2 else 0.56)
        add_leader_entry(
            doc,
            disp_md,
            pg,
            indent_in=indent,
            bold=(lvl == 1),
            size=11.0 if lvl == 1 else 10.5,
            space_after=2.5 if lvl == 1 else 1.5,
        )

    # 6. LIST OF FIGURES (Exact dotted-leader Arabic page numbers!)
    add_prelim_heading("LIST OF FIGURES", page_break=True)
    lof_sec = fm_text.split("# LIST OF FIGURES")[1].split("---")[0]
    for line in lof_sec.splitlines():
        m = re.match(r"^-\s+(.*)$", line.strip())
        if m:
            entry = m.group(1)
            f_m = re.search(r"(Figure\s+\d+\.\d+):", entry)
            pg = pmap.get(f"F:{f_m.group(1)}", "—") if f_m else "—"
            add_leader_entry(doc, entry, pg, indent_in=0.0, bold=False, size=11.0, space_after=6.0)

    # 7. LIST OF TABLES (Exact dotted-leader Arabic page numbers!)
    add_prelim_heading("LIST OF TABLES", page_break=True)
    lot_sec = fm_text.split("# LIST OF TABLES")[1].split("---")[0]
    for line in lot_sec.splitlines():
        m = re.match(r"^-\s+(.*)$", line.strip())
        if m:
            entry = m.group(1)
            t_m = re.search(r"(Table\s+[A0-9]+\.\d+):", entry)
            pg = pmap.get(f"T:{t_m.group(1)}", "—") if t_m else "—"
            add_leader_entry(doc, entry, pg, indent_in=0.0, bold=False, size=11.0, space_after=5.0)

    # 8. LIST OF ABBREVIATIONS
    add_prelim_heading("LIST OF ABBREVIATIONS", page_break=True)
    abbr_sec = fm_text.split("# LIST OF ABBREVIATIONS")[1]
    abbr_lines = [l for l in abbr_sec.splitlines() if l.strip().startswith("|")]
    add_apa_table(doc, caption_text=None, table_lines=abbr_lines, note_text=None, in_landscape=False, font_size=11.0)


# ---------------------------------------------------------------------------
# Substantive chapter, references, and appendix parser
# ---------------------------------------------------------------------------

def switch_section_orientation(doc: Document, landscape: bool) -> None:
    sec = doc.add_section(WD_SECTION.NEW_PAGE)
    set_a4_margins(sec, landscape=landscape)
    set_page_number_format(sec, fmt="decimal", start=None)
    add_centered_page_number_footer(sec, suppress=False)


def _leads_directly_to_wide_table(lines: List[str], start_idx: int) -> bool:
    k = start_idx
    n = len(lines)
    while k < n:
        s = lines[k].strip()
        if not s or s == "---" or s.startswith("#") or re.match(r"^\*\*Table\s+[A0-9]+\.\d+:", s):
            k += 1
            continue
        if s.startswith("|"):
            tbl_lines = []
            while k < n and lines[k].strip().startswith("|"):
                tbl_lines.append(lines[k])
                k += 1
            if len(tbl_lines) >= 2:
                headers, _, _ = parse_md_table(tbl_lines)
                return len(headers) >= WIDE_TABLE_MIN_COLS
            return False
        return False
    return False


def render_markdown_chapter(
    doc: Document,
    md_path: Path,
    eq_counter: List[int],
    chapter_num_for_eq: int,
    first_body_chapter: bool = False,
    is_references: bool = False,
    is_appendices: bool = False,
) -> None:
    raw = md_path.read_text(encoding="utf-8")
    lines = raw.splitlines()
    n = len(lines)

    if first_body_chapter:
        sec = doc.add_section(WD_SECTION.NEW_PAGE)
        set_a4_margins(sec, landscape=False)
        set_page_number_format(sec, fmt="decimal", start=1)
        add_centered_page_number_footer(sec, suppress=False)
    else:
        doc.add_page_break()

    i = 0
    pending_table_caption: Optional[str] = None
    seen_first_appendix = False
    currently_landscape = False

    def ensure_orientation(want_landscape: bool, force_break_if_same: bool = False) -> None:
        nonlocal currently_landscape
        if want_landscape != currently_landscape:
            switch_section_orientation(doc, landscape=want_landscape)
            currently_landscape = want_landscape
        elif force_break_if_same:
            doc.add_page_break()

    while i < n:
        line = lines[i]
        stripped = line.strip()

        if not stripped or stripped == "---":
            i += 1
            continue

        # 1. Fenced code block (Appendices I & II)
        if stripped.startswith("```"):
            ensure_orientation(False)
            lang = stripped[3:].strip().lower()
            code_lines = []
            i += 1
            while i < n and not lines[i].strip().startswith("```"):
                code_lines.append(lines[i])
                i += 1
            i += 1
            body_text = format_fasta_codeblock(code_lines, wrap_width=60) if lang == "fasta" else "\n".join(code_lines)
            p_code = doc.add_paragraph()
            p_code.alignment = WD_ALIGN_PARAGRAPH.LEFT
            p_code.paragraph_format.line_spacing = 1.05
            p_code.paragraph_format.space_before = Pt(4)
            p_code.paragraph_format.space_after = Pt(8)
            p_code.paragraph_format.left_indent = Inches(0.05)
            pPr = p_code._p.get_or_add_pPr()
            pPr.append(parse_xml(f'<w:shd {nsdecls("w")} w:val="clear" w:color="auto" w:fill="F7F7F7"/>'))
            style_run(p_code.add_run(body_text), font_name=FONT_MONO, size=10.0, color=DARK_GRAY)
            continue

        # 2. Display math block $$ ... $$
        if stripped.startswith("$$"):
            ensure_orientation(False)
            if stripped.endswith("$$") and len(stripped) > 4:
                expr = stripped[2:-2].strip()
                i += 1
            else:
                buf = [stripped[2:]]
                i += 1
                while i < n and not lines[i].strip().endswith("$$"):
                    buf.append(lines[i])
                    i += 1
                if i < n:
                    buf.append(lines[i].strip()[:-2])
                    i += 1
                expr = "\n".join(buf).strip()
            eq_counter[0] += 1
            add_display_equation(doc, expr, f"{chapter_num_for_eq}.{eq_counter[0]}")
            continue

        # 3. Headings
        if stripped.startswith("# "):
            ensure_orientation(False)
            heading_txt = stripped[2:].strip()
            next_idx = i + 1
            while next_idx < n and not lines[next_idx].strip():
                next_idx += 1
            if (
                not is_references
                and not is_appendices
                and next_idx < n
                and lines[next_idx].strip().startswith("## ")
            ):
                sub_title = lines[next_idx].strip()[3:].strip()
                sub_clean = re.sub(r"^\d+\.0\s+", "", sub_title)
                p = doc.add_paragraph(style="Heading 1")
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(16)
                p.paragraph_format.line_spacing = 1.5
                style_run(p.add_run(f"{heading_txt}: {sub_clean}"), size=14, bold=True)
                i = next_idx + 1
                continue
            else:
                p = doc.add_paragraph(style="Heading 1")
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(16)
                style_run(p.add_run(heading_txt), size=14, bold=True)
                i += 1
                continue

        if stripped.startswith("## "):
            heading_txt = stripped[3:].strip()
            if is_appendices:
                want_land = _leads_directly_to_wide_table(lines, i + 1)
                if seen_first_appendix:
                    ensure_orientation(want_land, force_break_if_same=True)
                else:
                    ensure_orientation(want_land)
                seen_first_appendix = True
                p = doc.add_paragraph(style="Heading 2")
                p.alignment = WD_ALIGN_PARAGRAPH.LEFT
                p.paragraph_format.space_before = Pt(6)
                p.paragraph_format.space_after = Pt(10)
                emit_rich_text(p, heading_txt, size=12, base_bold=True)
            else:
                ensure_orientation(False)
                p = doc.add_paragraph(style="Heading 2")
                emit_rich_text(p, heading_txt, size=12, base_bold=True)
            i += 1
            continue

        if stripped.startswith("### "):
            heading_txt = stripped[4:].strip()
            if _leads_directly_to_wide_table(lines, i + 1):
                ensure_orientation(True)
            else:
                ensure_orientation(False)
            p = doc.add_paragraph(style="Heading 2" if not is_appendices else "Heading 3")
            p.paragraph_format.space_before = Pt(12 if not currently_landscape else 4)
            p.paragraph_format.space_after = Pt(6)
            p.paragraph_format.line_spacing = 1.5
            p.paragraph_format.keep_with_next = True
            emit_rich_text(p, heading_txt, size=12, base_bold=True)
            i += 1
            continue

        if stripped.startswith("#### "):
            ensure_orientation(False)
            heading_txt = stripped[5:].strip()
            p = doc.add_paragraph(style="Heading 3")
            p.paragraph_format.space_before = Pt(10)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.line_spacing = 1.5
            p.paragraph_format.keep_with_next = True
            emit_rich_text(p, heading_txt, size=12, base_bold=True)
            i += 1
            continue

        # 4. Table caption
        if re.match(r"^\*\*Table\s+[A0-9]+\.\d+:", stripped):
            pending_table_caption = stripped
            i += 1
            continue

        # 5. Markdown table
        if stripped.startswith("|"):
            tbl_lines = []
            while i < n and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i])
                i += 1
            note_txt = None
            j = i
            while j < n and not lines[j].strip():
                j += 1
            if j < n and lines[j].strip().startswith("*Note."):
                note_txt = lines[j].strip()
                i = j + 1

            headers, _, _ = parse_md_table(tbl_lines)
            wide = len(headers) >= WIDE_TABLE_MIN_COLS
            if wide:
                ensure_orientation(True)
                add_apa_table(doc, pending_table_caption, tbl_lines, note_txt, in_landscape=True, font_size=10.0)
                k = i
                while k < n and not lines[k].strip():
                    k += 1
                if k < n and re.match(r"^\*\*Table\s+[A0-9]+\.\d+:", lines[k].strip()) and _leads_directly_to_wide_table(lines, k):
                    doc.add_page_break()
            else:
                ensure_orientation(False)
                add_apa_table(doc, pending_table_caption, tbl_lines, note_txt, in_landscape=False, font_size=10.0)
            pending_table_caption = None
            continue

        # 6. Embedded figure
        m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", stripped)
        if m_img:
            ensure_orientation(False)
            img_rel = m_img.group(2)
            i += 1
            cap_txt = None
            j = i
            while j < n and not lines[j].strip():
                j += 1
            if j < n and re.match(r"^\*Figure\s+\d+\.\d+:", lines[j].strip()):
                cap_txt = lines[j].strip()
                i = j + 1
            add_figure_block(doc, img_rel, cap_txt)
            continue

        # 7. References entries (APA 7th hanging indent 0.5 in, double-spaced)
        if is_references:
            ensure_orientation(False)
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            p.paragraph_format.line_spacing = 2.0
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.left_indent = Inches(0.5)
            p.paragraph_format.first_line_indent = Inches(-0.5)
            emit_rich_text(p, stripped, size=12)
            i += 1
            continue

        # 8. Numbered list item
        m_num = re.match(r"^(\d+\.)\s+(.*)$", stripped)
        if m_num:
            ensure_orientation(False)
            p = doc.add_paragraph()
            # Prevent ugly justification rivers when list item holds an unbroken DNA/protein string
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT if has_long_unbroken_token(m_num.group(2)) else WD_ALIGN_PARAGRAPH.JUSTIFY
            p.paragraph_format.line_spacing = 2.0 if not is_appendices else 1.5
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.left_indent = Inches(0.40)
            p.paragraph_format.first_line_indent = Inches(-0.28)
            style_run(p.add_run(m_num.group(1) + " "), size=12, bold=True)
            emit_rich_text(p, m_num.group(2), size=12)
            i += 1
            continue

        # 9. Bullet list item
        m_bul = re.match(r"^[-*]\s+(.*)$", stripped)
        if m_bul:
            ensure_orientation(False)
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT if has_long_unbroken_token(m_bul.group(1)) else WD_ALIGN_PARAGRAPH.JUSTIFY
            p.paragraph_format.line_spacing = 2.0 if not is_appendices else 1.5
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.left_indent = Inches(0.35)
            p.paragraph_format.first_line_indent = Inches(-0.20)
            style_run(p.add_run("• "), size=12, bold=True)
            emit_rich_text(p, m_bul.group(1), size=12)
            i += 1
            continue

        # 10. Normal body paragraph
        ensure_orientation(False)
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT if has_long_unbroken_token(stripped) else WD_ALIGN_PARAGRAPH.JUSTIFY
        p.paragraph_format.line_spacing = 2.0
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(6)
        emit_rich_text(p, stripped, size=12)
        i += 1

    if currently_landscape:
        switch_section_orientation(doc, landscape=False)


# ---------------------------------------------------------------------------
# Two-pass PDF page-number extractor for exact live TOC / LOF / LOT
# ---------------------------------------------------------------------------

def extract_exact_page_map(docx_path: Path) -> Dict[str, str]:
    """Convert draft .docx to PDF via LibreOffice and extract exact Roman/Arabic page labels."""
    if not Path(SOFFICE).exists():
        return {}
    try:
        import pymupdf
    except ImportError:
        return {}

    with tempfile.TemporaryDirectory() as tmpd:
        subprocess.run(
            [SOFFICE, "--headless", "--convert-to", "pdf", "--outdir", tmpd, str(docx_path)],
            capture_output=True,
            text=True,
            check=True,
        )
        pdf_path = Path(tmpd) / (docx_path.stem + ".pdf")
        pdf = pymupdf.open(str(pdf_path))

        # Read rendered footer page label from bottom band of each page
        page_texts: List[Tuple[str, str]] = []
        for idx, page in enumerate(pdf):
            rect = page.rect
            full_txt = page.get_text("text")
            # Footer sits in bottom 10% of page
            foot_clip = pymupdf.Rect(0, rect.height * 0.89, rect.width, rect.height)
            foot_txt = page.get_text("text", clip=foot_clip).strip()
            m_pg = re.search(r"\b([ivxlcdm]+|\d+)\b", foot_txt)
            pg_lbl = m_pg.group(1) if m_pg else ""
            # Normalize whitespace for substring matching
            norm_txt = re.sub(r"\s+", " ", full_txt)
            page_texts.append((pg_lbl, norm_txt))

        pmap: Dict[str, str] = {}
        # Locate prelim headings (match first occurrence on Roman pages, skipping TOC/LOF/LOT pages after themselves)
        prelim_keys = [
            "DECLARATION",
            "ABSTRACT",
            "DEDICATION",
            "ACKNOWLEDGEMENT",
            "TABLE OF CONTENTS",
            "LIST OF FIGURES",
            "LIST OF TABLES",
            "LIST OF ABBREVIATIONS",
        ]
        toc_end_idx = 0
        for p_idx, (pg_lbl, ntxt) in enumerate(page_texts):
            if p_idx == 0:
                continue
            for pk in prelim_keys:
                if f"H:{pk}" not in pmap and ntxt.startswith(pk) or (f"H:{pk}" not in pmap and f"{pg_lbl} {pk}" in ntxt[:60]):
                    pmap[f"H:{pk}"] = pg_lbl
            # Also handle clean match at top of page (clip top 18%)
            top_clip = pymupdf.Rect(0, 0, pdf[p_idx].rect.width, pdf[p_idx].rect.height * 0.22)
            top_txt = re.sub(r"\s+", " ", pdf[p_idx].get_text("text", clip=top_clip)).strip()
            for pk in prelim_keys:
                if f"H:{pk}" not in pmap and top_txt.startswith(pk):
                    pmap[f"H:{pk}"] = pg_lbl
            if pg_lbl == "1":
                toc_end_idx = p_idx
                break

        # Locate all body/reference/appendix headings, figures, and tables starting from Arabic page 1!
        toc_items = collect_toc_items()
        body_pages = page_texts[toc_end_idx:]

        for _, _, lookup_key in toc_items:
            if f"H:{lookup_key}" in pmap:
                continue
            target = re.sub(r"\s+", " ", lookup_key).strip()
            # Match prefix (first 38 chars) to remain resilient across line wraps
            probe = target[: min(42, len(target))]
            for pg_lbl, ntxt in body_pages:
                if probe in ntxt:
                    pmap[f"H:{lookup_key}"] = pg_lbl
                    break

        for fig_no in ["Figure 4.1", "Figure 4.2", "Figure 4.3", "Figure 4.4", "Figure 4.5"]:
            for pg_lbl, ntxt in body_pages:
                if f"{fig_no}:" in ntxt:
                    pmap[f"F:{fig_no}"] = pg_lbl
                    break

        for tbl_no in [
            "Table 2.1", "Table 2.2", "Table 3.1", "Table 3.2",
            "Table 4.1", "Table 4.2", "Table 4.3", "Table 4.4", "Table 4.5", "Table 4.6",
            "Table A1.1", "Table A2.1",
        ]:
            for pg_lbl, ntxt in body_pages:
                if f"{tbl_no}:" in ntxt:
                    pmap[f"T:{tbl_no}"] = pg_lbl
                    break

        return pmap


def _render_main_once(page_map: Optional[Dict[str, str]] = None) -> None:
    doc = Document()
    configure_base_styles(doc)
    enable_update_fields_on_open(doc)

    build_title_page(doc)
    build_preliminary_pages(doc, page_map=page_map)

    chapters = [
        ("01_chapter1_introduction.md", 1, True, False, False),
        ("02_chapter2_literature_review.md", 2, False, False, False),
        ("03_chapter3_materials_and_methods.md", 3, False, False, False),
        ("04_chapter4_results.md", 4, False, False, False),
        ("05_chapter5_discussion.md", 5, False, False, False),
        ("06_chapter6_conclusions.md", 6, False, False, False),
        ("07_references.md", 0, False, True, False),
        ("08_appendices.md", 0, False, False, True),
    ]
    for fname, ch_num, is_first, is_ref, is_app in chapters:
        eq_counter = [0]
        render_markdown_chapter(
            doc,
            CHAPTERS_DIR / fname,
            eq_counter=eq_counter,
            chapter_num_for_eq=ch_num,
            first_body_chapter=is_first,
            is_references=is_ref,
            is_appendices=is_app,
        )

    doc.save(str(MAIN_DOCX))


def build_main_dissertation() -> None:
    # Two-pass convergence for 100% exact TOC / LOF / LOT page numbers
    _render_main_once(page_map=None)
    pmap = extract_exact_page_map(MAIN_DOCX)
    if pmap:
        _render_main_once(page_map=pmap)
        pmap2 = extract_exact_page_map(MAIN_DOCX)
        if pmap2 != pmap:
            _render_main_once(page_map=pmap2)
            pmap = pmap2
        missing = [k for k, v in pmap.items() if v == "—"]
        print(f"TOC/LOF/LOT live page map synchronized: {len(pmap)} entries (unresolved={len(missing)})")
    print(f"Built main dissertation: {MAIN_DOCX} ({MAIN_DOCX.stat().st_size:,} bytes)")


def build_standalone_abstract() -> None:
    sa_text = (CHAPTERS_DIR / "00_abstract_standalone.md").read_text(encoding="utf-8")
    abs_body = re.search(r"## ABSTRACT\n\n(.*)", sa_text, re.S).group(1).strip()

    doc = Document()
    configure_base_styles(doc)
    sec = doc.sections[0]
    set_a4_margins(sec, landscape=False)
    add_centered_page_number_footer(sec, suppress=False)
    set_page_number_format(sec, fmt="decimal", start=1)

    if UG_LOGO.exists():
        p_logo = doc.add_paragraph()
        p_logo.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_logo.paragraph_format.space_before = Pt(0)
        p_logo.paragraph_format.space_after = Pt(6)
        p_logo.paragraph_format.line_spacing = 1.0
        p_logo.add_run().add_picture(str(UG_LOGO), width=Inches(0.85))

    meta_lines = [
        ("TITLE: ", "Machine Learning–Guided Antibody Sequence Design Targeting the PfRH5 Subunit of the Malaria PCRCR Complex"),
        ("CANDIDATE: ", "Redeemer Salami Okekale (22495746)"),
        ("SUPERVISORS: ", "Prof. Peter Kojo Quashie; Dr. Henrietta Esi Mensah-Brown"),
    ]
    for lbl, val in meta_lines:
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT
        p.paragraph_format.line_spacing = 1.35
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(2)
        style_run(p.add_run(lbl), size=12, bold=True)
        style_run(p.add_run(val), size=12, bold=False)

    p_hdr = doc.add_paragraph()
    p_hdr.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_hdr.paragraph_format.space_before = Pt(8)
    p_hdr.paragraph_format.space_after = Pt(8)
    p_hdr.paragraph_format.line_spacing = 1.2
    style_run(p_hdr.add_run("ABSTRACT"), size=14, bold=True)

    for para_txt in [b.strip() for b in abs_body.split("\n\n") if b.strip()]:
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        p.paragraph_format.line_spacing = 2.0
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(4)
        emit_rich_text(p, para_txt, size=12)

    doc.save(str(ABSTRACT_DOCX))
    print(f"Built standalone abstract: {ABSTRACT_DOCX} ({ABSTRACT_DOCX.stat().st_size:,} bytes)")


if __name__ == "__main__":
    build_main_dissertation()
    build_standalone_abstract()
