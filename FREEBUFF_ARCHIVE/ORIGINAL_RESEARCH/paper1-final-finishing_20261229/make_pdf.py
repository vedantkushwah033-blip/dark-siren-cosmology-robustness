"""Generate FINAL_MANUSCRIPT.pdf from FINAL_MANUSCRIPT.md using fpdf2."""
from __future__ import annotations
import re, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.dirname(HERE)
# manuscript source: finishing dir has its own copy? Use the publication package's manuscript.
SRC = os.path.join(HERE, "FINAL_MANUSCRIPT.md")
OUT = os.path.join(HERE, "FINAL_MANUSCRIPT.pdf")

from fpdf import FPDF

class PDF(FPDF):
    def header(self):
        if self.page_no() > 1:
            self.set_font("Helvetica", "I", 8)
            self.cell(0, 8, "Finite Galaxy-Catalogue Uncertainty in Dark-Siren Cosmology", align="C")
            self.ln(10)
    def footer(self):
        self.set_y(-12)
        self.set_font("Helvetica", "I", 8)
        self.cell(0, 10, f"Page {self.page_no()}", align="C")

pdf = PDF(orientation="P", unit="mm", format="A4")
pdf.set_auto_page_break(auto=True, margin=18)
pdf.add_page()
pdf.set_margins(20, 20, 20)

def write_text(text, size=10.5, bold=False, italic=False, align="L", space_after=3):
    pdf.set_font("Helvetica", "B" if bold else ("I" if italic else ""), size)
    pdf.multi_cell(0, 5.5, text, align=align)
    pdf.ln(space_after - 2)

def write_heading(text, size, space_before=8):
    pdf.ln(space_before)
    pdf.set_font("Helvetica", "B", size)
    pdf.multi_cell(0, 7, text)
    pdf.ln(2)

def write_bullet(text):
    pdf.set_font("Helvetica", "", 10.5)
    pdf.cell(5, 5.5, "-")
    pdf.multi_cell(0, 5.5, text)
    pdf.ln(1)

def write_table(rows):
    if not rows:
        return
    ncol = len(rows[0])
    width = (pdf.w - 40) / ncol
    pdf.set_font("Helvetica", "B", 8.5)
    for i, row in enumerate(rows):
        if i == 0:
            pdf.set_font("Helvetica", "B", 8.5)
        else:
            pdf.set_font("Helvetica", "", 8.5)
        for cell in row:
            pdf.cell(width, 6, str(cell)[:40], border=1)
        pdf.ln()
    pdf.ln(3)

# Parse markdown
with open(SRC, encoding="utf-8") as fh:
    lines = fh.read().split("\n")

i = 0
table_buf = []
in_code = False
in_table = False

def flush_table():
    global table_buf
    if table_buf:
        rows = []
        for t in table_buf:
            if re.match(r"^\|[-\s|:]+$", t):
                continue
            cells = [c.strip() for c in t.strip().strip("|").split("|")]
            rows.append(cells)
        write_table(rows)
        table_buf = []

while i < len(lines):
    line = lines[i]
    # code fence
    if line.strip().startswith("```"):
        in_code = not in_code
        i += 1
        continue
    if in_code:
        pdf.set_font("Courier", "", 8.5)
        pdf.multi_cell(0, 4.5, line)
        i += 1
        continue
    # table
    if line.strip().startswith("|"):
        table_buf.append(line)
        in_table = True
        i += 1
        continue
    else:
        if in_table:
            flush_table()
            in_table = False
    # headings
    m = re.match(r"^(#{1,3})\s+(.*)", line)
    if m:
        level = len(m.group(1))
        text = m.group(2).strip()
        if level == 1:
            write_heading(text, 16, space_before=4)
        elif level == 2:
            write_heading(text, 13, space_before=6)
        else:
            write_heading(text, 11, space_before=4)
        i += 1
        continue
    # bullet
    if re.match(r"^\s*[-*]\s+", line):
        write_bullet(re.sub(r"^\s*[-*]\s+", "", line))
        i += 1
        continue
    # numbered list
    if re.match(r"^\s*\d+\.\s+", line):
        write_bullet(re.sub(r"^\s*\d+\.\s+", "", line))
        i += 1
        continue
    # blank
    if line.strip() == "":
        pdf.ln(2)
        i += 1
        continue
    # paragraph
    write_text(line, size=10.5)
    i += 1

if in_table:
    flush_table()

pdf.output(OUT)
print("WROTE", OUT, "pages:", pdf.page_no())
