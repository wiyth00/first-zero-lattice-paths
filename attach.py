"""Add supplementary files to the compiled article. Requires PyMuPDF."""
from pathlib import Path
import fitz
base = Path(__file__).resolve().parent
paper = base / 'Taylor-FirstZero.pdf'
files = ['verify.py','coefficients.py','results.txt']
with fitz.open(paper) as pdf:
    for name in files:
        if name in pdf.embfile_names():
            pdf.embfile_del(name)
        pdf.embfile_add(name,(base/name).read_bytes(),filename=name,desc=name)
    temp=paper.with_suffix('.tmp.pdf')
    pdf.save(temp,deflate=True,garbage=3)
with fitz.open(temp) as check:
    for name in files:
        assert check.embfile_get(name)==(base/name).read_bytes()
temp.replace(paper)
