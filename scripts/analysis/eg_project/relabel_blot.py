"""Replace only the parental-strain label in the white margin of the figure.

The archived vector composition and embedded blot pixels remain unchanged.
Coordinates refer to the inspected 510.24-pt-wide original PDF. No image data
or lanes are painted over; the label is outside the blot rectangle.
"""
from pathlib import Path
import io
from pypdf import PdfReader, PdfWriter
from reportlab.pdfgen import canvas

root=Path(__file__).resolve().parents[2]
source=root/'output/pdf/Expressionskassette_Westernblot.pdf'
reader=PdfReader(source);page=reader.pages[0]
w,h=float(page.mediabox.width),float(page.mediabox.height)
assert abs(w-510.236)<.1
buffer=io.BytesIO();c=canvas.Canvas(buffer,pagesize=(w,h))
c.setFillColorRGB(1,1,1);c.rect(134,h-123,24,20,fill=1,stroke=0)
c.saveState();c.translate(143,h-121);c.rotate(45)
c.setFillColorRGB(0,0,0);c.setFont('Helvetica',8.5);c.drawString(0,0,'AX2');c.restoreState()
c.save();buffer.seek(0);page.merge_page(PdfReader(buffer).pages[0])
writer=PdfWriter();writer.add_page(page)
with (root/'figures/eg/cassette_blot_author.pdf').open('wb') as f:writer.write(f)
print('Updated parental-strain label outside blot image; original retained.')
