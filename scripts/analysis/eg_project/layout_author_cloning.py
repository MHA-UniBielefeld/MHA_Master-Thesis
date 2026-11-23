"""Arrange author-supplied PowerPoint PDF vectors and unchanged labelled blot."""
from pathlib import Path
import os, io, json, hashlib, copy
import numpy as np
import pypdfium2 as pdfium
from pypdf import PdfReader, PdfWriter, PageObject, Transformation
from pypdf.generic import RectangleObject
from reportlab.pdfgen import canvas
from reportlab.lib.utils import ImageReader
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
SOURCE = Path(os.environ['TEMP'])/'cloning_corrected_review/padded_export.pdf'
OUT = ROOT/'output/pdf'
reader = PdfReader(SOURCE)
rendered = pdfium.PdfDocument(str(SOURCE))
MM = 72/25.4
W = 180*MM
bounds = []
for i, page in enumerate(rendered):
    a = np.asarray(page.render(scale=2).to_pil().convert('RGB'))
    ys, xs = np.where(np.min(a,axis=2)<225)
    bounds.append((max(0,(xs.min()-5)/2), max(0,(ys.min()-5)/2),
                   min(page.get_width(),(xs.max()+6)/2), min(page.get_height(),(ys.max()+6)/2)))
# Exclude a helper-line fragment outside the original left slide edge.
bounds[1] = (90.0, *bounds[1][1:])

def size(i, width):
    x0,y0,x1,y1 = bounds[i]
    return width*(y1-y0)/(x1-x0)

def place(target, i, x, top, width, height):
    source = copy.copy(reader.pages[i])
    x0,y0,x1,y1 = bounds[i]
    ph=float(source.mediabox.height)
    source.trimbox=RectangleObject((x0,ph-y1,x1,ph-y0))
    source.cropbox=RectangleObject((x0,ph-y1,x1,ph-y0))
    s=width/(x1-x0)
    tx=x-s*x0; ty=height-top-s*(ph-y0)
    target.merge_transformed_page(source,Transformation((s,0,0,s,tx,ty)))

def overlay(target, height, labels, image=None, extra=None):
    b=io.BytesIO(); c=canvas.Canvas(b,pagesize=(W,height))
    c.setFont('Helvetica-Bold',11)
    for text,x,top in labels:c.drawString(x,height-top,text)
    if image:
        path,x,top,width=image
        iw,ih=Image.open(path).size; h=width*ih/iw
        c.drawImage(str(path),x,height-top-h,width=width,height=h)
    if extra: extra(c, height)
    c.save();b.seek(0);target.merge_page(PdfReader(b).pages[0])

def save(page,name):
    path=OUT/(name+'.pdf'); writer=PdfWriter();writer.add_page(page)
    writer.add_metadata({'/Title':name,'/Creator':'Author PowerPoint artwork; lossless vector layout'})
    with path.open('wb') as f:writer.write(f)
    doc=pdfium.PdfDocument(str(path))
    doc[0].render(scale=3).to_pil().save(OUT/(name+'.png'))
    print(path)

margin=2*MM; usable=W-2*margin
h1=size(0,usable);h2=size(1,usable);hl=size(2,usable)
height=8*MM+h1+8*MM+h2+6*MM+hl+17*MM
p=PageObject.create_blank_page(width=W,height=height)
place(p,0,margin,8*MM,usable,height)
place(p,1,margin,16*MM+h1,usable,height)
place(p,2,margin,22*MM+h1+h2,usable,height)
def cloning_notes(c,H):
    c.setFont('Helvetica',9)
    c.drawString(9*MM,H-5*MM,'Assembly of aldA-fucO')
    c.drawString(9*MM,H-13*MM-h1,'TEV insertion and transfer to pDM310')
    y=10*MM
    c.setFillColorRGB(.75,.75,.75);c.rect(2*MM,y-1*MM,7*MM,3*MM,fill=1,stroke=0)
    c.saveState();path=c.beginPath();path.rect(2*MM,y-1*MM,7*MM,3*MM);c.clipPath(path,stroke=0)
    c.setStrokeColorRGB(.2,.2,.2);c.setLineWidth(.7)
    for x in range(-1,11,2):c.line(x*MM,y-1*MM,(x+3)*MM,y+2*MM)
    c.restoreState();c.setFillColorRGB(0,0,0);c.setFont('Helvetica',8)
    c.drawString(11*MM,y-.3*MM,'Partial feature')
    c.setStrokeColorRGB(1,0,0);c.setLineWidth(.7);c.ellipse(47*MM,y-1*MM,55*MM,y+2*MM)
    c.setFillColorRGB(0,0,0);c.drawString(58*MM,y-.3*MM,'Homologous regions for seamless cloning')
    c.setFont('Helvetica',7.5);c.drawString(2*MM,2*MM,'Schematics are not drawn to scale.')
overlay(p,height,[('A',margin,5*MM),('B',margin,13*MM+h1)],extra=cloning_notes)
save(p,'Klonierschema_final')

hc=size(3,usable); blot=ROOT/'figures/eg/gels/Western_Blot-labelled.png'
iw,ih=Image.open(blot).size; bw=82*MM; bh=bw*ih/iw
height=8*MM+hc+13*MM+bh+9*MM
p=PageObject.create_blank_page(width=W,height=height)
place(p,3,margin,8*MM,usable,height)
def blot_notes(c,H):
    c.setFont('Helvetica',9)
    c.drawString(9*MM,H-5*MM,'Expression cassette')
    c.drawString(9*MM,H-16*MM-hc,'Anti-2A immunoblot')
    c.setFont('Helvetica-Oblique',8)
    c.drawString(116*MM,H-(21*MM+hc)-bh*.26,'Candidate assignments')
    c.setFont('Helvetica',7.5)
    c.drawString(116*MM,H-(21*MM+hc)-bh*.26-11,'Predicted molecular masses')
    c.setStrokeColorRGB(.3,.3,.3);c.setFillColorRGB(0,0,0);c.setLineWidth(.6)
    for pix,lines in [(177,['AldA-2A: 55.8 kDa']),(240,['FucO-2A: 44.0 kDa']),(310,['VenusN-2A: 29.0 kDa /','TEV-2A: 31.1 kDa'])]:
        y=H-(21*MM+hc)-bh*pix/ih
        c.line(108*MM,y,114*MM,y)
        c.setFont('Helvetica',8.5)
        for j,line in enumerate(lines):c.drawString(116*MM,y-2.5-j*10,line)
    c.setFont('Helvetica',7.5)
    c.drawString(2*MM,2*MM,'Cassette not to scale. Yellow: TEV cleavage site; brown: 2A; pink: TEV peptidase.')
overlay(p,height,[('A',margin,5*MM),('B',margin,16*MM+hc)],
        (blot,25*MM,21*MM+hc,bw),extra=blot_notes)
save(p,'Expressionskassette_Westernblot')

provenance={'source_pptx':'E:/Nextcloud-Speicher/Master/Masterarbeit/Klonierschema_Matthes_korr.pptx',
 'source_pdf_sha256':hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
 'blot_sha256':hashlib.sha256(blot.read_bytes()).hexdigest(),
 'source_crop_bounds_top_left_points':bounds,
 'operations':'Native PowerPoint PDF export with enlarged temporary slide canvas; whitespace clipping, proportional placement, panel titles, symbol legend and candidate blot assignments outside original image. No image generation, no blot intensity changes or lane splicing.',
 'scale':'All schemes are not to scale. Brown: 2A; yellow: TEV cleavage site; pink: TEV peptidase. ApaLI intentionally omitted from overview per user.'}
(ROOT/'analysis/eg_project/output/author_cloning_layout.json').write_text(json.dumps(provenance,indent=2),encoding='utf-8')
