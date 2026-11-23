"""Reproducible vector concept sketches; no experimental image or result is simulated."""
from pathlib import Path
import math
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, Color, white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

OUT = Path('figures/introduction')
OUT.mkdir(parents=True, exist_ok=True)
pdfmetrics.registerFont(TTFont('Arial', 'C:/Windows/Fonts/arial.ttf'))
pdfmetrics.registerFont(TTFont('ArialB', 'C:/Windows/Fonts/arialbd.ttf'))
INK = HexColor('#25353e')
TEAL = HexColor('#247b83')
GREEN = HexColor('#1b9e77')
ORANGE = HexColor('#d95f02')
PURPLE = HexColor('#7570b3')
PALE = HexColor('#edf3f5')
GREY = HexColor('#657680')
W = 454

def text(c,x,y,s,size=9,bold=False,color=INK,align='center'):
    c.setFillColor(color); c.setFont('ArialB' if bold else 'Arial',size)
    getattr(c, {'center':'drawCentredString','left':'drawString','right':'drawRightString'}[align])(x,y,s)

def lines(c,x,y,ss,size=9,bold=False,color=INK,leading=12):
    for i,s in enumerate(ss): text(c,x,y-i*leading,s,size,bold,color)

def arrow(c,x1,y1,x2,y2,color=INK,dashed=False):
    c.setStrokeColor(color); c.setFillColor(color); c.setLineWidth(1.2)
    c.setDash(3,3) if dashed else c.setDash()
    c.line(x1,y1,x2,y2); c.setDash()
    a=math.atan2(y2-y1,x2-x1); p=c.beginPath(); p.moveTo(x2,y2)
    for da in [2.65,-2.65]: p.lineTo(x2+5*math.cos(a+da),y2+5*math.sin(a+da))
    p.close(); c.drawPath(p,stroke=0,fill=1)

def box(c,x,y,w,h,ss,color=TEAL,size=9):
    c.setStrokeColor(color); c.setFillColor(PALE); c.setLineWidth(.9)
    c.roundRect(x,y,w,h,5,stroke=1,fill=1)
    lines(c,x+w/2,y+h/2+(len(ss)-1)*6-3,ss,size)

def start(name,h):
    c=canvas.Canvas(str(OUT/name),pagesize=(W,h))
    c.setTitle(name.replace('_',' ').replace('.pdf',''))
    text(c,W-4,h-12,'CONCEPT SKETCH',7,color=GREY,align='right')
    return c

def pathway():
    c=start('pet_eg_pathways_sketch.pdf',318)
    text(c,6,299,'A  Hydrolytic reference system',11,True,align='left')
    box(c,8,245,86,32,['PET polymer'])
    arrow(c,100,261,210,261,TEAL)
    lines(c,155,279,['PETase + water'],8,color=TEAL)
    box(c,217,238,229,46,['Soluble product mixture','mainly MHET; also BHET and TPA'])
    text(c,228,220,'Product distribution depends on enzyme and conditions.',8,color=GREY)
    box(c,8,163,85,30,['BHET'])
    arrow(c,98,178,169,178,TEAL)
    lines(c,133,204,['PETase','+ water'],8,color=TEAL,leading=10)
    box(c,177,163,101,30,['MHET'])
    arrow(c,283,178,350,178,ORANGE)
    lines(c,316,204,['MHETase','+ water'],8,color=ORANGE,leading=10)
    box(c,357,163,89,30,['TPA'],ORANGE)
    text(c,133,151,'+ EG released',8,color=TEAL)
    text(c,316,151,'+ EG released',8,color=ORANGE)
    c.setStrokeColor(HexColor('#ced9dc')); c.line(8,131,446,131)
    text(c,6,111,'B  EG-conversion module targeted in this thesis',11,True,align='left')
    box(c,8,52,87,32,['EG'],GREEN)
    arrow(c,100,68,168,68,GREEN); text(c,134,91,'FucO',9,True,GREEN)
    box(c,175,52,105,32,['Glycolaldehyde'],GREEN)
    arrow(c,285,68,351,68,GREEN); text(c,318,91,'AldA',9,True,GREEN)
    box(c,358,52,88,32,['Glycolate'],GREEN)
    text(c,134,37,'NAD+ → NADH',8,color=GREEN)
    text(c,318,37,'NAD+ → NADH',8,color=GREEN)
    text(c,227,15,'Panel A: bacterial reference. Panel B: intended heterologous function.',8,color=GREY)
    c.save()

def particle_fate():
    c=start('particle_processing_sketch.pdf',245)
    text(c,6,225,'Particle processing in D. discoideum',11,True,align='left')
    c.setFillColor(Color(.95,.97,.97)); c.setStrokeColor(HexColor('#a8b8be'))
    c.roundRect(65,87,325,113,35,stroke=1,fill=1)
    text(c,222,183,'INTRACELLULAR COMPARTMENTS',7,color=GREY)
    xs=[25,116,226,337,426]; yy=143
    for x in xs:
        if x not in [25,426]:
            c.setFillColor(white); c.setStrokeColor(TEAL if x!=226 else ORANGE)
            c.circle(x,yy,27,stroke=1,fill=1)
        c.setFillColor(PURPLE); c.setStrokeColor(PURPLE); c.circle(x,yy,6,stroke=1,fill=1)
    for x1,x2 in [(35,83),(146,192),(256,303),(368,414)]: arrow(c,x1,yy,x2,yy)
    lines(c,25,112,['External','particle'],8)
    lines(c,116,105,['Phagosome','formation'],8)
    lines(c,226,105,['Acidification and','lysosomal processing'],8)
    lines(c,337,105,['Neutral','postlysosome'],8)
    lines(c,426,112,['Release of','residual cargo'],8)
    lines(c,227,72,['V-ATPase acidifies compartments; WASH promotes pump retrieval','and neutralisation before exocytosis.'],8,color=GREY,leading=11)
    c.setStrokeColor(ORANGE); c.setDash(3,3)
    c.roundRect(93,21,268,22,4,stroke=1,fill=0); c.setDash()
    text(c,227,28,'PET ester cleavage during processing?',9,True,ORANGE)
    text(c,227,12,'Open hypothesis; the diagram does not establish PET hydrolysis.',8,color=GREY)
    c.save()

def cells(c,x,y,mode):
    coords=[(22,20,9,7),(58,23,8,11),(87,22,10,7),(25,58,10,8),(61,55,9,7),(88,59,8,10)]
    c.setFillColor(HexColor('#f3f4f5')); c.setStrokeColor(HexColor('#bdc8cd')); c.rect(x,y,112,82,stroke=1,fill=1)
    for j,(cx,cy,rx,ry) in enumerate(coords):
        c.setFillColor(HexColor('#c2c7ca')); c.setStrokeColor(HexColor('#7d898e'))
        c.ellipse(x+cx-rx,y+cy-ry,x+cx+rx,y+cy+ry,stroke=1,fill=1)
        if mode=='detect':
            c.setStrokeColor(TEAL); c.setLineWidth(1.4); c.line(x+cx-4,y+cy,x+cx+4,y+cy); c.line(x+cx,y+cy-4,x+cx,y+cy+4)
        if mode=='segment':
            c.setStrokeColor([TEAL,ORANGE,PURPLE][j%3]); c.setLineWidth(1.5)
            c.ellipse(x+cx-rx-1,y+cy-ry-1,x+cx+rx+1,y+cy+ry+1,stroke=1,fill=0)
    c.setLineWidth(1)

def imaging():
    c=start('image_learning_sketch.pdf',358)
    text(c,6,338,'A  Image channels and analysis outputs',11,True,align='left')
    text(c,112,313,'Fluorescence: particles',9,True)
    c.setFillColor(HexColor('#25353e')); c.rect(56,219,112,82,stroke=0,fill=1)
    c.setFillColor(GREEN)
    for px,py,pr in [(16,19,3),(43,35,4),(83,20,2),(28,61,3),(76,59,5)]:
        c.circle(56+px,219+py,pr,stroke=0,fill=1)
    text(c,342,313,'Phase contrast: cells',9,True)
    cells(c,286,219,'segment')
    lines(c,112,204,['Thresholded regions / area','LoG spot detection'],8)
    lines(c,342,204,['Cell masks → cell count','Direct count regression'],8)
    text(c,227,169,'Schematic images and outputs; no experimental data.',7.5,color=GREY)
    c.setStrokeColor(HexColor('#ced9dc')); c.line(8,156,446,156)
    text(c,6,139,'B  Learning and evaluating a counting model',11,True,align='left')
    box(c,8,84,116,34,['Training images','+ manual counts'])
    arrow(c,129,101,163,101)
    box(c,169,84,116,34,['Adjust trainable','model parameters'],GREEN)
    arrow(c,290,101,324,101)
    box(c,330,84,116,34,['Held-out images','predict and compare'])
    text(c,227,69,'Validation data guide model choice; test data assess generalisation.',7.7,color=GREY)
    box(c,8,13,208,39,['Frozen features','pretrained encoder unchanged; fit output'],PURPLE,8)
    box(c,237,13,209,39,['Fine-tuning','adapt selected encoder layers + output'],GREEN,8)
    c.save()

if __name__=='__main__':
    pathway(); particle_fate(); imaging()
    print('Created three vector concept sketches in',OUT)
