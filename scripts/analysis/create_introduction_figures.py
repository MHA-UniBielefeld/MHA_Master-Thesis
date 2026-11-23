"""Original vector teaching figures for the thesis introduction; no measured data."""
from pathlib import Path
import math
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor, white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
OUT=Path('figures/introduction'); OUT.mkdir(parents=True,exist_ok=True)
for name,file in [('A','arial.ttf'),('AB','arialbd.ttf')]:
    pdfmetrics.registerFont(TTFont(name,'C:/Windows/Fonts/'+file))
INK=HexColor('#24343d'); GREY=HexColor('#62717b'); TEAL=HexColor('#1b9e77'); PURPLE=HexColor('#7570b3'); ORANGE=HexColor('#d95f02'); PALE=HexColor('#f2f5f6')
W=454

def txt(c,x,y,s,size=9,bold=False,color=INK,align='center'):
    font='AB' if bold else 'A';c.setFillColor(color)
    runs=[('2',size*.7,-size*.22) if ch=='₂' else ('+',size*.7,size*.35) if ch=='⁺' else (ch,size,0) for ch in s]
    width=sum(pdfmetrics.stringWidth(ch,font,sz) for ch,sz,dy in runs)
    xx=x-width/2 if align=='center' else x-width if align=='right' else x
    for ch,sz,dy in runs:
        c.setFont(font,sz);c.drawString(xx,y+dy,ch);xx+=pdfmetrics.stringWidth(ch,font,sz)
def lines(c,x,y,ss,size=9,bold=False,color=INK,leading=12):
    for i,s in enumerate(ss):txt(c,x,y-i*leading,s,size,bold,color)
def line(c,x1,y1,x2,y2,color=INK,width=1):
    c.setStrokeColor(color);c.setLineWidth(width);c.line(x1,y1,x2,y2)
def arrow(c,x1,y1,x2,y2,color=INK,dashed=False):
    c.setDash(3,2) if dashed else c.setDash()
    line(c,x1,y1,x2,y2,color);c.setDash()
    a=math.atan2(y2-y1,x2-x1);p=c.beginPath();p.moveTo(x2,y2)
    for da in [2.65,-2.65]:p.lineTo(x2+4*math.cos(a+da),y2+4*math.sin(a+da))
    p.close();c.setFillColor(color);c.drawPath(p,fill=1,stroke=0)
def box(c,x,y,w,h,ss,color=TEAL,size=9):
    c.setStrokeColor(color);c.setLineWidth(.8);c.setFillColor(PALE);c.roundRect(x,y,w,h,4,fill=1,stroke=1)
    lines(c,x+w/2,y+h/2+(len(ss)-1)*6-3,ss,size)
def start(name,h):
    c=canvas.Canvas(str(OUT/name),pagesize=(W,h));c.setTitle(name.replace('_',' ').replace('.pdf',''));return c

def material():
    c=start('pet_material.pdf',105)
    txt(c,4,93,'PET repeat unit',10,True,align='left')
    # -O-CH2-CH2-O-C(=O)-para-phenyl-C(=O)- ; closing joins next O.
    y=51
    txt(c,48,y-4,'O',12);txt(c,88,y-4,'CH₂',12);txt(c,137,y-4,'CH₂',12);txt(c,177,y-4,'O',12)
    for a,b in [(29,40),(56,73),(103,122),(152,169),(185,207)]:line(c,a,y,b,y)
    txt(c,215,y-4,'C',12);txt(c,215,y+24,'O',12)
    line(c,212,y+6,212,y+20);line(c,217,y+6,217,y+20)
    line(c,224,y,245,y)
    cx=271;r=26
    verts=[(cx+r*math.cos(k*math.pi/3),y+r*math.sin(k*math.pi/3)) for k in range(6)]
    for k in range(6):line(c,*verts[k],*verts[(k+1)%6])
    for k in [0,2,4]:
        p,q=verts[k],verts[(k+1)%6]
        line(c,cx+.77*(p[0]-cx),y+.77*(p[1]-y),cx+.77*(q[0]-cx),y+.77*(q[1]-y))
    line(c,297,y,319,y);txt(c,327,y-4,'C',12);txt(c,327,y+24,'O',12)
    line(c,324,y+6,324,y+20);line(c,329,y+6,329,y+20);line(c,336,y,376,y)
    for x,dx in [(34,5),(370,-5)]:
        line(c,x,y-20,x,y+39);line(c,x,y-20,x+dx,y-20);line(c,x,y+39,x+dx,y+39)
    txt(c,380,y-23,'n',10)
    # ester highlights identify groups, without altering chemical bonds
    c.setStrokeColor(TEAL);c.setLineWidth(.7);c.roundRect(165,y-11,66,49,3,fill=0,stroke=1)
    txt(c,199,16,'ester group',8,color=TEAL)
    c.save()

def metabolism():
    c=start('pet_metabolism.pdf',251)
    txt(c,4,237,'A   Polymer and ester hydrolysis',10,True,align='left')
    txt(c,450,237,'I. sakaiensis enzymes',8,color=GREY,align='right')
    box(c,177,191,100,27,['PET'],TEAL,11)
    arrow(c,227,191,227,166,TEAL);txt(c,238,174,'PETase',9,color=TEAL,align='left')
    line(c,68,166,386,166,TEAL)
    for x in [68,227,386]:arrow(c,x,166,x,151,TEAL)
    for x,s in [(25,'BHET'),(184,'MHET'),(343,'TPA')]:box(c,x,118,86,33,[s],TEAL,11)
    for a,b,label in [(111,184,'PETase'),(270,343,'MHETase')]:
        arrow(c,a,134,b,134,TEAL);txt(c,(a+b)/2,145,label,8,color=TEAL)
        txt(c,(a+b)/2,117,'H₂O in · EG out',7.5,color=GREY)
    line(c,4,85,450,85,HexColor('#cdd5d9'),.6)
    txt(c,4,69,'B   EG oxidation',10,True,align='left')
    txt(c,450,69,'Engineered E. coli',8,color=GREY,align='right')
    for x,w,s in [(4,48,'EG'),(104,112,'glycolaldehyde'),(269,77,'glycolate'),(390,64,'glyoxylate')]:box(c,x,10,w,27,[s],ORANGE,8.5)
    for a,b,label in [(52,104,'FucO'),(216,269,'AldA'),(346,390,'GlcDEF')]:
        arrow(c,a,24,b,24,ORANGE);txt(c,(a+b)/2,43,label,8,color=ORANGE)
    c.save()

def phagocytosis():
    c=start('phagocytic_processing.pdf',181)
    c.translate(0,-30)
    xs=[49,165,281,401];y=130
    for i,x in enumerate(xs):
        c.setStrokeColor(TEAL if i<3 else PURPLE);c.setFillColor(PALE);c.setLineWidth(1.3)
        if i==0:
            p=c.beginPath();p.moveTo(x-25,y+23);p.curveTo(x-50,y-23,x+50,y-23,x+25,y+23);c.drawPath(p)
        else:c.circle(x,y,28,fill=1,stroke=1)
        if i<2:
            c.setFillColor(ORANGE);c.roundRect(x-10,y-5,20,10,4,fill=1,stroke=0)
        else:
            for dx,dy in [(-8,5),(5,-7),(9,7)]:
                c.setFillColor(ORANGE);c.circle(x+dx,y+dy,2.2,fill=1,stroke=0)
    for a,b in zip(xs[:-1],xs[1:]):arrow(c,a+33,y,b-33,y,GREY)
    for x,ss in zip(xs,[['Engulfment'],['Maturation'],['Digestion'],['Post-lysosome']]):lines(c,x,91,ss,9,True)
    # delivery is staged, not one lysosome containing all contents
    lines(c,165,197,['Enzyme delivery','and acidification'],8.5,color=TEAL)
    arrow(c,165,171,165,161,TEAL)
    txt(c,170,145,'H⁺',8,color=TEAL)
    arrow(c,281,160,281,180,ORANGE)
    lines(c,281,198,['Nutrients','to cytosol'],8.5,color=ORANGE)
    lines(c,401,198,['Component retrieval','and neutralisation'],8.5,color=PURPLE)
    arrow(c,401,161,401,173,PURPLE)
    line(c,430,130,449,130,PURPLE);arrow(c,449,130,449,62,PURPLE)
    lines(c,401,49,['Exocytosis of','residual material'],8.5,color=PURPLE)
    c.save()

if __name__=='__main__':
    material();metabolism();phagocytosis()
    print('Generated three vector figures in',OUT)
