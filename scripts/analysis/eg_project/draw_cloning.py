"""Publication-sized, deterministic vector cloning schematic. No generated imagery."""
from pathlib import Path
import math
from reportlab.graphics.shapes import Drawing,Line,PolyLine,Polygon,Rect,Circle,String
from reportlab.graphics import renderPDF,renderSVG
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
for name,file in [('Helvetica','arial.ttf'),('Helvetica-Bold','arialbd.ttf'),('Helvetica-Oblique','ariali.ttf')]:
 pdfmetrics.registerFont(TTFont(name,'C:/Windows/Fonts/'+file))
M=72/25.4;W=180;H=158
root=Path(__file__).parent;out=root/'output';d=Drawing(W*M,H*M)
C={'ink':'#283238','muted':'#667279','line':'#8B9498','aldA':'#1B9E77','fucO':'#D95F02','TEV':'#55636B','Venus':'#7570B3','2A':'#C7CCD0','site':'#20282D'}
def col(c):return HexColor(C.get(c,c))
def text(x,y,s,size=8,font='Helvetica',anchor='middle',color='ink'):
 width=stringWidth(s,font,size)/M
 left=x-({'middle':width/2,'end':width}.get(anchor,0))
 assert left>=0 and left+width<=W,(s,x,width)
 d.add(String(x*M,(H-y)*M,s,fontName=font,fontSize=size,textAnchor=anchor,fillColor=col(color)))
def line(points,color='line',width=.7):
 d.add(PolyLine([z for x,y in points for z in (x*M,(H-y)*M)],strokeColor=col(color),strokeWidth=width,fillColor=None))
def arrow(points,color='line'):
 line(points,color,.8);(x0,y0),(x,y)=points[-2:];a=math.atan2(y-y0,x-x0);l=1.8;w=.8
 pts=[(x,y),(x-l*math.cos(a)+w*math.sin(a),y-l*math.sin(a)-w*math.cos(a)),(x-l*math.cos(a)-w*math.sin(a),y-l*math.sin(a)+w*math.cos(a))]
 d.add(Polygon([z for xx,yy in pts for z in(xx*M,(H-yy)*M)],fillColor=col(color),strokeColor=None))
def rect(x,y,w,h,c):d.add(Rect(x*M,(H-y-h)*M,w*M,h*M,fillColor=col(c),strokeColor=None))
def gene(x,y,w,label,c):
 pts=[(x,y-2),(x+w-1.8,y-2),(x+w,y),(x+w-1.8,y+2),(x,y+2)]
 d.add(Polygon([z for xx,yy in pts for z in(xx*M,(H-yy)*M)],fillColor=col(c),strokeColor=None))
 text(x+w/2,y-4,label,8,'Helvetica-Oblique')
def plasmid(x,y,name,sub,colors):
 r=10.5;d.add(Circle(x*M,(H-y)*M,r*M,fillColor=None,strokeColor=col('line'),strokeWidth=1))
 for i,c in enumerate(colors):
  a0=-150+i*85/len(colors);a1=-150+(i+1)*85/len(colors)-3
  pts=[(x+r*math.cos(math.radians(a)),y+r*math.sin(math.radians(a))) for a in [a0+(a1-a0)*j/40 for j in range(41)]]
  line(pts,c,4)
 text(x,y-.8,name,8,'Helvetica-Bold');text(x,y+3.4,sub,7.5)

text(8,9,'A',11,'Helvetica-Bold','start');text(15,9,'Cloning workflow',10,'Helvetica-Bold','start')
for x,s in [(23,'PCR amplification'),(66,'Seamless cloning'),(112,'Assembly'),(158,'Transfer')]:text(x,20,s,8,'Helvetica-Bold')
text(18.5,30,'E. coli K-12',7.5,'Helvetica-Oblique');text(23,34,'genomic DNA',7,color='muted')
gene(12,46,23,'aldA','aldA');text(23.5,53,'1,437 bp CDS',7,color='muted')
gene(12,83,23,'fucO*','fucO');text(23.5,90,'1,146 bp CDS',7,color='muted')
line([(8,37),(8,83)],width=.65);arrow([(8,46),(11,46)]);arrow([(8,83),(11,83)])
arrow([(37,46),(53,46)]);arrow([(37,83),(53,83)])
plasmid(66,46,'pV2AT','aldA',['aldA']);text(66,61,'4,967 bp',7,color='muted')
plasmid(66,83,'pV2AT','fucO*',['fucO']);text(66,98,'4,676 bp',7,color='muted')
line([(79,46),(89,46),(89,64.5)],width=.8);line([(79,83),(89,83),(89,64.5)],width=.8);arrow([(89,64.5),(99,64.5)])
gene(104,37,16,'TEV','TEV');arrow([(112,40),(112,51.5)])
plasmid(112,64.5,'pV2AT','AFT',['aldA','fucO','TEV'])
arrow([(125,64.5),(145,64.5)])
text(158,40,'pDM310 backbone',7,color='muted');arrow([(158,43),(158,51.5)])
plasmid(158,64.5,'pDM310','AFT',['aldA','fucO','TEV']);text(158,80,'13,346 bp design',7,color='muted')
text(66,106,'Sanger: cloning junctions',7,color='muted')
text(142,106,'Whole-plasmid sequencing',7,color='muted')
line([(8,112),(172,112)],'#D8DDDF',.5)
text(8,122,'B',11,'Helvetica-Bold','start');text(15,122,'Final expression cassette',10,'Helvetica-Bold','start')
text(172,122,'4,878 bp',8,anchor='end',color='muted')
# Exact reference coordinates, zero-based half-open. Entire cassette uses one linear scale.
X=lambda p:10+(p-452)/4878*160
line([(10,134),(170,134)],'line',.7)
for name,a,b,c in [('VenusN',452,1175,'Venus'),('aldA',1253,2690,'aldA'),('fucO*',2792,3938,'fucO'),('TEV',4040,4763,'TEV'),('VenusC',4871,5330,'Venus')]:
 rect(X(a),131,X(b)-X(a),6,c);text((X(a)+X(b))/2,135,name,7.5,'Helvetica-Oblique' if name in ['aldA','fucO*'] else 'Helvetica',color='#FFFFFF')
for a,b in [(1184,1250),(2723,2789),(3971,4037),(4796,4862)]:rect(X(a),131,X(b)-X(a),6,'2A')
for a,b in [(2693,2723),(3941,3971),(4766,4796)]:rect(X(a),130,X(b)-X(a),8,'site')
rect(10,145,3,3,'2A');text(15,147.5,'2A',7,anchor='start')
rect(30,144.5,.9,4,'site');text(33,147.5,'TEV cleavage region',7,anchor='start')
text(172,147.5,'Cassette drawn to scale',7,anchor='end',color='muted')
text(10,154,'* FucO variant introduced by the forward primer; plasmid circles are schematic.',7,anchor='start',color='muted')
renderPDF.drawToFile(d,str(out/'07_cloning_scheme.pdf'))
renderSVG.drawToFile(d,str(out/'07_cloning_scheme.svg'))
print('Created PDF and SVG: 180 x 158 mm; 7–11 pt Helvetica; true-scale cassette.')
