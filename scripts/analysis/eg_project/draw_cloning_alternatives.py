"""New vector artwork informed by Louisa's three supplied cloning-diagram assets."""
from pathlib import Path
import math
from reportlab.graphics.shapes import Drawing,PolyLine,Polygon,Rect,Circle,String
from reportlab.graphics import renderPDF,renderSVG
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
root=Path(__file__).parent;out=root/'output';mm=72/25.4
for n,f in [('Arial','arial.ttf'),('Arial-Bold','arialbd.ttf'),('Arial-Italic','ariali.ttf')]:pdfmetrics.registerFont(TTFont(n,'C:/Windows/Fonts/'+f))
colors={'black':'#111111','aldA':'#C72B80','fucO':'#22B9B0','TEV':'#8955C8','Venus':'#A6A6A6','blue':'#075781'}
class Figure:
 def __init__(self,h):self.h=h;self.d=Drawing(180*mm,h*mm)
 def xy(self,pts):return [v for x,y in pts for v in (x*mm,(self.h-y)*mm)]
 def text(self,x,y,s,size=8,font='Arial',color='black',anchor='middle'):
  width=pdfmetrics.stringWidth(s,font,size)/mm;left=x-({'middle':width/2,'end':width}.get(anchor,0))
  assert left>=1 and left+width<=179,(s,left,width)
  self.d.add(String(x*mm,(self.h-y)*mm,s,fontName=font,fontSize=size,fillColor=HexColor(colors.get(color,color)),textAnchor=anchor))
 def line(self,pts,c='black',w=1):self.d.add(PolyLine(self.xy(pts),strokeColor=HexColor(colors.get(c,c)),strokeWidth=w,fillColor=None))
 def arrow(self,pts):
  self.line(pts);(a,b),(x,y)=pts[-2:];ang=math.atan2(y-b,x-a);l=2.1;w=.8
  self.d.add(Polygon(self.xy([(x,y),(x-l*math.cos(ang)+w*math.sin(ang),y-l*math.sin(ang)-w*math.cos(ang)),(x-l*math.cos(ang)-w*math.sin(ang),y-l*math.sin(ang)+w*math.cos(ang))]),strokeColor=None,fillColor=HexColor('#111111')))
 def rect(self,x,y,w,h,c):self.d.add(Rect(x*mm,(self.h-y-h)*mm,w*mm,h*mm,strokeColor=None,fillColor=HexColor(colors.get(c,c))))
 def ring(self,x,y,r,name,insert='',size='',features=(),backbone='black'):
  self.d.add(Circle(x*mm,(self.h-y)*mm,r*mm,strokeWidth=3.5,strokeColor=HexColor(colors[backbone]),fillColor=None))
  if features:
   span=130/len(features)
   for i,c in enumerate(features):
    a=-155+i*span;b=a+span
    pts=[(x+r*math.cos(math.radians(a+(b-a)*j/100)),y+r*math.sin(math.radians(a+(b-a)*j/100))) for j in range(101)]
    self.line(pts,c,3.5)
  self.text(x,y-1.5,name,9)
  if insert:self.text(x,y+3,insert,8,'Arial-Italic' if insert in ['aldA','fucO*'] else 'Arial')
  if size:self.text(x,y+7.5,size,7)
 def fragment(self,x,y,w,name,c):
  self.rect(x,y,w,1.8,'black');self.rect(x+2,y,w-4,1.8,c)
  self.text(x+w/2,y-2.5,name,8,'Arial-Italic',c)
 def save(self,name):
  renderPDF.drawToFile(self.d,str(out/(name+'.pdf')));renderSVG.drawToFile(self.d,str(out/(name+'.svg')))

# Variant 1: explicit, separate cloning reactions; large reagent/product maps.
f=Figure(188)
f.text(6,8,'A',11,'Arial-Bold',anchor='start');f.text(13,8,'Individual gene cloning',9,'Arial-Bold',anchor='start')
f.text(30,18,'PCR from E. coli K-12',8)
for y,label,c,length in [(31,'aldA','aldA','1,437 bp CDS'),(65,'fucO*','fucO','1,146 bp CDS')]:
 f.fragment(12,y,30,label,c);f.text(27,y+7,length,7)
 f.text(50,y+2,'+',14)
 f.ring(73,y+1,12,'pV2AT',size='3,530 bp')
 f.arrow([(89,y+1),(124,y+1)]);f.text(106.5,y-3,'Seamless cloning',7.5)
 f.ring(148,y+1,14,'pV2AT',label,'4,967 bp' if c=='aldA' else '4,676 bp',[c])
f.text(6,91,'B',11,'Arial-Bold',anchor='start');f.text(13,91,'Assembly of the AFT construct',9,'Arial-Bold',anchor='start')
f.ring(23,114,13,'pV2AT','aldA',features=['aldA']);f.text(43,116,'+',14)
f.ring(63,114,13,'pV2AT','fucO*',features=['fucO']);f.text(83,116,'+',14)
f.fragment(92,113,18,'TEV','TEV');f.arrow([(115,114),(127,114)])
f.ring(150,114,17,'pV2AT','AFT',features=['aldA','fucO','TEV'])
f.text(6,140,'C',11,'Arial-Bold',anchor='start');f.text(13,140,'Transfer to the expression vector',9,'Arial-Bold',anchor='start')
f.ring(28,164,16,'pV2AT','AFT',features=['aldA','fucO','TEV'])
f.arrow([(48,164),(124,164)]);f.text(86,160,'Transfer into pDM310',8)
f.ring(150,164,17,'pDM310','AFT','13,346 bp design',['aldA','fucO','TEV'],backbone='blue')
f.save('08_cloning_reference_style')

# Variant 2: compact convergence layout, without an extra architecture panel.
f=Figure(116)
f.text(29,9,'E. coli K-12 genomic DNA',8)
f.text(29,14,'PCR',8)
f.fragment(9,28,26,'aldA','aldA');f.fragment(9,76,26,'fucO*','fucO')
for y in [29,77]:
 f.arrow([(38,y),(47,y)])
 f.text(22,y+8,'Seamless cloning',7)
 f.text(22,y+12,'into pV2AT',7)
f.ring(64,29,14,'pV2AT','aldA','4,967 bp',['aldA'])
f.ring(64,77,14,'pV2AT','fucO*','4,676 bp',['fucO'])
f.arrow([(80,33),(91,44)]);f.arrow([(80,73),(91,62)])
f.text(87,55,'+',13)
f.fragment(103,17,20,'TEV','TEV');f.arrow([(113,21),(113,33)])
f.ring(113,53,17,'pV2AT','AFT',features=['aldA','fucO','TEV'])
f.text(113,80,'Assembly',8)
f.arrow([(133,53),(140,53)])
f.text(157,25,'Transfer into pDM310',7.5)
f.ring(158,53,15,'pDM310','AFT',features=['aldA','fucO','TEV'],backbone='blue')
f.text(158,76,'13,346 bp design',7)
f.rect(12,100,5,1.8,'aldA');f.text(19,102,'aldA',7.5,'Arial-Italic',anchor='start')
f.rect(43,100,5,1.8,'fucO');f.text(50,102,'fucO*',7.5,'Arial-Italic',anchor='start')
f.rect(77,100,5,1.8,'TEV');f.text(84,102,'TEV',7.5,anchor='start')
f.text(12,111,'* Primer-introduced FucO variant. Plasmid maps are schematic.',7,anchor='start')
f.save('09_cloning_compact')
print('Created two vector alternatives, 180 × 188 mm and 180 × 116 mm.')
