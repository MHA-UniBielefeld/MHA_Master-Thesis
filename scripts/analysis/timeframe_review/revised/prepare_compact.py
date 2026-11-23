from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
from reportlab.pdfgen import canvas
from reportlab.lib.utils import ImageReader
import hashlib,json,zipfile,xml.etree.ElementTree as E,math
p=Path('analysis/timeframe_review/revised');out=Path('output/pdf');out.mkdir(parents=True,exist_ok=True)
font=ImageFont.truetype('C:/Windows/Fonts/arial.ttf',29)
W,H,HEAD,GAP=618,524,40,6
selected=[3,4,10,11,12,13]
ns={'p':'http://schemas.openxmlformats.org/presentationml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
arrows={}
with zipfile.ZipFile(r'C:/Users/matth/Downloads/timeframe.pptx') as z:
 for i in range(1,14):
  root=E.fromstring(z.read(f'ppt/slides/slide{i}.xml'))
  picture=root.find('.//p:pic/p:spPr/a:xfrm',ns)
  po=picture.find('a:off',ns);pe=picture.find('a:ext',ns)
  sx=W/int(pe.get('cx'));sy=H/int(pe.get('cy'))
  arrows[i]=[]
  for shape in root.findall('.//p:sp',ns):
   geom=shape.find('p:spPr/a:prstGeom',ns)
   if geom is None or geom.get('prst')!='rightArrow': continue
   xf=shape.find('p:spPr/a:xfrm',ns);off=xf.find('a:off',ns);ext=xf.find('a:ext',ns)
   w,h=int(ext.get('cx')),int(ext.get('cy'));ox,oy=int(off.get('x')),int(off.get('y'))
   angle=math.radians(int(xf.get('rot','0'))/60000)
   # OOXML rightArrow defaults: half-height shaft and half-short-side head.
   head=min(w,h)/2
   vertices=[(0,h/4),(w-head,h/4),(w-head,0),(w,h/2),(w-head,h),(w-head,3*h/4),(0,3*h/4)]
   points=[]
   for vx,vy in vertices:
    dx,dy=vx-w/2,vy-h/2
    px=ox+w/2+dx*math.cos(angle)-dy*math.sin(angle)
    py=oy+h/2+dx*math.sin(angle)+dy*math.cos(angle)
    points.append(((px-int(po.get('x')))*sx,(py-int(po.get('y')))*sy))
   fill=shape.find('p:spPr/a:solidFill/a:srgbClr',ns).get('val')
   arrows[i].append({'points':points,'fill':fill,'outline':'030E14','width':19050*sx,'rotation_degrees':int(xf.get('rot','0'))/60000})
def compose(ids,cols,name):
 rows=(len(ids)+cols-1)//cols;cw=cols*W+(cols-1)*GAP;ch=rows*(H+HEAD)+(rows-1)*GAP
 imout=Image.new('RGB',(cw,ch),'white');d=ImageDraw.Draw(imout)
 scale=170*72/25.4/cw
 c=canvas.Canvas(str(out/f'{name}.pdf'),pagesize=(cw*scale,ch*scale));c.setTitle('Microscopy time series');c.setAuthor('')
 for k,i in enumerate(ids):
  x=k%cols*(W+GAP);y=k//cols*(H+HEAD+GAP);src=p/f'frame_{i:02}.png';im=Image.open(src).convert('RGB');assert im.size==(W,H)
  text=f'(t = {75+(i-1)*5} min)'
  d.rectangle((x,y,x+W-1,y+HEAD-1),fill='black');d.text((x+10,y+3),text,font=font,fill='white');imout.paste(im,(x,y+HEAD))
  assert imout.crop((x,y+HEAD,x+W,y+HEAD+H)).tobytes()==im.tobytes()
  c.setFillColorRGB(0,0,0);c.rect(x*scale,(ch-y-HEAD)*scale,W*scale,HEAD*scale,fill=1,stroke=0)
  c.drawImage(ImageReader(im),x*scale,(ch-y-HEAD-H)*scale,width=W*scale,height=H*scale)
  for arrow in arrows[i]:
   pts=[(x+ax,y+HEAD+ay) for ax,ay in arrow['points']]
   d.polygon(pts,fill='#'+arrow['fill'])
   d.line(pts+[pts[0]],fill='#'+arrow['outline'],width=max(1,round(arrow['width'])))
   path=c.beginPath();path.moveTo(pts[0][0]*scale,(ch-pts[0][1])*scale)
   for ax,ay in pts[1:]: path.lineTo(ax*scale,(ch-ay)*scale)
   path.close()
   from reportlab.lib.colors import HexColor
   c.setFillColor(HexColor('#'+arrow['fill']));c.setStrokeColor(HexColor('#'+arrow['outline']));c.setLineWidth(arrow['width']*scale)
   c.drawPath(path,fill=1,stroke=1)
  c.setFillColorRGB(1,1,1);c.setFont('Helvetica',29*scale);c.drawString((x+10)*scale,(ch-y-30)*scale,text)
 imout.save(p/f'{name}.png',dpi=(cw/170*25.4,cw/170*25.4));c.showPage();c.save()
compose(selected,3,'timeframe_main')
compose(list(range(1,14)),3,'timeframe_appendix')
manifest={'source':r'C:/Users/matth/Downloads/timeframe.pptx','source_sha256':hashlib.sha256(Path(r'C:/Users/matth/Downloads/timeframe.pptx').read_bytes()).hexdigest(),'processing':'13 unique embedded PNG images. Original 618 x 524 pixels retained, no crop, resampling, intensity adjustment or image generation. Black 40-pixel header added outside image, 6-pixel gutters. Pixel identity checked for every panel. Time = 75 + (slide - 1) * 5 min. Revised source resolves former slide 9/10 duplicate.','selected_slides':selected,'frames':[{'slide':i,'time_min':75+(i-1)*5,'sha256':hashlib.sha256((p/f'frame_{i:02}.png').read_bytes()).hexdigest()} for i in range(1,14)]}
assert len(set(r['sha256'] for r in manifest['frames']))==13
manifest['processing'] += ' Original PowerPoint rightArrow annotations restored from slide shape coordinates, rotations, sizes and fill colours on slides 1-4 and 11-13. Underlying image pixel identity verified before annotation overlay.'
manifest['arrows']=arrows
(p/'provenance.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
