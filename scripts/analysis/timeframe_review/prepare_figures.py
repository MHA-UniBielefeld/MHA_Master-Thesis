from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import hashlib,json
p=Path('analysis/timeframe_review')
f=ImageFont.truetype('C:/Windows/Fonts/arial.ttf',30)
selected=[3,4,10,11,12,13]
manifest=[]
def label(i):
 return f'(t = {75+(i-1)*5} min)' if i<10 else '(t = ? min)'
def compose(ids,cols,name):
 w,h=618,524; header=52;gap=18
 rows=(len(ids)+cols-1)//cols
 canvas=Image.new('RGB',(cols*w+(cols-1)*gap,rows*(h+header)+(rows-1)*gap),'white')
 d=ImageDraw.Draw(canvas)
 for k,i in enumerate(ids):
  im=Image.open(p/f'slide_{i:02d}_image_01.png').convert('RGB');x=k%cols*(w+gap);y=k//cols*(h+header+gap)
  d.text((x+6,y+7),label(i),font=f,fill='black')
  canvas.paste(im,(x,y+header))
  assert canvas.crop((x,y+header,x+w,y+header+h)).tobytes()==im.tobytes()
 canvas.save(p/name,dpi=(300,300))
compose(selected,2,'main_selection_preview.png')
compose(list(range(1,14)),3,'full_series_preview.png')
for i in range(1,14):
 src=p/f'slide_{i:02d}_image_01.png'
 manifest.append({'slide':i,'sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'time_min':75+(i-1)*5 if i<10 else None,'selected':i in selected})
(p/'provenance.json').write_text(json.dumps({'source':r'C:/Users/matth/Downloads/timeframe.pptx','source_sha256':hashlib.sha256(Path(r'C:/Users/matth/Downloads/timeframe.pptx').read_bytes()).hexdigest(),'processing':'Original embedded PNG images, no cropping, resizing or intensity changes. Time labels placed outside image bounds. Pixel equality verified. Slides 9 and 10 share the same embedded image; times from slide 10 require clarification.','images':manifest},indent=2),encoding='utf-8')
