"""Lay out unchanged SnapGene screenshots with explicit rectangular PDF clipping."""
from pathlib import Path
import hashlib,json
from PIL import Image
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
root=Path(__file__).resolve().parents[2]
src=root/'figures/eg/sequencing'
pdfmetrics.registerFont(TTFont('Arial','C:/Windows/Fonts/arial.ttf'))
pdfmetrics.registerFont(TTFont('Arial-Bold','C:/Windows/Fonts/arialbd.ttf'))
configs={'aldA':[('aldA_Fwd.png',60,960,140,290,'A   aldA: 5\u2032 junction | forward read'),('aldA_Rev.png',1080,1980,140,290,'B   aldA: 3\u2032 junction | reverse read')], 'fucO':[('fucO_Fwd.png',300,1200,142,291,'A   fucO: 5\u2032 junction | forward read'),('fucO_rev.png',1000,1900,140,290,'B   fucO: 3\u2032 junction | reverse read')]}
audit={}
for gene,panels in configs.items():
 c=canvas.Canvas(str(src/f'{gene}_sanger.pdf'),pagesize=(454,412))
 c.setTitle(f'{gene} insertion: Sanger junction excerpts')
 for idx,(name,x0,x1,upper,lower,title) in enumerate(panels):
  im=Image.open(src/name);w,h=im.size;scale=454/(x1-x0)
  top=412-idx*206
  c.setFont('Arial-Bold',10);c.drawString(0,top-12,title)
  c.setFont('Arial',8);c.drawString(0,top-26,'LGC' if idx==0 else 'CeBiTec sequencing platform, Bielefeld')
  def clip(y0,y1,top):
   height=(y1-y0)*scale
   c.saveState();p=c.beginPath();p.rect(0,top-height,454,height);c.clipPath(p,stroke=0,fill=0)
   c.drawImage(str(src/name),-x0*scale,top-(h-y0)*scale,width=w*scale,height=h*scale)
   c.restoreState()
  clip(0,upper,top-34)
  clip(lower,h,top-34-upper*scale-5)
  audit[name]={'sha256':hashlib.sha256((src/name).read_bytes()).hexdigest(),'dimensions':[w,h],'horizontal_crop':[x0,x1],'vertical_bands':[[0,upper],[lower,h]],'note':'Original pixels embedded; PDF clipping removes horizontal flanks and blank inter-track space. No trace or base editing.'}
 c.save()
(root/'analysis/eg_project/output/sequencing_screenshot_layout.json').write_text(json.dumps(audit,indent=2)+'\n')
