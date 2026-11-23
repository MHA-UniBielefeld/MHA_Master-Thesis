"""Layout original overlay images without intensity changes or cropping."""
from pathlib import Path
from zipfile import ZipFile
from PIL import Image
from reportlab.pdfgen import canvas
from reportlab.lib.utils import ImageReader
from reportlab.lib.units import mm
import io,json
dest=Path('figures/microfluidics');dest.mkdir(parents=True,exist_ok=True)
z=ZipFile(r'C:\Users\matth\Documents\Mikrofluidik-Paket (2).zip')
provenance=[]
def montage(name,items,cols,width_mm,cell_mm):
 rows=(len(items)+cols-1)//cols; W=width_mm*mm; gap=3*mm; cw=(W-(cols-1)*gap)/cols; ch=cell_mm*mm; H=rows*ch+(rows-1)*gap
 c=canvas.Canvas(str(dest/(name+'.pdf')),pagesize=(W,H))
 for i,(member,label) in enumerate(items):
  data=z.read('Mikrofluidik-Paket/'+member);im=Image.open(io.BytesIO(data)); x=(i%cols)*(cw+gap);y=H-(i//cols+1)*ch-(i//cols)*gap
  c.setFont('Helvetica-Bold',10);c.drawString(x,y+ch-10,label)
  ah=ch-17;scale=min(cw/im.width,ah/im.height);iw=im.width*scale;ih=im.height*scale
  c.drawImage(ImageReader(im),x+(cw-iw)/2,y+(ah-ih)/2,width=iw,height=ih)
  provenance.append({'figure':name,'member':member,'label':label,'pixels':im.size,'processing':'proportional placement only; no crop, colour or intensity changes'})
 c.save()
montage('flask_overlays',[('Kolben/1h.png','A   1 h'),('Kolben/4d.png','B   4 d')],2,160,82)
montage('pet48_overlays',[('PET/PET0h.png','A   PET only, 0 h'),('PET/PET48h.png','B   PET only, 48 h'),('PET/PET+WT0h.png','C   PET + cells, 0 h'),('PET/PET+WT48h.png','D   PET + cells, 48 h')],2,155,76)
montage('silica_pet_overlays',[('Silica_PET/PET0h.png','A   PET, 0 h'),('Silica_PET/PET48h.png','B   PET, 48 h'),('Silica_PET/Silica0h.png','C   Silica, 0 h'),('Silica_PET/Silica24h.png','D   Silica, 48 h')],2,155,76)
montage('holder_photos',[('Aufbau/Hersteller-Rahmen.jpg','A   Commercial holder'),('Aufbau/eigener Rahmen.jpg','B   Milled holder')],2,150,80)
(Path('analysis/microfluidics')/'IMAGE_PROVENANCE.json').write_text(json.dumps(provenance,indent=2),encoding='utf-8')
