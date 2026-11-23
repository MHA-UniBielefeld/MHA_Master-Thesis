"""Compose scientific figure panels; embed the original photograph unchanged.
Only PDF viewport clipping and a 90-degree rotation are applied to the photo.
No generated pixels, retouching, contrast adjustment or band enhancement.
"""
from pathlib import Path
import json,sys
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
root=Path(__file__).parent; out=root/'output'
sys.path.insert(0,str(root/'python_lib'))
from Bio import SeqIO
from Bio.SeqUtils import molecular_weight
r=SeqIO.read(root/'input/7a. pDM_AFT.dna','snapgene')
aa=str(r.seq[452:5330].translate()).rstrip('*')
parts=aa.replace('NPGP','NPG|P').split('|')
masses=[]
for name,p in zip(['VenusN','AldA','FucO','TEV','VenusC'],parts):
 masses.append({'protein':name,'aa_after_2A_skipping':len(p),'kDa_before_TEV':molecular_weight(p,'protein')/1000,'sequence':p,'TEV_site':p.find('ENLYFQG')})
(out/'protein_products.json').write_text(json.dumps(masses,indent=2))
pdf=canvas.Canvas(str(out/'05_western_annotated.pdf'),pagesize=(700,560))
pdf.setFont('Helvetica-Bold',16);pdf.drawString(30,530,'Anti-2A immunoblot')
# Original image pixel coordinates use a top-left origin. Clip x=340..740, y=535..910.
# After clockwise rotation, u=960-y and v=x. Display the crop at native aspect ratio.
left,top,scale=35,475,.9
pdf.saveState();p=pdf.beginPath();p.rect(left,top-400*scale,375*scale,400*scale);pdf.clipPath(p,stroke=0)
pdf.translate(left-50*scale,top+340*scale);pdf.scale(scale,scale)
pdf.rotate(-90);pdf.drawImage(str(root/'input/photo_2026-11-07_20-04-30.jpg'),0,0,width=1280,height=960)
pdf.restoreState()
pdf.setFont('Helvetica',11)
for label,y in [('AFT -Dox',830),('AFT +Dox',710),('WT',620),('M',555)]:
 pdf.drawCentredString(left+(910-y)*scale,490,label)
pdf.setFont('Helvetica-Bold',11);pdf.drawString(395,465,'Candidate assignments')
pdf.setFont('Helvetica',10)
for x,name in [(488,'AldA-2A: 55.8 kDa'),(555,'FucO-2A: 44.0 kDa'),(620,'VenusN-2A: 29.0 kDa')]:
 yy=top-(x-340)*scale;pdf.line(378,yy,390,yy);pdf.drawString(398,yy-3,name)
pdf.drawString(398,top-(640-340)*scale,'TEV-2A: 31.1 kDa may overlap')
pdf.setFont('Helvetica',9)
for i,line in enumerate(['Lane identities: user-confirmed. Candidate protein identities are not established by migration alone.',
 'Expected masses include linkers and retained 2A sequence before TEV cleavage.',
 'Gel percentage/buffer unresolved; no calibrated kDa scale or densitometry.',
 'Original photo: 90-degree rotation and rectangular display crop only; no intensity adjustment.']): pdf.drawString(30,75-i*14,line)
pdf.save()
pdf=canvas.Canvas(str(out/'06_construct_and_pathway.pdf'),pagesize=(800,480))
pdf.setFont('Helvetica-Bold',15);pdf.drawString(30,450,'A  Intended biochemical conversion')
pdf.setFont('Helvetica',12)
for x,t in [(45,'Ethylene glycol'),(310,'Glycolaldehyde'),(575,'Glycolate')]:pdf.drawString(x,399,t)
for x,t in [(170,'FucO variant'),(435,'AldA')]:
 pdf.line(x,403,x+120,403);pdf.line(x+120,403,x+113,407);pdf.line(x+120,403,x+113,399);pdf.drawCentredString(x+60,423,t);pdf.setFont('Helvetica',9);pdf.drawCentredString(x+60,381,'NAD+ -> NADH');pdf.setFont('Helvetica',12)
pdf.setFont('Helvetica',10);pdf.drawString(45,350,'Subsequent assimilation in D. discoideum was not established in this experiment.')
pdf.setFont('Helvetica-Bold',15);pdf.drawString(30,300,'B  Sequence-supported expression cassette')
feats=[('VenusN',452,1175,'#7570B3'),('aldA',1253,2690,'#1B9E77'),('fucO',2792,3938,'#D95F02'),('TEV',4040,4763,'#666666'),('VenusC',4871,5330,'#7570B3')]
xx=lambda n:40+(n-452)/4878*720
pdf.setStrokeColor(HexColor('#333333'));pdf.line(40,240,760,240)
for name,start,end,col in feats:
 pdf.setFillColor(HexColor(col));pdf.rect(xx(start),225,xx(end)-xx(start),30,fill=1,stroke=0);pdf.setFillColor(HexColor('#FFFFFF'));pdf.setFont('Helvetica-Bold',11);pdf.drawCentredString((xx(start)+xx(end))/2,235,name)
pdf.setFillColor(HexColor('#000000'));pdf.setFont('Helvetica',9)
for n in [1184,2723,3971,4796]:pdf.drawCentredString(xx(n),272,'2A')
for n in [2690,3938,4763]:pdf.drawCentredString(xx(n),210,'TEV site')
pdf.drawString(40,181,'Cassette positions 453-5330 in the supplied 13,346-bp design; linear scale.')
pdf.drawString(40,164,'The complete 4,878-bp cassette matches the supplied 13,380-nt sequencing consensus.')
pdf.drawString(40,147,'2A labels indicate ribosomal skipping; TEV sites indicate subsequent proteolytic processing.')
pdf.setFont('Helvetica-Bold',12);pdf.drawString(40,110,'Cloning route')
pdf.setFont('Helvetica',10)
pdf.drawString(40,90,'E. coli K-12 genomic PCR -> individual pV2AT inserts -> aldA-fucO-TEV assembly -> pDM310 -> Dictyostelium')
pdf.drawString(40,65,'No Dictyostelium-codon-optimised variant was realised (user confirmation).')
pdf.save()
