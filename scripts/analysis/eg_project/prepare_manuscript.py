"""Copy reviewed figure inputs and generate a compact molecular validation panel/table."""
from pathlib import Path
import shutil,json
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
root=Path(__file__).parent;repo=root.parent.parent;out=root/'output';dest=repo/'figures/eg';dest.mkdir(exist_ok=True)
for name,file in [('Arial','arial.ttf'),('Arial-Bold','arialbd.ttf'),('Arial-Italic','ariali.ttf')]:pdfmetrics.registerFont(TTFont(name,'C:/Windows/Fonts/'+file))
for a,b in [('09_cloning_compact.pdf','cloning_placeholder.pdf'),('04_eg_within_run.pdf','eg_relative.pdf'),('03_growth_viability.pdf','growth_viability.pdf'),('01_hplc_eg.pdf','hplc_complete.pdf'),('02_hplc_glucose.pdf','glucose_complete.pdf')]:shutil.copyfile(out/a,dest/b)
shutil.copyfile(root/'input/photo_2026-11-07_20-04-30.jpg',dest/'blot_original.jpg')
c=canvas.Canvas(str(dest/'molecular_validation.pdf'),pagesize=(453.5433,382.6772))
def txt(x,y,t,size=8,bold=False,center=False):
 c.setFillColor(HexColor('#111111'));c.setFont('Arial-Bold' if bold else 'Arial',size)
 (c.drawCentredString if center else c.drawString)(x,y,t)
txt(12,365,'A',11,True);txt(29,365,'Expression cassette',10,True)
xx=lambda n:20+(n-452)/4878*414
c.setLineWidth(.6);c.line(20,330,434,330)
for label,a,b,color in [('VenusN',452,1175,'#A6A6A6'),('aldA',1253,2690,'#C72B80'),('fucO*',2792,3938,'#22B9B0'),('TEV',4040,4763,'#8955C8'),('VenusC',4871,5330,'#A6A6A6')]:
 c.setFillColor(HexColor(color));c.rect(xx(a),321,xx(b)-xx(a),18,fill=1,stroke=0)
 c.setFillColor(HexColor('#FFFFFF'));c.setFont('Arial',8);c.drawCentredString((xx(a)+xx(b))/2,327,label)
for a,b in [(1184,1250),(2723,2789),(3971,4037),(4796,4862)]:
 c.setFillColor(HexColor('#D1D1D1'));c.rect(xx(a),321,xx(b)-xx(a),18,fill=1,stroke=0)
for a,b in [(2693,2723),(3941,3971),(4766,4796)]:
 c.setFillColor(HexColor('#111111'));c.rect(xx(a),319,xx(b)-xx(a),22,fill=1,stroke=0)
c.setFillColor(HexColor('#D1D1D1'));c.rect(20,305,7,7,fill=1,stroke=0);txt(31,306,'2A',7)
c.setFillColor(HexColor('#111111'));c.rect(65,304,2,9,fill=1,stroke=0);txt(72,306,'TEV cleavage region',7)
txt(353,306,'4,878 bp; to scale',7)
txt(12,286,'B',11,True);txt(29,286,'Anti-2A immunoblot',10,True)
left,top,scale=20,259,.5
c.saveState();p=c.beginPath();p.rect(left,top-400*scale,375*scale,400*scale);c.clipPath(p,stroke=0)
c.translate(left-50*scale,top+340*scale);c.scale(scale,scale);c.rotate(-90)
c.drawImage(str(root/'input/photo_2026-11-07_20-04-30.jpg'),0,0,width=1280,height=960);c.restoreState()
for label,y in [('−Dox',830),('+Dox',710),('WT',620),('M',555)]:txt(left+(910-y)*scale,267,label,8,center=True)
txt(233,249,'Candidate products',8,True)
for x,label,mass in [(488,'AldA–2A','55.8 kDa'),(555,'FucO–2A','44.0 kDa'),(620,'VenusN–2A / TEV–2A','29.0 / 31.1 kDa')]:
 y=top-(x-340)*scale;c.setLineWidth(.5);c.line(211,y,225,y);txt(233,y+2,label,8);txt(233,y-9,mass,7)
txt(233,75,'Predicted masses;',7);txt(233,64,'not marker-calibrated assignments.',7)
c.save()

events=json.loads((out/'variant_audit.json').read_text())['variants']
esc=lambda s:s.replace('_',r'\_').replace("'",r"$'$")
head=r'''{\footnotesize\setstretch{1.05}\setlength{\tabcolsep}{4pt}
\begin{longtable}{@{}lp{2.05cm}p{1.55cm}p{2.6cm}rrrr@{}}
\caption[Candidate backbone differences]{Candidate backbone differences relative to the pDM-AFT design. See the preceding text for coordinate and quality definitions.}\label{tab:eg-variants}\\
\toprule
ID & Position & Change & Region & Q-call & Q-flank & Q-repeat & Class \\
\midrule\endfirsthead
\toprule
ID & Position & Change & Region & Q-call & Q-flank & Q-repeat & Class \\
\midrule\endhead
\bottomrule\endfoot
'''
rows=[]
for e in events:
 change=e['ref']+'>'+e['alt'] if e['kind']=='SNV' else (('+'+str(len(e['alt']))+' nt') if e['kind']=='INS' else (r'$-$'+str(len(e['ref']))+' nt'))
 if e['kind']!='SNV':
  allele=e['alt'] or e['ref'];sign='+' if e['kind']=='INS' else r'$-$'
  if len(allele)==1:change=sign+allele
  elif len(set(allele))==1:change=sign+str(len(allele))+allele[0]
 region=e['features'].replace('unannotated backbone','Unannotated').replace('TRE; tetO','TRE / tetO').replace('TRE; P-act15','TRE / P-act15')
 if e['id']=='V02':region='TRE boundary'
 pos=e['position'].replace('ins','').replace('del','').replace('_','--')
 if e['kind']=='DEL' and e['b']-e['a']==1:pos=str(e['a']+1)
 q=lambda v:'--' if v is None else str(v)
 rows.append(' & '.join([e['id'],pos,change,esc(region),q(e['allele_Q_min']),q(e['flank5_Q_min']),q(e['repeat_Q_min']),e['support'][0]])+r' \\')
(repo/'backmatter/eg_variant_table.tex').write_text(head+'\n'.join(rows)+'\n'+r'\end{longtable}}'+'\n',encoding='utf8')
print('Copied six figure assets; created molecular panel and 29-row variant table.')
