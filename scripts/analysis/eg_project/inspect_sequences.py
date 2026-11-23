from pathlib import Path
import sys,json,hashlib,shutil
sys.path.insert(0,str(Path(__file__).parent/'python_lib'))
from Bio import SeqIO, Align
from Bio.SeqUtils import molecular_weight
root=Path(__file__).parent; inp=root/'input'; out=root/'output'; dl=Path('C:/Users/matth/Downloads')
names=['1a. pV2AT_aldA.dna','2a. pV2AT_fucO.dna','7a. pDM_AFT.dna','pV2AT.dna','6. pDM310_Venus-TEV.dna','61-140844-Christin_Reimer-EF05-F.ab1','62-140844-Christin_Reimer-EF05-R.ab1','65-140844-Christin_Reimer-EA01-F.ab1','66-140844-Christin_Reimer-EA01-R.ab1','Project plan.odt','EG degradation test.odt','EC1_HPLC_Uebergabe_Work.docx','photo_2026-11-07_20-04-30.jpg','photo_2026-11-07_20-04-33.jpg']
for n in names: shutil.copy2(dl/n,inp/n)
shutil.copy2('C:/Users/matth/AppData/Local/Temp/pDM310-AFT.fastq',inp/'pDM310-AFT.fastq')
records={n:SeqIO.read(inp/n,'snapgene') for n in names if n.endswith('.dna')}
report={}; features=[]
for n,r in records.items():
 SeqIO.write(r,out/(n+'.gb'),'genbank')
 report[n]={'length':len(r)}
 for f in r.features:
  label=f.qualifiers.get('label',[''])[0]
  if n=='7a. pDM_AFT.dna':
   features.append({'label':label,'type':f.type,'start':int(f.location.start)+1,'end':int(f.location.end),'strand':f.location.strand})
   if label in ['aldA','fucO','VenusN','VenusC','TEV']:
    aa=str(f.extract(r.seq).translate()).rstrip('*')
    report.setdefault('proteins',{})[label]={'aa':len(aa),'sequence':aa,'kDa_CDS_only':molecular_weight(aa,'protein')/1000}
ref=str(records['7a. pDM_AFT.dna'].seq).upper()
q=SeqIO.read(inp/'pDM310-AFT.fastq','fastq'); query=str(q.seq).upper()
# Find exact unique anchor to orient and rotate a circular consensus before global alignment.
candidates=[]
for strand,s in [('+',query),('-',str(q.seq.reverse_complement()).upper())]:
 for pos in range(0,len(s)-60,60):
  hit=ref.find(s[pos:pos+60])
  if hit>=0: candidates.append((strand,(pos-hit)%len(s)))
from collections import Counter
strand,rotation=Counter(candidates).most_common(1)[0][0]
s=query if strand=='+' else str(q.seq.reverse_complement()).upper(); s=s[rotation:]+s[:rotation]
aligner=Align.PairwiseAligner(scoring='blastn'); aligner.mode='global'
a=aligner.align(ref,s)[0]; changes=[]; identical=0
assert ref[452:5330] in s, 'Expression cassette is not an exact contiguous match'
for k in range(a.coordinates.shape[1]-1):
 r0,r1=a.coordinates[0,k:k+2]; q0,q1=a.coordinates[1,k:k+2]
 if r1-r0==q1-q0:
  for i,j in zip(range(r0,r1),range(q0,q1)):
   if ref[i]==s[j]: identical+=1
   else: changes.append({'reference_start':int(i+1),'ref':ref[i],'query':s[j]})
 else: changes.append({'reference_start':int(r0+1),'ref':ref[r0:r1],'query':s[q0:q1]})
for c in changes:
 c['features']=[f['label'] for f in features if f['start']<=c['reference_start']<=f['end']]
report['FASTQ']={'records':len(list(SeqIO.parse(inp/'pDM310-AFT.fastq','fastq'))),'length':len(q),'orientation':strand,'rotation':rotation,'identical_bases':identical,'changes':changes,'quality_min':min(q.letter_annotations['phred_quality']),'quality_mean':sum(q.letter_annotations['phred_quality'])/len(q)}
report['FASTQ']['exact_cassette_reference_coordinates_1based']=[453,5330]
(out/'consensus_alignment.txt').write_text(str(a),encoding='utf8')
# Sanger: longest contiguous >=Q20 stretch, local alignment to matching intermediate.
aligner.mode='local'; sang=[]
for n in names:
 if not n.endswith('.ab1'): continue
 r=SeqIO.read(inp/n,'abi'); quals=r.letter_annotations['phred_quality']; runs=[]; start=0
 for i,v in enumerate(quals+[0]):
  if v<20:
   if i>start:runs.append((start,i))
   start=i+1
 lo,hi=max(runs,key=lambda t:t[1]-t[0]) if runs else (0,len(r)); seq=r.seq[lo:hi]
 rn='1a. pV2AT_aldA.dna' if 'EA01' in n else '2a. pV2AT_fucO.dna'; target=str(records[rn].seq).upper()
 opts=[(aligner.align(target,str(z).upper())[0],orientation) for z,orientation in [(seq,'+'),(seq.reverse_complement(),'-')]]
 aa,orientation=max(opts,key=lambda t:t[0].score)
 counts=aa.counts(); sang.append({'file':n,'raw_length':len(r),'quality_filter':'longest Q20 run' if runs else 'NO Q20 BASES; unfiltered local alignment only','selected_start':lo+1,'selected_end':hi,'orientation':orientation,'ref_start':int(aa.coordinates[0,0]+1),'ref_end':int(aa.coordinates[0,-1]),'identities':counts.identities,'mismatches':counts.mismatches,'gaps':counts.gaps})
 (out/(n+'.alignment.txt')).write_text(str(aa),encoding='utf8')
report['Sanger']=sang
(out/'sequence_report.json').write_text(json.dumps(report,indent=2),encoding='utf8')
(out/'features.json').write_text(json.dumps(features,indent=2),encoding='utf8')
(out/'input_hashes.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in inp.iterdir()},indent=2),encoding='utf8')
print(json.dumps(report,indent=2))
