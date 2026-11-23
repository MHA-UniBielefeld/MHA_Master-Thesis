"""Consensus-supported candidate differences, not validated biological mutations."""
from pathlib import Path
import sys,json,csv,zipfile,io,hashlib
import numpy as np
sys.path.insert(0,str(Path(__file__).parent/'python_lib'))
from Bio import SeqIO,Align
from Bio.Seq import Seq
root=Path(__file__).parent; out=root/'output'; out.mkdir(exist_ok=True)
refrec=SeqIO.read(root/'input/7a. pDM_AFT.dna','snapgene'); ref=str(refrec.seq).upper()
query=SeqIO.read(root/'input/pDM310-AFT.fastq','fastq')
previous=json.loads((out/'sequence_report.json').read_text())['FASTQ']
assert previous['orientation']=='-'
rot=previous['rotation']; qseq=str(query.seq.reverse_complement()).upper(); quals=np.array(query.letter_annotations['phred_quality'][::-1])
qseq=qseq[rot:]+qseq[:rot]; quals=np.concatenate([quals[rot:],quals[:rot]])
aligner=Align.PairwiseAligner(scoring='blastn'); aligner.mode='global'
alignment=aligner.align(ref,qseq)[0]; events=[]; ref_to_query={}
for k in range(alignment.coordinates.shape[1]-1):
 a,b=map(int,alignment.coordinates[0,k:k+2]);c,d=map(int,alignment.coordinates[1,k:k+2])
 if b-a==d-c:
  for i,j in zip(range(a,b),range(c,d)):
   ref_to_query[i]=j
   if ref[i]!=qseq[j]:events.append(dict(a=i,b=i+1,c=j,d=j+1,ref=ref[i],alt=qseq[j],kind='SNV'))
 else:events.append(dict(a=a,b=b,c=c,d=d,ref=ref[a:b],alt=qseq[c:d],kind='INS' if a==b else 'DEL'))
features=[f for f in refrec.features if f.type not in ['source','primer_bind']]
parent=str(SeqIO.read(root/'input/6. pDM310_Venus-TEV.dna','snapgene').seq).upper()
def circular_has(seq,pattern):return pattern in seq+seq
for num,e in enumerate(events,1):
 a,b,c,d=[e[k] for k in ['a','b','c','d']]
 e['id']=f'V{num:02d}'
 e['position']=str(a+1) if e['kind']=='SNV' else (f'{a}_{a+1}ins' if a==b else f'{a+1}_{b}del')
 e['query_position_original_1based']=[len(query)-((j+rot)%len(query)) for j in range(c,d)]
 e['allele_Q_min']=int(min(quals[c:d])) if d>c else None
 e['allele_Q_median']=float(np.median(quals[c:d])) if d>c else None
 flank=list(quals[max(0,c-5):c])+list(quals[d:min(len(quals),d+5)])
 e['flank5_Q_min']=int(min(flank));e['flank5_Q_median']=float(np.median(flank))
 local=quals[max(0,c-5):min(len(quals),d+5)]
 e['local_Q_min']=int(min(local))
 # Conservative local review: a high-Q call next to a weak indel is not isolated evidence.
 score=e['local_Q_min']
 e['support']='A: high consensus support' if score>=30 else ('B: intermediate consensus support' if score>=20 else 'C: low consensus support')
 e['support_basis']='minimum called-base and 5-base flanking Q; indirect for deletion'
 overlaps=[f for f in features if (int(f.location.start)<b and int(f.location.end)>a) if a!=b] if a!=b else [f for f in features if int(f.location.start)<a<int(f.location.end)]
 e['features']='; '.join(f.qualifiers.get('label',[f.type])[0] for f in overlaps) or 'unannotated backbone'
 e['reference_context']=ref[max(0,a-25):a]+'['+(e['ref'] or '-')+']'+ref[b:b+25]
 e['query_context']=qseq[max(0,c-25):c]+'['+(e['alt'] or '-')+']'+qseq[d:d+25]
 # Equivalent placement range for pure homopolymer indels. Coordinates in homopolymers are not unique.
 allele=e['alt'] or e['ref'];e['homopolymer_base']='';e['homopolymer_reference_span']=''
 if e['kind']!='SNV' and len(set(allele))==1:
  base=allele[0];l=a;r=b
  while l>0 and ref[l-1]==base:l-=1
  while r<len(ref) and ref[r]==base:r+=1
  if r-l>1:e['homopolymer_base']=base;e['homopolymer_reference_span']=f'{l+1}-{r} ({r-l} bases)'
 e['repeat_Q_min']=None;e['repeat_Q_median']=None;e['repeat_query_length']=None
 if e['homopolymer_base']:
  left=c;right=d;base=e['homopolymer_base']
  while left>0 and qseq[left-1]==base:left-=1
  while right<len(qseq) and qseq[right]==base:right+=1
  rq=quals[left:right]
  e['repeat_Q_min']=int(min(rq));e['repeat_Q_median']=float(np.median(rq));e['repeat_query_length']=right-left
  score=min(score,e['repeat_Q_min'])
  e['support']='A: high consensus support' if score>=30 else ('B: intermediate consensus support' if score>=20 else 'C: low consensus support')
  e['support_basis']+='; includes entire affected homopolymer'
 e['parent_reference_context_match']=circular_has(parent,ref[max(0,a-40):min(len(ref),b+40)])
 e['parent_alternative_context_match']=circular_has(parent,ref[max(0,a-40):a]+e['alt']+ref[b:min(len(ref),b+40)])
 e['sequence_effect']='noncoding or intergenic; direction of regulatory effect not inferable'
 for f in overlaps:
  if f.type!='CDS':continue
  label=f.qualifiers.get('label',['CDS'])[0];start,end=int(f.location.start),int(f.location.end)
  mutated=ref[start:a]+e['alt']+ref[b:end]
  original=ref[start:end]
  if f.location.strand==-1:original=str(Seq(original).reverse_complement());mutated=str(Seq(mutated).reverse_complement())
  origaa=str(Seq(original[:len(original)//3*3]).translate());altaa=str(Seq(mutated[:len(mutated)//3*3]).translate())
  delta=len(mutated)-len(original)
  e['sequence_effect']=f'{label}: '+('frameshift in supplied annotation' if delta%3 else f'in-frame length change {delta//3:+d} aa')
  e['coding_detail']={'label':label,'delta_nt':delta,'reference_aa':origaa,'alternative_aa':altaa,'reference_first_stop':origaa.find('*')+1,'alternative_first_stop':altaa.find('*')+1,'is_partial_annotation':label=="D1'"}
 # Reconstruct original FASTQ calls and Q for every called allele base.
 for j,rawpos in zip(range(c,d),e['query_position_original_1based']):
  assert query.letter_annotations['phred_quality'][rawpos-1]==int(quals[j])
  assert str(Seq(str(query.seq[rawpos-1])).complement()).upper()==qseq[j]
assert len(events)==29
# Events reconstruct the rotated consensus exactly.
chunks=[];last=0
for e in events:chunks.extend([ref[last:e['a']],e['alt']]);last=e['b']
chunks.append(ref[last:]);assert ''.join(chunks)==qseq
assert ref[452:5330] in qseq
z=zipfile.ZipFile('C:/Users/matth/Downloads/Sequencing_results.zip')
supplied=SeqIO.read(io.BytesIO(z.read('pDM310_AFT.dna')),'snapgene')
meta={'reference':'7a. pDM_AFT.dna','reference_length':len(ref),'consensus_length':len(qseq),'orientation':'reverse complement','rotation':rot,'thresholds':'A>=30; B 20-29; C<20. Minimum called/inserted bases and 5-base flanks for all events; deletions have no direct Q. Heuristic review classes, not posterior mutation probabilities.','result_zip_snapgene_sequence_matches_design':str(supplied.seq).upper()==ref,'result_zip_fastq_matches_input':z.read('pDM310-AFT.fastq')==(root/'input/pDM310-AFT.fastq').read_bytes(),'reference_sha256':hashlib.sha256((root/'input/7a. pDM_AFT.dna').read_bytes()).hexdigest(),'FASTQ_sha256':hashlib.sha256((root/'input/pDM310-AFT.fastq').read_bytes()).hexdigest()}
(out/'variant_audit.json').write_text(json.dumps({'metadata':meta,'variants':events},indent=2),encoding='utf8')
meta['thresholds']+=' For homopolymer indels, also include the minimum Q of the entire affected consensus homopolymer.'
(out/'variant_audit.json').write_text(json.dumps({'metadata':meta,'variants':events},indent=2),encoding='utf8')
fields=['id','position','kind','ref','alt','features','allele_Q_min','allele_Q_median','flank5_Q_min','flank5_Q_median','repeat_Q_min','repeat_Q_median','repeat_query_length','support','support_basis','homopolymer_reference_span','sequence_effect','parent_reference_context_match','parent_alternative_context_match','reference_context','query_context']
with (out/'variant_audit.csv').open('w',newline='',encoding='utf-8-sig') as f:
 w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(events)
print(json.dumps(meta,indent=2))
for e in events:print(e['id'],e['position'],e['ref'] or '-',e['alt'] or '-',e['features'],'Q',e['allele_Q_min'],'flank',e['flank5_Q_min'],e['support'],e['sequence_effect'])
for e in events:
 if 'coding_detail' in e:print('CODING',e['id'],json.dumps(e['coding_detail']))
report=root/'VARIANT_REVIEW.md'
if report.exists():
 body=report.read_text(encoding='utf8').split('<!-- VARIANT_TABLE -->')[0]
 rows=['| ID | Referenzposition | Änderung | Annotation | Q-Aufruf | Q-Flanke | Q-Repeat min. | Klasse | Homopolymer (Referenz) |','|---|---|---|---|---:|---:|---:|---|---|']
 for e in events:
  change=(e['ref']+'>'+e['alt']) if e['kind']=='SNV' else (('+'+e['alt']) if e['kind']=='INS' else ('−'+e['ref']))
  if len(change)>24:change=f"+{len(e['alt'])} nt"
  label=e['features'] if e['id']!='V02' else 'TRE / Grenze P-act15'
  rows.append(f"| {e['id']} | {e['position']} | {change} | {label} | {e['allele_Q_min'] if e['allele_Q_min'] is not None else '–'} | {e['flank5_Q_min']} | {e['repeat_Q_min'] if e['repeat_Q_min'] is not None else '–'} | {e['support'][0]} | {e['homopolymer_reference_span'] or '–'} |")
 report.write_text(body+'<!-- VARIANT_TABLE -->\n\n'+'\n'.join(rows)+'\n',encoding='utf8')
