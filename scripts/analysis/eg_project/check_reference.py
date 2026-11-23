"""Compare local variant contexts with deposited pDM310; audit full repeat Q."""
import contextlib,io,runpy,json,re
from pathlib import Path
root=Path(__file__).parent
with contextlib.redirect_stdout(io.StringIO()):
 d=runpy.run_path(str(root/'analyze_variants.py'))
SeqIO=d['SeqIO'];np=d['np'];ref=d['ref'];q=d['qseq'];quals=d['quals']
pub=SeqIO.read(root/'input/pDM310_EU908845.gb','genbank');p=str(pub.seq).upper();p2=p+p
rows=[]
for e in d['events']:
 a,b=e['a'],e['b'];r=ref[max(0,a-40):b+40];alt=ref[max(0,a-40):a]+e['alt']+ref[b:b+40]
 hit=p2.find(r);ahit=p2.find(alt)
 row={'id':e['id'],'published_reference_context':hit>=0,'published_alternative_context':ahit>=0,'published_reference_context_start_1based':hit+1 if hit>=0 else None}
 if hit>=0:
  pos=(hit+min(40,a))%len(p)
  row['published_features']=[{'type':f.type,'location':str(f.location),'qualifiers':f.qualifiers} for f in pub.features if f.type!='source' and int(f.location.start)<=pos<int(f.location.end)]
 if e['homopolymer_base']:
  c,t=e['c'],e['d'];base=e['homopolymer_base']
  while c>0 and q[c-1]==base:c-=1
  while t<len(q) and q[t]==base:t+=1
  v=quals[c:t]
  row.update(repeat_query_length=t-c,repeat_Q_min=int(min(v)),repeat_Q_median=float(np.median(v)),repeat_Q_below20=int(sum(v<20)),repeat_Q_below30=int(sum(v<30)))
 rows.append(row)
result={'accession':pub.id,'length':len(pub),'description':pub.description,'comparisons':rows}
(root/'output/reference_audit.json').write_text(json.dumps(result,indent=2),encoding='utf8')
for row in rows:print(row['id'],row['published_reference_context'],row['published_alternative_context'],row.get('repeat_query_length'),row.get('repeat_Q_min'),row.get('repeat_Q_median'),[(f['type'],f['qualifiers'].get('gene'),f['qualifiers'].get('product')) for f in row.get('published_features',[])])
