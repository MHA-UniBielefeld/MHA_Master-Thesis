from pathlib import Path
import pandas as pd
import numpy as np
import hashlib,json
from pypdf import PdfReader
root=Path(__file__).parent; out=root/'output'
h=pd.read_csv(out/'hplc_annotated.csv');s=pd.read_csv(out/'hplc_summary.csv')
assert len(h)==90 and not h.duplicated(['source','source_row']).any()
changed=h[h.EG_Area!=h.EG_Area_original]
assert len(changed)==1
r=changed.iloc[0]
assert (r.source,r.source_row,r.HPLC_ID,r.EG_Area_original,r.EG_Area)==('EC1.0_2.txt',74,87,19312,13912)
for source,z in h.groupby('source'):
 raw=pd.read_csv(root/'input'/source,header=None)
 assert np.array_equal(z.EG_Area_original.to_numpy(),raw.iloc[z.source_row.to_numpy()-1,2].to_numpy())
count=0
for _,r in s.iterrows():
 z=h[(h.condition==r.condition)&(h.time_h==r.time_h)]
 for v in ['EG_Area','Glc_Area','EG_pct_provisional','Glc_gL_provisional']:
  assert np.isclose(z[v].mean(),r[v],equal_nan=True)
  assert np.isclose(z[v].std(ddof=1),r[v+'_sd'],equal_nan=True)
  assert z[v].count()==r[v+'_n'];count+=1
c=pd.read_csv(out/'casy_annotated.csv')
c=c.groupby(['group','condition','day'],as_index=False)[['count','viability']].mean()
assert len(c)==90
for _,r in pd.read_csv(out/'casy_summary.csv').iterrows():
 z=c[(c.condition==r.condition)&(c.day==r.day)]
 for v in ['count','viability']:
  assert len(z)==2
  assert np.isclose(z[v].mean(),r[v])
  assert np.isclose(z[v].std(ddof=1),r[v+'_sd']);count+=1
for name,sha in json.loads((out/'input_hashes.json').read_text()).items():assert hashlib.sha256((root/'input'/name).read_bytes()).hexdigest()==sha
for name,source in [('EC1.0.csv','G:/Casy/EC1.0.csv'),('EC1.0_1.txt','G:/HPLC/EC1.0_1.txt'),('EC1.0_2.txt','G:/HPLC/EC1.0_2.txt')]:assert (root/'input'/name).read_bytes()==Path(source).read_bytes()
assert len(PdfReader(out/'all_figures.pdf').pages)==6
assert (root/'index.html').exists() and (root/'concept.html').exists()
text=f'{count} metric summaries independently verified (mean, sample SD, n).\n90 HPLC samples; 90 CASY flask/day records; n=2 flasks in all 45 CASY condition/day summaries.\nAll input hashes and original HPLC/CASY copies match. Six-page figure collection present.\n'
(out/'validation.txt').write_text(text);print(text)
