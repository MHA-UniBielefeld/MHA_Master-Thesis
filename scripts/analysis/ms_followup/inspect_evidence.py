from pathlib import Path
import pandas as pd,numpy as np
R=Path(__file__).parent
for date,ids in [('20260401',[298,238,196,188,1265,859,949,996]),('20260427',[696,804,904,913,917,677]),('20260515',[452,516,614,634,119,120,223,1084,1032])]:
 d=R/date/'output';s=pd.read_csv(d/'all_feature_summaries.csv');m=pd.read_csv(d/'sample_qc.csv');c=pd.read_csv(d/'feature_catalog.csv').set_index('id')
 print('\n',date,'IS CV',m.IS_area.std()/m.IS_area.mean())
 z=s[(s.scenario=='IS_ratio')&s.id.isin(ids)&(s.group!='MeOH')]
 print(z.pivot_table(index=['id','group'],columns='time',values='median').round(5).to_string())
 if date=='20260401':
  x=pd.read_csv(d/'areas_IS_ratio.csv').set_index('id'); print('TA individual',x.loc[859,m[m.Medium=='TA'].filename].to_string())
 if date=='20260515':
  x=pd.read_csv(d/'areas_IS_ratio.csv').set_index('id');print('TA individual',x.loc[452,m[m.Medium=='TA'].filename].to_string());print('BHET core raw t1 sample',pd.read_csv(d/'areas_raw.csv').set_index('id').loc[[516,614,634],['MHA_25.raw','MHA_13.raw','MHA_27.raw']].to_string())
