from pathlib import Path
import pandas as pd,numpy as np,json
R=Path(__file__).parent;checks={}
for date,standard in [('20260401',985),('20260427',843),('20260515',554)]:
 d=R/date;out=d/'output';x=pd.read_csv(out/'areas_raw.csv').set_index('id');n=pd.read_csv(out/'areas_IS_ratio.csv').set_index('id');s=pd.read_csv(out/'all_feature_summaries.csv');m=pd.read_csv(out/'sample_qc.csv').set_index('filename');q=pd.read_csv(next((d/'input').glob('*gnps_quant.csv'))).set_index('row ID')
 assert x.index.is_unique and m.index.is_unique
 assert np.allclose(n.loc[standard],1)
 assert np.allclose(n.to_numpy(),x.div(x.loc[standard],axis=1).to_numpy(),equal_nan=True)
 assert not s.duplicated(['id','scenario','group','time']).any()
 assert (s.n_detected<=s.n_observed).all() and (s.n_observed<=s.n_samples).all()
 assert s[(s.n_observed<2)].sd.isna().all()
 common=x.index.intersection(q.index);err=[]
 for col in x:
  if col+' Peak area' not in q:continue
  a=x.loc[common,col];b=q.loc[common,col+' Peak area'];ok=a>0;err.extend(((a[ok]-b[ok]).abs()/a[ok]).dropna().tolist())
 c=dict(features=len(x),samples=len(m),summary_rows=len(s),max_quant_relative_difference=max(err) if err else None,IS_verified=True,counts_verified=True)
 if date=='20260515':
  a=pd.read_csv(out/'existing_plot_audit.csv');mask=(a.Timepoint==2)&a.Medium.isin(['TA','BHET']);assert mask.sum()==6;assert np.allclose(a.loc[mask,'supplied_terephthalic_over_recomputed'],1.5625);assert np.allclose(a.supplied_normalized_over_recomputed,1);assert np.allclose(a.loc[mask,'corrected_once']/a.loc[mask,'recomputed_IS_ratio'],1.25);c['t2_audit_verified']=True
 if date=='20260427':
  a=pd.read_csv(out/'all_two_sample_halving_scenarios.csv');assert a.halved_samples.nunique()==91;c['halving_pairs_verified']=91
 checks[date]=c
(R/'validation.json').write_text(json.dumps(checks,indent=2));print(json.dumps(checks,indent=2))
