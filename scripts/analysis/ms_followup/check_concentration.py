from pathlib import Path
import pandas as pd,numpy as np
d=Path(__file__).parent/'20260427/output';n=pd.read_csv(d/'areas_IS_ratio.csv').set_index('id');s=pd.read_csv(d/'feature_states.csv').set_index('id');m=pd.read_csv(d/'sample_qc.csv').set_index('filename')
ref=m.index[~m.Medium.isin(['BW','MeOH'])];v=n[ref];med=v.median(axis=1);iq=(v.quantile(.75,axis=1)-v.quantile(.25,axis=1))/med
ok=(iq<.25)&((s[ref]=='DETECTED').sum(axis=1)>=10)&(med>0)
r=n.loc[ok].div(med[ok],axis=0);out=pd.DataFrame({'sample':r.columns,'median_over_reference':r.median(),'q25':r.quantile(.25),'q75':r.quantile(.75),'n_features':ok.sum()});out.to_csv(d/'stable_reference_concentration.csv',index=False);print(out.to_string(index=False))
