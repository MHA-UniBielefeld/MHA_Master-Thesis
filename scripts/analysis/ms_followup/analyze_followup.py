from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,warnings
warnings.filterwarnings('ignore',category=pd.errors.DtypeWarning)
ROOT=Path(__file__).parent
CFG={'20260401':985,'20260427':843,'20260515':554}
TARGETS={'TPA':165.0193322,'MHET':209.04554695,'BHET':253.0717617,'BHET_formate':299.077239,'ethylene_glycol':61.02950296,'protocatechuate':153.0193322,'hydroxyterephthalate':181.0142468,'catechol':109.02950296,'glycolate':75.0087675,'glyoxylate':72.9931174,'oxalate':88.9880319,'PET_unknown_265':265.14792,'PET_unknown_293':293.17850}
allchecks={}
for date,standard in CFG.items():
 d=ROOT/date;out=d/'output';out.mkdir(exist_ok=True)
 f=pd.read_csv(next((d/'input').glob('*full_feature_table.csv')),low_memory=False).set_index('id')
 a=pd.read_csv(next((d/'input').glob('*annotations.csv')));best=a.sort_values('score',ascending=False).drop_duplicates('id').set_index('id')
 q=pd.read_csv(next((d/'input').glob('*gnps_quant.csv'))).set_index('row ID')
 m=pd.read_csv(d/'input/metadata.csv').set_index('filename'); samples=[c.split(':')[1] for c in f if c.startswith('datafile:') and c.endswith(':area')]
 missing=list(m.index.difference(samples));extra=list(set(samples)-set(m.index));m=m.reindex(samples)
 for s in extra:m.loc[s,'Medium']='MeOH' if 'MeOH' in s else 'UNKNOWN'
 if 'Timepoint' not in m:m['Timepoint']=0
 m['Timepoint']=m.Timepoint.fillna(-1)
 X=pd.DataFrame({s:f['datafile:'+s+':area'] for s in samples});state=pd.DataFrame({s:f['datafile:'+s+':feature_state'] for s in samples})
 I=X.loc[standard];N=X.div(I.where(I>0),axis=1)
 m['IS_area']=I;m['IS_state']=state.loc[standard];m['n_detected']=(state=='DETECTED').sum();m['sum_feature_area']=X.sum();m.to_csv(out/'sample_qc.csv')
 f[['mz','rt','fragment_scans']].join(best[['compound_name','score','adduct','mol_formula']]).assign(detected_n=(state=='DETECTED').sum(axis=1),observed_n=X.notna().sum(axis=1)).to_csv(out/'feature_catalog.csv')
 X.to_csv(out/'areas_raw.csv');N.to_csv(out/'areas_IS_ratio.csv');state.to_csv(out/'feature_states.csv')
 candidates=[]
 for name,mass in TARGETS.items():
  ppm=(f.mz-mass)/mass*1e6
  for i in f.index[ppm.abs()<=5]:candidates.append(dict(target=name,id=i,mz=f.at[i,'mz'],rt=f.at[i,'rt'],ppm=ppm[i],annotation=best.at[i,'compound_name'] if i in best.index else '',detected_n=(state.loc[i]=='DETECTED').sum()))
 T=pd.DataFrame(candidates);T.to_csv(out/'target_candidates.csv',index=False)
 scenarios={'raw':X,'IS_ratio':N}
 if date!='20260427':
  factor=pd.Series(1.,index=samples);factor[(m.Timepoint==2)&m.Medium.isin(['TA','BHET'])]=1.25
  scenarios['raw_t2_x1.25_hypothesis']=X.mul(factor,axis=1);scenarios['IS_t2_x1.25_hypothesis']=N.mul(factor,axis=1)
 else:
  factor=pd.Series(1.,index=samples);factor.loc[['BW1.raw','BW3.raw']]=.5
  scenarios['raw_BW_half_hypothesis']=X.mul(factor,axis=1);scenarios['IS_BW_half_hypothesis']=N.mul(factor,axis=1)
 summaries=[]
 for scenario,Z in scenarios.items():
  for (g,t),idx in m.groupby(['Medium','Timepoint']).groups.items():
   z=Z[idx];summaries.append(pd.DataFrame(dict(id=f.index,scenario=scenario,group=g,time=t,n_samples=len(idx),n_observed=z.notna().sum(axis=1),n_detected=(state[idx]=='DETECTED').sum(axis=1),mean=z.mean(axis=1),median=z.median(axis=1),sd=z.std(axis=1),min=z.min(axis=1),max=z.max(axis=1))).reset_index(drop=True))
 S=pd.concat(summaries,ignore_index=True);S.to_csv(out/'all_feature_summaries.csv',index=False)
 S[S.id.isin(T.id)].merge(T,on='id').to_csv(out/'target_summaries.csv',index=False)
 ratios=[]
 for s in samples:
  peers=m.index[(m.Medium==m.at[s,'Medium'])&(m.Timepoint==m.at[s,'Timepoint'])&(m.index!=s)]
  if not len(peers):continue
  ref=X[peers].median(axis=1);ok=(X[s]>0)&(ref>0)&(state[s]=='DETECTED')&(state[peers]=='DETECTED').all(axis=1);r=X.loc[ok,s]/ref[ok]
  ratios.append(dict(sample=s,peer_n=len(peers),detected_common_n=len(r),sample_over_peer_median=r.median(),q25=r.quantile(.25),q75=r.quantile(.75),IS_over_peer=I[s]/I[peers].median()))
 pd.DataFrame(ratios).to_csv(out/'concentration_diagnostics.csv',index=False)
 effects=[]
 if date!='20260427':
  for g,idx in m[m.Medium!='MeOH'].groupby('Medium').groups.items():
   times=sorted(m.loc[idx,'Timepoint'].unique());t0,t1=times[0],times[-1]
   for i in f.index:
    early=m.loc[idx].index[m.loc[idx,'Timepoint']==t0];late=m.loc[idx].index[m.loc[idx,'Timepoint']==t1]
    ev=N.loc[i,early];lv=N.loc[i,late];ratio=lv.median()/ev.median() if ev.median()>0 else np.nan
    effects.append(dict(id=i,group=g,first_time=t0,last_time=t1,n_first=ev.count(),n_last=lv.count(),median_ratio_end_start=ratio,independent_samples=True))
 pd.DataFrame(effects).to_csv(out/'independent_endpoint_changes.csv',index=False)
 blank=m.index[m.Medium=='MeOH'];qc={}
 if len(blank):
  blankmed=X[blank].median(axis=1);bs=[]
  for g,idx in m[m.Medium!='MeOH'].groupby('Medium').groups.items():
   bs.append(pd.DataFrame(dict(id=f.index,group=g,sample_median=X[idx].median(axis=1),blank_median=blankmed,sample_over_blank=X[idx].median(axis=1)/blankmed,n_blank_observed=X[blank].notna().sum(axis=1))))
  pd.concat(bs).to_csv(out/'blank_comparison.csv',index=False)
 checks=dict(features=len(f),samples=len(samples),missing_metadata_samples=missing,unmapped_data_samples=extra,quant_missing_ids=sorted(set(f.index)-set(q.index)),standard_id=standard,hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (d/'input').glob('*')})
 (out/'checks.json').write_text(json.dumps(checks,indent=2));allchecks[date]={k:v for k,v in checks.items() if k not in ['hashes','quant_missing_ids']}
 print('\nEXPERIMENT',date);print(m[['Medium','Timepoint','IS_area','IS_state']].to_string());print(T.to_string(index=False));print('CORE normalized medians');print(S[(S.scenario=='IS_ratio')&S.id.isin(T[T.target.isin(['TPA','MHET','BHET','BHET_formate'])].id)].pivot_table(index=['id','group'],columns='time',values='median').round(6).to_string())
(ROOT/'checks_overview.json').write_text(json.dumps(allchecks,indent=2))
