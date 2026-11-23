from pathlib import Path
import pandas as pd, numpy as np, re, json, html, hashlib
root=Path(__file__).parent
out=root/'output'; out.mkdir(exist_ok=True)
f=pd.read_csv(root/'input/mzwizard_PKS13_neg_full_feature_table.csv').set_index('id')
q=pd.read_csv(root/'input/mzwizard_PKS13_neg_iimn_gnps_quant.csv').set_index('row ID')
a=pd.read_csv(root/'input/mzwizard_PKS13_neg_annotations.csv')
best=a.sort_values('score',ascending=False).drop_duplicates('id').set_index('id')
samples=[c.split(':')[1] for c in f if c.startswith('datafile:') and c.endswith(':area')]
meta=pd.DataFrame([dict(sample=s,group=s[0],day=int(s.split('_')[1]),flask=int(s.split('_')[2].split('.')[0])) for s in samples]).set_index('sample')
X=pd.DataFrame({s:f['datafile:'+s+':area'] for s in samples})
states=pd.DataFrame({s:f['datafile:'+s+':feature_state'] for s in samples})
meta['sum_feature_area']=X.sum(); meta['nonmissing']=X.notna().sum(); meta['detected']=(states=='DETECTED').sum();meta['estimated']=(states=='ESTIMATED').sum()
meta.to_csv(out/'sample_qc.csv')
rows=[]
for s in samples:
 g,d,r=meta.loc[s,['group','day','flask']]; peers=meta.index[(meta.group==g)&(meta.day==d)&(meta.flask!=r)]
 ref=X[peers].median(axis=1); valid=(X[s]>0)&(ref>0)&(X[peers].notna().sum(axis=1)==len(peers))
 ratio=ref[valid]/X.loc[valid,s]
 det=valid&(states[s]=='DETECTED')&((states[peers]=='DETECTED').all(axis=1))
 rr=ref[det]/X.loc[det,s]
 rows.append(dict(sample=s,n=len(ratio),factor=ratio.median(),q25=ratio.quantile(.25),q75=ratio.quantile(.75),detected_n=len(rr),detected_factor=rr.median(),within_twofold=np.mean(abs(np.log2(ratio/ratio.median()))<=1),sum_factor=ref.sum()/X[s].sum()))
 dil=pd.DataFrame({'id':f.index,'ratio_reference_over_sample':ref/X[s],'detected_all':det});dil.to_csv(out/(s+'_ratios.csv'),index=False) if s in ['B_4_1.raw','B_5_1.raw'] else None
dil=pd.DataFrame(rows); dil.to_csv(out/'dilution_diagnostics.csv',index=False)
summ=[]; effects=[]
for scenario in ['included','excluded']:
 ss=[s for s in samples if scenario=='included' or s not in ['B_4_1.raw','B_5_1.raw']]
 for (g,d),m in meta.loc[ss].groupby(['group','day']):
  z=X[m.index]; z0=z.fillna(0)
  for i in f.index:
   summ.append(dict(scenario=scenario,id=i,group=g,day=d,n_samples=len(m),n_observed=z.loc[i].count(),n_detected=(states.loc[i,m.index]=='DETECTED').sum(),mean=z.loc[i].mean(),median=z.loc[i].median(),sd=z.loc[i].std(),mean_zero=z0.loc[i].mean()))
 for g in ['B','H','P']:
  for i in f.index:
   slopes=[]; end=[]
   for r in [1,2,3]:
    m=meta.loc[ss]; m=m[(m.group==g)&(m.flask==r)].sort_values('day'); v=X.loc[i,m.index]; ok=v>0
    if ok.sum()>=4: slopes.append(np.polyfit(m.day[ok],np.log2(v[ok]),1)[0])
    s0=f'{g}_0_{r}.raw';s5=f'{g}_5_{r}.raw'
    if s0 in ss and s5 in ss and X.at[i,s0]>0 and X.at[i,s5]>0:end.append(np.log2(X.at[i,s5]/X.at[i,s0]))
   effects.append(dict(scenario=scenario,id=i,group=g,n_slopes=len(slopes),median_log2_slope=np.median(slopes) if slopes else np.nan,n_positive_slopes=sum(v>0 for v in slopes),n_endpoint_pairs=len(end),median_log2_end_start=np.median(end) if end else np.nan))
S=pd.DataFrame(summ);S.to_csv(out/'timecourses_both_scenarios.csv',index=False)
E=pd.DataFrame(effects);E.to_csv(out/'within_flask_effects.csv',index=False)
catalog=f[['mz','rt','fragment_scans']].join(best[['compound_name','score','adduct','mol_formula']]);catalog['observed_n']=X.notna().sum(axis=1);catalog['detected_n']=(states=='DETECTED').sum(axis=1)
for g in ['B','P']:
 ratios=[]
 for d in range(6):
  b=S[(S.scenario=='excluded')&(S.group==g)&(S.day==d)].set_index('id')['median'];h=S[(S.scenario=='excluded')&(S.group=='H')&(S.day==d)].set_index('id')['median'];ratios.append(np.log2(b/h))
 catalog[g+'_max_abs_log2_vs_H']=pd.concat(ratios,axis=1).abs().max(axis=1)
catalog.to_csv(out/'feature_catalog.csv')
targets={'TPA':('C8H6O4',166.02660867),'MHET':('C10H10O5',210.05282342),'BHET':('C12H14O6',254.07903817),'ethylene_glycol':('C2H6O2',62.03677943)}
t=[]
for name,(formula,mass) in targets.items():
 for ad,offset in [('M-H',-1.00727647),('M+formate',44.998201),('M+Cl',34.969402)]:
  theo=mass+offset; ppm=(f.mz-theo)/theo*1e6
  for i in f.index[ppm.abs()<10]:t.append(dict(target=name,formula=formula,adduct=ad,id=i,mz=f.at[i,'mz'],rt=f.at[i,'rt'],ppm=ppm[i]))
pd.DataFrame(t).to_csv(out/'target_mass_screen.csv',index=False)
checks={'full_features':len(f),'quant_features':len(q),'samples':len(samples),'full_only_ids':sorted(set(f.index)-set(q.index)),'groups':meta.groupby('group').size().to_dict(),'input_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (root/'input').glob('*')}}
diff=[]
for s in samples:
 c=s+' Peak area'; ix=q.index.intersection(f.index);v=X.loc[ix,s]; w=q.loc[ix,c];ok=v.notna()&(v!=0);diff.extend(((v[ok]-w[ok]).abs()/v[ok]).tolist())
checks['quant_vs_full_max_relative_difference']=max(diff)
(out/'checks.json').write_text(json.dumps(checks,indent=2))
def plot(i):
 parts=['<svg viewBox="0 0 720 230" role="img">'];vals=X.loc[i]; mx=np.log10(1+vals.max());colors={'B':'#bc4034','H':'#45764b','P':'#246ab4'}
 parts.append('<text x="8" y="16">log10(1 + Peakfläche); B rot · H grün · P blau; × Ausschlusskandidat</text>')
 for d in range(6):parts.append(f'<text x="{45+d*125}" y="222">{d}</text>')
 for g in ['B','H','P']:
  for r in [1,2,3]:
   pts=[]
   for s in samples:
    if meta.at[s,'group']!=g or meta.at[s,'flask']!=r or pd.isna(vals[s]):continue
    x=50+meta.at[s,'day']*125;y=195-165*np.log10(1+vals[s])/mx;pts.append(f'{x},{y:.2f}')
    parts.append(f'<circle cx="{x}" cy="{y}" r="3" fill="{colors[g]}"/><title>{s}: {vals[s]}</title>')
    if s in ['B_4_1.raw','B_5_1.raw']:parts.append(f'<text x="{x-5}" y="{y+5}" fill="black">×</text>')
   parts.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{colors[g]}" opacity="0.6"/>')
 parts.append('</svg>');return ''.join(parts)
pages=[]
priority=[77]+[i for i in catalog.sort_values('P_max_abs_log2_vs_H',ascending=False).index if i!=77]
for i in priority:
 c=catalog.loc[i];name=c.compound_name if pd.notna(c.compound_name) else 'Unbekannt'
 table=S[(S.id==i)&(S.group=='B')][['scenario','day','n_samples','n_observed','mean','sd']].round(2).to_html(index=False)
 pages.append(f'<details id="f{i}"><summary>#{i} · m/z {c.mz:.5f} · RT {c.rt:.3f} · {html.escape(name)} · DETECTED {c.detected_n}/53</summary>{plot(i)}<p>Linien verbinden denselben Kolben. Fehlende Werte nicht als Null gewertet; Linien können fehlende Tage überbrücken. Bibliotheksname ist ein Kandidat, keine Bestätigung.</p>{table}</details>')
(out/'feature_atlas.html').write_text('<!doctype html><meta charset="utf-8"><title>MS Feature-Atlas</title><style>body{font:16px system-ui;max-width:1100px;margin:32px auto;color:#203040}summary{padding:14px;background:#edf2f5;cursor:pointer}details{margin:8px 0}svg{width:100%;max-width:850px}td,th{padding:6px}table{font-size:13px}</style><h1>MS Feature-Atlas: alle 183 Features</h1><p>53 Proben; drei Gruppen; Tage 0–5. Peakflächen ohne Konzentrationskalibrierung. Sortiert nach maximalem PET/HL5-Kontrast, TPA-Kandidat zuerst. Große Kontraste bei wenigen Nachweisen sind unsicher.</p>'+''.join(pages),encoding='utf-8')
print(json.dumps(checks,indent=2));print(dil[dil['sample'].isin(['B_4_1.raw','B_5_1.raw'])].to_string(index=False));print(S[(S.id==77)&(S.group=='B')].to_string(index=False));print(catalog.sort_values('P_max_abs_log2_vs_H',ascending=False).head(15).to_string())
