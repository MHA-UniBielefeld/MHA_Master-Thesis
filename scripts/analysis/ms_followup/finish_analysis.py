from pathlib import Path
import sys,os,itertools,json,html
ROOT=Path(__file__).parent
sys.path.insert(0,str(ROOT/'deps'));os.environ['MPLCONFIGDIR']=str(ROOT/'.mplconfig')
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
colors={'WT':'#555555','HL5':'#555555','BHET':'#d17a00','BW':'#157b54','TA':'#3975be','TAWT':'#8955a5','MeOH':'#999999'}
selected={'20260401':[859,949,996,1021,1016,1030],'20260427':[696,804,904,917,913,831],'20260515':[452,516,614,634,631,530]}
labels=['TPA candidate, early RT','MHET candidate, early RT','BHET formate candidate','BHET [M-H] candidate','MHET mass, late RT','TPA mass, late RT']
for date,ids in selected.items():
 out=ROOT/date/'output';m=pd.read_csv(out/'sample_qc.csv').set_index('filename');N=pd.read_csv(out/'areas_IS_ratio.csv').set_index('id');X=pd.read_csv(out/'areas_raw.csv').set_index('id');st=pd.read_csv(out/'feature_states.csv').set_index('id');cat=pd.read_csv(out/'feature_catalog.csv').set_index('id');S=pd.read_csv(out/'all_feature_summaries.csv');T=pd.read_csv(out/'target_candidates.csv')
 fig,axs=plt.subplots(2,3,figsize=(15,8),layout='constrained')
 for ax,i,label in zip(axs.flat,ids,labels):
  c=cat.loc[i];ax.set_title(f'{label}\nm/z {c.mz:.5f}, RT {c.rt:.3f}, #{i}')
  for g,idx in m[m.Medium!='MeOH'].groupby('Medium',sort=False).groups.items():
   mm=m.loc[idx];xx=mm.Timepoint.to_numpy(float) if date!='20260427' else np.full(len(idx),list(m.Medium.unique()).index(g),float)
   for k,s in enumerate(idx):
    v=N.at[i,s]
    if pd.notna(v) and v>0:ax.scatter(xx[k]+(float(mm.at[s,'Replicate'])-2)*.055,v,s=28,facecolors=colors[g] if st.at[i,s]=='DETECTED' else 'none',edgecolors=colors[g],alpha=.8)
   if date!='20260427':
    med=[N.loc[i,mm.index[mm.Timepoint==t]].median() for t in sorted(mm.Timepoint.unique())];ax.plot(sorted(mm.Timepoint.unique()),med,color=colors[g],label=g)
    if date=='20260515' and g in ['TA','BHET']:
     vv=N.loc[i,mm.index[mm.Timepoint==2]].median()*1.25;ax.scatter([2],[vv],marker='D',color=colors[g],s=35)
   else:ax.plot([],[],color=colors[g],label=g)
  if date=='20260427':
   gs=list(m.Medium.unique());ax.set_xticks(range(len(gs)),gs,rotation=35)
  else:ax.set_xlabel('Timepoint (1-day intervals)')
  blanks=m.index[m.Medium=='MeOH']
  if len(blanks) and N.loc[i,blanks].median()>0:ax.axhline(N.loc[i,blanks].median(),color='#aaa',ls=':',label='MeOH median')
  ax.set_yscale('log');ax.set_ylabel('Peak area / coumaric acid area');ax.legend(fontsize=8,ncol=2)
 fig.suptitle(f'{date}: independent samples; filled = DETECTED, open = ESTIMATED; lines = group medians\nMay diamonds: t2 median multiplied once by 1.25. No concentration correction in other panels.',fontsize=12)
 fig.savefig(out/'core_signals.png',dpi=170);fig.savefig(out/'core_signals.svg');plt.close(fig)
 # Full feature screening: effect size and strict per-time detection support.
 ranks=[]
 for i in cat.index:
  z=S[(S.id==i)&(S.scenario=='IS_ratio')&(S.group!='MeOH')];valid=z[(z.n_detected>=2)&(z['median']>0)]
  if len(valid)>=2:
   lo=valid.loc[valid['median'].idxmin()];hi=valid.loc[valid['median'].idxmax()]
   ranks.append(dict(id=i,max_log2_span=np.log2(hi['median']/lo['median']),low_group=lo.group,low_time=lo.time,high_group=hi.group,high_time=hi.time,supported_cells=len(valid)))
 rank=pd.DataFrame(ranks).merge(cat,on='id').sort_values('max_log2_span',ascending=False);rank.to_csv(out/'exploratory_ranking.csv',index=False)
 # Co-variation cannot establish identity; preserve precise RT separately.
 pairs=[]
 for i,j in itertools.combinations(ids,2):
  valid=(N.loc[i]>0)&(N.loc[j]>0)&m.Medium.isin(['BHET','BW']);v=N.columns[valid]
  if len(v)>=3:pairs.append(dict(id1=i,id2=j,n=len(v),spearman=spearmanr(N.loc[i,v],N.loc[j,v]).statistic,rt_difference=abs(cat.at[i,'rt']-cat.at[j,'rt'])))
 pd.DataFrame(pairs).to_csv(out/'core_covariation.csv',index=False)
 # Full searchable atlas: independent points, no linking of replicate numbers.
 data={'samples':[dict(name=s,group=m.at[s,'Medium'],time=float(m.at[s,'Timepoint']),rep=None if pd.isna(m.at[s,'Replicate']) else float(m.at[s,'Replicate'])) for s in N.columns], 'features':[dict(id=int(i),mz=float(cat.at[i,'mz']),rt=float(cat.at[i,'rt']),name=str(cat.at[i,'compound_name']) if pd.notna(cat.at[i,'compound_name']) else 'unannotiert',raw=[None if pd.isna(v) else float(v) for v in X.loc[i]],norm=[None if pd.isna(v) else float(v) for v in N.loc[i]],state=st.loc[i].tolist()) for i in N.index]}
 template='''<!doctype html><meta charset="utf-8"><title>MS Feature-Atlas DATE</title><style>body{font:16px system-ui;max-width:1200px;margin:30px auto;color:#203040}input,select{font:inherit;padding:7px;margin:5px}svg{width:100%;border:1px solid #ddd}td,th{padding:6px;text-align:right}table{border-collapse:collapse}tr:nth-child(even){background:#f0f3f5}</style><h1>MS Feature-Atlas DATE</h1><p>Unabhängige Proben pro Zeitpunkt. Leere Kreise: ESTIMATED; gefüllte Kreise: DETECTED. Keine Konzentrationskalibrierung. Fehlende Werte werden ausgelassen.</p><input id="search" placeholder="Feature-ID, Masse oder Name"><select id="pick"></select><select id="mode"><option value="norm">Fläche / Coumarsäure</option><option value="raw">Rohfläche</option></select><div id="info"></div><svg id="plot" viewBox="0 0 1100 430"></svg><div id="table"></div><script>const D=DATA; const colors={WT:'#555555',HL5:'#555555',BHET:'#d17a00',BW:'#157b54',TA:'#3975be',TAWT:'#8955a5',MeOH:'#999999'};let filtered=D.features; const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;');function fill(){filtered=D.features.filter(f=>(f.id+' '+f.mz+' '+f.name).toLowerCase().includes(search.value.toLowerCase()));pick.innerHTML=filtered.map(f=>`<option value="${f.id}">#${f.id} | ${f.mz.toFixed(5)} | ${esc(f.name)}</option>`).join('');draw()}function draw(){const f=D.features.find(f=>f.id==pick.value);if(!f){plot.innerHTML='';return}let vals=f[mode.value];let cells=[...new Set(D.samples.map(s=>s.group+' t'+s.time))];let logs=vals.filter(v=>v>0).map(Math.log10);if(!logs.length){plot.innerHTML='';return}let lo=Math.floor(Math.min(...logs)),hi=Math.ceil(Math.max(...logs));if(hi==lo)hi++;let svg='';for(let y=lo;y<=hi;y++){let yy=340-(y-lo)/(hi-lo)*290;svg+=`<path d="M70 ${yy}H1080" stroke="#eee"/><text x="5" y="${yy}">10^${y}</text>`}cells.forEach((c,k)=>{let x=85+k*970/Math.max(1,cells.length-1);svg+=`<text transform="translate(${x},365) rotate(50)" font-size="11">${esc(c)}</text>`});D.samples.forEach((s,k)=>{let v=vals[k];if(!(v>0))return;let x=85+cells.indexOf(s.group+' t'+s.time)*970/Math.max(1,cells.length-1)+((s.rep||2)-2)*3;let y=340-(Math.log10(v)-lo)/(hi-lo)*290;svg+=`<circle cx="${x}" cy="${y}" r="4" stroke="${colors[s.group]||'black'}" fill="${f.state[k]=='DETECTED'?(colors[s.group]||'black'):'white'}"><title>${esc(s.name)}: ${v.toPrecision(5)} (${f.state[k]})</title></circle>`});plot.innerHTML=svg;info.textContent=`#${f.id} · m/z ${f.mz} · RT ${f.rt} · ${f.name}`;table.innerHTML='<table><tr><th>Probe</th><th>Gruppe</th><th>t</th><th>Wert</th><th>Status</th></tr>'+D.samples.map((s,k)=>`<tr><td>${esc(s.name)}</td><td>${esc(s.group)}</td><td>${s.time}</td><td>${vals[k]==null?'fehlend':vals[k].toPrecision(6)}</td><td>${f.state[k]}</td></tr>`).join('')+'</table>'}search.oninput=fill;pick.onchange=draw;mode.onchange=draw;fill();</script>'''
 (out/'atlas.html').write_text(template.replace('DATE',date).replace('DATA',json.dumps(data,allow_nan=False)),encoding='utf-8')
 # compact automatically generated numerical evidence for report
 print(date,'TOP supported annotated changes');print(rank[rank.compound_name.notna()][['id','mz','compound_name','max_log2_span','low_group','low_time','high_group','high_time']].head(12).to_string(index=False))

# Exact provenance of t2 correction.
d=ROOT/'20260515';p=pd.read_csv(d/'input/terephthalic_acid_plot_values.csv');N=pd.read_csv(d/'output/areas_IS_ratio.csv').set_index('id');p['recomputed_IS_ratio']=p.filename.map(N.loc[452]);p['supplied_terephthalic_over_recomputed']=p.terephthalic_area/p.recomputed_IS_ratio;p['supplied_normalized_over_recomputed']=p.normalized_area/p.recomputed_IS_ratio;p['corrected_once']=p.recomputed_IS_ratio*np.where((p.Timepoint==2)&p.Medium.isin(['TA','BHET']),1.25,1);p.to_csv(d/'output/existing_plot_audit.csv',index=False)
assert np.allclose(p.supplied_normalized_over_recomputed,1)
assert np.allclose(p.loc[(p.Timepoint==2)&p.Medium.isin(['TA','BHET']),'supplied_terephthalic_over_recomputed'],1.5625)
# Unidentified two concentrated samples: enumerate all biological pairs, no choice implied.
d=ROOT/'20260427/output';m=pd.read_csv(d/'sample_qc.csv').set_index('filename');N=pd.read_csv(d/'areas_IS_ratio.csv').set_index('id');bio=m.index[m.Medium!='MeOH'];rr=[]
for i in [696,804,904,913,917]:
 for g,h in [('TAWT','TA'),('BW','BHET')]:
  for pair in itertools.combinations(bio,2):
   v=N.loc[i].copy();v.loc[list(pair)]*=.5;a=v[m.index[m.Medium==g]].median();b=v[m.index[m.Medium==h]].median();rr.append(dict(id=i,comparison=g+'/'+h,halved_samples=';'.join(pair),median_ratio=a/b if b>0 else np.nan))
rr=pd.DataFrame(rr);rr.to_csv(d/'all_two_sample_halving_scenarios.csv',index=False);rr.groupby(['id','comparison']).median_ratio.agg(['min','max']).to_csv(d/'halving_scenario_envelopes.csv')
# Update initial experiment with IS normalization and both exclusions, independent display.
d=ROOT.parent/'ms_pks13';f=pd.read_csv(d/'input/mzwizard_PKS13_neg_full_feature_table.csv').set_index('id');samples=[c.split(':')[1] for c in f if c.startswith('datafile:') and c.endswith(':area')];X=pd.DataFrame({s:f['datafile:'+s+':area'] for s in samples});N=X.div(X.loc[91],axis=1);N.to_csv(ROOT/'initial_experiment_IS_ratios.csv');r=[]
for sc in ['included','excluded']:
 for g in ['B','H','P']:
  for t in range(6):
   ss=[s for s in samples if s.startswith(f'{g}_{t}_') and (sc=='included' or s not in ['B_4_1.raw','B_5_1.raw'])]
   for i in [77,88,96,97,122,141]:r.append(dict(scenario=sc,group=g,time=t,id=i,n=len(ss),median=N.loc[i,ss].median(),mean=N.loc[i,ss].mean()))
pd.DataFrame(r).to_csv(ROOT/'initial_experiment_normalized_summary.csv',index=False)
print('Audit passed: normalized column unchanged; six t2 numerator values multiplied by 1.5625.')
