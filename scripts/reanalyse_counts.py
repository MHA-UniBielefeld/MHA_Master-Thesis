#!/usr/bin/env python3
"""Recompute thesis Fig. 3.14 summaries and Table B.1 from published CSVs.
New publication helper, not the original analysis code. Requires numpy and pandas.
Run from any directory: python scripts/reanalyse_counts.py --out results
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True,help='Output directory (new derived CSVs)')
    args=parser.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    root=Path(__file__).resolve().parents[1]
    obs=pd.read_csv(root/'data/microfluidics_silica_pet/observations.csv')
    d=obs.pivot(index=['chamber_id','frame_index','time_h','particle_type'],columns='measurement',values='value').reset_index()
    d=d.sort_values(['chamber_id','frame_index'])
    ratio=d.particles_per_intact_cell
    baseline=d.assign(ratio=ratio).groupby('chamber_id').ratio.transform(lambda x:x.iloc[0])
    d['relative_particle_to_cell_ratio']=100*ratio/baseline.where(baseline>0)
    r=d.melt(id_vars=['chamber_id','time_h','particle_type'],value_vars=['particles_per_intact_cell','relative_particle_to_cell_ratio'],var_name='measurement',value_name='value')
    s=r.groupby(['particle_type','time_h','measurement']).value.agg(n='count',mean='mean',sd='std').reset_index()
    s.to_csv(args.out/'particle_to_cell_summary.csv',index=False)
    rows=[]
    for material in ['Silica','PET']:
        for method,column in [('TrackMate','trackmate_particles'),('Fiji','fiji_particles')]:
            for omit in ([False,True] if material=='PET' else [False]):
                a=d.loc[d.particle_type.eq(material)].dropna(subset=['intact_cells',column]).copy()
                if omit: a=a.loc[~a.chamber_id.isin([72,89])]
                X=np.column_stack([np.ones(len(a)),a.intact_cells,pd.get_dummies(a.frame_index,drop_first=True,dtype=float),pd.get_dummies(a.chamber_id,drop_first=True,dtype=float)])
                y=np.log1p(a[column].to_numpy()); b=np.linalg.lstsq(X,y,rcond=None)[0]
                n,k=X.shape; G=a.chamber_id.nunique(); residual=y-X@b
                scores=pd.DataFrame(X*residual[:,None]).groupby(a.chamber_id.to_numpy()).sum().to_numpy()
                bread=np.linalg.inv(X.T@X); cov=bread@(scores.T@scores)@bread*(n-1)/(n-k)*G/(G-1)
                se=np.sqrt(cov[1,1]); beta=b[1]
                rows.append(dict(particle_type=material,method=method,selection='Without chambers 72 and 89' if omit else 'All chambers',n=n,chambers=G,beta=beta,se=se,low=beta-1.96*se,high=beta+1.96*se))
    pd.DataFrame(rows).to_csv(args.out/'fixed_effects.csv',index=False)
if __name__=='__main__': main()
