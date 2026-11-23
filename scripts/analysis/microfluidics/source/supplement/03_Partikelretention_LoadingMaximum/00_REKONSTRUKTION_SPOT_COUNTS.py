#!/usr/bin/env python3
"""Rebuilds the TrackMate count-table input from the stored merged measurement table.
Note: this is a newly written compatibility converter, NOT an original 2026 script.
No original TrackMate spot-level coordinates are reconstructed here.
"""
from pathlib import Path
import csv
src=Path(__file__).parent.parent/'01_Neue_Datengrundlage/TrackMate/results_trackmate.csv'
out=Path(__file__).parent/'trackmate_spot_counts.csv'
with src.open(newline='', encoding='utf-8-sig') as f: rows=list(csv.DictReader(f))
with out.open('w',newline='',encoding='utf-8') as f:
    wr=csv.DictWriter(f,fieldnames=['series','frame','time_h','count','particle_type'])
    wr.writeheader()
    for x in rows:
        wr.writerow({'series':x['series'],'frame':x['timepoint'],
                     'time_h':3*(int(x['timepoint'])-1),
                     'count':x['partikelzahl_trackmate'],
                     'particle_type':x['partikeltyp']})
print(f'{len(rows)} Zeilen geschrieben: {out}')
