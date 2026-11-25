#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Dicty Mikrofluidik: 1000 full-resolution frames from ND2, no annotations needed.

Cellpose-SAM | image-based RF correction | optimized classical local-contrast peaks.
- 1-based P/T indexing as in results.csv; C=0 phase contrast, no Z projection.
- Preflight runs an actual FULL-RESOLUTION Cellpose inference before launch.
- Whole chambers assigned to train/validation/test to prevent temporal leakage.
- No downsampling for either detector; thumbnailing only for image FEATURES and plots.
- Atomic checkpoints, fail-per-image logging, resuming and generated figures.

Requirements and workflow instructions are distributed with this script.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import platform
import shutil
import sys
import time
import traceback
import zipfile
from collections import Counter
from pathlib import Path

import cv2
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error
from sklearn.model_selection import train_test_split

ROOT = Path(r'D:\Dicty-Mikrofluidik\PET\20260519')
OUT_SUBFOLDER = 'Zellzaehlung_Nachtlauf_1000_Original_v2'
SEED = 20260519
EXPECTED_N = 1000
KNOWN_BAD = (42, 5)
MODEL_NAME = 'cpsam_v2'
SPLIT_FRACTIONS = {'train': 0.70, 'validation': 0.15, 'test': 0.15}
DENSITY_BINS = (0.0, 0.33, 0.66, 0.90, 1.0) # ranks of per-chamber maximum cell count
# Full-resolution parameters in pixels; smallest 15 px ROI is removed by Cellpose.
CLASS_THRESHOLDS = (0.07, 0.10, 0.14, 0.19, 0.25)
CLASS_RADII = (16, 24, 32, 48)
AREA_MINIMA = (0, 50, 150, 300, 600)
CP_BATCH_SIZES = (16, 8, 4, 2, 1)
THUMB_SIZE = 512  # only global features, NEVER a resized detector input


def stamp():
    return time.strftime('%Y-%m-%d %H:%M:%S')


def log(*message):
    line = stamp() + ' | ' + ' '.join(map(str, message))
    print(line, flush=True)
    path = globals().get('LOG_FILE')
    if path:
        with open(path, 'a', encoding='utf-8') as f:
            f.write(line + '\n')


def save_csv(df, path):
    temp = path.with_suffix(path.suffix + '.tmp')
    df.to_csv(temp, index=False, encoding='utf-8-sig', float_format='%.6g')
    os.replace(temp, path)


def safe_json(obj, path):
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(obj, indent=2, ensure_ascii=False, default=str), encoding='utf-8')
    os.replace(temp, path)


def csv_from_file(path):
    return pd.read_csv(path, encoding='utf-8-sig')


def csv_source(root, explicit):
    if explicit:
        path = Path(explicit)
        if not path.exists():
            raise FileNotFoundError(f'CSV nicht gefunden: {path}')
        return path
    preferred = root / 'CellCounting' / 'results.csv'
    if preferred.exists():
        return preferred
    options = list((root / 'CellCounting').glob('results*.csv'))
    if len(options) != 1:
        raise RuntimeError('results.csv nicht eindeutig. Nutze --csv PFAD. Gefunden: ' + repr(options))
    return options[0]


def nd2_source(root, explicit):
    if explicit:
        path = Path(explicit)
        if not path.exists():
            raise FileNotFoundError(f'ND2 nicht gefunden: {path}')
        return path
    preferred = root / 'Silica+PET_3h.nd2'
    if preferred.exists():
        return preferred
    options = list(root.glob('*.nd2'))
    if len(options) != 1:
        raise RuntimeError('ND2 nicht eindeutig. Nutze --nd2 PFAD. Gefunden: ' + repr(options))
    return options[0]


def read_reference(path):
    df = pd.read_csv(path, sep=None, engine='python', encoding='utf-8-sig')
    df.columns = [s.strip() for s in df.columns]
    req = {'series', 'timepoint', 'partikeltyp', 'lebende_zellen'}
    if not req.issubset(df.columns):
        raise ValueError('CSV-Spalten fehlen: ' + str(req - set(df.columns)))
    for name in ('series', 'timepoint', 'lebende_zellen', 'tote_zellen', 'partikelzahl'):
        if name in df:
            df[name] = pd.to_numeric(df[name], errors='coerce')
    if df[['series', 'timepoint']].isna().any().any():
        raise ValueError('Nicht-numerische/fehlende Serien- oder Zeitpunkt-IDs in Referenz-CSV')
    if df.duplicated(['series', 'timepoint']).any():
        raise ValueError('Doppelte Paare series/timepoint in results.csv!')
    df = df[df.lebende_zellen.notna()].copy()
    df = df[~((df.series == KNOWN_BAD[0]) & (df.timepoint == KNOWN_BAD[1]))]
    df['series'] = df.series.astype(int)
    df['timepoint'] = df.timepoint.astype(int)
    df['partikeltyp'] = df.partikeltyp.astype(str).str.strip()
    if not (df.lebende_zellen >= 0).all():
        raise ValueError('Negative Lebendzellzahl!')
    if df.empty:
        raise ValueError('Keine gueltigen Zaehldaten')
    if df.groupby('series').partikeltyp.nunique().max() != 1:
        raise ValueError('Dieselbe Serie kommt mit mehreren Partikeltypen vor')
    df['id'] = df.apply(lambda r: f"{r.partikeltyp}_serie_{r.series:03d}_t_{r.timepoint:02d}", axis=1)
    return df


def choose_times(part, n, rng):
    """Uniform time coverage PLUS min/max cell-count examples per chamber.

    Sampling uses reference counts deliberately for stratification only; held-out
    counts are never used for fitting/tuning or feature extraction.
    """
    part = part.sort_values('timepoint')
    if n >= len(part):
        return part
    ix = list(part.index)
    times = list(np.linspace(0, len(part)-1, n).round().astype(int))
    selected = {ix[i] for i in times}
    for extreme in (part.lebende_zellen.idxmin(), part.lebende_zellen.idxmax()):
        if extreme not in selected:
            # Replace nearest selected time to preserve broad temporal coverage.
            ep = ix.index(extreme)
            candidates = [k for k in selected if k not in (ix[0], ix[-1])]
            if candidates:
                nearest = min(candidates, key=lambda k: abs(ix.index(k)-ep))
                selected.remove(nearest)
                selected.add(extreme)
    if len(selected) < n:
        extras = [x for x in ix if x not in selected]
        if extras:
            selected.update(rng.choice(extras, min(n-len(selected), len(extras)), replace=False).tolist())
    return part.loc[sorted(selected)].sort_values('timepoint').head(n)


def chamber_density_strata(df):
    """Define high/medium/low-density chamber strata before sampling frames.

    One stratum is based on the rank of the maximum living-cell count per
    chamber *within each particle group*. Ties get a deterministic ranking.
    Four quantile strata reserve the top 10% of chambers as a special group.
    Labels are used solely to build the split, never to train from held-out chambers.
    """
    chambers = (df.groupby(['partikeltyp', 'series'], as_index=False)
                  .agg(max_cells=('lebende_zellen','max'),
                       mean_cells=('lebende_zellen','mean')))
    rows = []
    for group, sub in chambers.groupby('partikeltyp'):
        ordered = sub.sort_values(['max_cells','mean_cells','series']).copy()
        # Sorting then adding evenly-spaced mid-rank positions avoids qcut
        # dropping bins if many chamber maxima are tied (common for PET).
        pct = (np.arange(len(ordered))+0.5)/len(ordered)
        ordered['density_bin'] = np.searchsorted(DENSITY_BINS[1:-1], pct, side='right')
        ordered['density_label'] = ordered.density_bin.map({0:'niedrig',1:'mittel',2:'hoch',3:'top10'})
        rows.append(ordered)
    return pd.concat(rows,ignore_index=True)


def choose_selection(df, n, seed):
    if n < 100:
        raise ValueError('Nachtlauf erwartet mindestens 100 Bilder')
    rng = np.random.default_rng(seed)
    groups = sorted(df.partikeltyp.unique())
    if groups != ['PET', 'Silica']:
        raise ValueError('Erwartet PET und Silica, erhalten: ' + repr(groups))
    strata = chamber_density_strata(df)
    # First, split complete chambers stratified by density, separately within
    # PET and Silica. Never split by image or timepoint.
    chamber_split = {}
    for group, sub in strata.groupby('partikeltyp'):
        chambers = sub.series.to_numpy(dtype=int)
        bins = sub.density_bin.to_numpy(dtype=int)
        # 15% per group for test, and 15% of total for validation.
        remaining, test = train_test_split(chambers, test_size=0.15,
            random_state=int(rng.integers(1,2**31)), stratify=bins)
        bin_by_ch = dict(zip(chambers,bins))
        left_bins=np.array([bin_by_ch[x] for x in remaining])
        train, validation = train_test_split(remaining, test_size=0.15/0.85,
            random_state=int(rng.integers(1,2**31)), stratify=left_bins)
        for partition, names in [('train',train),('validation',validation),('test',test)]:
            for chamber in names:
                chamber_split[int(chamber)] = partition
        # Additionally distribute the three highest-density chambers across
        # train/test/validation, otherwise the sparse, extremely dense PET
        # examples can all end up in TRAIN despite broad quantile strata.
        # Swap chamber labels only *within the top10 bin*, preserving all split
        # sizes and the class-stratification; no image is moved individually.
        richest=(sub.sort_values(['max_cells','mean_cells','series'],ascending=[False,False,True])
                    .series.astype(int).head(3).tolist())
        top_bin=set(sub.loc[sub.density_bin==3,'series'].astype(int))
        for target_ch, target_split in zip(richest,('train','test','validation')):
            current=chamber_split[target_ch]
            if current==target_split: continue
            # Do not dislodge a top-three chamber already fixed for a prior split.
            fixed=set(richest[:richest.index(target_ch)])
            options=sorted(ch for ch in top_bin
                           if chamber_split[ch]==target_split and ch not in fixed)
            if not options:
                raise RuntimeError('Dichte-Extrema koennen nicht ohne Verlust der Stratifizierung verteilt werden')
            swap_ch=options[0]
            chamber_split[swap_ch]=current
            chamber_split[target_ch]=target_split
        # Require top 10% in each split, and low density too.
        for partition in ('train','validation','test'):
            sub_part=sub[sub.series.map(chamber_split)==partition]
            if (sub_part.density_bin==3).sum()<1 or (sub_part.density_bin==0).sum()<1:
                raise ValueError(f'Dichte-Schichtung misslungen: {group} / {partition}')
    selected=[]
    for group, count in zip(groups, (n//2, n-n//2)):
        rows=df[df.partikeltyp==group]
        chambers=rows.series.unique().astype(int)
        rng.shuffle(chambers)
        if count>len(rows): raise ValueError('Zu wenig Bilder in '+group)
        k,extra=divmod(count,len(chambers))
        allocation={int(ch):k+int(j<extra) for j,ch in enumerate(chambers)}
        for chamber in chambers:
            part=rows[rows.series==chamber]
            chosen=choose_times(part, allocation[int(chamber)], rng).copy()
            chosen['split']=chamber_split[int(chamber)]
            selected.append(chosen)
    sample=pd.concat(selected,ignore_index=True)
    # Keep strata and chamber-level reference characteristics for transparent
    # diagnostics, not as ML prediction features.
    sample=sample.merge(strata[['series','density_bin','density_label','max_cells','mean_cells']],
                        on='series', how='left', validate='many_to_one')
    sample=sample.sort_values(['partikeltyp','series','timepoint']).reset_index(drop=True)
    if len(sample)!=n or sample.duplicated('id').any():
        raise ValueError(f'Fehler Stichprobengroesse/Duplikate: {len(sample)} statt {n}')
    if sample.groupby('series').split.nunique().max()!=1:
        raise ValueError('DATA LEAKAGE: Serie auf unterschiedliche Splits verteilt')
    return sample

def validate_axes(sizes, sample):
    if not {'P', 'T', 'Y', 'X'}.issubset(sizes):
        raise ValueError(f'ND2-Achsen unpassend: {sizes}; P/T/Y/X erforderlich')
    if sizes.get('Z', 1) != 1:
        raise ValueError(f'Datei enthaelt Z-Stack ({sizes["Z"]}); kein automatisches Z-Projizieren')
    if sizes.get('C', 1) < 1:
        raise ValueError('ND2 enthaelt keinen Kanal')
    other = {k: v for k, v in sizes.items() if k not in ('P','T','C','Z','Y','X') and v != 1}
    if other:
        raise ValueError(f'ND2 enthaelt unbekannte mehrdimensionale Achsen: {other}')
    if sample.series.max() > sizes['P'] or sample.timepoint.max() > sizes['T']:
        raise ValueError(f'CSV-Referenzen ausserhalb ND2-Dimensionen: {sizes}')
    if sizes['Y'] < 2000 or sizes['X'] < 2000:
        raise ValueError(f'Originalbild unerwartet klein: {sizes["Y"]}x{sizes["X"]}; keine Verkleinerung vorgesehen')


def get_plane(lazy, sizes, series, timepoint):
    index = []
    for axis, number in sizes.items():
        if axis == 'P':
            index.append(series - 1)
        elif axis == 'T':
            index.append(timepoint - 1)
        elif axis == 'C':
            index.append(0)  # Phase contrast channel, fluorescence ignored
        elif axis in ('Y', 'X'):
            index.append(slice(None))
        elif number == 1:
            index.append(0)
        else:
            raise ValueError(f'Nicht unterstuetzte Achse: {axis}={number}')
    raw = np.asarray(lazy[tuple(index)].compute(scheduler='synchronous'))
    if raw.ndim != 2 or raw.shape != (sizes['Y'], sizes['X']):
        raise ValueError(f'Falsche Form fuer Serie={series}, Zeit={timepoint}: {raw.shape}')
    if not np.issubdtype(raw.dtype, np.number):
        raise ValueError('Ungueltiger Pixeltyp: ' + str(raw.dtype))
    if not np.isfinite(raw).all():
        raise ValueError('Nichtendliche Pixel in ND2-Aufnahme')
    if float(np.max(raw) - np.min(raw)) < 1:
        raise ValueError('Konstante / defekte ND2-Aufnahme')
    return raw


def normalize8(raw):
    lo, hi = np.percentile(raw, [1, 99])
    if hi <= lo:
        raise ValueError('Kein verwertbarer Kontrast: Perzentile identisch')
    return np.clip((raw.astype(np.float32) - lo) * (255 / (hi-lo)), 0, 255).astype(np.uint8)


def image_features(img):
    small = cv2.resize(img, (THUMB_SIZE, THUMB_SIZE), interpolation=cv2.INTER_AREA)
    x = small.astype(np.float32) / 255.
    smooth = cv2.GaussianBlur(x, (0,0), 3)
    local = np.sqrt(np.maximum(cv2.GaussianBlur(x*x,(0,0),3)-smooth*smooth, 0))
    lap = cv2.Laplacian(x, cv2.CV_32F)
    vals = {
        'feat_mean': float(x.mean()), 'feat_std': float(x.std()),
        'feat_p10': float(np.quantile(x,.10)), 'feat_p50': float(np.median(x)),
        'feat_p90': float(np.quantile(x,.90)),
        'feat_sharpness': float(lap.var()),
        'feat_local_contrast': float(local.mean()),
        'feat_local_contrast_p90': float(np.quantile(local,.9)),
        'feat_bright_ratio': float((x>.8).mean()),
        'feat_dark_ratio': float((x<.2).mean()),
        'feat_highpass': float(np.abs(x-smooth).mean()),
    }
    for iy in range(2):
        for ix in range(2):
            tile=x[iy*256:(iy+1)*256,ix*256:(ix+1)*256]
            vals[f'feat_tile_std_{iy}{ix}']=float(tile.std())
    return vals


def classic_features(img):
    x = img.astype(np.float32)/255.
    smooth = cv2.GaussianBlur(x, (0,0), 12)
    var = np.maximum(cv2.GaussianBlur(x*x,(0,0),12) - smooth*smooth, 0.)
    response = cv2.GaussianBlur(np.sqrt(var), (0,0), 8)
    result = {}
    for radius in CLASS_RADII:
        kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(radius*2+1,radius*2+1))
        max_img = cv2.dilate(response, kernel)
        peaks = (response >= max_img - 1e-7) & (response >= min(CLASS_THRESHOLDS))
        # Handle plateau maxima by treating each connected plateau as ONE candidate.
        n, labels, _, _ = cv2.connectedComponentsWithStats(peaks.astype(np.uint8), 8)
        # Intensity for every plateau, lower maxima suppressed by thresholds.
        peak_values = np.zeros(max(0,n-1), dtype=np.float32)
        if n > 1:
            flat_labels=labels[peaks] - 1
            np.maximum.at(peak_values,flat_labels,response[peaks])
        for threshold in CLASS_THRESHOLDS:
            result[f'klass_t{threshold:.2f}_r{radius}'] = int(np.count_nonzero(peak_values>=threshold))
    return result


def cellpose_features(mask, duration, batch):
    mask = np.asarray(mask)
    if mask.ndim != 2 or not np.issubdtype(mask.dtype, np.integer):
        raise RuntimeError('Cellpose lieferte keine 2D Integer-Segmentierung')
    if int(mask.min()) < 0:
        raise ValueError('Negative Masken-IDs')
    counts = np.bincount(mask.ravel().astype(np.int32))
    areas = counts[1:]
    areas = areas[areas > 0]
    row={'cp_detected':int(len(areas)), 'cp_duration_sec':float(duration), 'cp_batch':int(batch)}
    for minarea in AREA_MINIMA:
        row[f'cp_n_minarea_{minarea}']=int(np.sum(areas>=minarea))
    kept=areas[areas>=150]
    row.update({'cp_small_n':int(np.sum(areas<150)),
                'cp_area_mean':float(kept.mean()) if len(kept) else 0.,
                'cp_area_median':float(np.median(kept)) if len(kept) else 0.,
                'cp_area_sd':float(kept.std()) if len(kept) else 0.,
                'cp_area_p90':float(np.quantile(kept,.9)) if len(kept) else 0.,
                'cp_area_fraction':float(kept.sum()/mask.size)})
    return row


def cp_eval_with_oom_retry(model, raw, torch, initial=16):
    last_exception = None
    for batch in [b for b in CP_BATCH_SIZES if b<=initial]:
        try:
            before = time.perf_counter()
            with torch.inference_mode():
                masks = model.eval(raw, batch_size=batch, diameter=None,
                                   normalize=True, min_size=15, augment=False)[0]
            if isinstance(masks, list):
                if len(masks) != 1:
                    raise ValueError('Cellpose lieferte unerwartete Maskenliste')
                masks = masks[0]
            if np.asarray(masks).shape != raw.shape:
                raise ValueError(f'Cellpose-Bildform stimmt nicht: {np.asarray(masks).shape} vs. {raw.shape}')
            return np.asarray(masks), time.perf_counter()-before, batch
        except (RuntimeError, MemoryError) as exc:
            last_exception = exc
            if 'out of memory' not in str(exc).lower() and 'cuda error: out of memory' not in str(exc).lower():
                raise
            log(f'GPU-Speicher knapp bei batch_size={batch}; versuche kleinere Batchgroesse')
            try: torch.cuda.empty_cache()
            except Exception: pass
    raise RuntimeError('Cellpose konnte bei keiner Batchgroesse arbeiten: '+str(last_exception))


def overlay(img, masks, output):
    small = cv2.resize(img, (960,960), interpolation=cv2.INTER_AREA)
    labels = cv2.resize(masks.astype(np.int32), (960,960), interpolation=cv2.INTER_NEAREST)
    edges = (labels != np.roll(labels,1,0)) | (labels != np.roll(labels,1,1))
    edges &= labels>0
    base=cv2.cvtColor(small,cv2.COLOR_GRAY2BGR)
    base[edges]=(35,50,240)
    if not cv2.imwrite(str(output),base):
        raise RuntimeError('Schreiben des Segmentierungsbildes fehlgeschlagen')


def fhash(path):
    digest=hashlib.sha256()
    with open(path,'rb') as f:
        while True:
            part=f.read(1024*1024)
            if not part:break
            digest.update(part)
    return digest.hexdigest()


def check_resources(out):
    import psutil
    free=shutil.disk_usage(out).free
    if free < 3*1024**3:
        raise RuntimeError(f'Zu wenig freier Speicherplatz: {free/1024**3:.1f} GiB; wenigstens 3 GiB empfohlen')
    mem=psutil.virtual_memory()
    if mem.available < 7*1024**3:
        raise RuntimeError(f'Zu wenig freier RAM: {mem.available/1024**3:.1f} GiB; andere Programme schliessen')
    test=out/'test_write.tmp'
    test.write_bytes(os.urandom(1024))
    if test.stat().st_size!=1024:raise RuntimeError('Ausgabe-Verzeichnis ist nicht voll schreibbar')
    test.unlink()
    log(f'RAM verfuegbar: {mem.available/1024**3:.1f} GiB; Platte frei: {free/1024**3:.1f} GiB')


def prepare_inputs(args):
    root=Path(args.root)
    nd2_path=nd2_source(root,args.nd2)
    csv_path=csv_source(root,args.csv)
    out=Path(args.out) if args.out else root/'CellCounting'/OUT_SUBFOLDER
    out.mkdir(parents=True,exist_ok=True)
    global LOG_FILE
    LOG_FILE=out/'nachtlauf.log'
    df=read_reference(csv_path)
    selected_path=out/'auswahl.csv'
    if selected_path.exists():
        sample=csv_from_file(selected_path)
        if len(sample)!=EXPECTED_N:raise ValueError('Bestehende Auswahl hat nicht 1000 Zeilen!')
    else:
        sample=choose_selection(df,EXPECTED_N,SEED)
        save_csv(sample,selected_path)
    for key in ('id','series','timepoint','partikeltyp','split','lebende_zellen'):
        if key not in sample:raise ValueError('Auswahl.csv: Spalte fehlt '+key)
    if sample.duplicated('id').any() or sample.groupby('series').split.nunique().max()>1:
        raise ValueError('Unzulaessige Auswahl (Doppelungen oder Kammer-Leakage)')
    if not {'density_bin','density_label','max_cells','mean_cells'}.issubset(sample.columns):
        raise ValueError('Auswahl.csv aus alter Version! Bitte NEUEN v2-Ausgabeordner verwenden.')
    if set(sample.split.unique()) != {'train','validation','test'}:
        raise ValueError('Fehler: train/validation/test nicht vollstaendig')
    for group in ('PET','Silica'):
        for split in ('train','validation','test'):
            subset=sample[(sample.partikeltyp==group)&(sample.split==split)]
            if not {0,1,2,3}.issubset(set(subset.density_bin)):
                raise ValueError(f'Nicht alle Dichteklassen enthalten: {group}/{split}')
    if ((sample.series==42)&(sample.timepoint==5)).any():
        raise ValueError('Defektes Bild 42/5 in Auswahl!')
    if set(sample.partikeltyp.unique())!={'PET','Silica'}:
        raise ValueError('Auswahl nicht PET/Silica')
    # For repeatability, ensure selected CSV references still match original reference.
    expected=df.set_index('id')
    for r in sample.itertuples():
        if r.id not in expected.index or float(r.lebende_zellen)!=float(expected.loc[r.id,'lebende_zellen']):
            raise ValueError('Auswahl/Referenz nicht konsistent: '+r.id)
    cfg={'version':'2026-10-31-night-2-stratified-validation','n':EXPECTED_N,'seed':SEED,'model':MODEL_NAME,
         'nd2':str(nd2_path.resolve()),'nd2_size':nd2_path.stat().st_size,
         'nd2_mtime':nd2_path.stat().st_mtime,'csv':str(csv_path.resolve()),
         'csv_sha256':fhash(csv_path),'channel_zero_based':0,
         'excluded_image':{'series':42,'timepoint':5},
         'full_spatial_resolution':True,'cellpose_batch_try':list(CP_BATCH_SIZES),
         'methods':['Cellpose-SAM','Cellpose+RandomForest-Residual','Contrast peaks optimized'],
         'split_fractions':SPLIT_FRACTIONS,'density_bins':DENSITY_BINS,
         'parameter_selection':'validation MAE, no test-based tuning',
         'class_thresholds':list(CLASS_THRESHOLDS),'class_radii':list(CLASS_RADII),
         'area_thresholds':list(AREA_MINIMA)}
    cfgpath=out/'konfiguration.json'
    if cfgpath.exists():
        old=json.loads(cfgpath.read_text(encoding='utf-8'))
        if old != cfg:
            raise ValueError('Konfiguration/Quell-Dateien haben sich geaendert. Bestehenden Nachtlauf nicht ueberschreiben: '+str(cfgpath))
    else:
        safe_json(cfg,cfgpath)
    log('ND2:',nd2_path,'CSV:',csv_path)
    log('1000er-Stichprobe:',sample.groupby(['partikeltyp','split']).size().to_dict())
    log('Kammern pro Dichteklasse / Split:',sample.drop_duplicates('series').groupby(['partikeltyp','split','density_label']).size().to_dict())
    save_csv(sample.drop_duplicates('series')[['partikeltyp','series','split','density_bin','density_label','max_cells','mean_cells']]
        .sort_values(['partikeltyp','density_bin','series']),out/'kammer_split.csv')
    return nd2_path, csv_path, out, sample


def load_model(torch):
    from cellpose import models
    if not torch.cuda.is_available():
        raise RuntimeError('CUDA nicht verfuegbar. Kein stiller CPU-Fallback!')
    props=torch.cuda.get_device_properties(0)
    mem=props.total_memory/1024**3
    log(f'CUDA: {props.name}, VRAM: {mem:.1f} GiB; torch {torch.__version__}')
    if mem<10:
        raise RuntimeError('Weniger als 10 GiB VRAM erkennbar. Fuer Nachtlauf nicht vorgesehen.')
    check=torch.randn((128,128),device='cuda')
    check=(check @ check).sum()
    torch.cuda.synchronize()
    if not torch.isfinite(check):raise RuntimeError('CUDA-Matrixoperation ungueltig')
    model=models.CellposeModel(gpu=True,pretrained_model=MODEL_NAME)
    if 'cuda' not in str(model.device).lower():
        raise RuntimeError('Cellpose-Modell verwendet keine CUDA-GPU: '+str(model.device))
    return model


def preflight(nd2_path, sample, out, model, torch):
    log('=== VORABTEST START: Quelle, GPU, Cellpose, klassische Auswertung, Plot, ML ===')
    check_resources(out)
    import nd2
    with nd2.ND2File(nd2_path) as f:
        sizes=dict(f.sizes)
        validate_axes(sizes,sample)
        log('ND2-Achsen:',sizes,'Kanal 0 (Phasenkontrast)')
        # Inspect 4 independent chambers, incl. extreme series/time points.
        probes=[sample[sample.partikeltyp=='Silica'].iloc[0],
                sample[sample.partikeltyp=='PET'].iloc[-1],
                sample[sample.lebende_zellen==sample.lebende_zellen.max()].iloc[0],
                sample[sample.timepoint==sample.timepoint.max()].iloc[0]]
        lazy=f.to_dask()
        first=None
        previews=[]
        for r in probes:
            raw=get_plane(lazy,sizes,int(r.series),int(r.timepoint))
            q=np.percentile(raw,[1,50,99])
            log(f'Bildtest: {r.id}, Form={raw.shape}, Typ={raw.dtype}, Pixelperzentile={q}')
            if q[2]<=q[0]:raise ValueError('Bild hat keinen brauchbaren Kontrast: '+r.id)
            u8=normalize8(raw)
            previews.append((u8,r.id))
            if first is None:
                first=raw
        # Verify entire detector pipeline on a genuine FULL-resolution ND2 frame.
        u8=normalize8(first)
        cls=classic_features(u8)
        feats=image_features(u8)
        if len(cls)!=len(CLASS_RADII)*len(CLASS_THRESHOLDS) or not np.isfinite(list(feats.values())).all():
            raise RuntimeError('Klassik/Bildmerkmale im Selbsttest nicht gueltig')
        masks, secs, batch=cp_eval_with_oom_retry(model,first,torch)
        cp=cellpose_features(masks,secs,batch)
        log(f'FULL-RES Cellpose-Selbsttest: {secs:.1f}s, batch={batch}, Masken={cp["cp_detected"]}')
        overlay(u8,masks,out/'vorabtest_cellpose_overlay.png')
        # Test trained RF model and matplotlib on tiny synthetic dataset as an I/O smoke check.
        smoke=RandomForestRegressor(n_estimators=8,n_jobs=4,random_state=SEED)
        X=np.column_stack((np.arange(12),np.arange(12)**2))
        smoke.fit(X,np.arange(12))
        if not np.isfinite(smoke.predict(X[:2])).all():raise RuntimeError('RandomForest-Selbsttest fehlgeschlagen')
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(7,3))
        for i, (img,name) in enumerate(previews):
            thumb=cv2.resize(img,(256,256),interpolation=cv2.INTER_AREA)
            if i==0: mosaic=thumb.copy()
            else: mosaic=np.hstack((mosaic,thumb))
        ax.imshow(mosaic,cmap='gray',vmin=0,vmax=255)
        ax.axis('off')
        fig.tight_layout()
        fig.savefig(out/'vorabtest_vorschaubilder.png',dpi=120)
        plt.close(fig)
        if (out/'vorabtest_vorschaubilder.png').stat().st_size<1000:
            raise RuntimeError('Diagramm konnte nicht gespeichert werden')
        details={'timestamp':stamp(),'result':'PASSED','source':str(nd2_path),
                 'nd2_axes':sizes,'sample_count':len(sample),
                 'torch':str(torch.__version__), 'gpu':torch.cuda.get_device_name(0),
                 'cellpose_test_seconds':round(secs,2),'batch_size':batch,
                 'test_mask_count':cp['cp_detected']}
        safe_json(details,out/'VORABTEST_OK.json')
        log('=== ALLE VORABTESTS BESTANDEN ===')
        return sizes


def progress_fields():
    return ['id','series','timepoint','status','error','duration_total_s',
            *[f'klass_t{t:.2f}_r{rad}' for rad in CLASS_RADII for t in CLASS_THRESHOLDS],
            *[f'cp_n_minarea_{a}' for a in AREA_MINIMA],
            'cp_detected','cp_duration_sec','cp_batch','cp_small_n','cp_area_mean',
            'cp_area_median','cp_area_sd','cp_area_p90','cp_area_fraction',
            'feat_mean','feat_std','feat_p10','feat_p50','feat_p90',
            'feat_sharpness','feat_local_contrast','feat_local_contrast_p90',
            'feat_bright_ratio','feat_dark_ratio','feat_highpass',
            'feat_tile_std_00','feat_tile_std_01','feat_tile_std_10','feat_tile_std_11']


def progress_lookup(path):
    if not path.exists():return set(),set()
    df=csv_from_file(path)
    if not {'id','status'}.issubset(df):raise RuntimeError('Checkpoint defekt: id/status fehlt')
    success=set(df[df.status=='ok'].id)
    failed=set(df[df.status!='ok'].id)
    return success, failed


def append_progress(path, row):
    fields=progress_fields()
    if not path.exists():
        with open(path,'w',newline='',encoding='utf-8-sig') as f:
            writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader()
    with open(path,'a',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore')
        writer.writerow({k:row.get(k,'') for k in fields})
        f.flush();os.fsync(f.fileno())


def run_images(nd2_path,sample,out,model,torch,overlay_limit=14):
    import nd2
    progress_path=out/'checkpoint_pro_bild.csv'
    done,old_failures=progress_lookup(progress_path)
    pending=sample[~sample.id.isin(done)]
    log(f'Fortsetzung: {len(done)} bereits fertig, {len(pending)} noch offen; alte Fehler: {len(old_failures)}')
    if pending.empty:return
    # Run CPU with all meaningful cores (OpenCV is already multithreaded).
    cv2.setNumThreads(min(8,os.cpu_count() or 8))
    os.environ.setdefault('OMP_NUM_THREADS','8')
    overlay_dir=out/'cellpose_overlay_auswahl'
    overlay_dir.mkdir(exist_ok=True)
    failures=0
    t0=time.perf_counter()
    with nd2.ND2File(nd2_path) as f:
        sizes=dict(f.sizes)
        validate_axes(sizes,sample)
        lazy=f.to_dask()
        for i,r in enumerate(pending.itertuples(index=False),1):
            started=time.perf_counter()
            row={'id':r.id,'series':int(r.series),'timepoint':int(r.timepoint), 'status':'error','error':''}
            try:
                raw=get_plane(lazy,sizes,int(r.series),int(r.timepoint))
                img=normalize8(raw)
                row.update(classic_features(img))
                row.update(image_features(img))
                masks,secs,batch=cp_eval_with_oom_retry(model,raw,torch)
                row.update(cellpose_features(masks,secs,batch))
                row['status']='ok'
                if len(list(overlay_dir.glob('*.png')))<overlay_limit and r.split=='test':
                    try:overlay(img,masks,overlay_dir/(r.id+'.png'))
                    except Exception as ex: log('WARNUNG: Overlay fehlgeschlagen:',repr(ex))
                failures=0
            except Exception as exc:
                row['error']=(str(exc) or repr(exc))[:500]
                failures+=1
                log(f'BILD FEHLGESCHLAGEN {r.id}:',repr(exc))
                with open(out/'fehlerdetails.txt','a',encoding='utf-8') as fh:
                    fh.write(f'\n{stamp()} {r.id}\n{traceback.format_exc()}\n')
            row['duration_total_s']=round(time.perf_counter()-started,2)
            append_progress(progress_path,row)
            finished=len(done)+i
            remaining=len(sample)-finished
            if row['status']=='ok':
                log(f'{finished}/{len(sample)} | {r.id} | Cellpose={int(row["cp_detected"])}'
                    f' | Referenz={int(r.lebende_zellen)} | {row["duration_total_s"]:.1f}s'
                    f' | Restzeit ~{(time.perf_counter()-t0)/i*remaining/3600:.1f} h')
            if failures>=8:
                log('ABBRUCH nach 8 konsekutiven Bildfehlern. Checkpoint + Teilergebnisse bleiben erhalten.')
                break
            if finished%100==0:
                log('CHECKPOINT bei Bild',finished,'- keine Testauswertung waehrend des Laufs')
                safe_json({'zeit':stamp(),'verarbeitet':finished,'gesamt':len(sample),
                           'aktuelle_fehlerserie':failures},out/'lauf_fortschritt.json')


def get_progress(sample,out):
    path=out/'checkpoint_pro_bild.csv'
    if not path.exists():return sample.assign(status='missing')
    ck=csv_from_file(path)
    ck=ck.drop_duplicates('id',keep='last')
    # Failed rows do not count towards outcomes; retain status for error overview.
    return sample.merge(ck,on=['id','series','timepoint'],how='left',validate='one_to_one')


def select_classical(data, out):
    """Optimize classic hyperparameters on validation chambers, never test."""
    keys = [k for k in data.columns if k.startswith('klass_t')]
    train = data[(data.split=='train')&(data.status=='ok')]
    val = data[(data.split=='validation')&(data.status=='ok')]
    if len(train)<20 or len(val)<15:
        return None, {}, {}
    rows=[]
    for key in keys:
        rows.append({'parameter':key,
                     'train_MAE':mae(train.lebende_zellen,train[key]),
                     'validation_MAE':mae(val.lebende_zellen,val[key])})
    grid=pd.DataFrame(rows).sort_values(['validation_MAE','train_MAE','parameter'])
    save_csv(grid,out/'parametersuche_klassik.csv')
    best=str(grid.iloc[0].parameter)
    return best, dict(zip(grid.parameter,grid.train_MAE)), dict(zip(grid.parameter,grid.validation_MAE))


def select_cellpose(data, out):
    """Select mask size cutoff on VAL only; raw trained Cellpose remains fixed."""
    keys=[f'cp_n_minarea_{a}' for a in AREA_MINIMA]
    train=data[(data.split=='train')&(data.status=='ok')]
    val=data[(data.split=='validation')&(data.status=='ok')]
    if len(train)<20 or len(val)<15:
        return None, {}, {}
    rows=[]
    for key in keys:
        rows.append({'parameter':key,
                     'train_MAE':mae(train.lebende_zellen,train[key]),
                     'validation_MAE':mae(val.lebende_zellen,val[key])})
    grid=pd.DataFrame(rows).sort_values(['validation_MAE','train_MAE','parameter'])
    save_csv(grid,out/'parametersuche_cellpose.csv')
    best=str(grid.iloc[0].parameter)
    return best, dict(zip(grid.parameter,grid.train_MAE)), dict(zip(grid.parameter,grid.validation_MAE))


def train_correction(data,out):
    """Fit residual models on TRAIN and select RF hyperparameters on VAL.

    The val-set residuals are not fitted to; only used for choosing one of a
    small fixed list of RF configurations. TEST is never consulted.
    """
    cp_cols=[f'cp_n_minarea_{a}' for a in AREA_MINIMA]
    feat_cols=[c for c in data.columns if c.startswith('feat_')]
    extra=['cp_small_n','cp_area_mean','cp_area_median','cp_area_sd','cp_area_p90','cp_area_fraction']
    Xcols=cp_cols+feat_cols+extra
    train=data[(data.split=='train')&(data.status=='ok')]
    val=data[(data.split=='validation')&(data.status=='ok')]
    if len(train)<80 or len(val)<30:
        log('Korrekturmodell: zu wenige Train/Validation-Bilder (80/30 benoetigt).')
        return None,Xcols,None
    residual=train.lebende_zellen.to_numpy(dtype=float)-train.cellpose_vorhersage.to_numpy(dtype=float)
    choices=[
        {'max_depth':5,'min_samples_leaf':max(5,len(train)//60)},
        {'max_depth':8,'min_samples_leaf':max(4,len(train)//75)},
        {'max_depth':12,'min_samples_leaf':max(3,len(train)//90)},
    ]
    candidates=[]
    for cfg in choices:
        rf=RandomForestRegressor(n_estimators=220,max_features=0.8,
            n_jobs=min(8,os.cpu_count() or 8),random_state=SEED,**cfg)
        rf.fit(train[Xcols].fillna(0),residual)
        prediction=np.maximum(0,val.cellpose_vorhersage.to_numpy(dtype=float)
                              +rf.predict(val[Xcols].fillna(0)))
        validation_mae=mae(val.lebende_zellen,prediction)
        candidates.append({'name':f'depth_{cfg["max_depth"]}_leaf_{cfg["min_samples_leaf"]}',
                           'model':rf,'validation_MAE':validation_mae,
                           'depth':cfg['max_depth'],'leaf':cfg['min_samples_leaf']})
    best=min(candidates,key=lambda c:(c['validation_MAE'],c['depth']))
    save_csv(pd.DataFrame([{k:v for k,v in c.items() if k!='model'} for c in candidates])
        .sort_values('validation_MAE'),out/'parametersuche_random_forest.csv')
    from joblib import dump
    dump({'model':best['model'],'features':Xcols,'target':'residual to Cellpose',
          'source':'train chambers, hyperparameters selected on validation chambers',
          'validation_MAE':best['validation_MAE']},out/'rf_korrekturmodell.joblib')
    imp=pd.DataFrame({'merkmal':Xcols,'importance':best['model'].feature_importances_})
    save_csv(imp.sort_values('importance',ascending=False),out/'merkmale_random_forest.csv')
    return best['model'],Xcols,best

def mae(y,p):return float(mean_absolute_error(y,p))


def report(sample,out,interim=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    data=get_progress(sample,out)
    usable=data.status.eq('ok')
    classic_key,class_scores,class_val_scores=select_classical(data,out)
    cp_key,cp_scores,cp_val_scores=select_cellpose(data,out)
    if classic_key is None or cp_key is None:
        log('Noch zu wenig Trainings-/Validierungsdaten fuer einen Bericht')
        return
    data['klassik_vorhersage']=pd.to_numeric(data[classic_key],errors='coerce')
    data['cellpose_vorhersage']=pd.to_numeric(data[cp_key],errors='coerce')
    rf,Xcols,rf_selection=train_correction(data,out)
    data['korrektur_vorhersage']=np.nan
    if rf is not None:
        ready=data.status=='ok'
        residual=rf.predict(data.loc[ready,Xcols].fillna(0))
        data.loc[ready,'korrektur_vorhersage']=np.maximum(0,data.loc[ready,'cellpose_vorhersage'].to_numpy(dtype=float)+residual)
    # Scores are calculated on test only AFTER candidate and hyperparameters
    # have been fixed using TRAIN and VALIDATION references respectively.

    columns=['id','partikeltyp','series','timepoint','split','status','error',
             'lebende_zellen','tote_zellen','partikelzahl',
             'klassik_vorhersage','cellpose_vorhersage','korrektur_vorhersage',
             'duration_total_s','cp_duration_sec','cp_batch','cp_detected']
    for col in columns:
        if col not in data:data[col]=np.nan
    save_csv(data[columns],out/'ergebnisse_alle.csv')
    save_csv(data[data.split=='test'][columns],out/'ergebnisse_test.csv')
    methods={'klassik_vorhersage':'Klassische Bildanalyse',
             'cellpose_vorhersage':'Cellpose-SAM',
             'korrektur_vorhersage':'Cellpose + RF-Korrektur'}
    metrics=[]
    for split in ('train','validation','test'):
        sub=data[(data.split==split)&usable]
        for group,grp in [('gesamt',sub),*list(sub.groupby('partikeltyp'))]:
            for field,label in methods.items():
                rows=grp[grp[field].notna()]
                if len(rows)<2:continue
                err=rows[field].to_numpy(dtype=float)-rows.lebende_zellen.to_numpy(dtype=float)
                metrics.append({'split':split,'partikelgruppe':group,'methode':label,'bilder':len(rows),
                                'MAE':round(np.mean(np.abs(err)),3),
                                'RMSE':round(np.sqrt(np.mean(err**2)),3),
                                'Bias':round(np.mean(err),3),
                                'MedAE':round(np.median(np.abs(err)),3)})
    mdf=pd.DataFrame(metrics)
    save_csv(mdf,out/'metriken.csv')
    # All three methods on same paired TEST images to avoid unfair comparisons.
    test=data[(data.split=='test')&usable]
    paired=test.dropna(subset=list(methods.keys())) if rf is not None else test.dropna(subset=['klassik_vorhersage','cellpose_vorhersage'])
    if len(paired)>=2:
        pairs=[]
        for field,label in methods.items():
            if paired[field].isna().any():continue
            err=paired[field].to_numpy()-paired.lebende_zellen.to_numpy()
            pairs.append({'methode':label,'bilder':len(paired),'MAE':np.mean(np.abs(err)),
                          'RMSE':np.sqrt(np.mean(err*err)),'Bias':np.mean(err)})
        save_csv(pd.DataFrame(pairs),out/'metriken_gepaarter_test.csv')
    # Figures: no enforced palette, default Matplotlib cycle.
    if not test.empty:
        fig,ax=plt.subplots(figsize=(7,7))
        peak=float(test.lebende_zellen.max())
        for field,label in methods.items():
            s=test[test[field].notna()]
            if len(s)<2:continue
            ax.scatter(s.lebende_zellen,s[field],s=21,alpha=.60,label=f'{label} (n={len(s)})')
            peak=max(peak,float(s[field].max()))
        ax.plot([0,peak],[0,peak],'k--',alpha=.5,label='Ideale Vorhersage')
        ax.set(xlabel='Manuell gezählte intakte Zellen',ylabel='Automatisch gezählte Zellen',
               title='Testkammern: Vorhersage gegen manuelle Zählung')
        ax.legend(fontsize=8);fig.tight_layout()
        fig.savefig(out/'01_vergleich_test.png',dpi=170);plt.close(fig)
        testmetrics=mdf[(mdf.split=='test')&(mdf.partikelgruppe.isin(['PET','Silica']))]
        if not testmetrics.empty:
            piv=testmetrics.pivot(index='partikelgruppe',columns='methode',values='MAE')
            ax=piv.plot.bar(figsize=(9,5),rot=0)
            ax.set(ylabel='MAE (Zellen/Bild)',title='Test: Zählfehler pro Versuchsgruppe')
            ax.legend(loc='upper right',fontsize=8)
            fig=ax.figure;fig.tight_layout();fig.savefig(out/'02_mae_nach_gruppe.png',dpi=170);plt.close(fig)
        fig,ax=plt.subplots(figsize=(9,5))
        errors=[];names=[]
        for field,label in methods.items():
            s=test[test[field].notna()]
            if len(s)>1:
                errors.append((s[field]-s.lebende_zellen).to_numpy(dtype=float));names.append(label)
        if errors:
            ax.boxplot(errors,showfliers=True)
            ax.set_xticks(range(1,len(names)+1),names)
            ax.axhline(0,linestyle='--',color='black',linewidth=1)
            ax.set(ylabel='Vorhersage minus manuelle Zellzahl',title='Test: systematische Unter-/Überzählung')
            ax.tick_params(axis='x',rotation=12)
            fig.tight_layout();fig.savefig(out/'03_fehlerverteilung_test.png',dpi=170)
        plt.close(fig)
        # Example full chamber time courses (sampled timepoints, not every ND2 frame).
        fig,axs=plt.subplots(2,2,figsize=(12,8),sharex=False)
        for ax,group in zip(axs.ravel()[:2],['PET','Silica']):
            grp=test[test.partikeltyp==group]
            candidates=grp.groupby('series').size()
            if candidates.empty: continue
            chamber=int(candidates.sort_values(ascending=False).index[0]);s=grp[grp.series==chamber].sort_values('timepoint')
            ax.plot(s.timepoint,s.lebende_zellen,'k-o',label='Manuell')
            for field,label in methods.items():
                if s[field].notna().sum()>1:ax.plot(s.timepoint,s[field],'-o',label=label,alpha=.8)
            ax.set(title=f'{group}: Serie {chamber}',xlabel='Zeitpunkt (nur Stichprobe)',ylabel='Intakte Zellen')
            ax.legend(fontsize=7)
        # Additional chambers chosen by highest and lowest manual counts across test, illustrative only.
        for ax,criterion in zip(axs.ravel()[2:],['max','min']):
            indices=test.groupby('series').lebende_zellen.mean()
            if indices.empty:continue
            chamber=int(indices.idxmax() if criterion=='max' else indices.idxmin())
            s=test[test.series==chamber].sort_values('timepoint')
            ax.plot(s.timepoint,s.lebende_zellen,'k-o',label='Manuell')
            for field,label in methods.items():
                if s[field].notna().sum()>1:ax.plot(s.timepoint,s[field],'-o',label=label,alpha=.8)
            ax.set(title=f'Serie {chamber} ({s.partikeltyp.iloc[0]})',xlabel='Zeitpunkt (nur Stichprobe)',ylabel='Intakte Zellen')
        fig.tight_layout();fig.savefig(out/'04_zeitverlaeufe_beispiele.png',dpi=170);plt.close(fig)
        # Error vs true count.
        fig,ax=plt.subplots(figsize=(9,5))
        for field,label in methods.items():
            s=test[test[field].notna()]
            if len(s)>1:ax.scatter(s.lebende_zellen,np.abs(s[field]-s.lebende_zellen),s=16,alpha=.5,label=label)
        ax.set(xlabel='Manuell gezählte intakte Zellen',ylabel='Absoluter Zählfehler',title='Test: Fehler in Abhängigkeit von der Zelldichte')
        ax.legend(fontsize=8);fig.tight_layout();fig.savefig(out/'05_fehler_vs_zellzahl.png',dpi=170);plt.close(fig)
    info={'zeit':stamp(),'full_resolution':True,
          'n_ausgewaehlt':len(sample),'n_ausgewertet':int(usable.sum()),
          'n_fehler':int(data.status.eq('error').sum()),
          'n_offen':int(data.status.isna().sum()),
          'n_test_ausgewertet':int(((data.split=='test')&usable).sum()),
          'klassik_optimum_validation':classic_key,'klassik_train_mae':class_scores[classic_key],
          'klassik_validation_mae':class_val_scores[classic_key],
          'cellpose_min_flaeche_validation':cp_key,'cellpose_train_mae':cp_scores[cp_key],
          'cellpose_validation_mae':cp_val_scores[cp_key],
          'rf_wahl_validation':None if rf_selection is None else rf_selection['name'],
          'rf_validation_mae':None if rf_selection is None else rf_selection['validation_MAE'],
          'korrektur_trainiert':rf is not None,'zwischenbericht':interim}
    safe_json(info,out/'lauf_status.json')
    txt=[
        'Dicty Mikrofluidik – Nachtlauf: 1000 Bilder in ORIGINALAUFLOESUNG',
        '='*72, 'Stand: '+stamp(),
        f'Verarbeitet: {info["n_ausgewertet"]}/{len(sample)}; Fehler: {info["n_fehler"]}; offen: {info["n_offen"]}',
        'Nur Phase-Kontrast: Kanal 0. Nur 42/5 ausgeschlossen.',
        'Bildquelle: Original-ND2 ohne Downsampling fuer beide Detektoren.',
        'Ziel: lebende_zellen (= manuell als morphologisch intakt klassifiziert).',
        'Chamber-Splits: alle Zeitpunkte einer Serie gehoeren zum selben Split.',
        'Train: Modellfit; Validation: Parameterauswahl; Test: nur abschliessende Auswertung.',
        'Kammer-Split nach PET/Silica UND maximaler Zellzahl stratifiziert.',
        'Klassik: '+str(classic_key)+' (min. Validation-MAE).',
        'Cellpose: '+str(cp_key)+' (min. Validation-MAE).',
        'RF-Wahl: '+str(info['rf_wahl_validation'])+' (Validation-MAE).',
        'Korrektur: RandomForest fuer Residuen aus Vollbild- und Segmentierungsmerkmalen.',
        'Methoden werden auf gleichen Testbildern verglichen.',
        'IMPORTANT: Nur 1 Versuchstag; keine Generalisierung auf neue Experimente belegt.',
        'Zeitreihen-Grafik: Nur ausgewaehlte Zeitpunkte, keine Tracking-Analyse.',
        '', 'TEST-METRIKEN:',
        mdf[mdf.split=='test'].to_string(index=False) if not mdf.empty else '(noch keine)',
        '', 'Dateien: kammer_split.csv, parametersuche_*.csv, metriken.csv, metriken_gepaarter_test.csv, ergebnisse_alle.csv,',
        'ergebnisse_test.csv, 01...05*.png, merkmale_random_forest.csv, vorabtest*.png.',
    ]
    (out/'KURZBERICHT.txt').write_text('\n'.join(txt),encoding='utf-8')
    package=out/'ERGEBNISSE_ZUM_HOCHLADEN.zip'
    temp=package.with_suffix('.zip.tmp')
    with zipfile.ZipFile(temp,'w',zipfile.ZIP_DEFLATED,compresslevel=5) as z:
        for pattern in ('*.csv','*.json','*.txt','*.png','*.log'):
            for p in sorted(out.glob(pattern)):
                if p.name.startswith('checkpoint_pro_bild') and interim:continue
                z.write(p,arcname=p.name)
        for p in sorted((out/'cellpose_overlay_auswahl').glob('*.png')) if (out/'cellpose_overlay_auswahl').exists() else []:
            z.write(p,arcname='cellpose_overlay_auswahl/'+p.name)
    os.replace(temp,package)
    log('Bericht gespeichert:',package,'Testbilder vorhanden:',int(((data.split=='test')&usable).sum()))


def main():
    parser=argparse.ArgumentParser(description='Dicty Nachtlauf – 1000 ND2 Bilder, volle Bildgroesse')
    parser.add_argument('--root',default=str(ROOT))
    parser.add_argument('--nd2',default=None)
    parser.add_argument('--csv',default=None)
    parser.add_argument('--out',default=None)
    parser.add_argument('--preflight-only',action='store_true')
    parser.add_argument('--no-pause',action='store_true',help='Nach erfolgreichem Test direkt starten')
    args=parser.parse_args()
    cv2.setNumThreads(min(8,os.cpu_count() or 8))
    import torch
    nd2_path, csv_path, out, sample=prepare_inputs(args)
    try:
        # No hidden CPU fallback. These calls download model weights if not cached.
        model=load_model(torch)
        preflight(nd2_path,sample,out,model,torch)
    except Exception as exc:
        log('VORABTEST FEHLGESCHLAGEN: Nachtlauf NICHT gestartet!',repr(exc))
        log(traceback.format_exc())
        safe_json({'zeit':stamp(),'result':'FAILED','error':repr(exc)},out/'VORABTEST_FEHLER.json')
        raise
    if args.preflight_only:
        log('Nur Vortest bestellt. Kein Nachtlauf ausgefuehrt.')
        return
    if not args.no_pause:
        print('\n'+'='*72+'\nVORABTEST BESTANDEN – Bilder/Zuordnung/GPU und Cellpose getestet.\n'
              +'Pruefe optional vorabtest_vorschaubilder.png im Ausgabeordner.\n'
              +'ENTER startet jetzt den unbeaufsichtigten 1000-Bilder-Lauf.\n'+'='*72)
        try:input('Zum Start ENTER druecken: ')
        except EOFError:raise RuntimeError('Kein bestaetigter Start: Konsole ohne Tastatureingabe')
    try:
        run_images(nd2_path,sample,out,model,torch)
    except BaseException as exc:
        log('UNERWARTETER FEHLER IN HAUPTSCHLEIFE:',repr(exc))
        log(traceback.format_exc())
        raise
    finally:
        try:report(sample,out,interim=False)
        except Exception as exc:
            log('WARNUNG Berichtserstellung fehlgeschlagen:',repr(exc))
            log(traceback.format_exc())
    df=get_progress(sample,out)
    n_ok=int(df.status.eq('ok').sum())
    if n_ok<len(sample):
        log('TEILERGEBNIS: nur',n_ok,'von',len(sample),'Bildern. Fehler/Status nachlesen, erneut starten zum Fortsetzen.')
        sys.exit(2)
    log('=== NACHTLAUF ERFOLGREICH ABGESCHLOSSEN: 1000/1000 BILDER ===')

if __name__=='__main__':
    main()
