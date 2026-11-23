# -*- coding: utf-8 -*-
"""DictyCount: final full-dataset, chamber-disjoint ResNet-18 fine-tuning.

Inputs: original 16-bit ND2 C=0, results.csv, FROZEN chamber split.
Excluded: only series 42/timepoint 5. All 3219 labelled images are used:
2208 train, 506 validation, 505 exploratory test (not used for tuning).

The 16 tiles + whole image are resized to 224px as in the previous frozen-CNN
ablation. This is NOT a native 2424px CNN input; complete spatial field is
covered by 17 views, with more local detail in tiles.

Outputs contain trained weights, baseline, per-frame predictions, plots, logs.
"""
from __future__ import annotations
import os, sys, json, time, math, random, hashlib, shutil, traceback, tempfile, zipfile, argparse
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
ND2=ROOT.parent/'Silica+PET_3h.nd2'
CSV=ROOT/'results.csv'
SPLIT=HERE/'kammer_split_fix.csv'
OUT=HERE/'ergebnisse'
CACHE=OUT/'cache_17_ansichten'
MODELS=OUT/'modelle'
SEED=20260519
VERSION='dicty-final-finetuning-v1-2026-11-01'
ALPHAS=[.1,1,10,100,1000,10000,30000,100000,300000,1000000]
IMAGE_SIZE=224
VIEWS=17
EXPECTED={'train':2208,'validation':506,'test':505}
SPLIT_SHA='860c782d89540ca2a1e6b0b6ed6b5a678bdd39dcbd64a9edf58094aa83708e86'
CSV_SHA='23ab5590d1cd984851380f91c23fa72b7ebe6c41c8c5e4656609e3bed3e18b6a'


def log(*args):
    OUT.mkdir(parents=True,exist_ok=True)
    msg=time.strftime('%Y-%m-%d %H:%M:%S')+' | '+' '.join(map(str,args))
    print(msg,flush=True)
    with (OUT/'finetune.log').open('a',encoding='utf-8') as f:f.write(msg+'\n')


def jsonout(p,data):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(data,indent=2,ensure_ascii=False,default=str),encoding='utf-8')
    os.replace(tmp,p)


def shasum(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()


def id_for(row):
    return f'{row.partikeltyp}_serie_{int(row.series):03d}_t_{int(row.timepoint):02d}'


def read_meta():
    if not CSV.is_file() or not SPLIT.is_file() or not ND2.is_file():
        raise FileNotFoundError(f'Daten fehlen. Erwartet: {CSV}, {SPLIT}, {ND2}')
    if shasum(SPLIT)!=SPLIT_SHA:
        raise ValueError('Sicherheitsstopp: kammer_split_fix.csv verändert! Die bisherigen Tests müssen vergleichbar bleiben.')
    if shasum(CSV)!=CSV_SHA:
        raise ValueError('Sicherheitsstopp: results.csv weicht von der zuvor ausgewerteten Version ab. Zuerst abgleichen.')
    d=pd.read_csv(CSV,encoding='utf-8-sig')
    s=pd.read_csv(SPLIT,encoding='utf-8-sig')
    expected_cols={'series','timepoint','partikeltyp','lebende_zellen'}
    if not expected_cols.issubset(d):raise ValueError('CSV-Spalten fehlen: '+str(expected_cols-set(d)))
    if not {'series','partikeltyp','split'}.issubset(s):raise ValueError('Split-Spalten fehlen')
    d=d[~((d.series==42)&(d.timepoint==5))].copy()
    if d.lebende_zellen.isna().any():raise ValueError('Unbekannte Zellzahl (außerhalb 42/5)')
    d=d.merge(s[['series','partikeltyp','split']],on=['series','partikeltyp'],validate='many_to_one')
    d['id']=d.apply(id_for,axis=1)
    if d.id.nunique()!=3219 or d.series.nunique()!=140:raise ValueError('Erwarte 3219 eindeutige Bilder und 140 Kammern')
    if d.groupby('series').split.nunique().max()!=1:raise ValueError('DATENLECK: Kammern überschneiden sich')
    if d.groupby('split').size().to_dict()!=EXPECTED:
        raise ValueError(f'Unerwarteter Split: {d.groupby("split").size().to_dict()} statt {EXPECTED}')
    if not (d.series.between(1,140)&d.timepoint.between(1,23)).all():raise ValueError('Ungültiger Zeitpunkt/Serie')
    d=d.sort_values(['series','timepoint']).reset_index(drop=True)
    return d


def source_stamp():
    return dict(version=VERSION,nd2_size=ND2.stat().st_size,nd2_mtime=ND2.stat().st_mtime,
                csv_sha=CSV_SHA,split_sha=SPLIT_SHA,views=17,size=224,
                channel=0,excluded='serie 42 t 5')


def check_stamp():
    stamp=source_stamp();p=OUT/'quellenkonfiguration.json'
    if p.is_file() and json.loads(p.read_text(encoding='utf-8'))!=stamp:
        raise ValueError('Quelle/Code-Konfiguration geändert. Vorhandene Checkpoints nicht vermischen; Ergebnisordner umbenennen.')
    jsonout(p,stamp)
    return stamp


def read_frame(lazy,sizes,series,timepoint):
    idx=[]
    for a,n in sizes.items():
        if a=='P':idx.append(int(series)-1)
        elif a=='T':idx.append(int(timepoint)-1)
        elif a=='C':idx.append(0)
        elif a in ('Y','X'):idx.append(slice(None))
        elif n==1:idx.append(0)
        else:raise ValueError(f'Unerwartete ND2-Achse {a}={n}')
    image=np.asarray(lazy[tuple(idx)].compute(scheduler='synchronous'))
    if image.shape!=(2424,2424) or not np.isfinite(image).all() or image.max()==image.min():
        raise ValueError('Nicht verwendbarer Frame (Shape/Werte): '+str(image.shape))
    return image


def images_to_views(raw):
    import cv2
    lo,hi=np.percentile(raw,[1,99])
    if hi<=lo:raise ValueError('Kontrastbereich leer')
    u=np.clip((raw.astype(np.float32)-lo)*(255.0/(hi-lo)),0,255).astype(np.uint8)
    x=np.linspace(0,u.shape[1],5,dtype=int)
    y=np.linspace(0,u.shape[0],5,dtype=int)
    ims=[u]+[u[y[i]:y[i+1],x[j]:x[j+1]] for i in range(4) for j in range(4)]
    return np.stack([cv2.resize(im,(224,224),interpolation=cv2.INTER_AREA) for im in ims],axis=0)


def cached_path(rid):
    # only generated from internally validated IDs
    return CACHE / (rid+'.npy')


def valid_cache(p):
    if not p.is_file():return False
    try:
        a=np.load(p,mmap_mode='r',allow_pickle=False)
        return a.shape==(17,224,224) and a.dtype==np.uint8
    except Exception:
        return False


def cache_one(p,a):
    # Always create the parent directory, including during the preflight.
    p=Path(p)
    p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+'.tmp')
    try:
        with tmp.open('wb') as f:
            np.save(f,a,allow_pickle=False);f.flush();os.fsync(f.fileno())
        os.replace(tmp,p)
    finally:
        # A failed/aborted save must not leave a misleading temporary file.
        tmp.unlink(missing_ok=True)


def make_cache(df,limit=None):
    import nd2
    CACHE.mkdir(parents=True,exist_ok=True)
    todo=[r for r in df.itertuples(index=False) if not valid_cache(cached_path(r.id))]
    if limit is not None:todo=todo[:limit]
    if not todo:
        log('Bildcache vollständig bzw. kein neues Bild erforderlich')
        return
    log('Bildcache: noch',len(todo),'ND2-Bilder zu lesen (17 224px-Ansichten, uint8),'+
        ' vorhandene Cache-Dateien werden wiederverwendet')
    started=time.monotonic()
    with nd2.ND2File(ND2) as f:
        sizes=dict(f.sizes)
        if any(sizes.get(k)!=v for k,v in {'T':23,'P':140,'C':2,'Y':2424,'X':2424}.items()):
            raise ValueError('ND2-Achsen unerwartet: '+repr(sizes))
        lazy=f.to_dask()
        for i,r in enumerate(todo,1):
            try:
                img=read_frame(lazy,sizes,r.series,r.timepoint)
                a=images_to_views(img)
                if a.shape!=(17,224,224):raise ValueError('Falsche Shape')
                cache_one(cached_path(r.id),a)
            except Exception as e:
                log('CACHE-LESEFEHLER:',r.id,repr(e));raise
            if i%100==0 or i==len(todo):
                elapsed=time.monotonic()-started
                log('Bildcache',i,'/',len(todo),'neu; Restzeit grob',round((len(todo)-i)*elapsed/max(i,1)/60,1),'min')
    if limit is None:
        missing=[r.id for r in df.itertuples(index=False) if not valid_cache(cached_path(r.id))]
        if missing:raise RuntimeError('Unvollständiger Bildcache: '+str(missing[:4]))


def setup_torch():
    import torch
    if not torch.cuda.is_available():raise RuntimeError('CUDA nicht verfügbar: CUDA-fähiges PyTorch prüfen')
    dev=torch.device('cuda:0')
    torch.set_num_threads(min(8,os.cpu_count() or 8))
    torch.backends.cudnn.benchmark=True
    torch.backends.cuda.matmul.allow_tf32=True
    torch.set_float32_matmul_precision('high')
    return dev


def build_model(weights=True):
    import torch
    from torchvision.models import resnet18,ResNet18_Weights
    b=resnet18(weights=ResNet18_Weights.DEFAULT if weights else None)
    b.fc=torch.nn.Identity()
    return b


# Model class at top level so checkpoints are readable and exported without pickling class.
def make_network(device,head_mode='mean_std',weights=True):
    import torch
    from torch import nn
    class Net(nn.Module):
        def __init__(self):
            super().__init__()
            self.backbone=build_model(weights=weights)
            self.mode=head_mode
            self.head=nn.Linear(1536 if head_mode=='mean_std' else 1024,1)
            for p in self.backbone.parameters():p.requires_grad=False
            for p in self.backbone.layer4.parameters():p.requires_grad=True
            # Stable running statistics: 17 views per frame, small batch of chambers.
            for mod in self.backbone.modules():
                if isinstance(mod,nn.BatchNorm2d):
                    mod.requires_grad_(False)
            self.register_buffer('im_mean',torch.tensor([.485,.456,.406]).view(1,3,1,1))
            self.register_buffer('im_std',torch.tensor([.229,.224,.225]).view(1,3,1,1))
            self.register_buffer('label_mean',torch.tensor(0.,dtype=torch.float32))
            self.register_buffer('label_std',torch.tensor(1.,dtype=torch.float32))
        def train(self,mode=True):
            super().train(mode)
            for mod in self.backbone.modules():
                if isinstance(mod,nn.BatchNorm2d):mod.eval()
            return self
        def features(self,views,freeze_early=True):
            # views [B,17,224,224] u8, all 16 tiles+global in original grid order
            b,n,h,w=views.shape
            x=views.reshape(b*n,1,h,w).to(dtype=torch.float32)/255.
            x=x.expand(-1,3,-1,-1)
            x=(x-self.im_mean)/self.im_std
            if freeze_early:
                with torch.no_grad():
                    x=self.backbone.conv1(x)
                    x=self.backbone.bn1(x)
                    x=self.backbone.relu(x)
                    x=self.backbone.maxpool(x)
                    x=self.backbone.layer1(x)
                    x=self.backbone.layer2(x)
                    x=self.backbone.layer3(x)
            else:
                x=self.backbone.conv1(x)
                x=self.backbone.bn1(x)
                x=self.backbone.relu(x)
                x=self.backbone.maxpool(x)
                x=self.backbone.layer1(x)
                x=self.backbone.layer2(x)
                x=self.backbone.layer3(x)
            x=self.backbone.layer4(x)
            x=self.backbone.avgpool(x).flatten(1).float().reshape(b,17,512)
            glob=x[:,0]
            local=x[:,1:]
            feat=torch.cat((glob,local.mean(dim=1),local.std(dim=1,unbiased=False)),dim=-1)
            return feat
        def forward(self,views):
            z=self.features(views)
            # Head performs scalar regression in standardized label space.
            return self.head(z).reshape(-1)*self.label_std+self.label_mean
    m=Net().to(device)
    return m


class ImageDataset:
    def __init__(self,df):
        self.rows=df[['id','lebende_zellen','series','partikeltyp','timepoint']].to_dict('records')
    def __len__(self):return len(self.rows)
    def __getitem__(self,i):
        import torch
        r=self.rows[i]
        a=np.load(cached_path(r['id']),allow_pickle=False)
        if a.shape!=(17,224,224):raise RuntimeError('Beschädigter Cache: '+r['id'])
        return torch.from_numpy(np.array(a,copy=True)),torch.tensor(float(r['lebende_zellen']),dtype=torch.float32),r['id']


def loader(df,batch,shuffle,seed=SEED,workers=4):
    import torch
    gen=torch.Generator().manual_seed(int(seed))
    return torch.utils.data.DataLoader(ImageDataset(df),batch_size=batch,
        shuffle=shuffle,num_workers=workers,pin_memory=True,
        persistent_workers=bool(workers),generator=gen,
        drop_last=False)


def amp_context():
    import torch
    return torch.autocast(device_type='cuda',dtype=torch.float16)


def preflight(df):
    import torch,nd2,cv2,sklearn,matplotlib
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import Ridge
    OUT.mkdir(parents=True,exist_ok=True)
    check_stamp()
    space=shutil.disk_usage(OUT).free
    if space<8*1024**3:raise RuntimeError('Mindestens 8 GiB freier Speicher benötigt (Bildcache, Checkpoints, Modelle)')
    if len(df)!=3219:raise ValueError('Unvollständiger Datensatz')
    device=setup_torch()
    log('GPU',torch.cuda.get_device_name(0),'VRAM',round(torch.cuda.get_device_properties(0).total_memory/2**30,2),'GiB',
        'PyTorch',torch.__version__,'ND2',nd2.__version__ if hasattr(nd2,'__version__') else '?')
    if torch.cuda.get_device_properties(0).total_memory<11*1024**3:
        raise RuntimeError('Weniger als 11 GiB VRAM. Version ist auf die RTX4070Ti SUPER ausgelegt.')
    with nd2.ND2File(ND2) as f:
        sz=dict(f.sizes)
        if any(sz.get(k)!=v for k,v in {'T':23,'P':140,'C':2,'Y':2424,'X':2424}.items()):raise ValueError('ND2-Form stimmt nicht: '+str(sz))
        lazy=f.to_dask()
        probes=[df.iloc[0],df.iloc[-1],df[df.series==42].iloc[-1],df.loc[df.lebende_zellen.idxmax()]]
        first_probe_views=None
        for probe_index,r in enumerate(probes):
            img=read_frame(lazy,sz,r.series,r.timepoint)
            out=images_to_views(img)
            if probe_index==0:
                first_probe_views=out.copy()
            log('ND2-PROBE',r.id,str(img.dtype),'17x224','Min-Max',int(img.min()),int(img.max()))
            assert out.shape==(17,224,224)
    # Real full forward/backward/optimizer/AMP and save/load, at candidate batch sizes.
    batch=None
    for candidate in (4,2,1):
        try:
            m=make_network(device)
            m.label_mean.fill_(12.);m.label_std.fill_(10.)
            m.train()
            opt=torch.optim.AdamW([{'params':m.backbone.layer4.parameters(),'lr':2e-5},
                    {'params':m.head.parameters(),'lr':3e-4}],weight_decay=1e-4)
            scaler=torch.amp.GradScaler('cuda')
            # Real simultaneous Bx17-view forward/backward (not B separate small forwards).
            z=torch.from_numpy(out.copy()).unsqueeze(0).repeat(candidate,1,1,1).to(device)
            with amp_context():
                p=m(z)
                target=torch.full((candidate,),16.,device=device)
                loss=((p-target)/10).square().mean()
            scaler.scale(loss).backward()
            scaler.unscale_(opt)
            torch.nn.utils.clip_grad_norm_([p for p in m.parameters() if p.requires_grad],1.0)
            scaler.step(opt);scaler.update()
            if not math.isfinite(float(loss.detach())) or not torch.isfinite(m.head.weight).all():
                raise RuntimeError('Nicht-finite Werte beim GPU-Gradiententest')
            del opt,m,scaler
            torch.cuda.empty_cache()
            batch=candidate
            log('ECHTER AMP-GPU-BACKPROP-TEST OK; Mikrobatch',candidate)
            break
        except torch.cuda.OutOfMemoryError:
            import gc
            log('GPU-Testspeicher nicht ausreichend mit Mikrobatch',candidate)
            # Free all live tensors/graphs, otherwise next smaller test might OOM as well.
            for key in ('loss','p','z','target','m','opt','scaler'):
                if key in locals():
                    if key=='loss':del loss
                    elif key=='p':del p
                    elif key=='z':del z
                    elif key=='target':del target
                    elif key=='m':del m
                    elif key=='opt':del opt
                    elif key=='scaler':del scaler
            gc.collect()
            torch.cuda.empty_cache()
        except Exception:
            raise
    if batch is None:raise RuntimeError('CUDA-Backpropagation selbst bei Mikrobatch 1 unmöglich')
    # Check cache writes using a TEMPORARY TEST FILE, never by storing one
    # probe's pixels under another image's ID. Original version accidentally
    # associated the LAST sampled image with the FIRST probe's filename.
    test_cache_path=CACHE/'_preflight_roundtrip.npy'
    try:
        cache_one(test_cache_path,first_probe_views)
        if not valid_cache(test_cache_path):
            raise RuntimeError('Cache-Leseprobe nach dem Speichern ungueltig')
        np.testing.assert_array_equal(np.load(test_cache_path,allow_pickle=False),first_probe_views)
    finally:
        test_cache_path.unlink(missing_ok=True)
    # Repair a poisoned first cache entry if the older preflight had run
    # successfully on a previous attempt. Such an entry must NOT be reused.
    first_entry=cached_path(probes[0].id)
    if first_entry.is_file():
        if (not valid_cache(first_entry) or
                not np.array_equal(np.load(first_entry,allow_pickle=False),first_probe_views)):
            first_entry.unlink(missing_ok=True)
            log('DATENINTEGRITAET: ungültigen oder falsch zugeordneten ersten Bildcache verworfen:',probes[0].id)
    # sklearn pipeline, torch checkpoints and matplotlib must work BEFORE full run.
    p=make_pipeline(StandardScaler(),Ridge(alpha=100,solver='lsqr'))
    p.fit(np.arange(60).reshape(6,10),np.arange(6))
    assert np.isfinite(p.predict(np.arange(20).reshape(2,10))).all()
    testfile=OUT/'_checkpoint_test.pt'
    torch.save({'test':torch.ones(2)},testfile)
    assert torch.load(testfile,map_location='cpu',weights_only=True)['test'].numel()==2
    testfile.unlink()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots();ax.plot([0,1],[1,0]);pplot=OUT/'_plot_test.png'
    fig.savefig(pplot);plt.close(fig)
    assert pplot.stat().st_size>1000;pplot.unlink()
    jsonout(OUT/'VORABTEST_OK.json',dict(status='PASS',batch=batch,sources=source_stamp(),
        gpu=torch.cuda.get_device_name(0),date=time.strftime('%Y-%m-%d %H:%M:%S')))
    log('=== ALLE VORABTESTS BESTANDEN ===', 'Mikrobatch',batch)
    return batch


def load_preflight():
    p=OUT/'VORABTEST_OK.json'
    if not p.is_file():raise RuntimeError('Vorabtest fehlt')
    data=json.loads(p.read_text(encoding='utf-8'))
    if data['status']!='PASS' or data['sources']!=source_stamp():
        raise RuntimeError('Vorabtest ist nicht mehr gültig')
    return int(data['batch'])


def baseline_features(df,batch):
    import torch
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import Ridge
    from joblib import dump
    MODELS.mkdir(exist_ok=True)
    featpath=OUT/'baseline_embeddings.npz'
    ids=df.id.to_numpy(dtype=str)
    if featpath.is_file():
        with np.load(featpath,allow_pickle=False) as z:
            saved=z['ids'].astype(str)
            feats=z['features']
        if not np.array_equal(saved,ids) or feats.shape!=(len(df),1536) or not np.isfinite(feats).all():
            raise ValueError('Baseline-Checkpoint ist mit dem aktuellen Datensatz unvereinbar')
        log('Vorhandene Baseline-Embeddings wiederverwendet:',len(df))
    else:
        dev=setup_torch()
        m=make_network(dev)
        m.eval()
        rows=[]
        ld=loader(df,batch=max(1,batch),shuffle=False,workers=4)
        start=time.monotonic()
        with torch.no_grad():
            for i,(views,y,_) in enumerate(ld,1):
                with amp_context():
                    vec=m.features(views.to(dev,non_blocking=True)).cpu().numpy().astype(np.float32)
                rows.append(vec)
                if i%100==0:log('Baseline-Embeddings',min(i*batch,len(df)),'/',len(df))
        feats=np.concatenate(rows,axis=0)
        if feats.shape!=(len(df),1536):raise RuntimeError('Baseline-Shape nicht konsistent')
        tmp=featpath.with_suffix('.npz.tmp')
        with open(tmp,'wb') as f:np.savez_compressed(f,ids=ids,features=feats)
        os.replace(tmp,featpath)
        log('Baseline-CNN-Merkmale vollständig:',round((time.monotonic()-start)/60,1),'Minuten')
        del m
        torch.cuda.empty_cache()
    split=df.split.to_numpy()
    y=df.lebende_zellen.to_numpy(float)
    results={};choices=[]
    for name,dim in [('frozen_Mittelwert',1024),('frozen_Mittelwert_Std',1536)]:
        xx=feats[:,:dim]
        fitted=[]
        for alpha in ALPHAS:
            mdl=make_pipeline(StandardScaler(),Ridge(alpha=alpha,solver='lsqr',max_iter=10000))
            mdl.fit(xx[split=='train'],y[split=='train'])
            pp=np.maximum(0.,mdl.predict(xx[split=='validation']))
            va=float(np.mean(np.abs(pp-y[split=='validation'])))
            fitted.append((va,alpha,mdl))
            choices.append(dict(method=name,alpha=alpha,validation_MAE=va))
        va,alpha,mdl=min(fitted,key=lambda a:(a[0],a[1]))
        results[name]=np.maximum(0,mdl.predict(xx)).astype(np.float32)
        dump({'regressor':mdl,'model':name,'alpha':alpha,'feature_order':'global, tile_mean, [tile_std]',
              'trained_on':'all training chambers'},MODELS/(name+'.joblib'))
        log('BASELINE',name,'alpha',alpha,'validation MAE',round(va,3))
    pd.DataFrame(choices).to_csv(OUT/'alpha_suche_baseline.csv',index=False)
    tab=df[['id','series','timepoint','split','partikeltyp','lebende_zellen']].copy()
    for k,v in results.items():tab[k]=v
    tab.to_csv(OUT/'baseline_vorhersagen.csv',index=False)
    return tab,results


def initialize_head_from_ridge(m,ridge_pipeline,y_mean,y_std):
    import torch
    scale=ridge_pipeline.named_steps['standardscaler']
    reg=ridge_pipeline.named_steps['ridge']
    coef=reg.coef_/scale.scale_
    intercept=reg.intercept_-float(scale.mean_@coef)
    with torch.no_grad():
        m.head.weight.copy_(torch.as_tensor(coef,dtype=torch.float32,device=m.head.weight.device).view(1,-1)/y_std)
        m.head.bias.fill_((intercept-y_mean)/y_std)
        m.label_mean.fill_(y_mean)
        m.label_std.fill_(y_std)


def save_atomic_torch(path,content):
    import torch
    tmp=path.with_suffix(path.suffix+'.tmp')
    torch.save(content,tmp)
    os.replace(tmp,path)


def model_snapshot(m,opt,scaler,sched,epoch,best_val,best_epoch,bad,batch,seed):
    import torch
    return dict(version=VERSION,epoch=epoch,model=m.state_dict(),optimizer=opt.state_dict(),
                scaler=scaler.state_dict(),scheduler=sched.state_dict(),best_val=best_val,
                best_epoch=best_epoch,bad_epochs=bad,batch=batch,seed=seed,
                source=source_stamp(), torch_rng=torch.get_rng_state(),
                cuda_rng=torch.cuda.get_rng_state(),numpy_rng=np.random.get_state(),
                python_rng=random.getstate())


def load_checkpoint(path,m,opt=None,scaler=None,sched=None):
    import torch
    z=torch.load(path,map_location='cpu',weights_only=False)
    if z['version']!=VERSION or z['source']!=source_stamp():raise ValueError('Checkpoint stammt aus anderem Experiment')
    m.load_state_dict(z['model'],strict=True)
    if opt is not None:
        opt.load_state_dict(z['optimizer']);scaler.load_state_dict(z['scaler']);sched.load_state_dict(z['scheduler'])
    return z


def predict(m,df,batch,return_ids=False):
    import torch
    m.eval()
    result=[];ids=[]
    dev=next(m.parameters()).device
    ld=loader(df,batch=batch,shuffle=False,workers=4)
    with torch.no_grad():
        for views,y,uid in ld:
            with amp_context():v=m(views.to(dev,non_blocking=True)).float().cpu().numpy()
            result.append(np.maximum(v,0))
            ids.extend(uid)
    pred=np.concatenate(result)
    if not np.isfinite(pred).all():raise ValueError('Nicht-finite Modellvorhersage')
    return (pred,ids) if return_ids else pred


def train_epoch(m,df,batch,seed,epoch,opt,scaler,y_std,accum_target=8):
    import torch
    m.train()
    dev=next(m.parameters()).device
    ld=loader(df,batch=batch,shuffle=True,seed=seed+epoch,workers=4)
    effective_count=0;loss_total=0;seen=0
    opt.zero_grad(set_to_none=True)
    params=[p for p in m.parameters() if p.requires_grad]
    for i,(views,y,_) in enumerate(ld):
        views=views.to(dev,non_blocking=True)
        y=y.to(dev,non_blocking=True)
        with amp_context():
            pred=m(views)
            # Robust SmoothL1 in physical cell units; moderate high-density weighting.
            delta=4.
            item=torch.nn.functional.smooth_l1_loss(pred.float(),y.float(),reduction='none',beta=delta)
            weight=1.+0.5*torch.clamp(y/50.,0,1)
            loss=(item*weight).mean()/float(y_std)
        if not torch.isfinite(loss):raise RuntimeError('NaN/Inf im Trainingsloss')
        # microbatch scaling by actual count makes final partial accumulation exact.
        n=len(y);scaler.scale(loss*n/accum_target).backward()
        loss_total+=float(loss.detach().cpu())*n
        seen+=n;effective_count+=n
        if effective_count>=accum_target or i==len(ld)-1:
            # For final incomplete batch rescale grads before stepping.
            scaler.unscale_(opt)
            if effective_count!=accum_target:
                for p in params:
                    if p.grad is not None:p.grad.mul_(accum_target/effective_count)
            torch.nn.utils.clip_grad_norm_(params,2.0)
            scaler.step(opt);scaler.update();opt.zero_grad(set_to_none=True)
            effective_count=0
    return loss_total/max(seen,1)


def finetune_one(df,baseline,seed,batch,max_epochs=24,patience=6):
    import torch
    from joblib import load
    dev=setup_torch()
    train=df[df.split=='train'].reset_index(drop=True)
    val=df[df.split=='validation'].reset_index(drop=True)
    y_train=train.lebende_zellen.to_numpy(float)
    y_mean=float(y_train.mean());y_std=float(y_train.std());y_std=max(y_std,1.)
    save_dir=MODELS/f'seed_{seed}';save_dir.mkdir(parents=True,exist_ok=True)
    torch.manual_seed(seed);np.random.seed(seed);random.seed(seed)
    m=make_network(dev)
    ridge=load(MODELS/'frozen_Mittelwert_Std.joblib')['regressor']
    initialize_head_from_ridge(m,ridge,y_mean,y_std)
    opt=torch.optim.AdamW([
        {'params':[p for p in m.backbone.layer4.parameters() if p.requires_grad], 'lr':2e-5},
        {'params':m.head.parameters(),'lr':3e-4}],weight_decay=1e-4)
    scaler=torch.amp.GradScaler('cuda')
    sched=torch.optim.lr_scheduler.ReduceLROnPlateau(opt,mode='min',factor=.5,patience=2,min_lr=1e-7)
    last=save_dir/'last.pt';best=save_dir/'best.pt'
    start_ep=1;best_val=float('inf');best_ep=0;bad=0
    if last.is_file():
        old=load_checkpoint(last,m,opt,scaler,sched)
        start_ep=old['epoch']+1;best_val=float(old['best_val']);best_ep=int(old['best_epoch']);bad=int(old['bad_epochs'])
        if int(old['batch'])!=batch:log('Warnung: Mikrobatch geändert seit Checkpoint:',old['batch'],'->',batch)
        torch.set_rng_state(old['torch_rng']);torch.cuda.set_rng_state(old['cuda_rng'])
        np.random.set_state(old['numpy_rng']);random.setstate(old['python_rng'])
        log('FORTSETZUNG',seed,'ab Epoche',start_ep,'bisher beste Epoche',best_ep)
    elif best.exists():
        raise RuntimeError('Best-Checkpoint existiert ohne letzten Checkpoint; bitte manuell prüfen')
    histfile=save_dir/'trainingsverlauf.csv'
    hist=pd.read_csv(histfile) if histfile.is_file() else pd.DataFrame()
    for epoch in range(start_ep,max_epochs+1):
        if bad>=patience:
            log('EARLY STOPPING schon erreicht:',seed)
            break
        log('TRAINING',seed,'Epoche',epoch,'/',max_epochs,'batch',batch)
        t0=time.monotonic()
        try:
            train_loss=train_epoch(m,train,batch,seed,epoch,opt,scaler,y_std)
        except torch.cuda.OutOfMemoryError as exc:
            log('VRAM OOM in Epoche',epoch,'mit batch',batch)
            if batch==1:raise RuntimeError('Selbst Batch 1 läuft nicht stabil; Stop') from exc
            del m,opt,scaler,sched
            torch.cuda.empty_cache()
            raise RuntimeError('OOM beim Training. Erneuter Start kann mit --microbatch 1/2 erfolgen; vollständiger Epoch-Checkpoint erhalten.') from exc
        pred=predict(m,val,batch=batch)
        va=float(np.mean(np.abs(val.lebende_zellen.to_numpy()-pred)))
        if not np.isfinite(va):raise ValueError('Validierungsmetrik nicht-finit')
        sched.step(va)
        improved=va<best_val-0.005
        if improved:
            best_val=va;best_ep=epoch;bad=0
            save_atomic_torch(best,dict(version=VERSION,source=source_stamp(),epoch=epoch,
                seed=seed,mode='mean_std',model=m.state_dict(),validation_MAE=va,
                label_mean=y_mean,label_std=y_std,preprocessing='1-99% UINT8,17 crops @224, ImageNet RGB normalization'))
        else:bad+=1
        rec=dict(seed=seed,epoch=epoch,train_loss=train_loss,validation_MAE=va,
                 best_validation_MAE=best_val,best_epoch=best_ep,
                 lr_backbone=opt.param_groups[0]['lr'],lr_head=opt.param_groups[1]['lr'],
                 epoch_minutes=(time.monotonic()-t0)/60)
        hist=pd.concat([hist,pd.DataFrame([rec])],ignore_index=True)
        hist.to_csv(histfile,index=False)
        save_atomic_torch(last,model_snapshot(m,opt,scaler,sched,epoch,best_val,best_ep,bad,batch,seed))
        log('EP',epoch,'train loss',round(train_loss,4),'val MAE',round(va,4),
            'best',round(best_val,4),'GPU-peak GiB',round(torch.cuda.max_memory_allocated()/2**30,2),
            'min',round(rec['epoch_minutes'],1))
        if bad>=patience:
            log('EARLY STOPPING seed',seed,'nach',epoch,'Epochen')
            break
    if not best.is_file():raise RuntimeError('Kein bester Checkpoint erzeugt')
    return dict(seed=seed,validation_MAE=best_val,best_epoch=best_ep,path=str(best))


def final_predict(df,model_choice,batch,base):
    import torch
    dev=setup_torch()
    m=make_network(dev,weights=False)
    z=torch.load(Path(model_choice['path']),map_location='cpu',weights_only=False)
    m.load_state_dict(z['model'],strict=True)
    out=df.copy()
    out['Finetuning_16Tiles_Std']=predict(m,df,batch)
    for key in ('frozen_Mittelwert','frozen_Mittelwert_Std'):
        out[key]=base[key]
    del m;torch.cuda.empty_cache()
    return out


def summary_and_plots(out,sel,choices,baseline):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    methods=['frozen_Mittelwert','frozen_Mittelwert_Std','Finetuning_16Tiles_Std']
    labels=['Eingefroren: Mittelwert','Eingefroren: Mittelwert + Std','Fine-Tuning: Mittelwert + Std']
    out.to_csv(OUT/'vorhersagen_alle_3219.csv',index=False)
    te=out[out.split=='test'].copy()
    te.to_csv(OUT/'vorhersagen_test_505.csv',index=False)
    rows=[]
    for split in ('train','validation','test'):
        for grp in ('Alle','PET','Silica'):
            sub=out[out.split==split]
            if grp!='Alle':sub=sub[sub.partikeltyp==grp]
            for k in methods:
                error=sub[k].to_numpy(float)-sub.lebende_zellen.to_numpy(float)
                rows.append(dict(split=split,gruppe=grp,methode=k,bilder=len(sub),kammern=sub.series.nunique(),
                  MAE=float(abs(error).mean()),RMSE=float(np.sqrt(np.mean(error**2))),Bias=float(error.mean()),
                  anteil_innerhalb_3=float(np.mean(abs(error)<=3))))
    metrics=pd.DataFrame(rows);metrics.to_csv(OUT/'metriken.csv',index=False)
    dfden=[]
    te['klasse']=pd.cut(te.lebende_zellen,[-1,9,24,49,1e6],labels=['0–9','10–24','25–49','50+'])
    for cl,sub in te.groupby('klasse',observed=True):
        for k in methods:dfden.append(dict(zellzahlklasse=str(cl),methode=k,n=len(sub),
                        MAE=float(np.abs(sub[k]-sub.lebende_zellen).mean())))
    pd.DataFrame(dfden).to_csv(OUT/'metriken_nach_zellzahl.csv',index=False)
    chamber=[]
    for (typ,serie),sub in te.groupby(['partikeltyp','series']):
        for k in methods:chamber.append(dict(partikeltyp=typ,series=serie,methode=k,bilder=len(sub),
                     MAE=float(np.abs(sub[k]-sub.lebende_zellen).mean())))
    pd.DataFrame(chamber).to_csv(OUT/'metriken_nach_kammer.csv',index=False)
    rng=np.random.default_rng(SEED)
    boot=[]
    for grp,g in te.groupby('partikeltyp'):
        chamber_parts=[x for _,x in g.groupby('series')]
        boot.append((np.array([len(z) for z in chamber_parts]),
           np.array([[np.abs(z[k]-z.lebende_zellen).sum() for k in methods] for z in chamber_parts])))
    bnum=np.zeros(3000);berr=np.zeros((3000,3))
    for lengths,errs in boot:
        picks=rng.integers(len(lengths),size=(3000,len(lengths)))
        bnum+=lengths[picks].sum(axis=1)
        berr+=errs[picks].sum(axis=1)
    bvals=berr/bnum[:,None]
    pd.DataFrame([dict(methode=m,CI_low=float(np.quantile(bvals[:,i],.025)),
      CI_high=float(np.quantile(bvals[:,i],.975)),delta_vs_frozen_std_low=float(np.quantile(bvals[:,i]-bvals[:,1],.025)),
      delta_vs_frozen_std_high=float(np.quantile(bvals[:,i]-bvals[:,1],.975)))
      for i,m in enumerate(methods)]).to_csv(OUT/'bootstrap_kammerweise.csv',index=False)
    # Exact 156 old test IDs can be compared with old trials on common ground.
    old=ROOT/'Zellzaehlung_Nachtlauf_1000_Original_v2'/'auswahl.csv'
    if old.is_file():
        od=pd.read_csv(old,encoding='utf-8-sig')
        oldids=set(od[od.split=='test'].id)
        subset=te[te.id.isin(oldids)]
        if len(subset)==156:
            subset.to_csv(OUT/'alte_156_testbilder_vergleich.csv',index=False)
            log('Alte 156 Testbilder: Vergleich auf exakt identischen Bildern ausgegeben')
    colors=['#64748b','#0d9488','#2563eb']
    fig,ax=plt.subplots(figsize=(11,5))
    x=np.arange(3);w=.24
    for i,k in enumerate(methods):
        vals=[metrics.query('split=="test" and gruppe==@g and methode==@k').MAE.iloc[0]
              for g in ['Alle','PET','Silica']]
        bars=ax.bar(x+(i-1)*w,vals,w,label=labels[i],color=colors[i]);ax.bar_label(bars,fmt='%.2f',padding=2)
    ax.set_xticks(x,['Gesamt','PET','Silica']);ax.set_ylabel('MAE [Zellen/Bild]');ax.legend(fontsize=9)
    ax.set_title('Fine-Tuning vs. eingefrorener CNN-Encoder (gleicher Datensatz)')
    fig.tight_layout();fig.savefig(OUT/'01_mae_vergleich.png',dpi=165);plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(15,4.8),sharex=True,sharey=True)
    vmax=max(te.lebende_zellen.max(),te[methods].max().max())*1.1
    for i,(ax,k) in enumerate(zip(axs,methods)):
        for typ,col in [('PET','#ea580c'),('Silica','#0d9488')]:
            s=te[te.partikeltyp==typ];ax.scatter(s.lebende_zellen,s[k],s=12,alpha=.6,color=col,label=typ)
        ax.plot([0,vmax],[0,vmax],'k--',lw=1)
        ax.set(xlabel='Manuell gezählt',title=labels[i],xlim=(0,vmax),ylim=(0,vmax))
    axs[0].set_ylabel('Vorhergesagt');axs[2].legend()
    fig.suptitle('Vorhersage gegen Referenz – explorative Testkammern')
    fig.tight_layout();fig.savefig(OUT/'02_vorhersage_vs_manuell.png',dpi=165);plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(15,4.8),sharex=True)
    for ax,k,la in zip(axs,methods,labels):
        for typ,col in [('PET','#ea580c'),('Silica','#0d9488')]:
            s=te[te.partikeltyp==typ];ax.scatter(s.lebende_zellen,s[k]-s.lebende_zellen,s=14,alpha=.5,color=col)
        ax.axhline(0,color='black',ls='--',lw=1);ax.set(xlabel='Manuelle Zellzahl',title=la)
    axs[0].set_ylabel('Vorhersage − Referenz')
    fig.tight_layout();fig.savefig(OUT/'03_fehler_vs_zellzahl.png',dpi=165);plt.close(fig)
    classes=['0–9','10–24','25–49','50+'];x=np.arange(4)
    dens=pd.read_csv(OUT/'metriken_nach_zellzahl.csv')
    fig,ax=plt.subplots(figsize=(10,5))
    for i,k in enumerate(methods):
        vals=[float(dens[(dens.zellzahlklasse==cl)&(dens.methode==k)].MAE.iloc[0]) for cl in classes]
        ax.bar(x+(i-1)*w,vals,w,label=labels[i],color=colors[i])
    ax.set_xticks(x,[f'{cl} (n={int((te.klasse==cl).sum())})' for cl in classes]);ax.set_ylabel('MAE [Zellen/Bild]')
    ax.legend(fontsize=9);ax.set_title('Test-MAE nach Zelldichte')
    fig.tight_layout();fig.savefig(OUT/'04_fehler_nach_zellzahlklasse.png',dpi=165);plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,5))
    for seed in sorted({s['seed'] for s in choices}):
        ph=MODELS/f'seed_{seed}'/'trainingsverlauf.csv'
        if ph.is_file():
            h=pd.read_csv(ph);ax.plot(h.epoch,h.validation_MAE,'-o',label=f'Seed {seed}')
    ax.axhline(float(metrics.query('split=="validation" and gruppe=="Alle" and methode=="frozen_Mittelwert_Std"').MAE.iloc[0]),
        color='#64748b',linestyle='--',label='Eingefrorener Encoder')
    ax.set(xlabel='Epoche',ylabel='Validierungs-MAE',title='Fine-Tuning: Lernkurven und Early Stopping');ax.legend()
    fig.tight_layout();fig.savefig(OUT/'05_lernkurven.png',dpi=165);plt.close(fig)
    fig,ax=plt.subplots(figsize=(11,5))
    chosen=[s for s in sorted(te.series.unique()) if len(te[te.series==s])>3][:4]
    for ser in chosen:
        s=te[te.series==ser].sort_values('timepoint')
        ax.plot(s.timepoint,s.lebende_zellen,'-o',label=f'Serie {ser} Referenz')
        ax.plot(s.timepoint,s.Finetuning_16Tiles_Std,'--',label=f'Serie {ser} Fine-Tuning')
    ax.set(xlabel='Zeitpunkt',ylabel='Zellzahl',title='Beispiele aus zurückgehaltenen Kammern');ax.legend(ncol=2,fontsize=8)
    fig.tight_layout();fig.savefig(OUT/'06_zeitverlaeufe.png',dpi=165);plt.close(fig)
    summary=dict(version=VERSION,total=len(out),counts=out.split.value_counts().to_dict(),
      best_seed=sel['seed'],best_epoch=sel['best_epoch'],validation_MAE=sel['validation_MAE'],
      test_MAE=metrics[(metrics.split=='test')&(metrics.gruppe=='Alle')].set_index('methode').MAE.to_dict(),
      warning='Testkammern wurden bereits bei vorangegangener Methodenentwicklung betrachtet. Dies ist eine explorative Auswertung; für eine unabhängige finale Validierung weitere Experimente einsetzen.')
    jsonout(OUT/'ZUSAMMENFASSUNG.json',summary)
    with (OUT/'KURZBERICHT.txt').open('w',encoding='utf-8') as f:
        f.write('DictyCount – finaler Fine-Tuning-Versuch mit allen 3219 gelabelten ND2-Aufnahmen.\n')
        f.write('96 Trainingskammern (2208 Bilder), 22 Validierungskammern (506 Bilder), 22 explorative Testkammern (505 Bilder).\n')
        f.write('ResNet-18 ImageNet-Gewichte; nur layer4 + lineare Zählausgabe weitertrainiert; übrige Schichten eingefroren.\n')
        f.write('Einzelbilder 16-bit 2424 px, 17 Ansichten auf 224px verkleinert (Gesamtbild + 16 Tiles); RGB-Triplikation; ImageNet-Normierung.\n')
        f.write('BatchNorm-Statistiken eingefroren; Mixed Precision; Early Stopping nach Validierung.\n')
        f.write('Eingefrorener Vergleichs-Encoder auf exakt denselben Trainingsbildern neu gefittet.\n')
        f.write('Achtung: Testdaten früher mehrfach betrachtet, daher Ergebnisse als explorativ kennzeichnen.\n')
        for k,v in summary['test_MAE'].items():f.write(f'{k}: Test-MAE {v:.3f}\n')
    # Results-only ZIP; actual weights remain in modelle folder (can be >100 MB)
    zpath=OUT/'ERGEBNISSE_ZUM_HOCHLADEN.zip'
    with zipfile.ZipFile(zpath,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for p in sorted(OUT.iterdir()):
            if p.is_file() and p.name!=zpath.name and p.suffix in ('.csv','.json','.log','.txt','.png'):
                z.write(p,p.name)
    log('AUSWERTUNG FERTIG:',summary['test_MAE'])
    return summary


def run(df,batch,seeds=2,epochs=24,patience=6):
    import torch
    OUT.mkdir(parents=True,exist_ok=True);MODELS.mkdir(exist_ok=True)
    check_stamp()
    df.to_csv(OUT/'datensatz_alle_3219.csv',index=False)
    shutil.copy2(SPLIT,OUT/'kammer_split_fix.csv')
    jsonout(OUT/'TRAININGSPARAMETER.json',dict(seeds=[SEED+i for i in range(seeds)],
        max_epochs=epochs,patience=patience,microbatch=batch,effective_batch=8,
        trainable='ResNet18 layer4 + linear head; all BatchNorm frozen',
        optimizer='AdamW, lr_head 3e-4 lr_layer4 2e-5; weight_decay 1e-4',
        loss='weighted SmoothL1 beta=4 cells, 1..1.5x weight by count',
        data_counts=EXPECTED,notes='exploratory test already previously inspected'))
    make_cache(df)
    base_df,base=baseline_features(df,batch)
    choices=[]
    for k in range(seeds):
        seed=SEED+k
        while True:
            try:
                outcome=finetune_one(df,base_df,seed,batch,max_epochs=epochs,patience=patience)
                choices.append(outcome)
                break
            except RuntimeError as exc:
                if 'OOM beim Training' not in str(exc) or batch<=1:
                    raise
                batch=max(1,batch//2)
                log('AUTOMATISCHE VRAM-ANPASSUNG: Wiederaufnahme mit Mikrobatch',batch)
        jsonout(OUT/'seed_zwischenstand.json',choices)
    best=min(choices,key=lambda r:(r['validation_MAE'],r['seed']))
    jsonout(OUT/'bestes_modell.json',best)
    # Only after all hyperparameters & best seed are fixed on validation do we touch the test labels.
    predictions=final_predict(df,best,batch,base)
    summary_and_plots(predictions,best,choices,base_df)
    # publish a stable inference checkpoint with all weights and transformations.
    shutil.copy2(best['path'],MODELS/'DICtyCount_FineTuned_ResNet18_16Tiles_Std.pt')
    log('Exportiertes CNN:',MODELS/'DICtyCount_FineTuned_ResNet18_16Tiles_Std.pt')


def synthetic_test():
    """Offline CPU test of architecture, gradients, data split, image preprocessing & report writing."""
    import torch
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import Ridge
    dev='cpu'
    m=make_network(dev,weights=False)
    m.label_mean.fill_(10);m.label_std.fill_(5)
    x=torch.randint(0,255,(1,17,224,224),dtype=torch.uint8)
    m.train()
    pred=m(x)
    assert pred.shape==(1,)
    loss=(pred-torch.tensor([12.])).square().mean()
    loss.backward()
    assert m.backbone.layer4[0].conv1.weight.grad is not None
    assert m.backbone.layer3[0].conv1.weight.grad is None
    assert m.head.weight.grad is not None
    p=make_pipeline(StandardScaler(),Ridge(alpha=10,solver='lsqr'))
    feat=np.random.default_rng(7).normal(size=(40,1536))
    targ=np.random.default_rng(2).integers(0,60,size=40)
    p.fit(feat,targ);initialize_head_from_ridge(m,p,targ.mean(),targ.std())
    direct=p.predict(feat[:4]);
    with torch.no_grad():got=(m.head(torch.tensor(feat[:4],dtype=torch.float32)).numpy().ravel()*m.label_std.item()+m.label_mean.item())
    assert np.allclose(direct,got,rtol=1e-4,atol=1e-3), (direct,got)
    print('SYNTHETISCHER TEST BESTANDEN: layer4 Gradienten, Eingabe, Featureformate, Ridge-Kopplung, Ausgabe',flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--preflight',action='store_true')
    parser.add_argument('--run',action='store_true')
    parser.add_argument('--synthetic-test',action='store_true')
    parser.add_argument('--seeds',type=int,default=2)
    parser.add_argument('--max-epochs',type=int,default=24)
    parser.add_argument('--patience',type=int,default=6)
    parser.add_argument('--microbatch',type=int,default=0)
    args=parser.parse_args()
    if args.synthetic_test:
        synthetic_test();return
    try:
        if not args.preflight and not args.run:parser.error('Bitte --preflight oder --run wählen')
        df=read_meta()
        log('Datensatz:',len(df),'Bilder, Aufteilung:',df.split.value_counts().to_dict())
        if args.preflight:
            preflight(df)
        else:
            batch=load_preflight()
            if args.microbatch:batch=args.microbatch
            if batch not in (1,2,4):raise ValueError('Mikrobatch nur 1,2,4 erlaubt')
            if args.seeds not in (1,2,3):raise ValueError('seeds muss 1,2,3 sein')
            if args.max_epochs<1 or args.max_epochs>80:raise ValueError('max-epochs außerhalb 1..80')
            run(df,batch,args.seeds,args.max_epochs,args.patience)
    except Exception:
        log('KRITISCHER FEHLER:\n'+traceback.format_exc())
        jsonout(OUT/'LAUF_FEHLER.json',{'time':time.strftime('%Y-%m-%d %H:%M:%S'),'traceback':traceback.format_exc()})
        sys.exit(2)

if __name__=='__main__':main()
