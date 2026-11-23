# -*- coding: utf-8 -*-
"""Use trained DictyCount checkpoint on a single PHASE-CONTRAST image.

Examples:
  python PREDICT_EINZELBILD.py --image D:\\images\\phase.tif
  python PREDICT_EINZELBILD.py --nd2 D:\\data\\experiment.nd2 --series 3 --timepoint 5

Note: model was trained on 2424x2424 grayscale 16-bit ND2 C0 from one experiment.
Generalization to other optics, image sizes, cell densities must be validated.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from dicty_finetune import make_network, images_to_views, read_frame, setup_torch, OUT, MODELS

def main():
    p=argparse.ArgumentParser(description='DictyCount single image inference')
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--image',type=Path)
    g.add_argument('--nd2',type=Path)
    p.add_argument('--series',type=int,default=1,help='ND2 series index, 1-based')
    p.add_argument('--timepoint',type=int,default=1,help='ND2 frame index, 1-based')
    p.add_argument('--model',type=Path,default=MODELS/'DICtyCount_FineTuned_ResNet18_16Tiles_Std.pt')
    p.add_argument('--cpu',action='store_true')
    args=p.parse_args()
    import torch
    if args.image:
        import cv2
        frame=cv2.imread(str(args.image),cv2.IMREAD_UNCHANGED)
        if frame is None:raise FileNotFoundError(args.image)
        if frame.ndim==3:
            raise ValueError('Nur einkanalige Phasenkontrastbilder verwenden; keine RGB-Fluoreszenzbilder')
    else:
        import nd2
        with nd2.ND2File(args.nd2) as f:
            lazy=f.to_dask();frame=read_frame(lazy,dict(f.sizes),args.series,args.timepoint)
    if frame.shape!=(2424,2424):
        raise ValueError(f'Erwartete 2424x2424 Pixel. Vorliegend {frame.shape}; andere Auflösung ist nicht validiert.')
    if not args.model.is_file():raise FileNotFoundError('Trainiertes Modell fehlt: '+str(args.model))
    device=torch.device('cpu') if args.cpu or not torch.cuda.is_available() else setup_torch()
    m=make_network(device,weights=False)
    state=torch.load(args.model,map_location='cpu',weights_only=False)
    m.load_state_dict(state['model'],strict=True)
    m.eval()
    v=torch.from_numpy(images_to_views(frame)).unsqueeze(0).to(device)
    with torch.no_grad():
        if device.type=='cuda':
            with torch.autocast('cuda',dtype=torch.float16):val=float(m(v).item())
        else:val=float(m(v).item())
    value=max(0.,val)
    print(json.dumps({'count_prediction':value,'rounded':int(round(value)),
        'file':str(args.image or args.nd2),'series':args.series if args.nd2 else None,
        'timepoint':args.timepoint if args.nd2 else None,
        'model':str(args.model),'caution':'Validated only on held-out chambers of one experimental day; external validation outstanding.'},indent=2))

if __name__=='__main__':main()
