#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
CountParticles_v4.py
====================

Robuste Partikelzählung aus ND2 Zeitserien (long CSV) mit automatischem
Sonderfall-Handling für:
  - Halo/out-of-focus Frames (Ringstrukturen)
  - sehr unterschiedliche Intensitäten (superhell vs schwach)
  - verklebte/nahe Partikel (Cluster)

Kernidee
--------
Wir trennen zwei Probleme sauber:

(1) Maske finden (foreground/background)
    - Standard: global Otsu + (optional) Hysteresis
    - Wenn das nach Cleanup "flooded" (Maske ~ ganzes Bild):
      -> Rescue: lokaler Threshold (Sauvola) + vorsichtiges Hole-Filling

(2) Zählen innerhalb der Maske
    - Connected Components der Maske
    - pro Komponente: Anzahl Partikel = Anzahl Peaks in der Distance Transform
      (gut für Cluster; Halos werden durch Hole-Filling zu einem Blob => 1 Peak)

QC
--
Optional pro Frame:
  _raw_vis.png, _proc.png, _mask.png, _cc_overlay.png, _peaks_overlay.png, _title.txt
Dabei: _mask.png ist echte finale Maske (nicht vor Cleanup).

Wichtige Stellschrauben
-----------------------
* Flood-Erkennung:
  --flood_frac         (default 0.85)  -> ab welcher Maskenfläche gilt "Flood"
  --largest_cc_frac    (default 0.70)  -> ab welcher Fläche des größten Objekts gilt "Flood"

* Rescue (nur wenn Flood):
  --rescue_enable
  --rescue_window_factor  (default 8.0)  -> Fenstergröße ~ factor * expected_radius
  --rescue_k_start         (default 0.00) -> Sauvola k Start (wir iterieren Richtung negativ)
  --rescue_k_step          (default -0.05)
  --rescue_target_mask_frac(default 0.60) -> wir suchen k, sodass Maske <= target

* Halo:
  --close_px
  --fill_holes
  --fillholes_max_cc_frac (default 0.15) -> Hole-Filling nur für "nicht riesige" CCs
  --skip_fillholes_if_border -> CCs die Rand berühren werden nicht gefüllt

* Intensitäten:
  --clip_p
  --use_log
  --bg_radius_px

* Cluster-Trennung:
  --dist_sigma
  --peak_min_distance_px   (Default aus expected_radius)
  --peak_min_radius_px     (Default aus expected_radius)
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Any

import numpy as np
import pandas as pd
import nd2
import xarray as xr
from tqdm import tqdm

from scipy import ndimage as ndi
from skimage import filters, morphology, measure, feature
from skimage.color import label2rgb

import tifffile as tiff
import imageio.v2 as imageio


# ------------------------------------------------------------
# 0) Relevante Series und Gruppen (wie vorgegeben)
# ------------------------------------------------------------
RELEVANT_SERIES = {
    19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31,
    34, 35, 36, 37, 38, 39, 40,
    42, 43, 44, 45, 46, 47, 48, 49, 50, 51,
    54, 55, 56, 57, 58, 59, 60
}

def group_for_series(series_num: int) -> str:
    return "PET" if 19 <= series_num <= 40 else "WT + PET"

def sanitize(s: str) -> str:
    return s.replace(" ", "_").replace("+", "plus").replace("/", "_").replace("\\", "_")


# ------------------------------------------------------------
# 1) Utility: scikit-image remove_small_objects Future-proof
# ------------------------------------------------------------
def remove_small_objects_compat(mask: np.ndarray, min_area: int) -> np.ndarray:
    """
    scikit-image 0.26+: min_size wird langfristig ersetzt; wir bleiben kompatibel.
    """
    K = int(max(0, min_area))
    if K <= 0:
        return mask.astype(bool)
    # Neues Verhalten: max_size entfernt <= max_size
    # Um "area < K" zu entfernen, setzen wir max_size = K-1
    max_size = max(0, K - 1)
    try:
        return morphology.remove_small_objects(mask.astype(bool), max_size=max_size)
    except TypeError:
        return morphology.remove_small_objects(mask.astype(bool), min_size=K)


# ------------------------------------------------------------
# 2) Utility: Visualisierung ohne matplotlib
# ------------------------------------------------------------
def normalize_01(img: np.ndarray, p_low=1.0, p_high=99.5) -> np.ndarray:
    x = img.astype(np.float32)
    lo, hi = np.percentile(x, (p_low, p_high))
    if hi <= lo:
        x = x - x.min()
        mx = x.max()
        return (x / mx) if mx > 0 else x
    x = (x - lo) / (hi - lo)
    return np.clip(x, 0, 1)

def to_uint8(img01: np.ndarray) -> np.ndarray:
    return (img01 * 255).clip(0, 255).astype(np.uint8)

def ensure_uint16(img: np.ndarray) -> np.ndarray:
    if img.dtype == np.uint16:
        return img
    if np.issubdtype(img.dtype, np.integer):
        x = img.astype(np.int64)
        return np.clip(x, 0, 65535).astype(np.uint16)
    x = img.astype(np.float32)
    x[x < 0] = 0
    mx = float(np.max(x)) if np.any(np.isfinite(x)) else 0.0
    if mx <= 0:
        return np.zeros_like(x, dtype=np.uint16)
    return (x * (65535.0 / mx)).clip(0, 65535).astype(np.uint16)

def draw_points_rgb(rgb_u8: np.ndarray, coords: np.ndarray, radius: int = 2) -> np.ndarray:
    out = rgb_u8.copy()
    h, w, _ = out.shape
    for r, c in coords:
        r0 = max(0, int(r) - radius)
        r1 = min(h, int(r) + radius + 1)
        c0 = max(0, int(c) - radius)
        c1 = min(w, int(c) + radius + 1)
        out[r0:r1, c0:c1, 0] = 255
        out[r0:r1, c0:c1, 1] = 0
        out[r0:r1, c0:c1, 2] = 0
    return out


# ------------------------------------------------------------
# 3) Preprocessing für Maskierung
# ------------------------------------------------------------
def preprocess_for_mask(
    img_raw: np.ndarray,
    clip_p: float,
    use_log: bool,
    bg_radius_px: int,
    smooth_sigma: float,
) -> np.ndarray:
    """
    Zweck: Hintergrund glätten/subtrahieren + Dynamik stabilisieren.

    - clip_p:
        Deckt Extremwerte ab, damit ein superheller Partikel nicht alles dominiert.
    - use_log:
        Komprimiert Dynamik, schwache Partikel verlieren weniger gegen sehr helle.
    - bg_radius_px:
        Opening-Subtraktion (ähnlich TopHat): entfernt langsame Hintergrundgradienten.
        Muss größer als Partikelradius sein.
    - smooth_sigma:
        Leichte Glättung für stabilere Thresholds.
    """
    x = img_raw.astype(np.float32)

    hi = np.percentile(x, clip_p)
    if hi > 0:
        x = np.clip(x, 0, hi)

    if use_log:
        x = np.log1p(x)

    if bg_radius_px > 0:
        se = morphology.disk(int(bg_radius_px))
        bg = morphology.opening(x, se)
        x = x - bg

    x[x < 0] = 0

    if smooth_sigma and smooth_sigma > 0:
        x = filters.gaussian(x, sigma=float(smooth_sigma), preserve_range=True)

    return x


# ------------------------------------------------------------
# 4) Maskenbau: global (Otsu + optional Hysteresis)
# ------------------------------------------------------------
def build_mask_global(
    img_proc: np.ndarray,
    otsu_factor: float,
    mask_mode: str,
    hyst_low_factor: float,
    max_mask_fraction_pre: float,
    thr_step: float,
    thr_max_iter: int,
    roi_ignore_border_px: int,
) -> Tuple[np.ndarray, float, float, int]:
    """
    Erstellt Maske per globalem Otsu, optional hysteresis.
    Enthält einen *pre-guard* (vor Cleanup), der high_thr erhöht, wenn Maske zu groß ist.

    Hinweis:
    Dieser Guard hilft, aber Flood kann später noch durch closing/fill_holes entstehen.
    Darum gibt es in v4 zusätzlich Flood-Detection NACH Cleanup + Rescue-Pass.
    """
    x = img_proc.astype(np.float32)

    # Thresholding besser im "Inneren" schätzen (schwarze Ränder/vignetting nicht dominieren lassen)
    b = int(max(0, roi_ignore_border_px))
    if b > 0 and x.shape[0] > 2*b and x.shape[1] > 2*b:
        x_roi = x[b:-b, b:-b]
    else:
        x_roi = x

    vals = x_roi[x_roi > 0]
    if vals.size < 128:
        base_t = float(np.percentile(x_roi, 99) * 0.5)
    else:
        base_t = float(filters.threshold_otsu(vals))

    high_thr = max(1e-8, otsu_factor * base_t)
    low_thr = max(1e-8, hyst_low_factor * high_thr)

    def compute_mask(hthr: float) -> Tuple[np.ndarray, float]:
        lthr = max(1e-8, hyst_low_factor * hthr)
        low = x > lthr
        if mask_mode == "low":
            return low, lthr
        seed = x > hthr
        rec = morphology.reconstruction(seed.astype(np.uint8), low.astype(np.uint8), method="dilation")
        return (rec > 0), lthr

    mask, low_thr = compute_mask(high_thr)

    it = 0
    if max_mask_fraction_pre and max_mask_fraction_pre > 0:
        while (mask.mean() > float(max_mask_fraction_pre)) and (it < int(thr_max_iter)):
            high_thr *= float(thr_step)
            mask, low_thr = compute_mask(high_thr)
            it += 1

    return mask.astype(bool), float(high_thr), float(low_thr), int(it)


# ------------------------------------------------------------
# 5) Maskenbau: Rescue (lokaler Threshold: Sauvola mit k-Iteration)
# ------------------------------------------------------------
def build_mask_local_rescue(
    img_proc: np.ndarray,
    expected_radius_px: float,
    window_factor: float,
    k_start: float,
    k_step: float,
    target_mask_frac: float,
    max_iter: int,
    roi_ignore_border_px: int,
) -> Tuple[np.ndarray, float, int]:
    """
    Lokaler Threshold (Sauvola) ist oft besser bei:
      - sehr hellem/inhomogenem Hintergrund
      - Halo-only Frames (globaler Otsu kippt)

    Wir iterieren k in Richtung negativer Werte, bis die Maskenfläche <= target_mask_frac wird.
    (Bei Sauvola kann negatives k die Schwelle "strenger" machen.)

    window_size:
      ~ window_factor * expected_radius_px (auf ungerade Zahl gerundet).
      größer => mehr "lokal gemittelt" (glatter), kleiner => sehr lokal (rauschig).
    """
    x = img_proc.astype(np.float32)

    b = int(max(0, roi_ignore_border_px))
    if b > 0 and x.shape[0] > 2*b and x.shape[1] > 2*b:
        x_roi = x[b:-b, b:-b]
    else:
        x_roi = x

    # Fenstergröße (odd)
    w = int(max(15, round(window_factor * max(1.0, expected_radius_px))))
    if w % 2 == 0:
        w += 1

    k = float(k_start)
    best_mask = None
    best_k = k
    it = 0

    for it in range(int(max_iter)):
        thr = filters.threshold_sauvola(x_roi, window_size=w, k=k)
        mask_roi = x_roi > thr

        frac = float(mask_roi.mean())
        best_mask = mask_roi
        best_k = k

        if frac <= float(target_mask_frac):
            break

        k += float(k_step)  # z.B. -0.05 => wird negativer

    # ROI-Maske zurück ins Vollbild
    if b > 0 and x.shape[0] > 2*b and x.shape[1] > 2*b:
        mask = np.zeros_like(x, dtype=bool)
        mask[b:-b, b:-b] = best_mask
    else:
        mask = best_mask

    return mask.astype(bool), float(best_k), int(it + 1)


# ------------------------------------------------------------
# 6) Cleanup mit "sicherem" fill_holes (pro CC, nicht für riesige)
# ------------------------------------------------------------
def cc_touches_border(coords: np.ndarray, shape: Tuple[int, int]) -> bool:
    """True wenn eine Komponente den Bildrand berührt."""
    h, w = shape
    rr = coords[:, 0]
    cc = coords[:, 1]
    return (rr.min() == 0) or (cc.min() == 0) or (rr.max() == h - 1) or (cc.max() == w - 1)

def clean_mask_safe(
    mask: np.ndarray,
    min_obj_area_px: int,
    close_px: int,
    fill_holes: bool,
    open_px: int,
    fillholes_max_cc_frac: float,
    skip_fillholes_if_border: bool,
) -> np.ndarray:
    """
    Zentraler Fix gegen deinen Sonderfall:
    - fill_holes NICHT blind auf die komplette Maske anwenden,
      sondern pro Connected Component, und nur wenn sie nicht riesig ist.

    Sonst passiert genau das, was du zeigst:
      Halo-Fragmente + leicht verbundene Strukturen => ein riesiges Objekt
      fill_holes => füllt fast alles -> Maske wird Platte.
    """
    m = mask.astype(bool)

    if min_obj_area_px > 0:
        m = remove_small_objects_compat(m, int(min_obj_area_px))

    if close_px and close_px > 0:
        m = morphology.closing(m, morphology.disk(int(close_px)))

    if fill_holes:
        lbl = measure.label(m, connectivity=2)
        out = np.zeros_like(m, dtype=bool)
        img_area = float(m.size)

        for reg in measure.regionprops(lbl):
            if reg.label == 0:
                continue
            area_frac = float(reg.area) / img_area
            coords = reg.coords

            cc_mask = np.zeros_like(m, dtype=bool)
            cc_mask[coords[:, 0], coords[:, 1]] = True

            # Sehr große CCs werden NICHT gefüllt (sonst flood)
            if area_frac > float(fillholes_max_cc_frac):
                out |= cc_mask
                continue

            # Optional: CCs die Rand berühren nicht füllen (häufig "Hintergrund-Flood" hängt am Rand)
            if skip_fillholes_if_border and cc_touches_border(coords, m.shape):
                out |= cc_mask
                continue

            out |= ndi.binary_fill_holes(cc_mask)

        m = out

    if open_px and open_px > 0:
        m = morphology.opening(m, morphology.disk(int(open_px)))

    if min_obj_area_px > 0:
        m = remove_small_objects_compat(m, int(min_obj_area_px))

    return m.astype(bool)


# ------------------------------------------------------------
# 7) Flood-Detektion nach Cleanup
# ------------------------------------------------------------
def mask_is_flooded(mask: np.ndarray, flood_frac: float, largest_cc_frac: float) -> Tuple[bool, float, float]:
    """
    Flood wenn:
      - mask.mean() > flood_frac
      - oder größtes CC > largest_cc_frac
    """
    frac = float(mask.mean())
    lbl = measure.label(mask, connectivity=2)
    largest = 0
    for reg in measure.regionprops(lbl):
        largest = max(largest, int(reg.area))
    largest_frac = float(largest) / float(mask.size) if mask.size else 0.0
    flooded = (frac > float(flood_frac)) or (largest_frac > float(largest_cc_frac))
    return flooded, frac, largest_frac


# ------------------------------------------------------------
# 8) Zählen: Distance Peaks pro CC
# ------------------------------------------------------------
def count_particles_by_distance_peaks(
    mask: np.ndarray,
    expected_area_px2: float,
    final_min_area_px: int,
    dist_sigma: float,
    peak_min_distance_px: int,
    peak_min_radius_px: float,
    peak_cap_factor: float,
) -> Tuple[int, np.ndarray]:
    """
    Für jede CC:
      - DT berechnen und glätten (dist_sigma)
      - lokale Maxima finden
      - Peaks mit DT-Wert < peak_min_radius_px verwerfen
      - optional cap: max_peaks ~ (area/expected_area) * factor
    """
    lbl = measure.label(mask, connectivity=2)
    total = 0
    all_peaks = []

    for reg in measure.regionprops(lbl):
        if reg.label == 0:
            continue
        area = int(reg.area)
        if area < int(final_min_area_px):
            continue

        cc_mask = np.zeros_like(mask, dtype=bool)
        coords = reg.coords
        cc_mask[coords[:, 0], coords[:, 1]] = True

        dist = ndi.distance_transform_edt(cc_mask)
        if dist_sigma and dist_sigma > 0:
            dist_s = filters.gaussian(dist, sigma=float(dist_sigma), preserve_range=True)
        else:
            dist_s = dist

        coords_pk = feature.peak_local_max(
            dist_s,
            min_distance=max(1, int(peak_min_distance_px)),
            labels=cc_mask,
            exclude_border=False,
        )

        # filter by radius
        keep = []
        for r, c in coords_pk:
            if dist_s[r, c] >= float(peak_min_radius_px):
                keep.append((int(r), int(c)))
        coords_pk = np.array(keep, dtype=int) if keep else np.zeros((0, 2), dtype=int)

        n = int(coords_pk.shape[0])
        if n <= 0:
            n = 1

        # cap peaks to avoid insane overcount in noisy CCs
        if peak_cap_factor and peak_cap_factor > 0 and expected_area_px2 > 0:
            cap = int(np.ceil((area / expected_area_px2) * float(peak_cap_factor)))
            cap = max(1, cap)
            if n > cap:
                # keep strongest peaks
                strengths = np.array([dist_s[r, c] for r, c in coords_pk], dtype=float)
                order = np.argsort(-strengths)
                coords_pk = coords_pk[order[:cap]]
                n = cap

        total += n
        if coords_pk.shape[0] > 0:
            all_peaks.append(coords_pk)

    peaks = np.vstack(all_peaks) if all_peaks else np.zeros((0, 2), dtype=int)
    return int(total), peaks


# ------------------------------------------------------------
# 9) Series-Iteration
# ------------------------------------------------------------
def unravel_index(k: int, shape: List[int]) -> List[int]:
    idx = []
    for s in reversed(shape):
        idx.append(k % s)
        k //= s
    return list(reversed(idx))


# ------------------------------------------------------------
# 10) Main
# ------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="ND2 particle counting with automatic flood rescue (halos/out-of-focus).")

    # I/O
    ap.add_argument("nd2_path", type=str)
    ap.add_argument("--out_dir", type=str, default="results_v4")
    ap.add_argument("--out_csv", type=str, default="counts.long.csv")
    ap.add_argument("--save_qc", action="store_true")
    ap.add_argument("--qc_dir", type=str, default="qc")

    # ND2
    ap.add_argument("--channel", type=int, default=1)
    ap.add_argument("--z_project", type=str, default="max", choices=["max", "first"])
    ap.add_argument("--dt_hours", type=float, default=6.0)

    # Preprocess
    ap.add_argument("--clip_p", type=float, default=99.7)
    ap.add_argument("--use_log", action="store_true")
    ap.add_argument("--bg_radius_px", type=int, default=20)
    ap.add_argument("--smooth_sigma", type=float, default=0.6)

    # Global mask
    ap.add_argument("--mask_mode", type=str, default="hysteresis", choices=["hysteresis", "low"])
    ap.add_argument("--otsu_factor", type=float, default=1.00)
    ap.add_argument("--hyst_low_factor", type=float, default=0.55)

    ap.add_argument("--max_mask_fraction_pre", type=float, default=0.60, help="Guard VOR Cleanup")
    ap.add_argument("--thr_step", type=float, default=1.08)
    ap.add_argument("--thr_max_iter", type=int, default=20)

    ap.add_argument("--roi_ignore_border_px", type=int, default=0,
                    help="Ignore this many pixels at each border when estimating thresholds (helps with vignetting/dark edges).")

    # Cleanup / Halo
    ap.add_argument("--min_mask_area_px", type=int, default=3)
    ap.add_argument("--close_px", type=int, default=3)
    ap.add_argument("--fill_holes", action="store_true")
    ap.add_argument("--open_px", type=int, default=0)

    ap.add_argument("--fillholes_max_cc_frac", type=float, default=0.15,
                    help="Fill holes only for CCs smaller than this fraction of the image.")
    ap.add_argument("--skip_fillholes_if_border", action="store_true",
                    help="Do not fill holes in CCs that touch the image border (often background floods).")

    # Flood detection AFTER cleanup
    ap.add_argument("--flood_frac", type=float, default=0.85)
    ap.add_argument("--largest_cc_frac", type=float, default=0.70)

    # Rescue
    ap.add_argument("--rescue_enable", action="store_true", help="If flooded after cleanup, try local threshold rescue.")
    ap.add_argument("--rescue_window_factor", type=float, default=8.0)
    ap.add_argument("--rescue_k_start", type=float, default=0.00)
    ap.add_argument("--rescue_k_step", type=float, default=-0.05)
    ap.add_argument("--rescue_target_mask_frac", type=float, default=0.60)
    ap.add_argument("--rescue_max_iter", type=int, default=15)

    # Size / counting
    ap.add_argument("--expected_area", type=float, default=4.0)
    ap.add_argument("--area_unit", type=str, default="auto", choices=["auto", "px2", "um2"])
    ap.add_argument("--min_area", type=float, default=None)

    ap.add_argument("--dist_sigma", type=float, default=0.8)
    ap.add_argument("--peak_min_distance_px", type=int, default=None)
    ap.add_argument("--peak_min_radius_px", type=float, default=None)
    ap.add_argument("--peak_cap_factor", type=float, default=2.0)

    ap.add_argument("--save_params", action="store_true")

    args = ap.parse_args()

    nd2_path = Path(args.nd2_path)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = out_dir / args.out_csv
    qc_dir = out_dir / args.qc_dir

    # ND2 laden
    arr: xr.DataArray = nd2.imread(str(nd2_path), xarray=True, dask=True)
    dims = list(arr.dims)
    sizes = dict(arr.sizes)

    has_T = "T" in sizes
    has_C = "C" in sizes
    has_Z = "Z" in sizes
    nT = int(sizes.get("T", 1))
    nC = int(sizes.get("C", 1))

    series_dims = [d for d in dims if d not in ("T", "C", "Z", "Y", "X")]
    if len(series_dims) == 0:
        series_dims = ["_SINGLE_"]
        sizes["_SINGLE_"] = 1

    # Voxel size für um2->px2
    voxel_xy_um: Optional[Tuple[float, float]] = None
    with nd2.ND2File(str(nd2_path)) as f:
        try:
            vs = f.voxel_size()
            voxel_xy_um = (float(vs.x), float(vs.y))
        except Exception:
            voxel_xy_um = None

    area_unit = args.area_unit
    if area_unit == "auto":
        area_unit = "um2" if voxel_xy_um is not None else "px2"

    def area_to_px2(val: float) -> float:
        if area_unit == "px2":
            return float(val)
        if area_unit == "um2" and voxel_xy_um is not None:
            vx, vy = voxel_xy_um
            return float(val) / float(vx * vy)
        return float(val)

    expected_area_px2 = area_to_px2(float(args.expected_area))
    expected_radius_px = float(np.sqrt(max(1.0, expected_area_px2) / np.pi))

    if args.min_area is None:
        final_min_area_px = int(max(1, round(0.25 * expected_area_px2)))
    else:
        final_min_area_px = int(max(1, round(area_to_px2(float(args.min_area)))))

    peak_min_distance_px = args.peak_min_distance_px
    if peak_min_distance_px is None:
        peak_min_distance_px = int(max(1, round(0.8 * expected_radius_px)))

    peak_min_radius_px = args.peak_min_radius_px
    if peak_min_radius_px is None:
        peak_min_radius_px = float(max(0.5, 0.6 * expected_radius_px))

    # Channel check
    ch = int(args.channel)
    if has_C and (ch < 0 or ch >= nC):
        raise ValueError(f"Channel {ch} out of range (C={nC}).")

    # Series iteration
    series_sizes = [int(sizes[d]) for d in series_dims]
    series_total = int(np.prod(series_sizes))
    relevant_k = [k for k in range(series_total) if (k + 1) in RELEVANT_SERIES]

    records: List[Dict[str, Any]] = []
    total_frames = len(relevant_k) * (nT if has_T else 1)
    pbar = tqdm(total=total_frames, desc="Counting", unit="frame")

    for k in relevant_k:
        series_num = k + 1
        group = group_for_series(series_num)
        group_safe = sanitize(group)

        s_idx = unravel_index(k, series_sizes)
        series_sel = dict(zip(series_dims, s_idx))
        if "_SINGLE_" in series_sel:
            series_sel = {}

        for t in range(nT if has_T else 1):
            sel = dict(series_sel)
            if has_T:
                sel["T"] = t
            if has_C:
                sel["C"] = ch

            frame = arr.isel(**sel)
            if has_Z and int(frame.sizes.get("Z", 1)) > 1:
                frame = frame.max("Z") if args.z_project == "max" else frame.isel(Z=0)

            img_raw = np.asarray(frame.compute())

            # Preprocess
            img_proc = preprocess_for_mask(
                img_raw=img_raw,
                clip_p=float(args.clip_p),
                use_log=bool(args.use_log),
                bg_radius_px=int(args.bg_radius_px),
                smooth_sigma=float(args.smooth_sigma),
            )

            # ---- Pass 1: global mask ----
            mask0, high_thr, low_thr, guard_it = build_mask_global(
                img_proc=img_proc,
                otsu_factor=float(args.otsu_factor),
                mask_mode=str(args.mask_mode),
                hyst_low_factor=float(args.hyst_low_factor),
                max_mask_fraction_pre=float(args.max_mask_fraction_pre),
                thr_step=float(args.thr_step),
                thr_max_iter=int(args.thr_max_iter),
                roi_ignore_border_px=int(args.roi_ignore_border_px),
            )

            mask = clean_mask_safe(
                mask=mask0,
                min_obj_area_px=int(args.min_mask_area_px),
                close_px=int(args.close_px),
                fill_holes=bool(args.fill_holes),
                open_px=int(args.open_px),
                fillholes_max_cc_frac=float(args.fillholes_max_cc_frac),
                skip_fillholes_if_border=bool(args.skip_fillholes_if_border),
            )

            flooded, mask_frac, largest_frac = mask_is_flooded(
                mask, flood_frac=float(args.flood_frac), largest_cc_frac=float(args.largest_cc_frac)
            )

            rescue_used = False
            rescue_k = None
            rescue_iter = 0

            # ---- Pass 2: rescue local threshold, nur wenn nötig ----
            if flooded and args.rescue_enable:
                rescue_used = True
                maskR0, rescue_k, rescue_iter = build_mask_local_rescue(
                    img_proc=img_proc,
                    expected_radius_px=expected_radius_px,
                    window_factor=float(args.rescue_window_factor),
                    k_start=float(args.rescue_k_start),
                    k_step=float(args.rescue_k_step),
                    target_mask_frac=float(args.rescue_target_mask_frac),
                    max_iter=int(args.rescue_max_iter),
                    roi_ignore_border_px=int(args.roi_ignore_border_px),
                )

                # Cleanup wiederholen (hier ist fill_holes oft besonders wichtig, aber weiterhin "safe")
                maskR = clean_mask_safe(
                    mask=maskR0,
                    min_obj_area_px=int(args.min_mask_area_px),
                    close_px=int(args.close_px),
                    fill_holes=bool(args.fill_holes),
                    open_px=int(args.open_px),
                    fillholes_max_cc_frac=float(args.fillholes_max_cc_frac),
                    skip_fillholes_if_border=bool(args.skip_fillholes_if_border),
                )

                flooded2, mask_frac2, largest_frac2 = mask_is_flooded(
                    maskR, flood_frac=float(args.flood_frac), largest_cc_frac=float(args.largest_cc_frac)
                )

                # Wenn Rescue besser ist, übernehmen
                if (not flooded2) or (mask_frac2 < mask_frac):
                    mask = maskR
                    flooded, mask_frac, largest_frac = flooded2, mask_frac2, largest_frac2

            # Count
            count, peak_coords = count_particles_by_distance_peaks(
                mask=mask,
                expected_area_px2=expected_area_px2,
                final_min_area_px=final_min_area_px,
                dist_sigma=float(args.dist_sigma),
                peak_min_distance_px=int(peak_min_distance_px),
                peak_min_radius_px=float(peak_min_radius_px),
                peak_cap_factor=float(args.peak_cap_factor),
            )

            records.append({
                "series": int(series_num),
                "group": group,
                "t_index": int(t),
                "t_hours": float(t * float(args.dt_hours)),
                "count": int(count),
            })

            # QC output
            if args.save_qc:
                qc_dir.mkdir(parents=True, exist_ok=True)
                base = qc_dir / f"series{series_num:02d}" / f"series{series_num:02d}_t{t:02d}_h{t*float(args.dt_hours):.1f}_{group_safe}"
                base.parent.mkdir(parents=True, exist_ok=True)

                # raw (nur vis + tiff)
                raw_u16 = ensure_uint16(img_raw)
                tiff.imwrite(str(base) + "_raw.tif", raw_u16, photometric="minisblack")
                imageio.imwrite(str(base) + "_raw_vis.png", to_uint8(normalize_01(raw_u16)))

                # proc
                imageio.imwrite(str(base) + "_proc.png", to_uint8(normalize_01(img_proc)))

                # mask (final!)
                imageio.imwrite(str(base) + "_mask.png", (mask.astype(np.uint8) * 255))

                # CC overlay + Peaks
                cc = measure.label(mask, connectivity=2)
                proc01 = normalize_01(img_proc)
                cc_rgb = label2rgb(cc, image=proc01, bg_label=0, alpha=0.6)
                cc_u8 = (cc_rgb * 255).clip(0, 255).astype(np.uint8)
                imageio.imwrite(str(base) + "_cc_overlay.png", cc_u8)

                peaks_u8 = draw_points_rgb(cc_u8, peak_coords, radius=2)
                imageio.imwrite(str(base) + "_peaks_overlay.png", peaks_u8)

                title = (
                    f"Series {series_num} | {group} | t={t} ({t*float(args.dt_hours):.1f}h)\n"
                    f"GLOBAL: mode={args.mask_mode} otsu_factor={args.otsu_factor} hyst_low={args.hyst_low_factor}\n"
                    f"thr_hi={high_thr:.4g} thr_lo={low_thr:.4g} pre_guard_it={guard_it}\n"
                    f"CLEAN: close={args.close_px} fill_holes={bool(args.fill_holes)} open={args.open_px} "
                    f"fillholes_max_cc_frac={args.fillholes_max_cc_frac} skip_border={bool(args.skip_fillholes_if_border)}\n"
                    f"POST: mask_frac={mask_frac:.3f} largest_cc_frac={largest_frac:.3f} flooded={flooded}\n"
                    f"RESCUE used={rescue_used} k={rescue_k} iter={rescue_iter} (only if flooded)\n"
                    f"COUNT: expected_area_px2={expected_area_px2:.2f} expected_r_px={expected_radius_px:.2f} "
                    f"min_area_px={final_min_area_px} dist_sigma={args.dist_sigma} "
                    f"peak_min_dist={peak_min_distance_px} peak_min_radius={peak_min_radius_px:.2f} cap={args.peak_cap_factor}\n"
                    f"count={count}\n"
                )
                (Path(str(base) + "_title.txt")).write_text(title, encoding="utf-8")

            pbar.update(1)

    pbar.close()

    pd.DataFrame.from_records(records).to_csv(out_csv, index=False)
    print(f"Saved long table: {out_csv}")

    if args.save_params:
        out_json = out_csv.with_suffix(".params.json")
        params = vars(args)
        params.update({
            "dims": dims,
            "sizes": sizes,
            "area_unit_interpreted": area_unit,
            "voxel_xy_um": voxel_xy_um,
            "expected_area_px2_used": float(expected_area_px2),
            "expected_radius_px_used": float(expected_radius_px),
            "peak_min_distance_px_used": int(peak_min_distance_px),
            "peak_min_radius_px_used": float(peak_min_radius_px),
            "final_min_area_px_used": int(final_min_area_px),
        })
        out_json.write_text(json.dumps(params, indent=2, ensure_ascii=False), encoding="utf-8")
        print(f"Saved params: {out_json}")


if __name__ == "__main__":
    main()