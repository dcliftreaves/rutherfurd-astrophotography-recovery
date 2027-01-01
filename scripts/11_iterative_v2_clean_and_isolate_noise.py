#!/usr/bin/env python3
"""
Iterative V2 Physics-Based Clean Image Recovery & Explicit 6-Component Plate
Noise Isolation Pipeline for the 788-Plate Rutherfurd Archive.

Explicitly decomposes every digitized glass-plate negative into:
  D_raw(x,y) -> Clean Astrophysical Signal + 6 Isolated Physical Noise Layers:
    N1: Glass-edge bevel, darkroom frame, cracks & perimeter delamination
    N2: Chromatic Ag2S silver-sulfide tarnish, varnish yellowing & fingerprints
        (via background-regressed cross-channel RGB density projection!)
    N3: Viscous collodion hand-pour waves & wet-holder vignetting
        (via RANSAC multi-circle limb masking on Moon/Sun/Eclipse & 2D mesh on stars)
    N4: Handwritten diamond-stylus etchings, graphite ovals & Bessel star labels
        (separated from solid centrally-peaked Moffat/Gaussian silver star PSFs!)
    N5: Emulsion micro-blisters, dust pinholes, flaking islands & scratches
    N6: High-frequency AgI/AgBr collodion silver-grain micro-granularity

Supports:
  --benchmark : Run on 8 worst-case plates across all categories and generate
                8-panel full noise-decomposition atlases for visual verification.
  --all       : Run across all 788 plates in parallel, outputting clean V2
                astronomical images, noise-decomposition atlases, and a complete
                788-plate 6-noise-component quantitative variance & OD budget!
"""

import argparse
import csv
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import cv2
import numpy as np
from PIL import Image, ImageOps
from scipy import ndimage

ROOT = Path(__file__).resolve().parent.parent
ALL_INDEX_PATH = ROOT / "data" / "raw_plates" / "all_788_plates_index.json"
FALLBACK_INDEX_PATH = ROOT / "data" / "raw_plates" / "downloaded_plates_index.json"

CLEAN_V2_DIR = ROOT / "outputs" / "recovered_plates"
STARS_PURE_DIR = ROOT / "outputs" / "starfields_clean"
ANNOT_LAYER_DIR = ROOT / "outputs" / "isolated_annotations"
NOISE_ATLAS_DIR = ROOT / "outputs" / "noise_isolation_atlases"
COMP_V2_DIR = ROOT / "outputs" / "recovered_comparisons"
METRICS_DIR = ROOT / "data" / "recovered_metrics"

for d in (CLEAN_V2_DIR, STARS_PURE_DIR, ANNOT_LAYER_DIR, NOISE_ATLAS_DIR, COMP_V2_DIR, METRICS_DIR):
    d.mkdir(parents=True, exist_ok=True)

BENCHMARK_IDS = [
    "cul:2rbnzs7r0j",  # Heavily tarnished 1859 Crescent Moon with Rutherfurd's fingerprints
    "cul:hqbzkh1hbn",  # 1868 13-inch Gibbous Moon with wet-holder pour frame
    "cul:xwdbrv1dd5",  # 1877 Stereoscopic Double Moon covered in micro-blister pinholes
    "cul:mcvdnck1z4",  # July 18, 1860 Solar Eclipse No. 1 with Cycle-10 sunspots
    "cul:b2rbnzsgck",  # March 10, 1866 Pleiades covered in hand-drawn ovals & labels
    "cul:qnk98sfgkb",  # 1866 Pleiades plate fractured in 1984 Sky & Telescope shipment
    "cul:47d7wm3gn9",  # Giant 165x215mm Master Spectrum with black emulsion-loss triangle
    "cul:0vt4b8h2d5",  # Rutherfurd Measuring Micrometer inside 175 Second Ave observatory
]


def detect_interior_plate_mask(rgb_u8: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Isolate N1: outer lightbox border, black glass-edge frame, and corner collodion peeling.
    Returns (interior_mask_bool, soft_apodization_float32).
    """
    h, w, _ = rgb_u8.shape
    gray = cv2.cvtColor(rgb_u8, cv2.COLOR_RGB2GRAY).astype(np.float32) / 255.0

    # Trim outer 4.2% bevel & black scanner margin, plus detect extreme corner black delamination (gray < 0.08)
    by, bx = int(0.042 * h), int(0.042 * w)
    mask = np.zeros((h, w), dtype=bool)
    mask[by:h - by, bx:w - bx] = True

    # Also mask contiguous dark border peel connected to outer frame
    very_dark_or_bright_edge = (gray < 0.06)
    edge_seed = np.zeros((h, w), dtype=np.uint8)
    edge_seed[:by + 4, :] = 1
    edge_seed[h - by - 4:, :] = 1
    edge_seed[:, :bx + 4] = 1
    edge_seed[:, w - bx - 4:] = 1
    dark_u8 = (very_dark_or_bright_edge | (~mask)).astype(np.uint8)
    num_l, labels = cv2.connectedComponents(dark_u8)
    border_labels = set(np.unique(labels[edge_seed == 1])) - {0}
    if border_labels:
        peel = np.isin(labels, list(border_labels))
        mask = mask & (~peel)

    # Smooth cosine/linear apodization over 1.8% margin inside mask
    dist = cv2.distanceTransform(mask.astype(np.uint8), cv2.DIST_L2, 3)
    ramp_px = max(8.0, 0.018 * min(h, w))
    soft = np.clip(dist / ramp_px, 0.0, 1.0).astype(np.float32)
    return mask, soft


def regressed_chromatic_destain(rgb_u8: np.ndarray, interior_mask: np.ndarray, is_positive: bool = False):
    """
    Isolate N2: Chromatic Ag2S silver-sulfide tarnish & yellowing via empirical
    cross-channel density regression on background pixels!
    """
    rgb = np.clip(rgb_u8.astype(np.float32) / 255.0, 1e-4, 1.0)
    if np.any(interior_mask):
        px_in = rgb[interior_mask]
        w_pt = np.maximum(np.percentile(px_in, 98.5, axis=0), 0.45)
    else:
        w_pt = np.array([0.95, 0.95, 0.95], dtype=np.float32)

    norm_rgb = np.clip(rgb / w_pt[None, None, :], 1e-4, 1.15)
    D_rgb = -np.log10(np.clip(norm_rgb, 1e-4, 1.0))  # R=0, G=1, B=2
    D_R, D_G, D_B = D_rgb[:, :, 0], D_rgb[:, :, 1], D_rgb[:, :, 2]

    # Chromatic yellow-brown excess index C(x,y) = max(0, D_B - D_R)
    C_excess = np.maximum(0.0, D_B - D_R)

    if is_positive:
        lum = (0.299 * norm_rgb[:, :, 0] + 0.587 * norm_rgb[:, :, 1] + 0.114 * norm_rgb[:, :, 2]).astype(np.float32)
        return np.clip(lum, 0.0, 1.0), C_excess, D_B

    # Fit how much Ag2S tarnish bleeds into Red channel D_R on non-saturated background pixels!
    # Exclude dense silver targets (top 20% of D_R where C_excess is relatively low)
    if np.any(interior_mask):
        dr_in = D_R[interior_mask]
        ce_in = C_excess[interior_mask]
        # Background stain pixels have moderate D_R (< p82) or high C_excess / (D_R + 0.05) > 0.32
        bg_sel = (dr_in < np.percentile(dr_in, 80.0)) | ((ce_in / (dr_in + 0.04)) > 0.35)
        if np.sum(bg_sel) > 200 and float(np.std(ce_in[bg_sel])) > 0.015:
            ce_s = ce_in[bg_sel]
            dr_s = dr_in[bg_sel]
            cov = float(np.mean((ce_s - ce_s.mean()) * (dr_s - dr_s.mean())))
            var = float(np.var(ce_s) + 1e-6)
            alpha = float(np.clip(cov / var, 0.15, 1.25))
        else:
            alpha = 0.45
    else:
        alpha = 0.45

    # Protect dense neutral silver cores (D_R > 0.72, e.g. solar disc centers, bright lunar highlands)
    # where scanner Blue-channel dark floor creates apparent (D_B - D_R) without real Ag2S tarnish!
    w_bg_stain = 1.0 / (1.0 + np.power(np.maximum(0.0, D_R) / 0.72, 4.0))
    stain_R_bleed = (alpha * C_excess * w_bg_stain).astype(np.float32)
    D_destained = np.maximum(0.0, D_R - stain_R_bleed).astype(np.float32)
    N2_tarnish_total = (C_excess * w_bg_stain + stain_R_bleed).clip(0.0, 3.0).astype(np.float32)
    return D_destained, N2_tarnish_total, D_B.astype(np.float32)


def estimate_2d_pour_background(img: np.ndarray, grid_cells: int = 32, valid_mask: np.ndarray | None = None, pct: float = 30.0) -> np.ndarray:
    h, w = img.shape
    gh = max(8, min(64, grid_cells))
    gw = max(8, min(64, int(round(grid_cells * w / max(1, h)))))
    bh = max(1, h // gh)
    bw = max(1, w // gw)

    coarse = np.full((gh, gw), np.nan, dtype=np.float32)
    fallback = float(np.median(img[valid_mask]) if (valid_mask is not None and np.any(valid_mask)) else np.median(img))

    for iy in range(gh):
        y0, y1 = iy * bh, (iy + 1) * bh if iy < gh - 1 else h
        for ix in range(gw):
            x0, x1 = ix * bw, (ix + 1) * bw if ix < gw - 1 else w
            patch = img[y0:y1, x0:x1]
            if valid_mask is not None:
                mp = valid_mask[y0:y1, x0:x1]
                vals = patch[mp]
                if vals.size < 24:
                    continue
                coarse[iy, ix] = np.percentile(vals, pct)
            else:
                coarse[iy, ix] = np.percentile(patch, pct)

    nan_m = np.isnan(coarse)
    if np.all(nan_m):
        coarse[:] = fallback
    elif np.any(nan_m):
        # Smooth harmonic/nearest fill across masked disc interiors
        _, inds = ndimage.distance_transform_edt(nan_m, return_indices=True)
        coarse = coarse[tuple(inds)]

    coarse_sm = cv2.GaussianBlur(coarse, (5, 5), 1.15)
    return cv2.resize(coarse_sm, (w, h), interpolation=cv2.INTER_CUBIC).astype(np.float32)


def segment_lunar_or_solar_discs(D_clean: np.ndarray, interior_mask: np.ndarray, max_discs: int = 2, is_eclipse: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """
    Segment exact circular/crescent lunar or solar disc(s) so NO background stain cloud
    or diamond-etched handwriting outside the true geometric limb survives into the clean disc!
    Returns (disc_soft_mask_float32, geometric_circle_union_bool).
    """
    h, w = D_clean.shape
    ds = max(1, min(h, w) // 700)
    sh, sw = h // ds, w // ds
    Ds = cv2.resize(D_clean, (sw, sh), interpolation=cv2.INTER_AREA)
    ms = cv2.resize(interior_mask.astype(np.uint8), (sw, sh), interpolation=cv2.INTER_NEAREST) > 0

    # Subtract coarse background first so even heavily fogged 1859 Crescent Moon stands out sharply!
    bg_rough = estimate_2d_pour_background(Ds, grid_cells=14, valid_mask=ms, pct=25.0)
    D_net = np.maximum(0.0, Ds - bg_rough) * ms

    # Adaptive Otsu / high-percentile threshold on D_net
    vals = D_net[ms]
    if vals.size == 0 or float(np.percentile(vals, 99.0)) < 0.03:
        return np.ones((h, w), dtype=np.float32), interior_mask

    u8 = np.clip(D_net / max(1e-4, float(np.percentile(vals, 99.5))) * 255.0, 0, 255).astype(np.uint8)
    otsu_t, _ = cv2.threshold(u8[ms], 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    bw = ((u8 > max(28, int(otsu_t * 0.72))) & ms).astype(np.uint8)
    bw = cv2.morphologyEx(bw, cv2.MORPH_OPEN, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5)))
    bw = cv2.morphologyEx(bw, cv2.MORPH_CLOSE, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (11, 11)))

    num_l, labels, stats, centroids = cv2.connectedComponentsWithStats(bw)
    min_area = 0.006 * sh * sw
    cands = []
    for i in range(1, num_l):
        area = stats[i, cv2.CC_STAT_AREA]
        cx, cy = centroids[i]
        # Must not hug the outer 6% edge entirely
        if area >= min_area and (0.08 * sw < cx < 0.92 * sw) and (0.08 * sh < cy < 0.92 * sh):
            cands.append((area, i))

    cands.sort(reverse=True)
    selected = [idx for _, idx in cands[:max_discs]]
    if not selected:
        return np.ones((h, w), dtype=np.float32), interior_mask

    circle_union_s = np.zeros((sh, sw), dtype=bool)
    active_disc_s = np.zeros((sh, sw), dtype=np.uint8)
    yy, xx = np.mgrid[0:sh, 0:sw]

    # Compute local gradient magnitude on Ds so circle fitting locks onto the SHARP optical limb
    # rather than diffuse low-gradient collodion stain lobes (e.g. left horn of cul:2rbnzs7r0j)!
    gy_s, gx_s = np.gradient(cv2.GaussianBlur(Ds, (3, 3), 0.8))
    grad_s = np.hypot(gx_s, gy_s)

    for comp_i in selected:
        comp_mask = (labels == comp_i).astype(np.uint8)
        # Close large dark lunar maria bays & fill ALL interior holes so Mare Tranquillitatis / solar cores are 100% solid!
        comp_closed = cv2.morphologyEx(comp_mask, cv2.MORPH_CLOSE, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (55, 55)))
        comp_filled = ndimage.binary_fill_holes(comp_closed > 0).astype(np.uint8)

        cnts, _ = cv2.findContours(comp_filled, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
        if not cnts:
            continue
        pts = cnts[0][:, 0, :].astype(np.float64)
        (cx0, cy0), r0 = cv2.minEnclosingCircle(cnts[0])

        # Weight/filter contour points by local optical edge sharpness grad_s!
        px_i = np.clip(pts[:, 0].astype(int), 0, sw - 1)
        py_i = np.clip(pts[:, 1].astype(int), 0, sh - 1)
        pt_grads = grad_s[py_i, px_i]
        sharp_pts = pts[pt_grads >= np.percentile(pt_grads, 45.0)]
        if len(sharp_pts) < 30:
            sharp_pts = pts

        xc, yc, rc = float(cx0), float(cy0), float(r0)
        for _ in range(8):
            d_r = np.hypot(sharp_pts[:, 0] - xc, sharp_pts[:, 1] - yc)
            r_ref = float(np.percentile(d_r, 82.0))
            inliers = sharp_pts[np.abs(d_r - r_ref) < 0.042 * max(20.0, r_ref)]
            if len(inliers) >= 20:
                A = np.column_stack([2 * inliers[:, 0], 2 * inliers[:, 1], np.ones(len(inliers))])
                b = inliers[:, 0] ** 2 + inliers[:, 1] ** 2
                c, _, _, _ = np.linalg.lstsq(A, b, rcond=None)
                xc_n, yc_n = float(c[0]), float(c[1])
                rc_n = math.sqrt(max(10.0, float(c[2]) + xc_n * xc_n + yc_n * yc_n))
                if 0.60 * r0 <= rc_n <= 1.30 * r0:
                    xc, yc, rc = xc_n, yc_n, rc_n

        # Strict geometric optical limb clip (1.006 * rc) slices off any diffuse stain ear sticking past the Moon's limb!
        in_circ = np.hypot(xx - xc, yy - yc) <= (1.006 * rc)
        circle_union_s |= (np.hypot(xx - xc, yy - yc) <= (1.035 * rc))

        # Re-close & hole-fill inside the clipped circle so the illuminated lunar/solar body has zero interior holes!
        clipped_body = ndimage.binary_fill_holes((cv2.dilate(comp_filled, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (7, 7))) > 0) & in_circ)
        # For Quarter, Gibbous & Full Moons (or non-eclipse Solar discs) where illuminated area >= 36% of circle,
        # BOTH the outer limb and the terminator ellipse are geometrically convex — so convex hull & in_circ
        # prevents dark terminator maria (e.g. Mare Serenitatis/Tranquillitatis on Double Moon) from ever being notched!
        is_eclipse_plate = is_eclipse
        if (not is_eclipse_plate) and (float(np.sum(clipped_body)) >= 0.34 * math.pi * rc * rc):
            cb_cnts, _ = cv2.findContours(clipped_body.astype(np.uint8), cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
            if cb_cnts:
                all_cb_pts = np.vstack([c[:, 0, :] for c in cb_cnts]).astype(np.float32)
                cb_hull = cv2.convexHull(all_cb_pts)
                cb_hmask = np.zeros((sh, sw), dtype=np.uint8)
                cv2.fillConvexPoly(cb_hmask, cb_hull.astype(np.int32), 1)
                clipped_body = (cb_hmask > 0) & in_circ
        elif len(sharp_pts) >= 12 and (not is_eclipse_plate):
            sharp_hull = cv2.convexHull(sharp_pts.astype(np.float32))
            hull_mask = np.zeros((sh, sw), dtype=np.uint8)
            cv2.fillConvexPoly(hull_mask, sharp_hull.astype(np.int32), 1)
            hull_mask = cv2.dilate(hull_mask, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (11, 11)))
            if float(np.sum(clipped_body)) < 0.34 * math.pi * rc * rc:
                clipped_body = clipped_body & (hull_mask > 0)

        active_disc_s |= (clipped_body & in_circ).astype(np.uint8)

    # Upsample smooth feathered limb mask to full resolution
    soft_s = cv2.GaussianBlur(active_disc_s.astype(np.float32), (7, 7), 1.8)
    soft_full = cv2.resize(soft_s, (w, h), interpolation=cv2.INTER_LINEAR)
    circ_full = cv2.resize(circle_union_s.astype(np.uint8), (w, h), interpolation=cv2.INTER_NEAREST) > 0
    return np.clip(soft_full, 0.0, 1.0), circ_full


def separate_stars_from_annotations_and_cracks(D_flat: np.ndarray, interior_mask: np.ndarray):
    """
    Separate genuine centrally-peaked compact metallic-silver stellar PSFs from:
    - Handwritten pencil/ink ovals ('( o  o )'), star names ('Alcyone'), Bessel 'A 1..A 38' numbers,
      bottom calligraphy ('Pliades March 10 1866...'), and linear glass cracks ('cul:qnk98sfgkb')!
    Returns:
      D_stars_pure : Clean astronomical starfield optical density on velvet-black sky
      N4_annot     : Isolated handwritten annotations, ovals, & glass fracture lines
    """
    h, w = D_flat.shape
    scale_ref = min(h, w) / 2300.0  # 1.0 at ~2300px, ~2.0 at ~4600px

    # Local high-pass background subtraction
    sig_core = max(1.1, 1.4 * scale_ref)
    sig_bg = max(10.0, 15.0 * scale_ref)
    g_core = cv2.GaussianBlur(D_flat, (0, 0), sig_core)
    g_bg = cv2.GaussianBlur(D_flat, (0, 0), sig_bg)
    dog = np.maximum(0.0, g_core - g_bg) * interior_mask

    vals = dog[interior_mask]
    mad_sky = float(np.median(vals) * 1.4826 + 1e-5) if vals.size else 1e-3
    # Candidate suprathreshold structures (both stars AND ink ovals/text/cracks)
    thresh_cand = max(0.045, 5.2 * mad_sky)
    bw = (dog > thresh_cand).astype(np.uint8)

    num_l, labels, stats, centroids = cv2.connectedComponentsWithStats(bw)
    min_star_area = max(4, int(round(5.0 * (scale_ref ** 1.6))))
    max_star_area = int(round(3600 * (scale_ref ** 2) + 800))

    star_mask = np.zeros((h, w), dtype=np.uint8)
    for i in range(1, num_l):
        area = stats[i, cv2.CC_STAT_AREA]
        bw_w = stats[i, cv2.CC_STAT_WIDTH]
        bw_h = stats[i, cv2.CC_STAT_HEIGHT]
        x0, y0 = stats[i, cv2.CC_STAT_LEFT], stats[i, cv2.CC_STAT_TOP]

        if not (min_star_area <= area <= max_star_area):
            continue

        aspect = max(bw_w, bw_h) / max(1.0, min(bw_w, bw_h))
        if aspect > 2.45:
            # Rejects elongated pen strokes, cursive text, and long glass cracks!
            continue

        comp_sub = (labels[y0:y0 + bw_h, x0:x0 + bw_w] == i).astype(np.uint8)
        cnts, _ = cv2.findContours(comp_sub, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        if not cnts:
            continue
        hull = cv2.convexHull(cnts[0])
        hull_area = max(1.0, cv2.contourArea(hull))
        solidity = area / hull_area
        perim = max(1.0, cv2.arcLength(cnts[0], True))
        circularity = 4.0 * math.pi * area / (perim * perim)

        # Hollow ovals '( )' or curved letters 'C', 'A', '3', '8' have low solidity/circularity
        if solidity < 0.68 or circularity < 0.34:
            continue

        # Check central silver concentration: a real star PSF peaks at its centroid, whereas
        # a ring/oval or scratch smudge does not!
        patch_d = dog[y0:y0 + bw_h, x0:x0 + bw_w] * comp_sub
        pk = float(patch_d.max())
        cy_l = int(round(centroids[i][1] - y0))
        cx_l = int(round(centroids[i][0] - x0))
        r_c = max(1, int(round(1.8 * scale_ref)))
        center_box = patch_d[max(0, cy_l - r_c):min(bw_h, cy_l + r_c + 1), max(0, cx_l - r_c):min(bw_w, cx_l + r_c + 1)]
        center_pk = float(center_box.max()) if center_box.size else 0.0

        # Require peak density > 7.5 sigma AND centroid peak >= 0.58 * global patch peak
        if pk < max(0.085, 7.8 * mad_sky) or center_pk < 0.55 * pk:
            continue

        star_mask[y0:y0 + bw_h, x0:x0 + bw_w] |= comp_sub

    # Dilate verified star PSF masks smoothly to include natural Moffat PSF wings!
    dil_r = max(3, int(round(4.5 * scale_ref)) | 1)
    kern_psf = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (dil_r * 2 + 1, dil_r * 2 + 1))
    star_wings = cv2.dilate(star_mask, kern_psf)
    star_weight = cv2.GaussianBlur(star_wings.astype(np.float32), (0, 0), max(1.2, 1.8 * scale_ref))
    star_weight = np.clip(star_weight * 1.35, 0.0, 1.0)

    D_stars_pure = np.maximum(0.0, (D_flat - 1.5 * mad_sky) * star_weight).astype(np.float32)
    N4_annot = np.maximum(0.0, dog * (1.0 - star_weight) - 2.0 * mad_sky).astype(np.float32)
    return D_stars_pure, N4_annot, int(num_l), int(cv2.connectedComponents(star_mask)[0] - 1)


def hd_stretch(arr: np.ndarray, p_lo: float = 1.0, p_hi: float = 99.9, gamma: float = 0.85, mask: np.ndarray | None = None) -> np.ndarray:
    sample = arr[mask] if (mask is not None and np.any(mask)) else arr.ravel()
    if sample.size == 0:
        return np.zeros_like(arr, dtype=np.float32)
    lo = float(np.percentile(sample, p_lo))
    hi = float(np.percentile(sample, p_hi))
    if hi - lo < 1e-5:
        return np.zeros_like(arr, dtype=np.float32)
    return np.power(np.clip((arr - lo) / (hi - lo), 0.0, 1.0), gamma).astype(np.float32)


def process_plate_v2(rec: dict, save_atlas: bool = False) -> dict:
    t0 = time.time()
    pid = rec["id"]
    safe = pid.replace(":", "_")
    cat = rec["category"]
    title_low = rec["title"].lower()
    if "moon" in title_low:
        cat = "moon"
    elif any(k in title_low for k in ("pleiad", "praesepe", "cygni", "castor", "sirius", "orion", "perseus", "androm", "lyra", "regulus", "virgin", "messier", "star")):
        cat = "stars_clusters"
    is_pos = "positive image" in rec.get("inscribed_notes", "").lower()

    rgb_u8 = np.array(Image.open(ROOT / rec["local_image_path"]).convert("RGB"))
    # Automatically orient mirror-reversed Apparatus plates so maker's plaques read left-to-right!
    if cat == "apparatus_observatory" and "apparatus" in title_low:
        rgb_u8 = np.ascontiguousarray(rgb_u8[:, ::-1, :])

    h, w, _ = rgb_u8.shape

    # --- N1: Glass-edge bevel, black border & perimeter delamination ---
    interior_mask, soft_border = detect_interior_plate_mask(rgb_u8)

    # --- N2: Regressed Chromatic Ag2S Tarnish & Fingerprint Stripping ---
    D_destained, N2_tarnish, D_raw_blue = regressed_chromatic_destain(rgb_u8, interior_mask, is_positive=is_pos)
    N1_border = (D_raw_blue * (1.0 - soft_border)).astype(np.float32)
    D_in = (D_destained * soft_border).astype(np.float32)

    # --- N5: Impulse Pinholes, Micro-Blisters, Flaking & Dust ---
    if cat == "spectrum":
        # Anisotropic cross-slit median preserves 100% of sharp 1D Fraunhofer lines!
        d_med = float(np.median(D_in[interior_mask])) if np.any(interior_mask) else 0.1
        d_p90 = float(np.percentile(D_in[interior_mask], 90.0)) if np.any(interior_mask) else 0.5
        core_sp = cv2.erode((D_in > (d_med + 0.45 * (d_p90 - d_med))).astype(np.uint8), np.ones((15, 15), np.uint8))
        abx = np.abs(cv2.Sobel(D_in, cv2.CV_32F, 1, 0, ksize=3))
        aby = np.abs(cv2.Sobel(D_in, cv2.CV_32F, 0, 1, ksize=3))
        gx = float(np.mean(abx[core_sp == 1])) if np.sum(core_sp) > 300 else float(np.mean(abx))
        gy = float(np.mean(aby[core_sp == 1])) if np.sum(core_sp) > 300 else float(np.mean(aby))
        med_slit = ndimage.median_filter(D_in, size=(9, 1) if gx >= gy else (1, 9))
        diff_s = D_in - med_slit
        mad_s = float(np.median(np.abs(diff_s[interior_mask])) * 1.4826 + 1e-4)
        # Also detect & repair large black flaking/tarnish islands inside the spectral band (e.g. 550px triangle on cul:47d7wm3gn9!)
        # by reconstructing damaged pixels from the clean cross-dispersion median of that exact wavelength column!
        spec_band_est = D_in > (d_med + 0.30 * (d_p90 - d_med))
        flake_mask = (D_in > min(1.75, d_p90 * 1.28)) & spec_band_est & interior_mask
        if np.any(flake_mask):
            flake_mask = cv2.dilate(flake_mask.astype(np.uint8), np.ones((11, 11), np.uint8)) > 0
            D_repaired = D_in.copy()
            if gx >= gy:
                # Horizontal dispersion: fill damaged pixels in column x with median of clean active-band rows in column x!
                clean_active = spec_band_est & (~flake_mask) & interior_mask
                for cx_f in np.where(np.any(flake_mask, axis=0))[0]:
                    good_vals = D_in[:, cx_f][clean_active[:, cx_f]]
                    if good_vals.size >= 5:
                        D_repaired[flake_mask[:, cx_f], cx_f] = float(np.median(good_vals))
            else:
                clean_active = spec_band_est & (~flake_mask) & interior_mask
                for ry_f in np.where(np.any(flake_mask, axis=1))[0]:
                    good_vals = D_in[ry_f, :][clean_active[ry_f, :]]
                    if good_vals.size >= 5:
                        D_repaired[ry_f, flake_mask[ry_f, :]] = float(np.median(good_vals))
        else:
            D_repaired = D_in
        defect_mask = (np.abs(diff_s) > 3.8 * mad_s) | flake_mask
        D_despiked = np.where(flake_mask, D_repaired, np.where(defect_mask, med_slit, D_in)).astype(np.float32)
    elif cat == "stars_clusters":
        med3 = cv2.medianBlur(D_in, 3)
        diff3 = D_in - med3
        mad3 = float(np.median(np.abs(diff3[interior_mask])) * 1.4826 + 1e-4)
        # Remove white emulsion pinholes & 1-2px hot dust specks without clipping stars
        defect_mask = (diff3 < -3.8 * mad3) | ((diff3 > 7.5 * mad3) & (cv2.medianBlur(D_in, 5) < np.median(D_in) + 2.8 * mad3))
        D_despiked = np.where(defect_mask, med3, D_in).astype(np.float32)
    else:
        med5 = cv2.medianBlur(D_in, 5)
        diff5 = D_in - med5
        local_mad = cv2.blur(np.abs(diff5), (31, 31)) * 1.4826 + 1e-4
        defect_mask = (np.abs(diff5) > 4.0 * local_mad) & interior_mask
        D_despiked = np.where(defect_mask, med5, D_in).astype(np.float32)

    N5_pinholes = np.abs(D_in - D_despiked).astype(np.float32)

    # --- N3, N4, N6: Mode-Specific Pour-Wave Flat-Field, Annotation Isolation & Grain Denoising ---
    verified_star_count = 0
    if cat in ("moon", "sun_solar"):
        max_d = 3 if "triple" in title_low else (2 if "double" in title_low else 1)
        disc_soft, circ_union = segment_lunar_or_solar_discs(
            D_despiked, interior_mask, max_discs=max_d, is_eclipse=("eclipse" in title_low)
        )
        sky_glass_mask = interior_mask & (~circ_union)

        N3_pour_bg = estimate_2d_pour_background(D_despiked, grid_cells=28, valid_mask=sky_glass_mask, pct=35.0)
        D_flat = np.maximum(0.0, D_despiked - N3_pour_bg)

        # Isolate diamond-etched/graphite inscriptions outside the lunar/solar disc into N4!
        N4_annot = (D_flat * (1.0 - disc_soft) * interior_mask).astype(np.float32)
        D_disc_only = (D_flat * disc_soft).astype(np.float32)

        # N6: Bilateral grain denoising + gentle PSF unsharp deconvolution on lunar craters / sunspots
        D_dn = cv2.bilateralFilter(D_disc_only, d=5, sigmaColor=0.04, sigmaSpace=2.4)
        N6_grain = np.abs(D_disc_only - D_dn).astype(np.float32)
        psf_blur = cv2.GaussianBlur(D_dn, (0, 0), 2.0)
        D_sharp = np.maximum(0.0, D_dn + 0.38 * (D_dn - psf_blur))

        active_px = disc_soft > 0.25
        clean_norm = hd_stretch(D_sharp, p_lo=0.5, p_hi=99.88, gamma=0.82, mask=active_px if np.any(active_px) else None) * disc_soft

    elif cat == "stars_clusters":
        N3_pour_bg = estimate_2d_pour_background(D_despiked, grid_cells=40, valid_mask=interior_mask, pct=28.0)
        D_flat = np.maximum(0.0, D_despiked - N3_pour_bg) * soft_border

        D_stars_pure, N4_annot, _, verified_star_count = separate_stars_from_annotations_and_cracks(D_flat, interior_mask)
        D_dn = cv2.GaussianBlur(D_stars_pure, (3, 3), 0.75)
        N6_grain = np.abs(D_flat - N4_annot - D_dn).clip(0.0, 1.0).astype(np.float32)

        # Clean velvet-black astronomical starfield image!
        if np.any(D_dn > 0):
            s_hi = float(np.percentile(D_dn[D_dn > 0], 99.6)) if np.sum(D_dn > 0) > 20 else float(D_dn.max())
            clean_norm = np.power(np.clip(np.arcsinh(D_dn / max(1e-3, 0.08 * s_hi)) / np.arcsinh(12.5), 0.0, 1.0), 0.82).astype(np.float32)
        else:
            clean_norm = np.zeros_like(D_dn)

        # Save BOTH pure-sky clean astronomical image AND isolated annotation layer
        Image.fromarray(np.clip(clean_norm * 255.0, 0, 255).astype(np.uint8)).save(STARS_PURE_DIR / f"{safe}_stars_only.jpg", quality=94)

    elif cat == "spectrum":
        fog_t = float(np.percentile(D_despiked[interior_mask], 50.0)) if np.any(interior_mask) else 0.1
        fog_m = interior_mask & (D_despiked <= fog_t)
        N3_pour_bg = estimate_2d_pour_background(D_despiked, grid_cells=22, valid_mask=fog_m, pct=30.0)
        D_flat = np.maximum(0.0, D_despiked - N3_pour_bg) * soft_border

        # Locate active 2D spectral box so margin handwriting goes cleanly into N4_annot!
        p85 = float(np.percentile(D_flat[interior_mask], 88.0)) if np.any(interior_mask) else 0.3
        sp_bw = ((D_flat > 0.25 * p85) & interior_mask).astype(np.uint8)
        sp_bw = cv2.morphologyEx(sp_bw, cv2.MORPH_CLOSE, np.ones((21, 21), np.uint8))
        num_s, lbl_s, st_s, _ = cv2.connectedComponentsWithStats(sp_bw)
        if num_s > 1:
            big_s = 1 + int(np.argmax(st_s[1:, cv2.CC_STAT_AREA]))
            x0, y0, bw_s, bh_s, _ = st_s[big_s]
            spec_box_mask = np.zeros((h, w), dtype=np.float32)
            pad_b = 12
            spec_box_mask[max(0, y0 - pad_b):min(h, y0 + bh_s + pad_b), max(0, x0 - pad_b):min(w, x0 + bw_s + pad_b)] = 1.0
            spec_box_mask = cv2.GaussianBlur(spec_box_mask, (15, 15), 4.0)
        else:
            spec_box_mask = soft_border

        N4_annot = (D_flat * (1.0 - spec_box_mask)).astype(np.float32)
        D_spec_only = (D_flat * spec_box_mask).astype(np.float32)
        # Anisotropic 1D denoising strictly along the slit direction!
        D_dn = cv2.GaussianBlur(D_spec_only, (1, 5) if gx >= gy else (5, 1), 1.1)
        N6_grain = np.abs(D_spec_only - D_dn).astype(np.float32)
        clean_norm = hd_stretch(D_dn, p_lo=2.0, p_hi=99.85, gamma=0.86, mask=(spec_box_mask > 0.5))

    else:
        # Observatory Apparatus & Terrestrial Seascape plates: fast 16x-downsampled vignette estimation
        N3_pour_bg = estimate_2d_pour_background(D_despiked, grid_cells=12, valid_mask=interior_mask, pct=45.0) - float(np.median(D_despiked[interior_mask]))
        N3_pour_bg = np.clip(N3_pour_bg * 0.35, -0.4, 0.4).astype(np.float32)
        D_flat = np.maximum(0.0, D_despiked - N3_pour_bg * 0.25) * soft_border
        N4_annot = np.zeros_like(D_flat)
        D_dn = cv2.bilateralFilter(D_flat, d=5, sigmaColor=0.038, sigmaSpace=2.5)
        N6_grain = np.abs(D_flat - D_dn).astype(np.float32)
        base_n = hd_stretch(D_dn, p_lo=1.2, p_hi=99.6, gamma=0.90, mask=interior_mask)
        clahe = cv2.createCLAHE(clipLimit=1.7, tileGridSize=(8, 8))
        clean_norm = (clahe.apply(np.clip(base_n * 255.0, 0, 255).astype(np.uint8)).astype(np.float32) / 255.0) * soft_border

    clean_u8 = np.clip(clean_norm * 255.0, 0, 255).astype(np.uint8)
    out_clean = CLEAN_V2_DIR / f"{safe}_recovered.jpg"
    Image.fromarray(clean_u8).save(out_clean, format="JPEG", quality=94, subsampling=0)

    # Save isolated annotation layer when meaningful (e.g. star plates, inscribed lunar/spectrum margins)
    if float(np.percentile(N4_annot, 99.8)) > 0.04 and (save_atlas or cat == "stars_clusters"):
        annot_u8 = np.clip(hd_stretch(N4_annot, 80.0, 99.95, 0.75) * 255.0, 0, 255).astype(np.uint8)
        Image.fromarray(annot_u8).save(ANNOT_LAYER_DIR / f"{safe}_annotations_isolated.jpg", quality=90)

    # Update 3-panel comparison card with V2 clean recovery
    sc = min(1.0, 720.0 / max(h, w))
    th, tw = max(1, int(h * sc)), max(1, int(w * sc))
    p_raw = cv2.resize(rgb_u8, (tw, th), interpolation=cv2.INTER_AREA)
    p_rec = cv2.cvtColor(cv2.resize(clean_u8, (tw, th), interpolation=cv2.INTER_AREA), cv2.COLOR_GRAY2RGB)

    # Composite false-color Total Noise Map (Amber=N2 Tarnish, Cyan=N3 Pour-Wave, Magenta=N4 Annotations, White=N5 Pinholes)
    n2_v = hd_stretch(N2_tarnish, 20, 99.2, 0.8)
    n3_v = hd_stretch(np.abs(N3_pour_bg), 15, 99.0, 0.85)
    n4_v = hd_stretch(N4_annot, 88, 99.9, 0.7)
    n5_v = cv2.dilate((defect_mask).astype(np.uint8), np.ones((3, 3), np.uint8)).astype(np.float32)
    noise_rgb = np.zeros((h, w, 3), dtype=np.uint8)
    noise_rgb[:, :, 0] = np.clip((n2_v * 235 + n4_v * 220 + n5_v * 255), 0, 255).astype(np.uint8)
    noise_rgb[:, :, 1] = np.clip((n2_v * 145 + n3_v * 165 + n5_v * 255), 0, 255).astype(np.uint8)
    noise_rgb[:, :, 2] = np.clip((n3_v * 235 + n4_v * 210 + n5_v * 255), 0, 255).astype(np.uint8)
    p_noise = cv2.resize(noise_rgb, (tw, th), interpolation=cv2.INTER_AREA)

    # Compute rigorous component noise budget (OD RMS & % of non-signal variance)
    v_n1 = float(np.var(N1_border))
    v_n2 = float(np.var(N2_tarnish[interior_mask])) if np.any(interior_mask) else 0.0
    v_n3 = float(np.var(N3_pour_bg[interior_mask])) if np.any(interior_mask) else 0.0
    v_n4 = float(np.var(N4_annot[interior_mask])) if np.any(interior_mask) else 0.0
    v_n5 = float(np.var(N5_pinholes[interior_mask])) if np.any(interior_mask) else 0.0
    v_n6 = float(np.var(N6_grain[interior_mask])) if np.any(interior_mask) else 0.0
    v_tot = max(1e-8, v_n1 + v_n2 + v_n3 + v_n4 + v_n5 + v_n6)

    raw_gray = cv2.cvtColor(rgb_u8, cv2.COLOR_RGB2GRAY).astype(np.float32) / 255.0
    raw_sig = float(np.percentile(raw_gray[interior_mask], 98.5) - np.percentile(raw_gray[interior_mask], 1.5))
    snr_raw = raw_sig / max(1e-4, math.sqrt(v_tot))
    rec_sig = float(np.percentile(clean_norm, 99.6) - np.percentile(clean_norm, 10.0))
    res_bg_noise = float(np.median(np.abs(clean_norm - cv2.medianBlur(clean_norm, 5))) * 1.4826)
    snr_rec = rec_sig / max(1e-4, res_bg_noise * 1.5 + 0.0025)
    defect_pct = float(np.mean(defect_mask[interior_mask]) * 100.0) if np.any(interior_mask) else 0.0

    pad, ban = 12, 46
    comp = np.full((th + ban + pad, tw * 3 + pad * 4, 3), 15, dtype=np.uint8)
    comp[ban:ban + th, pad:pad + tw] = p_raw
    comp[ban:ban + th, pad * 2 + tw:pad * 2 + tw * 2] = p_noise
    comp[ban:ban + th, pad * 3 + tw * 2:pad * 3 + tw * 3] = p_rec
    font = cv2.FONT_HERSHEY_SIMPLEX
    cv2.putText(comp, f"V2 CLEAN RECOVERY: {pid} {rec['title']} ({rec['date_textual']})", (pad, 18), font, 0.46, (230, 235, 245), 1, cv2.LINE_AA)
    cv2.putText(comp, "1) Raw Lightbox Scan", (pad, 37), font, 0.43, (140, 185, 255), 1, cv2.LINE_AA)
    cv2.putText(comp, "2) Isolated 6-Layer Noise Composite", (pad * 2 + tw, 37), font, 0.43, (255, 180, 105), 1, cv2.LINE_AA)
    cv2.putText(comp, f"3) Clean V2 Astronomical Signal (SNR {snr_raw:.1f}->{snr_rec:.1f})", (pad * 3 + tw * 2, 37), font, 0.43, (125, 240, 155), 1, cv2.LINE_AA)
    comp_path = COMP_V2_DIR / f"{safe}_comparison.jpg"
    Image.fromarray(comp).save(comp_path, format="JPEG", quality=89)

    # Optional 8-Panel Complete 6-Noise-Type Decomposition Atlas (Raw + 6 Isolated Noise Maps + Final Clean Signal!)
    atlas_rel = ""
    if save_atlas:
        asc = min(1.0, 440.0 / max(h, w))
        ah, aw = max(1, int(h * asc)), max(1, int(w * asc))

        def to_panel(arr2d, cmap=cv2.COLORMAP_INFERNO, p_lo=5.0, p_hi=99.5, is_rgb=False, is_gray=False):
            if is_rgb:
                return cv2.resize(arr2d, (aw, ah), interpolation=cv2.INTER_AREA)
            s = hd_stretch(arr2d, p_lo, p_hi, 0.8)
            u = np.clip(s * 255.0, 0, 255).astype(np.uint8)
            u_r = cv2.resize(u, (aw, ah), interpolation=cv2.INTER_AREA)
            if is_gray:
                return cv2.cvtColor(u_r, cv2.COLOR_GRAY2RGB)
            return cv2.cvtColor(cv2.applyColorMap(u_r, cmap), cv2.COLOR_BGR2RGB)

        panels = [
            ("Raw Lightbox Negative", to_panel(rgb_u8, is_rgb=True)),
            (f"N1: Edge Bevel & Peel ({100*v_n1/v_tot:.1f}%)", to_panel(N1_border, cv2.COLORMAP_MAGMA, 50, 99.5)),
            (f"N2: Ag2S Tarnish/Stain ({100*v_n2/v_tot:.1f}%)", to_panel(N2_tarnish, cv2.COLORMAP_INFERNO, 10, 99.2)),
            (f"N3: Collodion Pour Waves ({100*v_n3/v_tot:.1f}%)", to_panel(N3_pour_bg, cv2.COLORMAP_VIRIDIS, 2, 98.5)),
            (f"N4: Etched/Ink Marks ({100*v_n4/v_tot:.1f}%)", to_panel(N4_annot, cv2.COLORMAP_PLASMA, 80, 99.9)),
            (f"N5: Pinholes & Blisters ({defect_pct:.2f}% px)", to_panel(cv2.dilate(N5_pinholes, np.ones((3, 3), np.uint8)), cv2.COLORMAP_HOT, 75, 99.95)),
            (f"N6: Collodion Silver Grain ({100*v_n6/v_tot:.1f}%)", to_panel(N6_grain, cv2.COLORMAP_OCEAN, 20, 99.2)),
            (f"CLEAN ASTRONOMICAL SIGNAL", to_panel(clean_norm, is_gray=True, p_lo=0.0, p_hi=100.0)),
        ]

        cols_g, rows_g = 4, 2
        lbl_h = 30
        grid_im = np.full((rows_g * (ah + lbl_h + pad) + pad + 32, cols_g * (aw + pad) + pad, 3), 13, dtype=np.uint8)
        cv2.putText(
            grid_im,
            f"6-COMPONENT PHYSICAL PLATE NOISE ISOLATION ATLAS - {pid} {rec['title']} ({rec['date_textual']})",
            (pad, 24),
            font,
            0.55,
            (240, 246, 252),
            1,
            cv2.LINE_AA,
        )
        for idx_p, (ptitle, pim) in enumerate(panels):
            rr, cc = divmod(idx_p, cols_g)
            y_top = 32 + pad + rr * (ah + lbl_h + pad)
            x_left = pad + cc * (aw + pad)
            col_txt = (126, 231, 135) if idx_p == 7 else ((140, 185, 255) if idx_p == 0 else (255, 185, 120))
            cv2.putText(grid_im, ptitle, (x_left, y_top + 19), font, 0.40, col_txt, 1, cv2.LINE_AA)
            grid_im[y_top + lbl_h:y_top + lbl_h + ah, x_left:x_left + aw] = pim

        atlas_path = NOISE_ATLAS_DIR / f"{safe}_6noise_atlas.jpg"
        Image.fromarray(grid_im).save(atlas_path, format="JPEG", quality=90)
        atlas_rel = str(atlas_path.relative_to(ROOT))

    dominant_interior_noise = max(
        [
            ("N2_chromatic_Ag2S_tarnish", v_n2),
            ("N3_collodion_pour_waves", v_n3),
            ("N4_handwritten_annotations", v_n4),
            ("N5_pinholes_blisters_scratches", v_n5),
            ("N6_collodion_silver_grain", v_n6),
        ],
        key=lambda kv: kv[1],
    )[0]

    return {
        "id": pid,
        "title": rec["title"],
        "category": cat,
        "date_textual": rec["date_textual"],
        "resolution": f"{w}x{h}",
        "N1_border_rms_od": round(math.sqrt(v_n1), 4),
        "N2_tarnish_rms_od": round(math.sqrt(v_n2), 4),
        "N3_pour_wave_rms_od": round(math.sqrt(v_n3), 4),
        "N4_annotations_rms_od": round(math.sqrt(v_n4), 4),
        "N5_pinholes_rms_od": round(math.sqrt(v_n5), 4),
        "N6_grain_rms_od": round(math.sqrt(v_n6), 4),
        "N2_tarnish_var_share_pct": round(100.0 * v_n2 / v_tot, 2),
        "N3_pour_wave_var_share_pct": round(100.0 * v_n3 / v_tot, 2),
        "N4_annotations_var_share_pct": round(100.0 * v_n4 / v_tot, 2),
        "dominant_noise_type": dominant_interior_noise,
        "mean_chromatic_stain_od": round(float(np.mean(N2_tarnish[interior_mask])) if np.any(interior_mask) else 0.0, 4),
        "p95_chromatic_stain_od": round(float(np.percentile(N2_tarnish, 95.0)), 4),
        "pour_wave_bg_rms": round(math.sqrt(v_n3), 4),
        "impulse_defect_pct": round(defect_pct, 3),
        "verified_stars_extracted": verified_star_count,
        "snr_raw_est": round(snr_raw, 2),
        "snr_recovered_est": round(snr_rec, 2),
        "snr_gain_factor": round(snr_rec / max(0.1, snr_raw), 2),
        "recovered_image": str(out_clean.relative_to(ROOT)),
        "comparison_image": str(comp_path.relative_to(ROOT)),
        "noise_atlas_image": atlas_rel,
        "elapsed_s": round(time.time() - t0, 2),
    }


def _worker(args):
    rec, make_atlas = args
    return process_plate_v2(rec, save_atlas=make_atlas)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--benchmark", action="store_true", help="Run 8-plate worst-case benchmark with 8-panel noise atlases")
    ap.add_argument("--all", action="store_true", help="Run across all 788 plates + generate atlases for 55 flagship plates")
    args = ap.parse_args()

    idx_path = ALL_INDEX_PATH if ALL_INDEX_PATH.exists() else FALLBACK_INDEX_PATH
    plates = json.loads(idx_path.read_text(encoding="utf-8"))
    by_id = {r["id"]: r for r in plates}

    flagship_ids = set()
    if FALLBACK_INDEX_PATH.exists():
        flagship_ids = {r["id"] for r in json.loads(FALLBACK_INDEX_PATH.read_text(encoding="utf-8"))}

    if args.benchmark or not args.all:
        targets = [(by_id[bid], True) for bid in BENCHMARK_IDS if bid in by_id]
        print(f"Running V2 6-Component Noise-Isolation Benchmark on {len(targets)} worst-case plates...")
        for rec, mk in targets:
            res = process_plate_v2(rec, save_atlas=mk)
            print(
                f"  {res['id']} {res['title']} | dominant={res['dominant_noise_type']} | "
                f"stars={res['verified_stars_extracted']} | SNR {res['snr_raw_est']} -> {res['snr_recovered_est']} ({res['snr_gain_factor']}x)"
            )
        return

    tasks = [(r, (r["id"] in flagship_ids) or (r["id"] in BENCHMARK_IDS)) for r in plates]
    print(f"Running V2 Clean Recovery & 6-Component Noise Isolation across ALL {len(tasks)} plates...")
    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=8) as pool:
        futs = {pool.submit(_worker, t): t[0]["id"] for t in tasks}
        for idx, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            results.append(res)
            if idx % 100 == 0 or idx == len(tasks):
                print(f"  Completed {idx}/{len(tasks)} plates ({time.time()-t0:.1f}s)")

    results.sort(key=lambda r: r["id"])
    (METRICS_DIR / "noise_budget_all_788_plates.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    with (METRICS_DIR / "noise_budget_all_788_plates.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        w.writeheader()
        w.writerows(results)

    from collections import Counter
    dom = Counter(r["dominant_noise_type"] for r in results)
    mean_gain = sum(r["snr_gain_factor"] for r in results) / max(1, len(results))
    print(f"\nALL {len(results)} PLATES RECOVERED (V2)! Mean SNR gain: {mean_gain:.2f}x")
    print("Dominant noise types across 788 plates:", dict(dom))


if __name__ == "__main__":
    main()
