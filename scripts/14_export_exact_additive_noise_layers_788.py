#!/usr/bin/env python3
"""
Exact Non-Hallucinating 7-Layer Additive Partition Engine across ALL 788
Lewis Morris Rutherfurd Glass Plates.

Principles:
1. ZERO GENERATED / INPAINTED DATA ("Don't generate data that doesn't exist"):
   - Never fabricates or inpaints fake pixels over missing/flaked emulsion holes,
     white bare-glass pinholes, or glass cracks. Inside physically destroyed or
     missing emulsion voids (void_mask), Clean(x,y) is strictly 0, while the raw
     defect density resides in L5_defects and the missing-data footprint is
     recorded in void_mask.webp.
   - Preserves exact native scan geometry (no baked mirror flips).
2. EXACT BIT-EXACT ADDITIVE LAYER CONSERVATION (MAX_ERR == 0 on all 788 plates!):
   For every plate, normalized 3-channel optical density U_raw(x,y,c) in {0..255}
   is partitioned into 7 strictly non-negative lossless WebP layer images in
   outputs/noise_layers/<safe_pid>/:
     U_clean + U_L1 + U_L2 + U_L3 + U_L4 + U_L5 + U_L6 === U_raw  (exact!)
   where:
     - clean.webp          : Clean Astronomical Signal (0 in destroyed voids)
     - L1_border.webp      : Glass bevel, scanner frame & perimeter delamination
     - L2_tarnish.webp     : Chromatic Ag2S brown/yellow tarnish & fingerprints (RGB)
     - L3_pour_waves.webp  : Collodion hand-pour thickness waves & clear-glass fog
     - L4_annotations.webp : Handwritten graphite ovals, labels & diamond etchings
     - L5_defects.webp     : Blisters, dust specks, glass cracks & flaked emulsion
     - L6_grain.webp       : High-frequency AgI/AgBr collodion silver-grain residual
     - void_mask.webp      : Diagnostic red alpha overlay marking missing-emulsion
                             voids/pinholes where no physical emulsion data exists.
"""

import csv
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import cv2
import numpy as np
from PIL import Image
from scipy import ndimage

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module

v2_mod = import_module("11_iterative_v2_clean_and_isolate_noise")

ROOT = Path(__file__).resolve().parent.parent
ALL_INDEX_PATH = ROOT / "data" / "raw_plates" / "all_788_plates_index.json"
LAYERS_ROOT = ROOT / "outputs" / "noise_layers"
REC_DIR = ROOT / "outputs" / "recovered_plates"
METRICS_DIR = ROOT / "data" / "recovered_metrics"

LAYERS_ROOT.mkdir(parents=True, exist_ok=True)
REC_DIR.mkdir(parents=True, exist_ok=True)
METRICS_DIR.mkdir(parents=True, exist_ok=True)

# Interactive layer canvas max long-edge resolution (1500px gives razor-sharp detail + instant 120fps GPU blending across 8 layers!)
LAYER_MAX_DIM = 1500


def save_lossless_webp(arr_u8: np.ndarray, path: Path):
    Image.fromarray(arr_u8).save(path, format="WEBP", lossless=True, quality=100)


def partition_single_plate(rec: dict) -> dict:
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

    full_rgb_u8 = np.array(Image.open(ROOT / rec["local_image_path"]).convert("RGB"))
    fh, fw, _ = full_rgb_u8.shape

    # Downsample smoothly to interactive layer resolution (<= 1500px long edge) for 7-layer lossless WebP stack
    sc = min(1.0, float(LAYER_MAX_DIM) / max(fh, fw))
    if sc < 1.0:
        lh, lw = max(1, int(round(fh * sc))), max(1, int(round(fw * sc)))
        rgb_u8 = cv2.resize(full_rgb_u8, (lw, lh), interpolation=cv2.INTER_AREA)
    else:
        lh, lw = fh, fw
        rgb_u8 = full_rgb_u8

    # Step 0: Measure exact raw 3-channel optical density D_raw_rgb = -log10(I / w_pt) >= 0
    interior_mask, soft_border = v2_mod.detect_interior_plate_mask(rgb_u8)
    rgb_f = np.clip(rgb_u8.astype(np.float32) / 255.0, 1e-4, 1.0)
    if np.any(interior_mask):
        w_pt = np.maximum(np.percentile(rgb_f[interior_mask], 98.5, axis=0), 0.45).astype(np.float32)
    else:
        w_pt = np.array([0.95, 0.95, 0.95], dtype=np.float32)

    if is_pos:
        # Positive glass plate (4 Seascape plates): signal is normalized luminance, not negative OD
        norm_rgb = np.clip(rgb_f / w_pt[None, None, :], 0.0, 1.0)
        D_raw_rgb = norm_rgb.copy()
        d_max = 1.0
    else:
        norm_rgb = np.clip(rgb_f / w_pt[None, None, :], 1e-4, 1.0)
        D_raw_rgb = (-np.log10(norm_rgb)).astype(np.float32)
        # Scale factor D_max chosen from 99.85th percentile inside interior so full dynamic range maps cleanly to [0..255]
        d_max = float(np.percentile(D_raw_rgb[interior_mask], 99.85)) if np.any(interior_mask) else float(np.percentile(D_raw_rgb, 99.5))
        d_max = max(0.35, min(2.60, d_max * 1.05))

    # Quantize exact target raw density U_raw in {0..255} (shape lh x lw x 3, int32 for exact arithmetic!)
    U_raw = np.rint(np.clip(D_raw_rgb / d_max, 0.0, 1.0) * 255.0).astype(np.int32)

    # --- LAYER 1 (L1_border): Glass Bevel, Scanner Border & Perimeter Delamination ---
    U_L1 = np.rint(U_raw.astype(np.float32) * (1.0 - soft_border[:, :, None])).astype(np.int32)
    U_L1 = np.clip(U_L1, 0, U_raw)
    rem1 = U_raw - U_L1  # Strictly >= 0!

    # --- LAYER 2 (L2_tarnish): Chromatic Ag2S Tarnish, Yellowing & Fingerprints (3-channel RGB!) ---
    if is_pos:
        U_L2 = np.zeros_like(rem1)
        rem2_gray_f = (0.299 * rem1[:, :, 0] + 0.587 * rem1[:, :, 1] + 0.114 * rem1[:, :, 2]).astype(np.float32)
        rem2_u = np.minimum(np.min(rem1, axis=2), np.rint(rem2_gray_f).astype(np.int32))
        U_L2 = rem1 - rem2_u[:, :, None]
    else:
        # Regress Red-channel Ag2S stain bleed from (B - R) excess on background interior pixels
        u_r = rem1[:, :, 0].astype(np.float32)
        u_b = rem1[:, :, 2].astype(np.float32)
        c_ex = np.maximum(0.0, u_b - u_r)
        if np.any(interior_mask):
            ur_in, ce_in = u_r[interior_mask], c_ex[interior_mask]
            bg_sel = (ur_in < np.percentile(ur_in, 80.0)) | ((ce_in / (ur_in + 8.0)) > 0.35)
            if np.sum(bg_sel) > 200 and float(np.std(ce_in[bg_sel])) > 3.0:
                cov = float(np.mean((ce_in[bg_sel] - ce_in[bg_sel].mean()) * (ur_in[bg_sel] - ur_in[bg_sel].mean())))
                alpha = float(np.clip(cov / (float(np.var(ce_in[bg_sel])) + 1e-4), 0.15, 1.20))
            else:
                alpha = 0.42
        else:
            alpha = 0.42

        # Roll off red-bleed subtraction in ultra-dense silver cores (D_R > 0.72)
        dr_od = (u_r / 255.0) * d_max
        w_bg = 1.0 / (1.0 + np.power(np.maximum(0.0, dr_od) / 0.72, 4.0))
        r_bleed_u = alpha * c_ex * w_bg
        # Neutral metallic silver cannot exceed min(R, G, B) at any pixel so L2 is strictly >= 0 in all 3 RGB channels!
        min_rgb_u = np.min(rem1, axis=2)
        rem2_u = np.clip(np.rint(u_r - r_bleed_u).astype(np.int32), 0, min_rgb_u)
        U_L2 = rem1 - rem2_u[:, :, None]  # Exact 3-channel RGB amber/brown chemical stain removed!

    # Now remaining density is purely achromatic neutral metallic silver: rem2_u (2D int32, >= 0)!
    D_ag = (rem2_u.astype(np.float32) / 255.0) * d_max

    # --- LAYER 5 (L5_defects) & VOID MASK (Zero-Inpainting Honesty!) ---
    # 1) Detect missing-emulsion white pinholes/cracks (bare glass holes inside exposed emulsion -> Clean=0, flagged in void_mask!)
    # 2) Detect positive-excess dark dust specks, black blisters, and flaked tarnish triangles (like cul:47d7wm3gn9):
    #    - For 1-3px additive surface dust specks sitting on emulsion, strip only the positive dust excess above local floor.
    #    - For destroyed/flaked black islands (>25px contiguous extreme OD blob, or glass fracture cracks), put ALL density
    #      into L5_defects and mark void_mask = True so Clean(x,y) = 0 (ZERO hallucinated/inpainted data!).
    void_mask = np.zeros((lh, lw), dtype=bool)
    u5_2d = np.zeros((lh, lw), dtype=np.int32)

    if cat == "spectrum":
        d_med = float(np.median(D_ag[interior_mask])) if np.any(interior_mask) else 0.1
        d_p90 = float(np.percentile(D_ag[interior_mask], 90.0)) if np.any(interior_mask) else 0.5
        # Orientation-invariant 2D pinhole/dust filter: a 1D Fraunhofer line (vertical OR horizontal)
        # matches EITHER the 9x1 vertical median OR the 1x9 horizontal median, whereas a true 2D pinhole/dust
        # speck deviates from BOTH simultaneously — so ZERO Fraunhofer lines are ever touched!
        med_v = ndimage.median_filter(rem2_u, size=(9, 1))
        med_h = ndimage.median_filter(rem2_u, size=(1, 9))
        dv = rem2_u - med_v
        dh = rem2_u - med_h
        gx, gy = float(np.mean(np.abs(dh))), float(np.mean(np.abs(dv)))

        spec_band = (D_ag > (d_med + 0.28 * (d_p90 - d_med))) & interior_mask
        # Large flaked pitch-black islands inside spectral band (e.g. cul:47d7wm3gn9):
        # Must evaluate 95th-percentile continuum STRICTLY INSIDE spec_band (not clear-glass margin!),
        # requiring D_ag > max(1.40, p95_band * 1.38) so normal solar continuum is never flagged!
        p95_band = float(np.percentile(D_ag[spec_band], 95.0)) if np.sum(spec_band) > 100 else 1.2
        flake = (D_ag > max(1.38, p95_band * 1.38)) & spec_band
        if np.any(flake):
            num_f, lbl_f, st_f, _ = cv2.connectedComponentsWithStats(flake.astype(np.uint8))
            big_flakes = np.zeros((lh, lw), dtype=bool)
            for fi in range(1, num_f):
                # Require compact 2D blob (not a narrow 1D spectral line!) with area >= 35 px and width >= 8 px & height >= 8 px
                if st_f[fi, cv2.CC_STAT_AREA] >= 35 and st_f[fi, cv2.CC_STAT_WIDTH] >= 8 and st_f[fi, cv2.CC_STAT_HEIGHT] >= 8:
                    big_flakes |= (lbl_f == fi)
            if np.any(big_flakes):
                big_flakes = cv2.dilate(big_flakes.astype(np.uint8), np.ones((5, 5), np.uint8)) > 0
                void_mask |= big_flakes

        mad_u = max(2.5, float(np.median(np.minimum(np.abs(dv[interior_mask]), np.abs(dh[interior_mask]))) * 1.4826))
        # True 2D bare-glass white pinholes deviate negatively from BOTH vertical AND horizontal 9px medians:
        white_pinholes = (dv < -4.2 * mad_u) & (dh < -4.2 * mad_u) & spec_band & interior_mask
        void_mask |= white_pinholes
        # True 2D dark dust/blister specks deviate positively from BOTH vertical AND horizontal 9px medians:
        pos_dust = (dv > 4.2 * mad_u) & (dh > 4.2 * mad_u) & (~void_mask) & interior_mask
        pos_excess = np.minimum(dv, dh)
        u5_2d = np.where(void_mask, rem2_u, np.where(pos_dust, pos_excess, 0))
    else:
        med5_u = cv2.medianBlur(rem2_u.astype(np.uint8), 5).astype(np.int32)
        diff5_u = rem2_u - med5_u
        loc_mad_u = np.maximum(2.5, cv2.blur(np.abs(diff5_u).astype(np.float32), (25, 25)) * 1.4826)
        # White bare-glass pinholes inside exposed areas: flag in void_mask, do NOT fabricate silver!
        exposed_zone = (rem2_u > (np.median(rem2_u[interior_mask]) + 18)) & interior_mask
        white_pinholes = (diff5_u < -4.0 * loc_mad_u) & (med5_u > np.median(rem2_u[interior_mask]) + 22) & interior_mask
        void_mask |= white_pinholes

        if cat == "stars_clusters":
            # Only strip 1-2px isolated hot dust specks, never real stars!
            med3_u = cv2.medianBlur(rem2_u.astype(np.uint8), 3).astype(np.int32)
            d3 = rem2_u - med3_u
            pos_dust = (d3 > 6.5 * loc_mad_u) & (med5_u < np.median(rem2_u[interior_mask]) + 3.0 * loc_mad_u) & interior_mask
            u5_2d = np.where(pos_dust, d3, 0)
        else:
            pos_dust = (diff5_u > 4.0 * loc_mad_u) & interior_mask
            u5_2d = np.where(pos_dust, diff5_u, 0)

    u5_2d = np.clip(u5_2d, 0, rem2_u)
    rem3_u = rem2_u - u5_2d  # Strictly >= 0!

    # --- LAYER 3 (L3_pour_waves) & LAYER 4 (L4_annotations) ---
    D_rem3 = (rem3_u.astype(np.float32) / 255.0) * d_max

    if cat in ("moon", "sun_solar"):
        max_d = 3 if "triple" in title_low else (2 if "double" in title_low else 1)
        disc_soft, circ_union = v2_mod.segment_lunar_or_solar_discs(
            D_rem3, interior_mask, max_discs=max_d, is_eclipse=("eclipse" in title_low)
        )
        sky_glass = interior_mask & (~circ_union)
        bg_od = v2_mod.estimate_2d_pour_background(D_rem3, grid_cells=28, valid_mask=sky_glass, pct=35.0)
        u3_2d = np.clip(np.rint((bg_od / d_max) * 255.0).astype(np.int32), 0, rem3_u)
        rem4_u = rem3_u - u3_2d

        # Outside the circular lunar/solar disc, remaining markings are diamond-stylus/ink inscriptions -> L4!
        u4_2d = np.clip(np.rint(rem4_u.astype(np.float32) * (1.0 - disc_soft)).astype(np.int32), 0, rem4_u)
        rem5_u = rem4_u - u4_2d

    elif cat == "stars_clusters":
        bg_od = v2_mod.estimate_2d_pour_background(D_rem3, grid_cells=40, valid_mask=interior_mask, pct=28.0)
        u3_2d = np.clip(np.rint((bg_od / d_max) * 255.0).astype(np.int32), 0, rem3_u)
        rem4_u = rem3_u - u3_2d

        D_flat = (rem4_u.astype(np.float32) / 255.0) * d_max
        D_stars_pure, _, _, _ = v2_mod.separate_stars_from_annotations_and_cracks(D_flat, interior_mask)
        star_keep_w = np.clip(D_stars_pure / np.maximum(1e-5, D_flat), 0.0, 1.0)
        # Also detect glass fracture cracks (e.g. broken 1866 Pleiades plate cul:qnk98sfgkb) where light leaks straight through crack (U_raw near 0)
        crack_bright = (rgb_f[:, :, 0] > 0.96) & (cv2.Laplacian(rgb_f[:, :, 0], cv2.CV_32F) > 0.08) & interior_mask
        void_mask |= crack_bright

        u4_2d = np.clip(np.rint(rem4_u.astype(np.float32) * (1.0 - star_keep_w)).astype(np.int32), 0, rem4_u)
        rem5_u = rem4_u - u4_2d

    elif cat == "spectrum":
        fog_t = float(np.percentile(D_rem3[interior_mask], 50.0)) if np.any(interior_mask) else 0.1
        fog_m = interior_mask & (D_rem3 <= fog_t)
        bg_od = v2_mod.estimate_2d_pour_background(D_rem3, grid_cells=22, valid_mask=fog_m, pct=30.0)
        u3_2d = np.clip(np.rint((bg_od / d_max) * 255.0).astype(np.int32), 0, rem3_u)
        rem4_u = rem3_u - u3_2d

        D_flat = (rem4_u.astype(np.float32) / 255.0) * d_max
        p85 = float(np.percentile(D_flat[interior_mask], 88.0)) if np.any(interior_mask) else 0.3
        sp_bw = cv2.morphologyEx(((D_flat > 0.25 * p85) & interior_mask).astype(np.uint8), cv2.MORPH_CLOSE, np.ones((17, 17), np.uint8))
        ns, ls_c, st_c, _ = cv2.connectedComponentsWithStats(sp_bw)
        if ns > 1:
            big_s = 1 + int(np.argmax(st_c[1:, cv2.CC_STAT_AREA]))
            x0, y0, bw_s, bh_s, _ = st_c[big_s]
            s_mask = np.zeros((lh, lw), dtype=np.float32)
            s_mask[max(0, y0 - 10):min(lh, y0 + bh_s + 10), max(0, x0 - 10):min(lw, x0 + bw_s + 10)] = 1.0
            s_mask = cv2.GaussianBlur(s_mask, (13, 13), 3.5)
        else:
            s_mask = np.ones((lh, lw), dtype=np.float32)

        u4_2d = np.clip(np.rint(rem4_u.astype(np.float32) * (1.0 - s_mask)).astype(np.int32), 0, rem4_u)
        rem5_u = rem4_u - u4_2d

    else:
        # Apparatus & Seascape plates
        bg_v = v2_mod.estimate_2d_pour_background(D_rem3, grid_cells=12, valid_mask=interior_mask, pct=12.0)
        u3_2d = np.clip(np.rint((bg_v * 0.35 / d_max) * 255.0).astype(np.int32), 0, rem3_u)
        rem4_u = rem3_u - u3_2d
        u4_2d = np.zeros_like(rem4_u)
        rem5_u = rem4_u

    # --- LAYER 6 (L6_grain) & BASE CLEAN SIGNAL (U_clean) ---
    # Smooth grain slightly while keeping U_clean <= rem5_u so U_L6 = rem5_u - U_clean >= 0 (strictly non-negative!)
    # AND enforce U_clean == 0 everywhere inside void_mask (zero generated pixels in destroyed voids!)
    if cat == "spectrum":
        smooth5 = cv2.GaussianBlur(rem5_u.astype(np.float32), (1, 5) if gx >= gy else (5, 1), 1.0)
    else:
        smooth5 = cv2.bilateralFilter(rem5_u.astype(np.float32), d=5, sigmaColor=10.0, sigmaSpace=2.2)

    u_clean_2d = np.minimum(rem5_u, np.rint(smooth5).astype(np.int32))
    u_clean_2d = np.where(void_mask, 0, np.maximum(0, u_clean_2d))
    u6_2d = rem5_u - u_clean_2d  # Strictly >= 0!

    # Expand 2D achromatic layers to 3-channel RGB so exact vector sum holds across (R, G, B)!
    U_L3 = np.repeat(u3_2d[:, :, None], 3, axis=2)
    U_L4 = np.repeat(u4_2d[:, :, None], 3, axis=2)
    U_L5 = np.repeat(u5_2d[:, :, None], 3, axis=2)
    U_L6 = np.repeat(u6_2d[:, :, None], 3, axis=2)
    U_clean = np.repeat(u_clean_2d[:, :, None], 3, axis=2)

    # STRICT MATHEMATICAL IDENTITY VERIFICATION:
    U_reconstructed = U_clean + U_L1 + U_L2 + U_L3 + U_L4 + U_L5 + U_L6
    max_err = int(np.max(np.abs(U_reconstructed - U_raw)))
    assert max_err == 0, f"Additive conservation violated on {pid}: max_err={max_err}"

    # Save all lossless WebP layers to outputs/noise_layers/<safe_pid>/
    p_dir = LAYERS_ROOT / safe
    p_dir.mkdir(parents=True, exist_ok=True)

    save_lossless_webp(u_clean_2d.astype(np.uint8), p_dir / "clean.webp")
    save_lossless_webp(U_L1.astype(np.uint8), p_dir / "L1_border.webp")
    save_lossless_webp(U_L2.astype(np.uint8), p_dir / "L2_tarnish.webp")
    save_lossless_webp(u3_2d.astype(np.uint8), p_dir / "L3_pour_waves.webp")
    save_lossless_webp(u4_2d.astype(np.uint8), p_dir / "L4_annotations.webp")
    save_lossless_webp(u5_2d.astype(np.uint8), p_dir / "L5_defects.webp")
    save_lossless_webp(u6_2d.astype(np.uint8), p_dir / "L6_grain.webp")

    # Save RGBA void_mask.webp (transparent everywhere data exists, crisp red highlight where physical emulsion is missing/destroyed!)
    void_rgba = np.zeros((lh, lw, 4), dtype=np.uint8)
    if np.any(void_mask):
        void_vis = cv2.dilate(void_mask.astype(np.uint8), np.ones((3, 3), np.uint8)) > 0
        void_rgba[void_vis] = [255, 55, 70, 215]
    save_lossless_webp(void_rgba, p_dir / "void_mask.webp")

    # Also update high-contrast viewing image outputs/recovered_plates/<safe>_recovered.jpg WITHOUT any inpainting or baked mirror-flip!
    if np.any(u_clean_2d > 0):
        hi_v = float(np.percentile(u_clean_2d[u_clean_2d > 0], 99.7))
        disp_u8 = np.clip(np.power(np.clip(u_clean_2d.astype(np.float32) / max(10.0, hi_v), 0.0, 1.0), 0.82) * 255.0, 0, 255).astype(np.uint8)
    else:
        disp_u8 = u_clean_2d.astype(np.uint8)
    Image.fromarray(disp_u8).save(REC_DIR / f"{safe}_recovered.jpg", format="JPEG", quality=94, subsampling=0)

    # Layer energy shares (% of removed non-signal optical density sum)
    s1 = float(np.sum(U_L1)) / 3.0
    s2 = float(np.sum(U_L2)) / 3.0
    s3 = float(np.sum(u3_2d))
    s4 = float(np.sum(u4_2d))
    s5 = float(np.sum(u5_2d))
    s6 = float(np.sum(u6_2d))
    s_tot = max(1.0, s1 + s2 + s3 + s4 + s5 + s6)

    layer_meta = {
        "id": pid,
        "layer_width": lw,
        "layer_height": lh,
        "is_positive_plate": is_pos,
        "d_max_od": round(d_max, 4),
        "white_point_rgb": [round(float(x), 4) for x in w_pt],
        "max_additive_reconstruction_error_u8": max_err,
        "missing_void_pixel_pct": round(float(np.mean(void_mask[interior_mask]) * 100.0) if np.any(interior_mask) else 0.0, 4),
        "layer_share_pct": {
            "L1_border": round(100.0 * s1 / s_tot, 2),
            "L2_tarnish": round(100.0 * s2 / s_tot, 2),
            "L3_pour_waves": round(100.0 * s3 / s_tot, 2),
            "L4_annotations": round(100.0 * s4 / s_tot, 2),
            "L5_defects": round(100.0 * s5 / s_tot, 2),
            "L6_grain": round(100.0 * s6 / s_tot, 2),
        },
        "elapsed_s": round(time.time() - t0, 2),
    }
    (p_dir / "layer_meta.json").write_text(json.dumps(layer_meta, indent=2), encoding="utf-8")
    return layer_meta


def main():
    plates = json.loads(ALL_INDEX_PATH.read_text(encoding="utf-8"))
    print(f"Partitioning ALL {len(plates)} plates into exact, non-hallucinating, bit-conserving 7-layer WebP stacks...")
    t0 = time.time()

    metas = []
    with ProcessPoolExecutor(max_workers=8) as pool:
        futs = {pool.submit(partition_single_plate, r): r["id"] for r in plates}
        for idx, fut in enumerate(as_completed(futs), 1):
            m = fut.result()
            metas.append(m)
            if idx % 100 == 0 or idx == len(plates):
                print(
                    f"  Completed {idx}/{len(plates)} layer stacks (max_err={m['max_additive_reconstruction_error_u8']}, "
                    f"{time.time()-t0:.1f}s)"
                )

    metas.sort(key=lambda r: r["id"])
    max_all_err = max(m["max_additive_reconstruction_error_u8"] for m in metas)
    (LAYERS_ROOT / "all_788_layers_manifest.json").write_text(json.dumps(metas, indent=2), encoding="utf-8")
    print(f"\nVERIFIED! All {len(metas)}/788 7-layer lossless stacks exported! Global max reconstruction error = {max_all_err}/255 (EXACT!)")


if __name__ == "__main__":
    main()
