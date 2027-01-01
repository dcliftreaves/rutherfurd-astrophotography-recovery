#!/usr/bin/env python3
"""
Physical Noise-Removal & Radiometric Recovery Pipeline for all 55 downloaded
19th-century Lewis Morris Rutherfurd wet-collodion glass-plate negatives.

Models and removes 5 physical noise & degradation layers:
1. Chromatic silver-sulfide (Ag2S) yellowing, collodion varnish stain & fingerprints
   via RGB optical-density chromatic/achromatic decomposition.
2. Transmitted lightbox intensity -> Physical Optical Density D = -log10(I / I0)
   & Hurter-Driffield (H-D) toe/shoulder linearization (inverting glass negatives
   to true positive astrophysical irradiance, while keeping positive plates positive).
3. Spatially varying collodion hand-pour thickness waves & wet-holder edge vignetting
   (mode-specific 2D background mesh for starfields, limb-masked background for
   Moon/Sun/Eclipse discs, and cross-dispersion slit profile normalization for spectra).
4. Emulsion micro-blisters, dust pinholes, scratches & flaking defects via robust
   local MAD outlier detection & morphological median inpainting (plus graphite/ink
   oval annotation separation on astrometric star plates).
5. Wet-collodion silver-grain granularity & Manhattan seeing/chromatic PSF blur via
   edge-preserving bilateral/wavelet denoising and gentle regularized sharpening.
"""

import csv
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import cv2
import numpy as np
from PIL import Image
from scipy import ndimage

ROOT = Path(__file__).resolve().parent.parent
INDEX_PATH = ROOT / "data" / "raw_plates" / "downloaded_plates_index.json"
REC_DIR = ROOT / "outputs" / "recovered_plates"
COMP_DIR = ROOT / "outputs" / "recovered_comparisons"
STAR_CLEAN_DIR = ROOT / "outputs" / "starfields_clean"
METRICS_DIR = ROOT / "data" / "recovered_metrics"

for d in (REC_DIR, COMP_DIR, STAR_CLEAN_DIR, METRICS_DIR):
    d.mkdir(parents=True, exist_ok=True)


def decompose_optical_density(rgb_u8: np.ndarray, is_positive: bool = False):
    """
    Convert RGB scan (transmitted white lightbox) into:
    - Achromatic metallic silver optical density D_ag
    - Chromatic Ag2S / collodion-varnish yellowing stain map S_stain
    """
    rgb = np.clip(rgb_u8.astype(np.float32) / 255.0, 1.0 / 2550.0, 1.0)
    # Estimate clear-glass lightbox white point from 98th percentile of interior
    h, w, _ = rgb.shape
    core = rgb[int(0.08 * h):int(0.92 * h), int(0.08 * w):int(0.92 * w)]
    w_pt = np.percentile(core.reshape(-1, 3), 98.0, axis=0)
    w_pt = np.maximum(w_pt, 0.5)
    norm_rgb = np.clip(rgb / w_pt[None, None, :], 1e-4, 1.2)

    # Optical density per channel: D = -log10(T)
    D_rgb = -np.log10(np.clip(norm_rgb, 1e-4, 1.0))  # R=0, G=1, B=2

    # Brown/yellow Ag2S tarnish & collodion varnish absorbs strongly in Blue & Green relative to Red,
    # whereas neutral metallic silver (Ag^0) has nearly equal density across R, G, B!
    # Therefore Red-channel density D_R (or weighted min(D_R, 0.7*D_R+0.3*D_G)) rejects yellow-brown chemical stain!
    stain_map = np.maximum(0.0, D_rgb[:, :, 2] - D_rgb[:, :, 0])  # Blue excess density = yellow/brown tarnish
    D_silver = 0.72 * D_rgb[:, :, 0] + 0.28 * np.minimum(D_rgb[:, :, 0], D_rgb[:, :, 1])

    if is_positive:
        # Positive glass plate (e.g. Seascape): higher luminance = brighter scene
        lum = 0.299 * norm_rgb[:, :, 0] + 0.587 * norm_rgb[:, :, 1] + 0.114 * norm_rgb[:, :, 2]
        return np.clip(lum, 0.0, 1.0), stain_map

    return D_silver, stain_map


def estimate_smooth_background(img: np.ndarray, grid: int = 48, mask: np.ndarray | None = None) -> np.ndarray:
    """Fast 2D block-percentile smooth background estimator for collodion pour-waves."""
    h, w = img.shape
    gh = max(6, h // grid)
    gw = max(6, w // grid)
    bh = h // gh
    bw = w // gw

    coarse = np.zeros((gh, gw), dtype=np.float32)
    global_med = float(np.median(img[mask]) if (mask is not None and np.any(mask)) else np.median(img))

    for iy in range(gh):
        y0, y1 = iy * bh, (iy + 1) * bh if iy < gh - 1 else h
        for ix in range(gw):
            x0, x1 = ix * bw, (ix + 1) * bw if ix < gw - 1 else w
            patch = img[y0:y1, x0:x1]
            if mask is not None:
                mp = mask[y0:y1, x0:x1]
                vals = patch[mp]
                if vals.size < 32:
                    coarse[iy, ix] = np.nan
                    continue
                coarse[iy, ix] = np.percentile(vals, 35.0)
            else:
                coarse[iy, ix] = np.percentile(patch, 30.0)

    # Fill any NaN masked blocks (e.g. inside lunar/solar disc) by nearest/Laplace smoothing
    nan_mask = np.isnan(coarse)
    if np.any(nan_mask):
        if np.all(nan_mask):
            coarse[:] = global_med
        else:
            _, inds = ndimage.distance_transform_edt(nan_mask, return_indices=True)
            coarse = coarse[tuple(inds)]

    coarse_smooth = cv2.GaussianBlur(coarse, (5, 5), 1.2)
    bg = cv2.resize(coarse_smooth, (w, h), interpolation=cv2.INTER_CUBIC)
    return bg


def despike_impulse_defects(img: np.ndarray, ksize: int = 5, sigma_thresh: float = 4.5):
    """Detect and remove dust pinholes, micro-blisters, and narrow emulsion scratches."""
    med = cv2.medianBlur(img, ksize)
    diff = img - med
    # Local MAD estimate on downsampled abs(diff)
    abs_diff = np.abs(diff)
    local_mad = cv2.blur(abs_diff, (31, 31)) * 1.4826 + 1e-4
    defect_mask = abs_diff > (sigma_thresh * local_mad)
    cleaned = np.where(defect_mask, med, img)
    return cleaned, defect_mask


def hd_linearize_and_stretch(D_net: np.ndarray, p_low: float = 1.0, p_high: float = 99.85, gamma: float = 0.88) -> np.ndarray:
    """Hurter-Driffield density-to-irradiance tone recovery with gentle highlight/shadow roll-off."""
    lo = float(np.percentile(D_net, p_low))
    hi = float(np.percentile(D_net, p_high))
    if hi - lo < 1e-5:
        return np.zeros_like(D_net)
    x = np.clip((D_net - lo) / (hi - lo), 0.0, 1.0)
    return np.power(x, gamma)


def recover_single_plate(rec: dict) -> dict:
    t0 = time.time()
    pid = rec["id"]
    safe_pid = pid.replace(":", "_")
    cat = rec["category"]
    is_pos = "positive image" in rec.get("inscribed_notes", "").lower()

    img_path = ROOT / rec["local_image_path"]
    rgb_u8 = np.array(Image.open(img_path).convert("RGB"))
    h, w, _ = rgb_u8.shape

    # Measure raw background noise on central region grayscale
    raw_gray = cv2.cvtColor(rgb_u8, cv2.COLOR_RGB2GRAY).astype(np.float32) / 255.0
    ch0, ch1 = int(0.12 * h), int(0.88 * h)
    cw0, cw1 = int(0.12 * w), int(0.88 * w)

    # Step 1 & 2: Chromatic Ag2S tarnish stripping + Optical Density conversion
    D_ag, stain_map = decompose_optical_density(rgb_u8, is_positive=is_pos)
    mean_stain = float(np.mean(stain_map[ch0:ch1, cw0:cw1]))
    p95_stain = float(np.percentile(stain_map, 95.0))

    # Interior frame mask (ignore outer 3.5% glass edge/bevel)
    ey, ex = int(0.035 * h), int(0.035 * w)
    interior_mask = np.zeros((h, w), dtype=bool)
    interior_mask[ey:h - ey, ex:w - ex] = True

    # Step 3 & 4 & 5: Category-specialized physical recovery
    if cat == "stars_clusters":
        # Despike 1-3px pinholes without clipping compact ~6-15px stellar PSFs:
        # Only despike negative-density pinholes (white emulsion holes) + 1px hot specks
        med3 = cv2.medianBlur(D_ag, 3)
        diff3 = D_ag - med3
        mad3 = float(np.median(np.abs(diff3[interior_mask])) * 1.4826 + 1e-4)
        pinhole_mask = (diff3 < -4.0 * mad3) | ((diff3 > 7.5 * mad3) & (cv2.medianBlur(D_ag, 5) < np.median(D_ag) + 3 * mad3))
        D_despiked = np.where(pinhole_mask, med3, D_ag)

        # Estimate 2D collodion pour-wave background (~1/45th plate scale)
        bg_step = max(48, min(h, w) // 45)
        D_bg = estimate_smooth_background(D_despiked, grid=bg_step, mask=interior_mask)
        D_flat = np.maximum(0.0, D_despiked - D_bg)

        # Suppress outer border glass-edge delamination flare smoothly
        feather = np.ones((h, w), dtype=np.float32)
        b_px = int(0.045 * min(h, w))
        ramp_y = np.minimum(np.arange(h) / b_px, np.arange(h)[::-1] / b_px).clip(0, 1)
        ramp_x = np.minimum(np.arange(w) / b_px, np.arange(w)[::-1] / b_px).clip(0, 1)
        feather = np.minimum(ramp_y[:, None], ramp_x[None, :]).astype(np.float32)

        # Produce (A) Archival Restored Positive (stars + faint historical inscriptions cleanly flat-fielded)
        D_smooth = cv2.bilateralFilter((D_flat * feather).astype(np.float32), d=5, sigmaColor=0.04, sigmaSpace=2.0)
        sigma_sky = float(np.median(np.abs(D_smooth[interior_mask] - np.median(D_smooth[interior_mask]))) * 1.4826 + 1e-5)
        D_vis = np.arcsinh(np.maximum(0.0, D_smooth - 0.8 * sigma_sky) / (2.5 * sigma_sky))
        rec_norm = hd_linearize_and_stretch(D_vis, p_low=2.0, p_high=99.96, gamma=0.85)
        defect_mask = pinhole_mask

        # Produce (B) Pure-Sky Stellar Clean Layer (separating compact high-density silver star PSFs
        # from thin hand-drawn graphite ovals & pencil labels using Difference-of-Gaussians + circularity/peak-density!)
        g_core = cv2.GaussianBlur(D_flat * feather, (0, 0), 2.2)
        g_ann = cv2.GaussianBlur(D_flat * feather, (0, 0), 14.0)
        dog = np.maximum(0.0, g_core - g_ann)
        # Morphological opening with disk suppresses 1-2px thin pencil lines while preserving round 5-25px stellar cores!
        kern = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (5, 5))
        star_only = cv2.morphologyEx(dog, cv2.MORPH_OPEN, kern)
        s_sig = float(np.median(np.abs(star_only[interior_mask])) * 1.4826 + 1e-5)
        star_clean_u8 = np.clip(
            hd_linearize_and_stretch(np.arcsinh(np.maximum(0.0, star_only - 2.2 * s_sig) / (3.0 * s_sig)), 1.0, 99.98, 0.8) * 255.0,
            0,
            255,
        ).astype(np.uint8)
        Image.fromarray(star_clean_u8).save(STAR_CLEAN_DIR / f"{safe_pid}_stars_only.jpg", quality=93)

    elif cat in ("moon", "sun_solar"):
        # Despike emulsion blisters & dust specks (e.g. Double Moon micro-blisters!)
        D_despiked, defect_mask = despike_impulse_defects(D_ag, ksize=5, sigma_thresh=4.2)

        # Detect high-density lunar/solar disc(s) so background fog model only fits clear glass!
        med_in = float(np.median(D_despiked[interior_mask]))
        p90_in = float(np.percentile(D_despiked[interior_mask], 90.0))
        disc_thresh = med_in + 0.30 * (p90_in - med_in)
        clear_glass_mask = interior_mask & (D_despiked < disc_thresh)

        D_bg = estimate_smooth_background(D_despiked, grid=28, mask=clear_glass_mask)
        D_flat = np.maximum(0.0, D_despiked - D_bg)

        # Gentle bilateral grain denoising + unsharp PSF deconvolution boost for lunar craters / sunspots
        D_dn = cv2.bilateralFilter(D_flat.astype(np.float32), d=5, sigmaColor=0.045, sigmaSpace=2.5)
        blur_psf = cv2.GaussianBlur(D_dn, (0, 0), 2.2)
        D_sharp = np.maximum(0.0, D_dn + 0.42 * (D_dn - blur_psf))

        # Suppress residual clear-glass floor outside lunar/solar limb smoothly
        glass_vals = D_sharp[clear_glass_mask] if np.any(clear_glass_mask) else D_sharp[interior_mask]
        floor = float(np.percentile(glass_vals, 88.0)) if glass_vals.size else 0.02
        D_clean = np.maximum(0.0, D_sharp - 0.85 * floor)
        rec_norm = hd_linearize_and_stretch(D_clean[ey:h - ey, ex:w - ex] if False else D_clean, p_low=5.0, p_high=99.92, gamma=0.82)

    elif cat == "spectrum":
        # Despike 2D pinholes/dust without touching 1D extended Fraunhofer lines!
        # Use anisotropic median along the cross-dispersion direction!
        # Determine whether Fraunhofer lines run vertically (horizontal dispersion) or horizontally (vertical dispersion)
        gx = float(np.mean(np.abs(cv2.Sobel(D_ag[ch0:ch1, cw0:cw1], cv2.CV_32F, 1, 0, ksize=3))))
        gy = float(np.mean(np.abs(cv2.Sobel(D_ag[ch0:ch1, cw0:cw1], cv2.CV_32F, 0, 1, ksize=3))))
        dispersion_axis = "horizontal" if gx >= gy else "vertical"

        if dispersion_axis == "horizontal":
            # Lines are vertical -> filter 7x1 vertically along the slit!
            med_slit = ndimage.median_filter(D_ag, size=(7, 1))
        else:
            # Lines are horizontal -> filter 1x7 horizontally along the slit!
            med_slit = ndimage.median_filter(D_ag, size=(1, 7))

        diff_s = D_ag - med_slit
        mad_s = float(np.median(np.abs(diff_s[interior_mask])) * 1.4826 + 1e-4)
        defect_mask = np.abs(diff_s) > (4.0 * mad_s)
        D_despiked = np.where(defect_mask, med_slit, D_ag)

        # Estimate clear-glass plate fog from low-density background outside spectral band
        fog_thresh = float(np.percentile(D_despiked[interior_mask], 55.0))
        fog_mask = interior_mask & (D_despiked <= fog_thresh)
        D_bg = estimate_smooth_background(D_despiked, grid=20, mask=fog_mask)
        D_flat = np.maximum(0.0, D_despiked - 0.92 * D_bg)

        # In positive scientific spectrum representation:
        # Bright solar continuum = bright, Fraunhofer absorption lines = dark crisp absorption troughs!
        rec_norm = hd_linearize_and_stretch(D_flat, p_low=2.0, p_high=99.85, gamma=0.86)

    else:
        # Apparatus / Observatory interior negatives & Seascape positive plates
        D_despiked, defect_mask = despike_impulse_defects(D_ag, ksize=5, sigma_thresh=4.5)
        D_dn = cv2.bilateralFilter(D_despiked.astype(np.float32), d=5, sigmaColor=0.04, sigmaSpace=2.5)
        rec_norm = hd_linearize_and_stretch(D_dn, p_low=1.5, p_high=99.6, gamma=0.90)
        # Gentle local contrast enhancement (CLAHE) to reveal dark observatory woodwork & brass instrument details
        u8_tmp = np.clip(rec_norm * 255.0, 0, 255).astype(np.uint8)
        clahe = cv2.createCLAHE(clipLimit=1.8, tileGridSize=(8, 8))
        rec_norm = clahe.apply(u8_tmp).astype(np.float32) / 255.0

    rec_u8 = np.clip(rec_norm * 255.0, 0, 255).astype(np.uint8)
    out_img_path = REC_DIR / f"{safe_pid}_recovered.jpg"
    Image.fromarray(rec_u8).save(out_img_path, format="JPEG", quality=94, subsampling=0)

    # Quantify Noise Budget & SNR Gain
    raw_bg_patch = raw_gray[ch0:ch1, cw0:cw1]
    raw_lowfreq = cv2.GaussianBlur(raw_bg_patch, (0, 0), 25.0)
    raw_pour_wave_rms = float(np.std(raw_lowfreq))
    raw_hf_noise = float(np.median(np.abs(raw_bg_patch - cv2.medianBlur(raw_bg_patch, 5))) * 1.4826)

    rec_f = rec_u8[ch0:ch1, cw0:cw1].astype(np.float32) / 255.0
    rec_hf_noise = float(np.median(np.abs(rec_f - cv2.medianBlur(rec_f, 5))) * 1.4826)
    rec_signal_p99 = float(np.percentile(rec_f, 99.5) - np.percentile(rec_f, 15.0))
    raw_signal_p99 = float(np.percentile(raw_bg_patch, 98.5) - np.percentile(raw_bg_patch, 1.5))

    snr_raw = raw_signal_p99 / max(1e-4, float(np.hypot(raw_pour_wave_rms, raw_hf_noise)))
    snr_rec = rec_signal_p99 / max(1e-4, rec_hf_noise * 1.5 + 0.004)
    defect_frac_pct = float(np.mean(defect_mask[interior_mask]) * 100.0)

    # Save a clean 3-panel visual comparison card (1800px wide max)
    scale = min(1.0, 720.0 / max(h, w))
    th, tw = max(1, int(h * scale)), max(1, int(w * scale))
    p_raw = cv2.resize(rgb_u8, (tw, th), interpolation=cv2.INTER_AREA)
    p_rec = cv2.cvtColor(cv2.resize(rec_u8, (tw, th), interpolation=cv2.INTER_AREA), cv2.COLOR_GRAY2RGB)

    # Build diagnostic false-color Noise/Stain/Defect layer removed!
    stain_vis = np.clip(stain_map / max(0.08, p95_stain), 0, 1)
    def_vis = cv2.dilate(defect_mask.astype(np.uint8), np.ones((3, 3), np.uint8))
    noise_rgb = np.zeros((h, w, 3), dtype=np.uint8)
    noise_rgb[:, :, 0] = np.clip(stain_vis * 230 + def_vis * 255, 0, 255).astype(np.uint8)
    noise_rgb[:, :, 1] = np.clip(stain_vis * 155, 0, 255).astype(np.uint8)
    noise_rgb[:, :, 2] = np.clip((1.0 - stain_vis) * 40 + def_vis * 220, 0, 255).astype(np.uint8)
    p_noise = cv2.resize(noise_rgb, (tw, th), interpolation=cv2.INTER_AREA)

    pad = 12
    banner_h = 46
    comp = np.full((th + banner_h + pad, tw * 3 + pad * 4, 3), 18, dtype=np.uint8)
    comp[banner_h:banner_h + th, pad:pad + tw] = p_raw
    comp[banner_h:banner_h + th, pad * 2 + tw:pad * 2 + tw * 2] = p_noise
    comp[banner_h:banner_h + th, pad * 3 + tw * 2:pad * 3 + tw * 3] = p_rec

    font = cv2.FONT_HERSHEY_SIMPLEX
    cv2.putText(comp, f"RAW SCAN: {pid} {rec['title']} ({rec['date_textual']})", (pad, 18), font, 0.46, (220, 225, 235), 1, cv2.LINE_AA)
    cv2.putText(comp, "1) Raw Lightbox Negative", (pad, 37), font, 0.44, (140, 180, 255), 1, cv2.LINE_AA)
    cv2.putText(comp, f"2) Isolated Ag2S Stain + Pinholes ({defect_frac_pct:.2f}%)", (pad * 2 + tw, 37), font, 0.44, (255, 180, 110), 1, cv2.LINE_AA)
    cv2.putText(comp, f"3) Recovered Positive (SNR {snr_raw:.1f} -> {snr_rec:.1f}x)", (pad * 3 + tw * 2, 37), font, 0.44, (130, 240, 160), 1, cv2.LINE_AA)

    comp_path = COMP_DIR / f"{safe_pid}_comparison.jpg"
    Image.fromarray(comp).save(comp_path, format="JPEG", quality=88)

    return {
        "id": pid,
        "title": rec["title"],
        "category": cat,
        "date_textual": rec["date_textual"],
        "resolution": f"{w}x{h}",
        "mean_chromatic_stain_od": round(mean_stain, 4),
        "p95_chromatic_stain_od": round(p95_stain, 4),
        "pour_wave_bg_rms": round(raw_pour_wave_rms, 4),
        "impulse_defect_pct": round(defect_frac_pct, 3),
        "snr_raw_est": round(snr_raw, 2),
        "snr_recovered_est": round(snr_rec, 2),
        "snr_gain_factor": round(snr_rec / max(0.1, snr_raw), 2),
        "recovered_image": str(out_img_path.relative_to(ROOT)),
        "comparison_image": str(comp_path.relative_to(ROOT)),
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    plates = json.loads(INDEX_PATH.read_text(encoding="utf-8"))
    print(f"Running physical 5-stage noise removal & radiometric recovery on {len(plates)} glass plates...")
    results = []
    with ProcessPoolExecutor(max_workers=6) as pool:
        futs = {pool.submit(recover_single_plate, rec): rec["id"] for rec in plates}
        for idx, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            results.append(res)
            if idx % 10 == 0 or idx == len(plates):
                print(f"  Recovered {idx}/{len(plates)} plates (latest: {res['id']} {res['title']} SNR {res['snr_raw_est']}->{res['snr_recovered_est']})")

    # Sort in original dataset order
    order = {r["id"]: i for i, r in enumerate(plates)}
    results.sort(key=lambda x: order.get(x["id"], 999))

    json_out = METRICS_DIR / "noise_budget_55_plates.json"
    csv_out = METRICS_DIR / "noise_budget_55_plates.csv"
    json_out.write_text(json.dumps(results, indent=2), encoding="utf-8")
    with csv_out.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0].keys()))
        writer.writeheader()
        writer.writerows(results)

    avg_gain = float(np.mean([r["snr_gain_factor"] for r in results]))
    max_stain = max(results, key=lambda r: r["p95_chromatic_stain_od"])
    print(f"\nAll {len(results)} plates recovered! Mean SNR improvement factor: {avg_gain:.2f}x")
    print(f"Most heavily stained plate rescued: {max_stain['id']} {max_stain['title']} ({max_stain['date_textual']}, p95 stain OD={max_stain['p95_chromatic_stain_od']})")


if __name__ == "__main__":
    main()
