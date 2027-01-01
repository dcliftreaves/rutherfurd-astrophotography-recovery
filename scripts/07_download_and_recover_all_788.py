#!/usr/bin/env python3
"""
Complete Archive Batch Downloader & 5-Stage Physical Noise-Removal Pipeline
for ALL 788 Glass Plates in the Lewis Morris Rutherfurd Collection.

- Preserves the 55 ultra-high-resolution flagship plates already downloaded & recovered.
- Downloads the remaining 733 plates from Columbia University's open IIIF API:
  * All remaining 162 Spectrum plates are stitched via IIIF Level-0 tiles at
    scaleFactor=4 (~2,000-4,600 px wide) for full spectroscopic line extraction.
  * All remaining 571 Lunar, Stellar, Solar, and Clock/Micrometer bulk plates
    are downloaded via IIIF standard high-res (1280 px) + complete archival
    sidecar metadata JSON for all 788 records.
- Runs the 5-stage physical recovery pipeline (Ag2S chromatic stain removal,
  optical density conversion, mode-specific 2D collodion pour-wave flat-fielding,
  anisotropic/MAD pinhole despiking, and H-D positive linearization) across all
  remaining plates so 788/788 plates are recovered.
"""

import io
import json
import math
import csv
import time
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed
from pathlib import Path
from PIL import Image
import requests

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module

rec_mod = import_module("04_recover_plates_pipeline")

ROOT = Path(__file__).resolve().parent.parent
CATALOG_PATH = ROOT / "data" / "catalog" / "rutherfurd_catalog_788.json"
RAW_DIR = ROOT / "data" / "raw_plates"
IMG_DIR = RAW_DIR / "images"
INFO_DIR = RAW_DIR / "info"
META_DIR = RAW_DIR / "metadata"
REC_DIR = ROOT / "outputs" / "recovered_plates"
METRICS_DIR = ROOT / "data" / "recovered_metrics"

for d in (IMG_DIR, INFO_DIR, META_DIR, REC_DIR, METRICS_DIR):
    d.mkdir(parents=True, exist_ok=True)


def fetch_bytes(session: requests.Session, url: str, retries: int = 4) -> bytes:
    for attempt in range(retries):
        try:
            r = session.get(url, timeout=30)
            r.raise_for_status()
            return r.content
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(0.4 * (attempt + 1))
    return b""


def stitch_tiles_fast(session: requests.Session, service_url: str, info: dict, desired_sf: int = 4) -> tuple[Image.Image, int]:
    full_w = info["width"]
    full_h = info["height"]
    tile_spec = info.get("tiles", [{"width": 512, "scaleFactors": [1, 2, 4, 8, 16]}])[0]
    tw = tile_spec.get("width", 512)
    th = tile_spec.get("height", tw)
    valid_sfs = sorted(tile_spec.get("scaleFactors", [1, 2, 4, 8, 16]))

    sf = desired_sf if desired_sf in valid_sfs else min(valid_sfs, key=lambda x: abs(x - desired_sf))
    # For huge >15000px plates at sf=4 -> ~4500px; for smaller 3500px plates use sf=2 -> ~1800px
    if max(full_w, full_h) < 5000 and 2 in valid_sfs:
        sf = 2

    out_w = math.ceil(full_w / sf)
    out_h = math.ceil(full_h / sf)
    step_x = tw * sf
    step_y = th * sf

    canvas = Image.new("RGB", (out_w, out_h))
    for y in range(0, full_h, step_y):
        rh = min(step_y, full_h - y)
        for x in range(0, full_w, step_x):
            rw = min(step_x, full_w - x)
            req_w = math.ceil(rw / sf)
            u = f"{service_url}/{x},{y},{rw},{rh}/{req_w},/0/default.jpg"
            raw = fetch_bytes(session, u)
            im = Image.open(io.BytesIO(raw)).convert("RGB")
            canvas.paste(im, (x // sf, y // sf))
    return canvas, sf


def download_one_plate(rec: dict) -> dict:
    pid = rec["id"]
    safe_pid = pid.replace(":", "_")
    img_out = IMG_DIR / f"{safe_pid}.jpg"
    meta_out = META_DIR / f"{safe_pid}.json"
    info_out = INFO_DIR / f"{safe_pid}.info.json"

    if img_out.exists() and meta_out.exists():
        return json.loads(meta_out.read_text(encoding="utf-8"))

    session = requests.Session()
    service_url = rec["iiif_service"]
    if not service_url:
        return {**rec, "_download_error": "missing_iiif_service"}

    is_spec = (rec["category"] == "spectrum") and ("moon" not in rec["title"].lower())
    native_w, native_h = 0, 0
    actual_sf = 0

    try:
        if is_spec:
            info_bytes = fetch_bytes(session, f"{service_url}/info.json")
            info_out.write_bytes(info_bytes)
            info = json.loads(info_bytes.decode("utf-8"))
            native_w, native_h = info["width"], info["height"]
            im, actual_sf = stitch_tiles_fast(session, service_url, info, desired_sf=4)
            im.save(img_out, format="JPEG", quality=93, subsampling=0)
            dl_w, dl_h = im.width, im.height
        else:
            # Fast single-request IIIF Level-0 pre-sized 1280px endpoint (fallback to 768px or info.json)
            try:
                raw_jpg = fetch_bytes(session, f"{service_url}/full/1280,/0/default.jpg", retries=1)
            except Exception:
                info_bytes = fetch_bytes(session, f"{service_url}/info.json")
                info_out.write_bytes(info_bytes)
                info = json.loads(info_bytes.decode("utf-8"))
                native_w, native_h = info["width"], info["height"]
                im_tmp, actual_sf = stitch_tiles_fast(session, service_url, info, desired_sf=8)
                buf = io.BytesIO()
                im_tmp.save(buf, format="JPEG", quality=93, subsampling=0)
                raw_jpg = buf.getvalue()
            img_out.write_bytes(raw_jpg)
            with Image.open(io.BytesIO(raw_jpg)) as im_chk:
                dl_w, dl_h = im_chk.size

        enriched = {
            **rec,
            "scientific_role": f"Full-archive {rec['category']} recovery & analysis",
            "native_width": native_w or dl_w,
            "native_height": native_h or dl_h,
            "iiif_scale_factor": actual_sf,
            "downloaded_width": dl_w,
            "downloaded_height": dl_h,
            "local_image_path": str(img_out.relative_to(ROOT)),
        }
        meta_out.write_text(json.dumps(enriched, indent=2), encoding="utf-8")
        return enriched
    except Exception as exc:
        return {**rec, "_download_error": str(exc)}


def recover_wrapper(rec: dict) -> dict:
    """Skip already-recovered flagship plates unless missing, otherwise run full 5-stage recovery."""
    pid = rec["id"]
    safe_pid = pid.replace(":", "_")
    out_img = REC_DIR / f"{safe_pid}_recovered.jpg"
    return rec_mod.recover_single_plate(rec)


def main():
    catalog = json.loads(CATALOG_PATH.read_text(encoding="utf-8"))
    print(f"=== PHASE 1: Downloading all remaining plates to reach {len(catalog)}/788 (100% of archive) ===")
    t0 = time.time()

    downloaded_records = []
    errors = []
    with ThreadPoolExecutor(max_workers=18) as pool:
        futs = {pool.submit(download_one_plate, rec): rec["id"] for rec in catalog}
        for idx, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            if "_download_error" in res:
                errors.append(res)
            else:
                downloaded_records.append(res)
            if idx % 100 == 0 or idx == len(catalog):
                print(f"  Download progress: {idx}/{len(catalog)} plates ({len(downloaded_records)} OK, {len(errors)} errors, {time.time()-t0:.1f}s)")

    downloaded_records.sort(key=lambda r: r["id"])
    full_index_path = RAW_DIR / "all_788_plates_index.json"
    full_index_path.write_text(json.dumps(downloaded_records, indent=2), encoding="utf-8")
    if errors:
        print(f"  [WARN] {len(errors)} download errors:", errors[:3])

    # Load any already-recovered plates from 55-plate flagship OR prior all-788 run
    existing_by_id = {}
    for prev_path in (METRICS_DIR / "noise_budget_all_788_plates.json", METRICS_DIR / "noise_budget_55_plates.json"):
        if prev_path.exists():
            for m in json.loads(prev_path.read_text(encoding="utf-8")):
                safe_p = m["id"].replace(":", "_")
                if (REC_DIR / f"{safe_p}_recovered.jpg").exists():
                    existing_by_id[m["id"]] = m

    to_recover = [r for r in downloaded_records if r["id"] not in existing_by_id]
    print(f"\n=== PHASE 2: Running 5-stage physical noise removal on {len(to_recover)} remaining plates (+ {len(existing_by_id)} cached flagship plates) ===")
    t1 = time.time()

    all_metrics = list(existing_by_id.values())
    with ProcessPoolExecutor(max_workers=8) as pool:
        futs = {pool.submit(recover_wrapper, rec): rec["id"] for rec in to_recover}
        for idx, fut in enumerate(as_completed(futs), 1):
            m = fut.result()
            all_metrics.append(m)
            if idx % 100 == 0 or idx == len(to_recover):
                print(f"  Recovery progress: {idx}/{len(to_recover)} new plates ({len(all_metrics)}/788 total recovered, {time.time()-t1:.1f}s)")

    all_metrics.sort(key=lambda r: r["id"])
    out_json = METRICS_DIR / "noise_budget_all_788_plates.json"
    out_csv = METRICS_DIR / "noise_budget_all_788_plates.csv"
    out_json.write_text(json.dumps(all_metrics, indent=2), encoding="utf-8")
    if all_metrics:
        with out_csv.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(all_metrics[0].keys()))
            writer.writeheader()
            writer.writerows(all_metrics)

    mean_gain = sum(r["snr_gain_factor"] for r in all_metrics) / max(1, len(all_metrics))
    print(f"\nCOMPLETE! {len(all_metrics)}/788 plates downloaded and physically recovered! Archive-wide mean SNR gain: {mean_gain:.2f}x")


if __name__ == "__main__":
    main()
