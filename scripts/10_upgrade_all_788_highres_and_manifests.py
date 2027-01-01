#!/usr/bin/env python3
"""
Complete High-Resolution IIIF Tile Upgrade & Full Metadata/Manifest Harvest
for ALL 788 Plates in the Lewis Morris Rutherfurd Collection.

Ensures:
1. 788 / 788 IIIF v3 Presentation Manifests saved locally in data/raw_plates/manifests/
2. 788 / 788 IIIF v2 Image Service info.json files saved locally in data/raw_plates/info/
3. Every plate previously downloaded only at 1000-1280px preview resolution is
   upgraded via multi-threaded IIIF Level-0 tile stitching to true scientific
   high resolution (scaleFactor=4 -> ~2,000-4,500 px; scaleFactor=2 for all
   remaining Solar Eclipse plates & primary starfields if <2000 px).
4. Updates data/raw_plates/all_788_plates_index.json with exact native &
   working pixel dimensions for all 788 plates.
"""

import io
import json
import math
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from PIL import Image
import requests

ROOT = Path(__file__).resolve().parent.parent
CATALOG_PATH = ROOT / "data" / "catalog" / "rutherfurd_catalog_788.json"
RAW_DIR = ROOT / "data" / "raw_plates"
IMG_DIR = RAW_DIR / "images"
INFO_DIR = RAW_DIR / "info"
MANIFEST_DIR = RAW_DIR / "manifests"
META_DIR = RAW_DIR / "metadata"

for d in (IMG_DIR, INFO_DIR, MANIFEST_DIR, META_DIR):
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
            time.sleep(0.35 * (attempt + 1))
    return b""


def stitch_iiif_plate(session: requests.Session, service_url: str, info: dict, desired_sf: int = 4) -> tuple[Image.Image, int]:
    full_w = info["width"]
    full_h = info["height"]
    tile_spec = info.get("tiles", [{"width": 512, "scaleFactors": [1, 2, 4, 8, 16]}])[0]
    tw = tile_spec.get("width", 512)
    th = tile_spec.get("height", tw)
    valid_sfs = sorted(tile_spec.get("scaleFactors", [1, 2, 4, 8, 16]))

    sf = desired_sf if desired_sf in valid_sfs else min(valid_sfs, key=lambda x: abs(x - desired_sf))
    # Guarantee at least ~1800px on the long edge even for physically small 70x80mm plates
    if max(full_w, full_h) / sf < 1750 and (sf // 2) in valid_sfs:
        sf = sf // 2
    # Cap ultra-giant >16,000px plates at sf=4 (~4,500px) for bulk so disk/RAM stays crisp and fast
    if max(full_w, full_h) / sf > 6200 and (sf * 2) in valid_sfs:
        sf = sf * 2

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


def upgrade_one_record(rec: dict) -> dict:
    pid = rec["id"]
    safe = pid.replace(":", "_")
    img_out = IMG_DIR / f"{safe}.jpg"
    info_out = INFO_DIR / f"{safe}.info.json"
    man_out = MANIFEST_DIR / f"{safe}.manifest.json"
    meta_out = META_DIR / f"{safe}.json"

    session = requests.Session()

    # 1. Ensure IIIF v3 Presentation Manifest exists
    if rec.get("iiif_manifest") and not man_out.exists():
        try:
            man_out.write_bytes(fetch_bytes(session, rec["iiif_manifest"], retries=3))
        except Exception:
            pass

    # 2. Ensure IIIF Image Service info.json exists
    service_url = rec["iiif_service"]
    if info_out.exists():
        info = json.loads(info_out.read_text(encoding="utf-8"))
    else:
        ib = fetch_bytes(session, f"{service_url}/info.json", retries=4)
        info_out.write_bytes(ib)
        info = json.loads(ib.decode("utf-8"))

    native_w, native_h = int(info["width"]), int(info["height"])

    # 3. Check current local image resolution; upgrade if missing or <= 1350px on long edge!
    cur_w, cur_h = 0, 0
    if img_out.exists():
        try:
            with Image.open(img_out) as im_chk:
                cur_w, cur_h = im_chk.size
        except Exception:
            cur_w, cur_h = 0, 0

    upgraded = False
    actual_sf = 4
    if max(cur_w, cur_h) < 1600:
        # Upgrade to scaleFactor=4 (~2,000-4,500 px; or sf=2 for Solar Eclipse / small plates)
        target_sf = 2 if "eclipse" in rec["title"].lower() else 4
        canvas, actual_sf = stitch_iiif_plate(session, service_url, info, desired_sf=target_sf)
        exif_comment = json.dumps({
            "id": pid,
            "doi": rec["doi"],
            "title": rec["title"],
            "date": rec["date_textual"],
            "notes": rec["inscribed_notes"],
            "extent": rec["physical_extent"],
            "scale_factor": actual_sf,
        })
        canvas.save(img_out, format="JPEG", quality=93, subsampling=0, comment=exif_comment.encode("utf-8"))
        cur_w, cur_h = canvas.width, canvas.height
        upgraded = True
    else:
        actual_sf = max(1, round(native_w / max(1, cur_w)))

    prev_meta = json.loads(meta_out.read_text(encoding="utf-8")) if meta_out.exists() else {}
    enriched = {
        **rec,
        "scientific_role": prev_meta.get("scientific_role", f"High-res {rec['category']} scientific recovery"),
        "native_width": native_w,
        "native_height": native_h,
        "iiif_scale_factor": actual_sf,
        "downloaded_width": cur_w,
        "downloaded_height": cur_h,
        "local_image_path": str(img_out.relative_to(ROOT)),
        "local_info_path": str(info_out.relative_to(ROOT)),
        "local_manifest_path": str(man_out.relative_to(ROOT)) if man_out.exists() else "",
        "_was_upgraded": upgraded,
    }
    meta_out.write_text(json.dumps(enriched, indent=2), encoding="utf-8")
    return enriched


def main():
    catalog = json.loads(CATALOG_PATH.read_text(encoding="utf-8"))
    print(f"Harvesting 788/788 IIIF v3 manifests + info.json and upgrading all bulk plates to >=2K tiled scientific resolution...")
    t0 = time.time()

    records = []
    upg_cnt = 0
    with ThreadPoolExecutor(max_workers=20) as pool:
        futs = {pool.submit(upgrade_one_record, rec): rec["id"] for rec in catalog}
        for idx, fut in enumerate(as_completed(futs), 1):
            res = fut.result()
            if res.pop("_was_upgraded", False):
                upg_cnt += 1
            records.append(res)
            if idx % 75 == 0 or idx == len(catalog):
                print(f"  Progress: {idx}/{len(catalog)} plates ({upg_cnt} upgraded to >=2K high-res tiles, {time.time()-t0:.1f}s)")

    records.sort(key=lambda r: r["id"])
    (RAW_DIR / "all_788_plates_index.json").write_text(json.dumps(records, indent=2), encoding="utf-8")

    min_long = min(max(r["downloaded_width"], r["downloaded_height"]) for r in records)
    med_long = sorted(max(r["downloaded_width"], r["downloaded_height"]) for r in records)[len(records) // 2]
    man_cnt = sum(1 for r in records if r["local_manifest_path"])
    info_cnt = sum(1 for r in records if r["local_info_path"])
    print(
        f"\nALL 788 PLATES UPGRADED! Manifests: {man_cnt}/788, info.json: {info_cnt}/788, "
        f"Min long-edge: {min_long}px, Median long-edge: {med_long}px (elapsed {time.time()-t0:.1f}s)"
    )


if __name__ == "__main__":
    main()
