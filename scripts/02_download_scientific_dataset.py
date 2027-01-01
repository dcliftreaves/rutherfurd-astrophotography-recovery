#!/usr/bin/env python3
"""
Download the comprehensive 55-plate scientific & historical dataset from
Columbia University's open IIIF v2/v3 endpoints (triclops.library.columbia.edu
and dlc.library.columbia.edu), stitching IIIF Level-0 tiles seamlessly to
achieve full/maximum scientific resolution for spectra, astrometry, and
apparatus plates and ~2000+ px resolution for bulk plates, alongside complete
IIIF manifests, image service info.json, and rich sidecar metadata.
"""

import io
import json
import math
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from PIL import Image, PngImagePlugin
import requests

ROOT = Path(__file__).resolve().parent.parent
CATALOG_PATH = ROOT / "data" / "catalog" / "rutherfurd_catalog_788.json"
RAW_DIR = ROOT / "data" / "raw_plates"
IMG_DIR = RAW_DIR / "images"
MANIFEST_DIR = RAW_DIR / "manifests"
INFO_DIR = RAW_DIR / "info"
META_DIR = RAW_DIR / "metadata"

for d in (IMG_DIR, MANIFEST_DIR, INFO_DIR, META_DIR):
    d.mkdir(parents=True, exist_ok=True)

# Curated 55-plate dataset: (cul_id, target_scale_factor, scientific_role)
# scaleFactor=1 -> native ~8300-11000 px; scaleFactor=2 -> ~4150-5500 px; scaleFactor=4 -> ~2075-2750 px
SELECTED_PLATES = [
    # --- 1. SOLAR & STELLAR SPECTRA (16 plates across all major spectral boxes) ---
    ("cul:98sf7m0mbt", 1, "Spectrum overview labeled H / F / b / D (full visible-UV anchor plate, Box RBML 5)"),
    ("cul:r4xgxd2d8z", 1, "Spectrum overview hand-labeled Purple / Blue / F (Green) / b / E / D (wavelength calibration Rosetta Stone, Box RBML 5)"),
    ("cul:00000006wq", 2, "High-dispersion Solar Spectrum around Fraunhofer F (H-beta 486.1 nm) with measurement marks (Box No 45 / RBML 25)"),
    ("cul:qv9s4mwfjh", 2, "High-dispersion Solar Spectrum labeled '12x / F' (12x magnification H-beta region, Box No 45 / RBML 25)"),
    ("cul:dv41ns20kr", 2, "High-dispersion Solar Spectrum labeled 'G / 3x' (CH/Fe I G-band 430.8 nm, Box No 45 / RBML 25)"),
    ("cul:g4f4qrfs2g", 2, "Blue-violet Solar Spectrum spanning Fraunhofer H (396.8 nm) to G (430.8 nm) (Solar Spectrum box)"),
    ("cul:6djh9w13rd", 2, "Solar Spectrum centered on Fraunhofer G band ('G / 3')"),
    ("cul:vmcvdncsnd", 2, "High-dispersion Spectrum labeled 'E / 15 x' (Fe I / Ca I 527.0 nm, Spectra Negatives Covered RBML 12)"),
    ("cul:02v6wwq6h4", 2, "Covered Spectrum negative '12 / p' with ruling measurement marks (RBML 12)"),
    ("cul:63xsj3v57q", 2, "Solar Spectrum No 80 ('No 7 [measurement marks] 10 11 12 13', 108x140mm, RBML 23)"),
    ("cul:rfj6q57bk8", 2, "Solar Spectrum No 80 ('No 1 / No 2 / F / +', 108x140mm, RBML 23)"),
    ("cul:n5tb2rbwwj", 2, "Solar Spectrum No 79 ('F / red / [measurement marks]', 108x140mm, RBML 37)"),
    ("cul:sxksn033dj", 2, "Solar Spectrum No 78 ('G / [measurement marks]', RBML 26)"),
    ("cul:p5hqbzkr2h", 2, "Spectra No 75 ('G', RBML 08)"),
    ("cul:1g1jwstzgx", 2, "Solar Spectrum No 34 ('2', 107x138mm, RBML 6)"),
    ("cul:47d7wm3gn9", 2, "Large-format 165x215mm Solar Spectrum No 91 ('R / v / 1', diffraction grating era, RBML 30)"),

    # --- 2. ASTROMETRIC STAR CLUSTERS, PROPER MOTION, PARALLAX & BINARIES (15 plates) ---
    ("cul:b2rbnzsgck", 2, "Pleiades (M45) astrometric plate, March 10, 1866, 4m exp, ST 6:27:45-6:32:26, Bar 30.295, Ther 34F"),
    ("cul:8w9ghx3ph7", 2, "Pleiades (M45) astrometric plate, Feb 26, 1866, 7:21 PM, 40s exp, Bar 30.74, Ther 28F"),
    ("cul:4xgxd25c0q", 4, "Pleiades (M45) early plate, Nov 15, 1865, ~10 PM, 3m exp"),
    ("cul:qnk98sfgkb", 4, "Pleiades 1866 plate fractured in 1984 Sky & Telescope shipment (glass fracture & conservation study)"),
    ("cul:bzkh189b1g", 4, "Pleiades Sept 27, 1900 Columbia plate (J.T. Monell) for internal 34-yr + 160-yr Gaia baseline"),
    ("cul:9ghx3ffkfm", 2, "61 Cygni No. 1, Nov 9, 1871 (measured Sept 1874 in Columbia Observatory monograph)"),
    ("cul:c2fqz619fk", 2, "61 Cygni No. 12, Nov 22, 1873 (winter parallax epoch; Bar 30.392, Att 38F, Ext 37F, Tele 40F, F 7.8)"),
    ("cul:4qrfj6qd69", 2, "61 Cygni No. 19, June 13, 1874 (summer parallax epoch; Bar 30.300, Att 59F)"),
    ("cul:1jwstqjxxd", 2, "Praesepe / Beehive Cluster (M44), March 10, 1866, ST 9:08:24-9:13:11, 4m exp, Bar 30.295, Ther 34F"),
    ("cul:b5mkkwhfzd", 4, "Praesepe (M44), April 3, 1867, 5m exp, albumen focus adjusted on Castor, Bar 30.275, Ther 51F"),
    ("cul:j3tx95xf7w", 2, "Gamma Andromedae (Almach binary/triple), Nov 29, 1859, 60s exp (earliest stellar era)"),
    ("cul:1vhhmgqwcf", 2, "Castor (Alpha Geminorum visual binary), Feb 17, 1866, 11:40 PM, 2s exp, Ther 28F, Bar 30.55"),
    ("cul:2bvq83bt7k", 4, "Epsilon Lyrae ('Double Double'), Aug 7, 1865, 20s exp"),
    ("cul:2jm63xsrzk", 4, "Sirius (Alpha Canis Majoris), March 5, 1866"),
    ("cul:08kprr55hh", 4, "Procyon Clouds, March 10, 1866 (same night as Praesepe/Pleiades; Manhattan cloud extinction plate)"),

    # --- 3. LUNAR EVOLUTION & STEREOSCOPIC DOUBLE-MOON PLATES (10 plates) ---
    ("cul:2rbnzs7r0j", 2, "Earliest dated Moon plate, March 9, 1858, 35s exp (uncorrected 11.25-in visual Fitz refractor)"),
    ("cul:3xsj3txj65", 4, "Waxing Crescent/Quarter Moon, March 10, 1859, 25s exp"),
    ("cul:v9s4mw6v9p", 4, "Waxing Gibbous Moon, March 15, 1859, 8s exp"),
    ("cul:2ngf1vhrj8", 2, "Moon, July 26, 1866, 1s exp (11.25-in photographic objective)"),
    ("cul:hqbzkh1hbn", 2, "Moon, Oct 30, 1868, '10 in 3/4 S' (13-in Rutherfurd objective stopped to 10-in, 0.75s exp!)"),
    ("cul:2547d7wv2f", 4, "Moon, Dec 31, 1873, 9:25 PM"),
    ("cul:fbg79cnx49", 4, "Moon, April 6, 1876, 10:08 PM"),
    ("cul:xwdbrv1dd5", 2, "Double Moon stereoscopic/orientation pair #1, Feb 21, 1877, 9:00 PM"),
    ("cul:cc2fqz6846", 4, "Double Moon stereoscopic/orientation pair #2, Feb 21, 1877, 9:30 PM"),
    ("cul:3bk3j9kn3j", 4, "Double Moon, Aug 4, 1876, 12:05 AM"),

    # --- 4. SOLAR PHOTOSPHERE & 1860 SOLAR ECLIPSE SEQUENCE (8 plates) ---
    ("cul:mcvdnck1z4", 2, "Solar Eclipse No. 1 (cataloged May 11, 1860; testing vs July 18, 1860 NYC eclipse ephemeris!)"),
    ("cul:q2bvq83kf5", 4, "Solar Eclipse No. 4 (cataloged May 11, 1860 sequence)"),
    ("cul:4mw6m90dkt", 4, "Solar Eclipse No. 7 (cataloged May 11, 1860 sequence)"),
    ("cul:2v6wwpzqhx", 2, "Solar Eclipse No. 10 (cataloged May 11, 1860 sequence)"),
    ("cul:msbcc2fzzk", 2, "Sun / Eclipse date check, July 17, 1860 (astronomical date of July 18, 1860 eclipse?), '2 20'"),
    ("cul:tb2rbp018k", 4, "Solar disc & sunspots, May 29, 1860, 12:18:30"),
    ("cul:02v6wwq6h8", 2, "Solar disc & sunspots, Feb 3, 1866, noon, Ther 26F, Bar 29.8 inHg"),
    ("cul:b8gtht7ffm", 4, "Solar disc, Aug 1871"),

    # --- 5. RUTHERFURD'S OBSERVATORY, APPARATUS, MICROMETER & TERRESTRIAL BASELINE (6 plates) ---
    ("cul:0vt4b8h2d5", 2, "Rutherfurd Apparatus / Instrument photograph #1 (RBML 27)"),
    ("cul:dbrv15f31x", 2, "Rutherfurd Apparatus / Instrument photograph #2 (RBML 27)"),
    ("cul:pc866t1q0d", 2, "Rutherfurd Apparatus / Instrument photograph #3 (RBML 27)"),
    ("cul:w6m905qpnv", 2, "Rutherfurd Apparatus / Instrument photograph #4 (RBML 27)"),
    ("cul:4xgxd25c0n", 4, "Measured Micrometer Reference Plate No. 9, May 22, 1866 (RBML 27)"),
    ("cul:7wm37pvv8b", 4, "Terrestrial Seascape positive glass plate (Sea views No 54, RBML 3)"),
]


def fetch_bytes(session: requests.Session, url: str, retries: int = 3) -> bytes:
    for attempt in range(retries):
        try:
            r = session.get(url, timeout=30)
            r.raise_for_status()
            return r.content
        except Exception as exc:
            if attempt == retries - 1:
                raise
            time.sleep(0.5 * (attempt + 1))
    return b""


def stitch_iiif_level0(service_url: str, info: dict, desired_sf: int) -> tuple[Image.Image, int]:
    """
    Download and stitch an image at exact IIIF Level-0 tile coordinates as
    declared in info.json ('tiles': [{'width': 512, 'scaleFactors': [1,2,4,...]}]).
    """
    full_w = info["width"]
    full_h = info["height"]
    tile_spec = info.get("tiles", [{"width": 512, "scaleFactors": [1, 2, 4, 8, 16]}])[0]
    tw = tile_spec.get("width", 512)
    th = tile_spec.get("height", tw)
    valid_sfs = sorted(tile_spec.get("scaleFactors", [1, 2, 4, 8, 16]))

    # Cap gigantic >10,500px plates at sf=2 unless sf=1 is <9500px so memory stays clean
    sf = desired_sf
    if sf not in valid_sfs:
        sf = min(valid_sfs, key=lambda x: abs(x - desired_sf))
    if sf == 1 and max(full_w, full_h) > 9500:
        sf = 2

    out_w = math.ceil(full_w / sf)
    out_h = math.ceil(full_h / sf)
    region_step_x = tw * sf
    region_step_y = th * sf

    tasks = []
    for y in range(0, full_h, region_step_y):
        rh = min(region_step_y, full_h - y)
        req_w_for_row = None
        for x in range(0, full_w, region_step_x):
            rw = min(region_step_x, full_w - x)
            req_w = math.ceil(rw / sf)
            tile_url = f"{service_url}/{x},{y},{rw},{rh}/{req_w},/0/default.jpg"
            paste_x = x // sf
            paste_y = y // sf
            tasks.append((paste_x, paste_y, tile_url))

    canvas = Image.new("RGB", (out_w, out_h))
    session = requests.Session()

    def grab(t):
        px, py, u = t
        raw = fetch_bytes(session, u)
        im = Image.open(io.BytesIO(raw)).convert("RGB")
        return px, py, im

    with ThreadPoolExecutor(max_workers=12) as pool:
        futs = [pool.submit(grab, t) for t in tasks]
        for f in as_completed(futs):
            px, py, tile_im = f.result()
            canvas.paste(tile_im, (px, py))

    return canvas, sf


def main():
    catalog = json.loads(CATALOG_PATH.read_text(encoding="utf-8"))
    by_id = {r["id"]: r for r in catalog}

    manifest_records = []
    session = requests.Session()

    print(f"Downloading {len(SELECTED_PLATES)} curated Rutherfurd glass plates + IIIF manifests + metadata...")
    for idx, (pid, target_sf, role) in enumerate(SELECTED_PLATES, 1):
        rec = by_id.get(pid)
        if not rec:
            print(f"  [WARN] {pid} not found in catalog, skipping.")
            continue

        safe_pid = pid.replace(":", "_")
        img_out = IMG_DIR / f"{safe_pid}.jpg"
        meta_out = META_DIR / f"{safe_pid}.json"
        info_out = INFO_DIR / f"{safe_pid}.info.json"
        man_out = MANIFEST_DIR / f"{safe_pid}.manifest.json"

        # 1. Fetch IIIF v3 Presentation Manifest
        if rec["iiif_manifest"] and not man_out.exists():
            try:
                man_bytes = fetch_bytes(session, rec["iiif_manifest"])
                man_out.write_bytes(man_bytes)
            except Exception as exc:
                print(f"  [WARN] manifest fetch failed for {pid}: {exc}")

        # 2. Fetch IIIF v2 Image info.json
        info_url = f"{rec['iiif_service']}/info.json"
        if info_out.exists():
            info = json.loads(info_out.read_text(encoding="utf-8"))
        else:
            info_bytes = fetch_bytes(session, info_url)
            info_out.write_bytes(info_bytes)
            info = json.loads(info_bytes.decode("utf-8"))

        # 3. Stitch high-res image via IIIF Level-0 tiles
        if img_out.exists() and meta_out.exists():
            saved_meta = json.loads(meta_out.read_text(encoding="utf-8"))
            manifest_records.append(saved_meta)
            print(f"[{idx:02d}/{len(SELECTED_PLATES)}] Cached {pid} ({saved_meta['downloaded_width']}x{saved_meta['downloaded_height']}) - {rec['title']}")
            continue

        t0 = time.time()
        canvas, actual_sf = stitch_iiif_level0(rec["iiif_service"], info, target_sf)
        # Save high-quality JPEG (quality=95, subsampling=0 to preserve sharp astrometric/spectral edges)
        exif_comment = json.dumps({
            "id": pid,
            "doi": rec["doi"],
            "title": rec["title"],
            "date": rec["date_textual"],
            "notes": rec["inscribed_notes"],
            "extent": rec["physical_extent"],
            "scale_factor": actual_sf,
        })
        canvas.save(img_out, format="JPEG", quality=95, subsampling=0, comment=exif_comment.encode("utf-8"))
        dt = time.time() - t0

        enriched_meta = {
            **rec,
            "scientific_role": role,
            "native_width": info["width"],
            "native_height": info["height"],
            "iiif_scale_factor": actual_sf,
            "downloaded_width": canvas.width,
            "downloaded_height": canvas.height,
            "local_image_path": str(img_out.relative_to(ROOT)),
            "local_info_path": str(info_out.relative_to(ROOT)),
            "local_manifest_path": str(man_out.relative_to(ROOT)) if man_out.exists() else "",
        }
        meta_out.write_text(json.dumps(enriched_meta, indent=2), encoding="utf-8")
        manifest_records.append(enriched_meta)
        print(
            f"[{idx:02d}/{len(SELECTED_PLATES)}] Downloaded {pid} | {rec['title']} ({rec['date_textual']}) | "
            f"{canvas.width}x{canvas.height} (native {info['width']}x{info['height']}, sf={actual_sf}) in {dt:.1f}s"
        )

    index_path = RAW_DIR / "downloaded_plates_index.json"
    index_path.write_text(json.dumps(manifest_records, indent=2), encoding="utf-8")
    print(f"\nCompleted! Saved {len(manifest_records)} high-resolution plates and metadata to {RAW_DIR}")


if __name__ == "__main__":
    main()
