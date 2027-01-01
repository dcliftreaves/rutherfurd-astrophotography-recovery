#!/usr/bin/env python3
"""
Unified Public Archival & Modern Reference Data Downloader
(`dcliftreaves/rutherfurd-astrophotography-recovery`).

 keeps the Git repository lightweight (< 25 MB) while providing deterministic
 one-command download of:
   1. All 788 Columbia University Rare Book & Manuscript Library (RBML)
      glass-plate scans, IIIF v3 Presentation Manifests, IIIF Image Service
      info.json descriptors, and archival metadata via Columbia's public
      Digital Library Collections API (`ldpd_17299242`, persistent `10.7916/...` DOIs).
   2. External modern astrophysical reference datasets omitted from Git due to size:
      - NASA Lunar Orbiter Laser Altimeter (LOLA) global elevation grid (`ldem_4.img`/`.lbl`)
        from NASA PDS Geosciences Node.
      - Modern Palomar Sky Survey (`DSS2-Blue`) FITS cutouts for Pleiades (M45),
        Praesepe (M44), and 61 Cygni via CDS HiPS2FITS.

Usage:
  python3 scripts/00_download_all_data.py --mode all       # Full 788-plate archive + modern FITS/PDS
  python3 scripts/00_download_all_data.py --mode showcase  # Fast 10-plate showcase verification
"""

import argparse
import json
import subprocess
import sys
import urllib.parse
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
MOD_REF_DIR = ROOT / "data" / "modern_reference"
CATALOG_PATH = ROOT / "data" / "catalog" / "rutherfurd_catalog_788.json"

SHOWCASE_10_IDS = [
    "cul:b2rbnzsgck",  # 1866 Pleiades Double-Exposure Astrometry
    "cul:c2fqz619fk",  # 1873 61 Cygni AB Astrometry (No. 12)
    "cul:vdncjsxtv6",  # Jan 31, 1866 Sirius Meridian Transit Seeing Trails
    "cul:m37pvmd39v",  # June 14, 1868 13-in Epsilon Lyrae Focus Calibration
    "cul:mcvdnck1z4",  # July 18, 1860 Partial Solar Eclipse No. 1
    "cul:ghx3ffbq35",  # May 11, 1860 Un-Occulted Sun (Catalog Contamination Source)
    "cul:00000006wq",  # 1870s Solar Diffraction Spectrum (Section 13 / 'Iron / 'F)
    "cul:xwdbrv1dd5",  # Feb 21, 1877 Terminator Moon (Limb-ESF Deconv & LOLA Craters)
    "cul:2rbnzs7r0j",  # March 9, 1859 Crescent Moon (1858 -> 1859 Ephemeris Fix)
    "cul:0vt4b8h2d5",  # 1860s Rutherfurd Micrometer on E. D. Bassford Stand
]

LOLA_PDS_BASE = (
    "https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/"
    "lrolol_1xxx/data/lola_gdr/cylindrical/img"
)

DSS2_TARGETS = [
    ("modern_dss2_blue_pleiades_m45.fits", 56.75, 24.1167, 1.85, 1200),
    ("modern_dss2_blue_praesepe_m44.fits", 130.10, 19.6667, 1.60, 1000),
    ("modern_dss2_blue_61_cygni.fits", 316.7248, 38.7494, 1.30, 1000),
]


def download_file(url: str, dest: Path, timeout: int = 90) -> bool:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 256:
        print(f"  [cached] {dest.relative_to(ROOT)} ({dest.stat().st_size / 1024:.1f} KB)")
        return True
    print(f"  [GET] {dest.relative_to(ROOT)} <- {url[:85]}...")
    r = requests.get(url, timeout=timeout)
    r.raise_for_status()
    dest.write_bytes(r.content)
    return True


def fetch_modern_reference_assets():
    print("\n[A] Ensuring external NASA PDS LOLA & CDS DSS2-Blue reference FITS/IMG assets...")
    MOD_REF_DIR.mkdir(parents=True, exist_ok=True)
    try:
        download_file(f"{LOLA_PDS_BASE}/ldem_4.img", MOD_REF_DIR / "nasa_pds_lola_ldem_4.img")
        download_file(f"{LOLA_PDS_BASE}/ldem_4.lbl", MOD_REF_DIR / "nasa_pds_lola_ldem_4.lbl")
    except Exception as exc:
        print(f"  [warn] NASA PDS LOLA fetch skipped/offline ({exc})")

    for fname, ra, dec, fov_deg, px in DSS2_TARGETS:
        params = urllib.parse.urlencode({
            "hips": "CDS/P/DSS2/blue",
            "width": px,
            "height": px,
            "fov": fov_deg,
            "projection": "TAN",
            "coordsys": "icrs",
            "ra": ra,
            "dec": dec,
            "format": "fits",
        })
        url = f"https://alasky.cds.unistra.fr/hips-image-services/hips2fits?{params}"
        try:
            download_file(url, MOD_REF_DIR / fname)
        except Exception as exc:
            print(f"  [warn] CDS HiPS2FITS fetch skipped/offline for {fname} ({exc})")


def fetch_showcase_subset():
    sys.path.insert(0, str(SCRIPTS_DIR))
    from importlib import import_module
    up_mod = import_module("10_upgrade_all_788_highres_and_manifests")
    records = json.loads(CATALOG_PATH.read_text(encoding="utf-8"))
    by_id = {r["id"]: r for r in records}
    print(f"\n[B] Downloading 10 flagship showcase plates from Columbia University RBML IIIF...")
    for cid in SHOWCASE_10_IDS:
        rec = by_id[cid]
        res = up_mod.upgrade_one_record(rec)
        print(f"  [OK] {cid} ({rec['title']}) -> {res.get('downloaded_width')}x{res.get('downloaded_height')} px")


def fetch_all_788_columbia_plates():
    if not CATALOG_PATH.exists():
        print("\n[B0] Harvesting 788-record catalog from Columbia University DLC...")
        subprocess.run([sys.executable, str(SCRIPTS_DIR / "01_harvest_catalog.py")], check=True)
    print("\n[B1] Downloading & upgrading all 788 glass plates + IIIF manifests from Columbia RBML...")
    subprocess.run([sys.executable, str(SCRIPTS_DIR / "07_download_and_recover_all_788.py")], check=True)
    subprocess.run([sys.executable, str(SCRIPTS_DIR / "10_upgrade_all_788_highres_and_manifests.py")], check=True)


def main():
    ap = argparse.ArgumentParser(description="Download Columbia RBML Rutherfurd glass plates & modern reference data.")
    ap.add_argument("--mode", choices=["all", "showcase"], default="all", help="Download all 788 plates or 10-plate showcase.")
    args = ap.parse_args()

    fetch_modern_reference_assets()
    if args.mode == "showcase":
        fetch_showcase_subset()
    else:
        fetch_all_788_columbia_plates()
    print("\nDownload complete!")


if __name__ == "__main__":
    main()
