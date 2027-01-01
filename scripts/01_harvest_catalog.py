#!/usr/bin/env python3
"""
Harvest the complete 788-plate metadata catalog of the Lewis Morris Rutherfurd
astrophotography glass-plate collection from Columbia University's open
Digital Library Collections API (dlc.library.columbia.edu).
"""

import csv
import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import requests

BASE_URL = "https://dlc.library.columbia.edu"
COLLECTION_NAME = "Lewis Morris Rutherfurd photographs"
OUT_DIR = Path(__file__).resolve().parent.parent / "data" / "catalog"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def fetch_search_pages() -> list[dict]:
    session = requests.Session()
    items = []
    page = 1
    while True:
        url = (
            f"{BASE_URL}/catalog.json"
            f"?f%5Blib_collection_sim%5D%5B%5D=Lewis+Morris+Rutherfurd+photographs"
            f"&per_page=100&page={page}"
        )
        resp = session.get(url, timeout=30)
        resp.raise_for_status()
        payload = resp.json()
        data = payload.get("data", [])
        items.extend(data)
        meta = payload.get("meta", {}).get("pages", {})
        total_pages = meta.get("total_pages", 1)
        print(f"Fetched search page {page}/{total_pages} ({len(data)} items, total so far: {len(items)})")
        if page >= total_pages or not data:
            break
        page += 1
    return items


def fetch_item_detail(pid: str) -> dict:
    url = f"{BASE_URL}/catalog/{pid}.json"
    for attempt in range(3):
        try:
            resp = requests.get(url, timeout=30)
            resp.raise_for_status()
            return resp.json().get("response", {}).get("document", {"id": pid})
        except Exception as exc:
            if attempt == 2:
                return {"id": pid, "_error": str(exc)}
            time.sleep(0.5 * (attempt + 1))
    return {"id": pid}


def first_or_join(val):
    if val is None:
        return ""
    if isinstance(val, list):
        return "; ".join(str(v) for v in val)
    return str(val)


def classify_plate(doc: dict) -> str:
    title = first_or_join(doc.get("title_display_ssm") or doc.get("dc_title_ssm")).lower()
    box = first_or_join(doc.get("location_shelf_locator_ssm")).lower()
    notes = first_or_join(doc.get("lib_untyped_notes_ssm")).lower()
    subjects = first_or_join(doc.get("lib_all_subjects_ssm")).lower()
    combined = f"{title} | {box} | {notes} | {subjects}"

    if any(k in combined for k in ["spectr", "grating", "prism", "solar spec"]):
        return "spectrum"
    if any(k in combined for k in ["apparatus", "instrument", "telescope", "microm", "observatory", "camera", "machine"]):
        if "star plates meas" in box and "apparatus" not in title and "instrument" not in title and "telescope" not in title and "machine" not in title:
            pass
        else:
            return "apparatus_observatory"
    if any(k in combined for k in ["moon", "lunar"]) and "androm" not in title:
        return "moon"
    if any(k in combined for k in ["sun", "solar", "eclipse", "transit"]):
        return "sun_solar"
    if any(k in combined for k in ["pleiad", "praesepe", "cygn", "cassiop", "perse", "cluster", "hyad", "ursa", "lyra", "androm", "boot", "hercul", "gemin", "orion", "star"]):
        return "stars_clusters"
    return "other"


def main():
    print("Step 1: Fetching index of all Rutherfurd plates...")
    summary_items = fetch_search_pages()
    pids = [item["id"] for item in summary_items]
    print(f"Found {len(pids)} plate records. Fetching full item-level archival metadata...")

    full_docs = []
    with ThreadPoolExecutor(max_workers=10) as pool:
        futures = {pool.submit(fetch_item_detail, pid): pid for pid in pids}
        for idx, fut in enumerate(as_completed(futures), 1):
            doc = fut.result()
            full_docs.append(doc)
            if idx % 100 == 0 or idx == len(pids):
                print(f"  Completed {idx}/{len(pids)} detailed records")

    # Sort deterministically by ID
    full_docs.sort(key=lambda d: d.get("id", ""))

    # Enrich with clean normalized fields and IIIF URLs
    normalized = []
    for doc in full_docs:
        pid = doc.get("id", "")
        rep_pid = doc.get("representative_generic_resource_pid_ssi", "")
        doi_raw = first_or_join(doc.get("ezid_doi_ssim"))
        doi = doi_raw.replace("doi:", "").strip()
        iiif_service = f"https://triclops.library.columbia.edu/iiif/2/standard/{rep_pid}" if rep_pid else ""
        iiif_manifest = f"https://dlc.library.columbia.edu/iiif/3/presentation/{doi}/manifest" if doi else ""
        iiif_1280 = f"{iiif_service}/full/1280,/0/default.jpg" if iiif_service else ""
        iiif_thumb = f"https://triclops.library.columbia.edu/iiif/2/featured/{rep_pid}/full/!256,256/0/default.jpg" if rep_pid else ""
        category = classify_plate(doc)

        norm = {
            "id": pid,
            "representative_pid": rep_pid,
            "doi": doi,
            "catalog_url": f"https://dlc.library.columbia.edu/catalog/{pid}",
            "title": first_or_join(doc.get("title_display_ssm") or doc.get("dc_title_ssm")),
            "category": category,
            "date_textual": first_or_join(doc.get("lib_date_textual_ssm")),
            "date_iso": first_or_join(doc.get("origin_info_date_created_ssm")),
            "year_start": doc.get("lib_start_date_year_itsi"),
            "year_end": doc.get("lib_end_date_year_itsi"),
            "physical_extent": first_or_join(doc.get("physical_description_extent_ssm")),
            "inscribed_notes": first_or_join(doc.get("lib_untyped_notes_ssm")),
            "shelf_locator": first_or_join(doc.get("location_shelf_locator_ssm")),
            "shelf_box": first_or_join(doc.get("lib_shelf_box_sim")),
            "subjects": first_or_join(doc.get("lib_all_subjects_ssm")),
            "genre": first_or_join(doc.get("lib_genre_ssim")),
            "format": first_or_join(doc.get("lib_format_ssm")),
            "identifiers": first_or_join(doc.get("dc_identifier_ssim")),
            "rights": doc.get("copyright_statement_ssi", ""),
            "iiif_manifest": iiif_manifest,
            "iiif_service": iiif_service,
            "iiif_1280_url": iiif_1280,
            "iiif_thumb_url": iiif_thumb,
        }
        normalized.append(norm)

    raw_path = OUT_DIR / "rutherfurd_raw_solr_788.json"
    norm_path = OUT_DIR / "rutherfurd_catalog_788.json"
    csv_path = OUT_DIR / "rutherfurd_catalog_788.csv"

    raw_path.write_text(json.dumps(full_docs, indent=2), encoding="utf-8")
    norm_path.write_text(json.dumps(normalized, indent=2), encoding="utf-8")

    if normalized:
        with csv_path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(normalized[0].keys()))
            writer.writeheader()
            writer.writerows(normalized)

    # Print summary breakdown
    from collections import Counter
    cat_counts = Counter(r["category"] for r in normalized)
    title_counts = Counter(r["title"] for r in normalized)
    box_counts = Counter(r["shelf_box"] for r in normalized)

    print("\n=== CATEGORY SUMMARY ===")
    for k, v in cat_counts.most_common():
        print(f"  {k}: {v}")

    print("\n=== TOP 35 TITLES ===")
    for k, v in title_counts.most_common(35):
        print(f"  {v:4d} x {k}")

    print("\n=== SHELF BOXES ===")
    for k, v in box_counts.most_common(35):
        print(f"  {v:4d} x {k}")


if __name__ == "__main__":
    main()
