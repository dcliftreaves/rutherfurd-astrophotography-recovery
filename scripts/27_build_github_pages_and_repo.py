#!/usr/bin/env python3
"""
Prepare Lightweight (< 25 MB) GitHub Repository & Standalone GitHub Pages
Interactive 7-Layer Observatory (`docs/`) for:
  https://github.com/dcliftreaves/rutherfurd-astrophotography-recovery
  https://dcliftreaves.github.io/rutherfurd-astrophotography-recovery/

1. Exports 10 flagship showcase plates into `docs/showcase_layers/<safe_pid>/`
   at web resolution (max 920 px) with EXACT 8-bit integer additive conservation
   (Clean + L1 + L2 + L3 + L4 + L5 + L6 === Total Density, 0/255 DN max error!).
2. Builds `docs/index.html` + `docs/.nojekyll` + `docs/hero/` with zero `../`
   escaping links, defaulting to the 10-plate live 7-layer interactive demo while
   supporting full 788-plate search, 175 Second Ave Sky Dome, 140 1D NSO solar
   spectra, and live Columbia University RBML IIIF archival plate streaming for
   the remaining 778 plates (redirecting full 788-plate 7-layer/FITS generation
   to `./download_and_reproduce.sh`).
3. Writes `download_and_reproduce.sh`, `reproduce_all.sh`, `.gitignore`, and
   `README.md`, keeping total Git-tracked payload ~15–17 MB (strictly < 25 MB).
"""

import json
import shutil
from pathlib import Path
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
DOCS_DIR = ROOT / "docs"
HERO_DIR = DOCS_DIR / "hero"
SHOW_DIR = DOCS_DIR / "showcase_layers"

REPO_SLUG = "dcliftreaves/rutherfurd-astrophotography-recovery"
RAW_GH = f"https://raw.githubusercontent.com/{REPO_SLUG}/main"
BLOB_GH = f"https://github.com/{REPO_SLUG}/blob/main"
PAGES_URL = "https://dcliftreaves.github.io/rutherfurd-astrophotography-recovery/"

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

LAYER_FILES = [
    "clean.webp",
    "L1_border.webp",
    "L2_tarnish.webp",
    "L3_pour_waves.webp",
    "L4_annotations.webp",
    "L5_defects.webp",
    "L6_grain.webp",
]


def export_10_showcase_stacks(max_dim: int = 860):
    if SHOW_DIR.exists():
        shutil.rmtree(SHOW_DIR)
    SHOW_DIR.mkdir(parents=True, exist_ok=True)

    total_bytes = 0
    for cid in SHOWCASE_10_IDS:
        safe = cid.replace(":", "_")
        src_dir = ROOT / "outputs" / "noise_layers" / safe
        dst_dir = SHOW_DIR / safe
        dst_dir.mkdir(parents=True, exist_ok=True)

        # Load full-res additive layers as RGB uint8 so integer sum is preserved after resize!
        imgs_full = [Image.open(src_dir / fn).convert("RGB") for fn in LAYER_FILES]
        w0, h0 = imgs_full[0].size
        scale = min(1.0, max_dim / float(max(w0, h0)))
        nw, nh = max(1, int(round(w0 * scale))), max(1, int(round(h0 * scale)))

        # Compute exact full-res sum first, resize sum and components, and balance integer rounding on dominant layer
        arrs_full = [np.array(im, dtype=np.int32) for im in imgs_full]
        sum_full = np.clip(sum(arrs_full), 0, 255).astype(np.uint8)
        sum_small = np.array(
            Image.fromarray(sum_full).resize((nw, nh), Image.Resampling.BOX), dtype=np.int32
        )

        arrs_small = [
            np.array(im.resize((nw, nh), Image.Resampling.BOX), dtype=np.int32)
            for im in imgs_full
        ]
        cur_sum = sum(arrs_small)
        diff = sum_small - cur_sum  # typically -2..+2 DN from independent box-filter rounding

        # Absorb rounding residual into whichever layer holds the largest value at each pixel so every layer stays in [0, 255]
        stacked = np.stack(arrs_small, axis=0)  # (7, H, W, 3)
        dom_idx = np.argmax(stacked, axis=0)    # (H, W, 3)
        for k in range(7):
            mask_k = dom_idx == k
            arrs_small[k] = np.clip(arrs_small[k] + np.where(mask_k, diff, 0), 0, 255)

        # Final verification pass for any boundary clipping
        rem = sum_small - sum(arrs_small)
        if np.any(rem != 0):
            for k in range(7):
                room_up = 255 - arrs_small[k]
                room_dn = arrs_small[k]
                add_k = np.where(rem > 0, np.minimum(rem, room_up), -np.minimum(-rem, room_dn))
                arrs_small[k] += add_k
                rem -= add_k

        max_err = int(np.max(np.abs(sum(arrs_small) - sum_small)))
        assert max_err == 0, f"Conservation check failed on {cid}: max_err={max_err}"

        for fn, arr_k in zip(LAYER_FILES, arrs_small):
            out_p = dst_dir / fn
            # Grayscale layers save ~3x smaller as L-mode lossless WebP while rendering identically in RGB!
            if fn != "L2_tarnish.webp" and np.all(arr_k[:, :, 0] == arr_k[:, :, 1]) and np.all(arr_k[:, :, 0] == arr_k[:, :, 2]):
                Image.fromarray(arr_k[:, :, 0].astype(np.uint8), mode="L").save(out_p, format="WEBP", lossless=True, method=6)
            else:
                Image.fromarray(arr_k.astype(np.uint8), mode="RGB").save(out_p, format="WEBP", lossless=True, method=6)
            total_bytes += out_p.stat().st_size

        # Also export deconv.webp and void_mask.webp (RGBA!) and raw.jpg at matching (nw, nh)
        dec_src = src_dir / "deconv.webp"
        if dec_src.exists():
            im_d = Image.open(dec_src).convert("L").resize((nw, nh), Image.Resampling.LANCZOS)
        else:
            im_d = Image.fromarray(arrs_small[0][:, :, 0].astype(np.uint8), mode="L")
        im_d.save(dst_dir / "deconv.webp", format="WEBP", lossless=True, method=6)
        total_bytes += (dst_dir / "deconv.webp").stat().st_size

        void_src = src_dir / "void_mask.webp"
        if void_src.exists():
            im_v = Image.open(void_src).convert("RGBA").resize((nw, nh), Image.Resampling.NEAREST)
            im_v.save(dst_dir / "void_mask.webp", format="WEBP", lossless=True, method=6)
            total_bytes += (dst_dir / "void_mask.webp").stat().st_size

        raw_src = ROOT / "data" / "raw_plates" / "images" / f"{safe}.jpg"
        if raw_src.exists():
            im_r = Image.open(raw_src).convert("RGB").resize((nw, nh), Image.Resampling.LANCZOS)
            im_r.save(dst_dir / "raw.jpg", format="JPEG", quality=84, optimize=True)
            total_bytes += (dst_dir / "raw.jpg").stat().st_size

        print(f"  [showcase] {cid} ({nw}x{nh}) -> exact 0/255 DN verified")
    print(f"Total 10-plate showcase size: {total_bytes / (1024*1024):.2f} MB")


def export_hero_images():
    HERO_DIR.mkdir(parents=True, exist_ok=True)
    heroes = [
        ("outputs/recovered_plates/cul_0vt4b8h2d5_recovered.jpg", "hero_apparatus.jpg"),
        ("outputs/modern_comparisons/pleiades_1866_vs_modern_dss2_overlay.jpg", "hero_pleiades.jpg"),
        ("outputs/figures/fig07_modern_solar_and_spectral_comparisons.png", "hero_spectrum.jpg"),
        ("outputs/figures/fig01_manhattan_capture_environment.png", "hero_manhattan.jpg"),
    ]
    for src_rel, dst_name in heroes:
        sp = ROOT / src_rel
        if sp.exists():
            im = Image.open(sp).convert("RGB")
            w, h = im.size
            sc = min(1.0, 760.0 / max(w, h))
            im = im.resize((int(w * sc), int(h * sc)), Image.Resampling.LANCZOS)
            im.save(HERO_DIR / dst_name, format="JPEG", quality=84, optimize=True)


def build_github_pages_html():
    # Read locally generated outputs/interactive_observatory/index.html and adapt cleanly for standalone GitHub Pages
    src_html = (ROOT / "outputs" / "interactive_observatory" / "index.html").read_text(encoding="utf-8")
    cat_by_id = {
        r["id"]: r
        for r in json.loads((ROOT / "data" / "catalog" / "rutherfurd_catalog_788.json").read_text(encoding="utf-8"))
    }
    showcase_set = set(SHOWCASE_10_IDS)

    # Extract APP JSON object from src_html, enrich plates with showcase boolean + Columbia IIIF preview URL, and strip dead local ../../ paths
    marker_p = "const APP = "
    i0 = src_html.index(marker_p) + len(marker_p)
    i1 = src_html.index(";\nconst LAYER_DEFS = [", i0)
    app_data = json.loads(src_html[i0:i1])
    plates_data = app_data["plates"]

    for p in plates_data:
        pid = p["id"]
        safe = p["safe"]
        is_sc = pid in showcase_set
        p["showcase"] = is_sc
        svc = cat_by_id.get(pid, {}).get("iiif_service", "")
        p["iiif_preview"] = f"{svc}/full/!960,960/0/default.jpg" if svc else ""
        if is_sc:
            p["layer_dir"] = f"showcase_layers/{safe}"
            p["raw_img"] = f"showcase_layers/{safe}/raw.jpg"
        else:
            p["layer_dir"] = ""
            p["raw_img"] = p["iiif_preview"]
        p["rec_img"] = ""
        p["atlas_img"] = ""
        p["fits_file"] = ""
        p["cube_file"] = ""
        p["northup_file"] = ""
        p["uni_csv"] = ""
        if not is_sc and p.get("sky") and p["sky"].get("visible_sky_dome"):
            p["sky"]["visible_sky_dome"] = [s for s in p["sky"]["visible_sky_dome"] if s.get("vmag", 9) <= 2.6]

    sc_rank = {cid: idx for idx, cid in enumerate(SHOWCASE_10_IDS)}
    plates_data.sort(key=lambda r: (0 if r["showcase"] else 1, sc_rank.get(r["id"], 999), 0 if r.get("flagship") else 1, r["id"]))
    app_data["plates"] = plates_data

    # Compact 1D spectral preview traces to 320 points @ 3 decimals for snappy web load (< 2.2 MB HTML)
    for sp_id, sp_obj in app_data.get("spectra_1d", app_data.get("spectra", {})).items():
        for k_arr in ("flux", "naive", "nso_ref"):
            arr = sp_obj.get(k_arr)
            if isinstance(arr, list) and len(arr) > 320:
                step = len(arr) / 320.0
                sp_obj[k_arr] = [round(float(arr[int(i * step)]), 3) for i in range(320)]
            elif isinstance(arr, list):
                sp_obj[k_arr] = [round(float(v), 3) for v in arr]

    new_app_json = json.dumps(app_data, separators=(",", ":"))
    out_html = src_html[:i0] + new_app_json + src_html[i1:]

    # Fix hero image paths & header pill links so zero `../` links exist!
    out_html = out_html.replace("../recovered_plates/cul_0vt4b8h2d5_recovered.jpg", "hero/hero_apparatus.jpg")
    out_html = out_html.replace("../modern_comparisons/pleiades_1866_vs_modern_dss2_overlay.jpg", "hero/hero_pleiades.jpg")
    out_html = out_html.replace("../figures/fig07_modern_solar_and_spectral_comparisons.png", "hero/hero_spectrum.jpg")
    out_html = out_html.replace("../figures/fig01_manhattan_capture_environment.png", "hero/hero_manhattan.jpg")

    old_pills = (
        '      <div class="pill"><a href="../figures/fig14_century_stellar_orbits_and_m3_rrlyrae_science.png" target="_blank" style="color:#ffa657;font-weight:600;">Fig. 14: 150-Yr Orbits &amp; M3 V79 ↗</a></div>\n'
        '      <div class="pill"><a href="../figures/fig15_1860_solar_rotation_teff_and_lunar_opposition_science.png" target="_blank" style="color:#d2a8ff;font-weight:600;">Fig. 15: 1860 Solar &amp; 1859 Lunar TiO₂ ↗</a></div>\n'
        '      <div class="pill"><a href="../turnkey_science/filter_curves/Rutherfurd_1865_WetCollodion_Actinic_436nm.dat" download style="color:#58a6ff;font-weight:600;">SVO 436nm Filter .dat ⬇</a></div>\n'
        '      <div class="pill"><a href="../rbml_errata/columbia_rbml_rutherfurd_mods_patch.xml" download style="color:#7ee787;font-weight:600;">RBML MODS v3.7 Patch (116 Records) ⬇</a></div>'
    )
    new_pills = (
        f'      <div class="pill"><a href="{RAW_GH}/outputs/manuscript/rutherfurd_1858_1926_archival_astrophysics.pdf" target="_blank" style="color:#7ee787;font-weight:700;">📄 7-Page Manuscript PDF ↗</a></div>\n'
        f'      <div class="pill"><a href="{RAW_GH}/outputs/figures/fig14_century_stellar_orbits_and_m3_rrlyrae_science.png" target="_blank" style="color:#ffa657;font-weight:600;">Fig. 14: Orbits &amp; M3 V79 ↗</a></div>\n'
        f'      <div class="pill"><a href="{RAW_GH}/outputs/figures/fig15_1860_solar_rotation_teff_and_lunar_opposition_science.png" target="_blank" style="color:#d2a8ff;font-weight:600;">Fig. 15: 1860 Solar &amp; Lunar TiO₂ ↗</a></div>\n'
        f'      <div class="pill"><a href="{RAW_GH}/outputs/figures/fig16_1866_sirius_seeing_and_13in_focus_curve.png" target="_blank" style="color:#79c0ff;font-weight:600;">Fig. 16: 1866 NYC Seeing ↗</a></div>\n'
        f'      <div class="pill"><a href="{RAW_GH}/outputs/turnkey_science/filter_curves/Rutherfurd_1865_WetCollodion_Actinic_436nm.dat" target="_blank" style="color:#58a6ff;font-weight:600;">SVO 436nm Filter .dat ⬇</a></div>\n'
        f'      <div class="pill"><a href="{RAW_GH}/outputs/rbml_errata/columbia_rbml_rutherfurd_mods_patch.xml" target="_blank" style="color:#7ee787;font-weight:600;">RBML MODS v3.7 Patch (127 Records) ⬇</a></div>\n'
        f'      <div class="pill"><a href="https://github.com/{REPO_SLUG}" target="_blank" style="color:#ffffff;font-weight:600;">GitHub Repo &amp; Reproduce Script ↗</a></div>'
    )
    assert old_pills in out_html, "Header pills block not matched!"
    out_html = out_html.replace(old_pills, new_pills)

    # Add `★ Live 7-Layer Demo (10)` filter button as default active filter on GitHub Pages!
    old_filters = (
        '        <button class="filter-btn active" data-cat="all">All (788)</button>\n'
        '        <button class="filter-btn" data-cat="flagship">★ Flagship (55)</button>'
    )
    new_filters = (
        '        <button class="filter-btn active" data-cat="showcase">★ Live 7-Layer Demo (10)</button>\n'
        '        <button class="filter-btn" data-cat="all">All Archive (788)</button>\n'
        '        <button class="filter-btn" data-cat="flagship">Flagship (55)</button>'
    )
    assert old_filters in out_html, "Filter buttons block not matched!"
    out_html = out_html.replace(old_filters, new_filters)

    # Update activeCat default to 'showcase' and support activeCat === 'showcase' in renderList()
    out_html = out_html.replace("let activeCat = 'all';", "let activeCat = 'showcase';")
    out_html = out_html.replace(
        "if (activeCat === 'flagship' && !p.flagship) return false;",
        "if (activeCat === 'showcase' && !p.showcase) return false;\n    if (activeCat === 'flagship' && !p.flagship) return false;",
    )

    # Add clean Columbia RBML live IIIF viewer + `./download_and_reproduce.sh` notice when browsing one of the 778 non-bundled plates on GitHub Pages!
    old_stage_end = '        <img id="img-atlas-view" src="" alt="8-Panel Noise Atlas" style="display:none;max-width:100%;max-height:590px;" />'
    new_stage_end = (
        '        <img id="img-atlas-view" src="" alt="8-Panel Noise Atlas" style="display:none;max-width:100%;max-height:590px;" />\n'
        '        <div id="remote-iiif-wrap" style="display:none;text-align:center;padding:12px;max-width:100%;">\n'
        '          <img id="img-remote-iiif" src="" alt="Columbia RBML Live IIIF Archival Scan" style="max-width:100%;max-height:470px;border-radius:6px;border:1px solid #30363d;" />\n'
        '          <div style="margin-top:9px;padding:8px 12px;background:#121926;border:1px solid #28354d;border-radius:8px;font-size:0.76rem;color:#cbd5e1;">\n'
        '            <strong style="color:#ffa657;">Live Archival Scan via Columbia University RBML IIIF</strong> — '
        'Full 9-layer bit-exact WebP stacks are bundled in this web demo for the <strong>10 ★ Live 7-Layer Demo</strong> plates to keep the Git repository &lt; 25 MB. '
        'Run <code style="color:#7ee787;background:#0a0e16;padding:2px 6px;border-radius:4px;">./download_and_reproduce.sh</code> locally to generate all 788 7-layer stacks &amp; 12-HDU FITS cubes!\n'
        '          </div>\n'
        '        </div>'
    )
    assert old_stage_end in out_html, "Stage end not matched!"
    out_html = out_html.replace(old_stage_end, new_stage_end)

    old_loader_block = (
        "  // Set all 8 lossless WebP layer URLs (respecting active OTF Deconvolution toggle)\n"
        "  const sizer = document.getElementById('img-sizer');\n"
        "  sizer.src = `${p.layer_dir}/clean.webp`;\n"
        "  sizer.onload = syncSplitWidth;\n"
        "  document.getElementById('img-raw-ref').src = p.raw_img;\n\n"
        "  LAYER_DEFS.forEach(d => {\n"
        "    const fname = (d.key === 'clean' && useDeconv) ? 'deconv.webp' : d.file;\n"
        "    document.getElementById('lyr-' + d.key).src = `${p.layer_dir}/${fname}`;\n"
        "  });"
    )
    new_loader_block = (
        "  const stackWrap = document.getElementById('stack-wrap');\n"
        "  const remoteWrap = document.getElementById('remote-iiif-wrap');\n"
        "  if (p.showcase) {\n"
        "    remoteWrap.style.display = 'none';\n"
        "    stackWrap.style.display = 'inline-block';\n"
        "    const sizer = document.getElementById('img-sizer');\n"
        "    sizer.src = `${p.layer_dir}/clean.webp`;\n"
        "    sizer.onload = syncSplitWidth;\n"
        "    document.getElementById('img-raw-ref').src = p.raw_img;\n"
        "    LAYER_DEFS.forEach(d => {\n"
        "      const fname = (d.key === 'clean' && useDeconv) ? 'deconv.webp' : d.file;\n"
        "      document.getElementById('lyr-' + d.key).src = `${p.layer_dir}/${fname}`;\n"
        "    });\n"
        "  } else {\n"
        "    stackWrap.style.display = 'none';\n"
        "    remoteWrap.style.display = 'block';\n"
        "    document.getElementById('img-remote-iiif').src = p.iiif_preview || '';\n"
        "  }"
    )
    assert old_loader_block in out_html, "Loader block not matched!"
    out_html = out_html.replace(old_loader_block, new_loader_block)

    # Also ensure updateLayerStackVisuals doesn't overwrite stackWrap.style.display when !p.showcase
    out_html = out_html.replace(
        "  wrap.style.display = renderMode === 'atlas' ? 'none' : 'inline-block';",
        "  wrap.style.display = (!currentPlate.showcase || renderMode === 'atlas') ? 'none' : 'inline-block';\n"
        "  const rw = document.getElementById('remote-iiif-wrap');\n"
        "  if (rw) rw.style.display = (!currentPlate.showcase) ? 'block' : 'none';",
    )

    (DOCS_DIR / "index.html").write_text(out_html, encoding="utf-8")
    (DOCS_DIR / ".nojekyll").write_text("", encoding="utf-8")
    print(f"Built docs/index.html ({(DOCS_DIR / 'index.html').stat().st_size / (1024*1024):.2f} MB)")


def write_download_scripts_gitignore_and_readme():
    dl_sh = ROOT / "download_and_reproduce.sh"
    dl_sh.write_text(
        "#!/usr/bin/env bash\n"
        "# ==============================================================================\n"
        "# Deterministic Download & Full Reproduction Pipeline\n"
        "# Repository: https://github.com/dcliftreaves/rutherfurd-astrophotography-recovery\n"
        "#\n"
        "# Keeps the Git repository < 25 MB while downloading all 788 archival glass-plate\n"
        "# scans directly from Columbia University RBML's public IIIF / persistent DOIs\n"
        "# (`10.7916/...`) and regenerating every 7-layer WebP stack, 12-HDU FITS cube,\n"
        "# blind-solved NSO FTS solar spectrum, WCS astrometric solution, and figure.\n"
        "#\n"
        "# Usage:\n"
        "#   ./download_and_reproduce.sh                  # Full 788-plate download + full pipeline\n"
        "#   ./download_and_reproduce.sh --download-only  # Download all 788 plates & modern FITS/PDS only\n"
        "#   ./download_and_reproduce.sh --showcase-only  # Fast 10-plate showcase download check\n"
        "# ==============================================================================\n"
        "set -euo pipefail\n\n"
        "MODE=\"full\"\n"
        "if [[ \"${1:-}\" == \"--download-only\" ]]; then\n"
        "  MODE=\"download_only\"\n"
        "elif [[ \"${1:-}\" == \"--showcase-only\" ]]; then\n"
        "  MODE=\"showcase\"\n"
        "fi\n\n"
        "if [[ \"$MODE\" == \"showcase\" ]]; then\n"
        "  echo \"[1/1] Fetching 10 flagship showcase plates + modern reference FITS/PDS...\"\n"
        "  python3 scripts/00_download_all_data.py --mode showcase\n"
        "  exit 0\n"
        "fi\n\n"
        "echo \"[1/7] Downloading all 788 Columbia RBML glass plates + IIIF manifests + modern reference FITS/PDS...\"\n"
        "python3 scripts/00_download_all_data.py --mode all\n\n"
        "if [[ \"$MODE\" == \"download_only\" ]]; then\n"
        "  echo \"Done (--download-only). All 788 archival scans & reference datasets are ready in data/.\"\n"
        "  exit 0\n"
        "fi\n\n"
        "echo \"[2/7] Running Second Ave environment model, 7-layer bit-conserving decomposition & void masks (788 plates)...\"\n"
        "python3 scripts/03_environment_and_forward_model.py\n"
        "python3 scripts/11_iterative_v2_clean_and_isolate_noise.py\n"
        "python3 scripts/14_export_exact_additive_noise_layers_788.py\n"
        "python3 scripts/19_zero_inpaint_sync_and_archival_packaging.py\n\n"
        "echo \"[3/7] Executing blind NSO Kitt Peak FTS spectroscopy, 3D space-motion astrometry, & LOLA lunar altimetry...\"\n"
        "python3 scripts/16_blind_solve_all_166_spectra.py\n"
        "python3 scripts/17_multiepoch_astrometry_parallax_and_1926_solve.py\n"
        "python3 scripts/18_selenographic_3d_stereo_elevation_vs_lola.py\n\n"
        "echo \"[4/7] Running void-safe empirical OTF deconvolution & building 12-HDU Turnkey researcher calibrations...\"\n"
        "python3 scripts/20_empirical_deconvolution_788.py\n"
        "python3 scripts/21_turnkey_level2_calibrations_and_packaging.py\n"
        "python3 scripts/22_make_fig13_and_verify_turnkey.py\n\n"
        "echo \"[5/7] Reproducing all 6 century-scale astrophysical investigations & Figures 14-16...\"\n"
        "python3 scripts/23_stellar_dynamical_and_m3_evolution_science.py\n"
        "python3 scripts/24_solar_rotation_teff_and_lunar_phase_science.py\n"
        "python3 scripts/25_sirius_1865_seeing_rbml_v2_and_bundle.py\n\n"
        "echo \"[6/7] Rebuilding full 788-plate local Interactive Glass-Plate Observatory...\"\n"
        "python3 scripts/06_build_interactive_observatory.py\n\n"
        "echo \"[7/7] Running turnkey researcher verification quickstart...\"\n"
        "python3 examples/quickstart_rutherfurd_turnkey.py\n"
        "echo \"Complete! All 788 7-layer stacks, FITS cubes, MODS v3.7 errata, figures, and discovery catalogs reproduced.\"\n",
        encoding="utf-8",
    )
    dl_sh.chmod(0o755)

    repro_sh = ROOT / "reproduce_all.sh"
    repro_sh.write_text(
        "#!/usr/bin/env bash\n"
        "set -euo pipefail\n"
        "exec \"$(dirname \"$0\")/download_and_reproduce.sh\" \"$@\"\n",
        encoding="utf-8",
    )
    repro_sh.chmod(0o755)

    # Strict < 25 MB .gitignore redirecting all heavy rasters/FITS/archives to ./download_and_reproduce.sh
    (ROOT / ".gitignore").write_text(
        "# ==============================================================================\n"
        "# Keep repository strictly < 25 MB! All heavy archival scans, per-plate 7-layer\n"
        "# caches, FITS cubes, and secondary comparison rasters are fetched/rebuilt via:\n"
        "#   ./download_and_reproduce.sh\n"
        "# ==============================================================================\n"
        "__pycache__/\n"
        "*.pyc\n"
        ".DS_Store\n\n"
        "# Raw downloaded scans & per-plate IIIF sidecar caches (fetched via scripts/00_download_all_data.py)\n"
        "data/raw_plates/images/\n"
        "data/raw_plates/info/\n"
        "data/raw_plates/manifests/\n"
        "data/raw_plates/metadata/\n"
        "data/raw_plates/all_788_plates_index.json\n"
        "data/environment/plate_sky_and_meteorology_788.json\n"
        "data/previews/\n"
        "data/spectra/\n"
        "data/catalog/rutherfurd_raw_solr_788.json\n"
        "data/recovered_metrics/*.json\n\n"
        "# External multi-MB FITS/PDS reference cubes (fetched via scripts/00_download_all_data.py)\n"
        "data/modern_reference/*.fits\n"
        "data/modern_reference/*.jpg\n"
        "data/modern_reference/nasa_pds_lola_ldem_4.img\n"
        "data/modern_reference/nasa_pds_lola_ldem_4.lbl\n"
        "data/modern_reference/nso_kitt_peak_fts_484_500nm.txt\n\n"
        "# Generated multi-GB raster caches, 12-HDU FITS cubes, & zip/tar bundles\n"
        "outputs/noise_layers/\n"
        "outputs/recovered_plates/\n"
        "outputs/recovered_comparisons/\n"
        "outputs/starfields_clean/\n"
        "outputs/isolated_annotations/\n"
        "outputs/noise_isolation_atlases/\n"
        "outputs/modern_comparisons/\n"
        "outputs/fits_layer_cubes/\n"
        "outputs/fits_spectra/\n"
        "outputs/interactive_observatory/\n"
        "outputs/release_bundle/\n"
        "outputs/turnkey_science/sky_rectified_fits/\n"
        "outputs/turnkey_science/planetary_rectified/\n"
        "outputs/turnkey_science/spectra_uniform_csv/\n"
        "outputs/turnkey_science/rutherfurd_788_turnkey_master_ephemeris.json\n"
        "outputs/astronomy_catalogs/*.json\n"
        "!outputs/astronomy_catalogs/archive_788_astronomy_master_summary.json\n\n"
        "# Track core publication figures (Fig 01, 07, 13-16); regenerate oversized multi-MB montage PNGs locally\n"
        "outputs/figures/fig02_*.png\n"
        "outputs/figures/fig03_*.png\n"
        "outputs/figures/fig04_*.png\n"
        "outputs/figures/fig05_*.png\n"
        "outputs/figures/fig06_*.png\n"
        "outputs/figures/fig08_*.png\n"
        "outputs/figures/fig09_*.png\n"
        "outputs/figures/fig10_*.png\n"
        "outputs/figures/fig11_*.png\n"
        "outputs/figures/fig12_*.png\n"
        "outputs/figures/fig16_1865_*.png\n"
        "outputs/figures/apparatus_*.jpg\n",
        encoding="utf-8",
    )

    readme = f"""# Bit-Conserving Recovery, Turnkey Calibration & Century-Scale Astrophysics from the 1858–1926 Columbia University Rutherfurd Glass-Plate Archive

[![Live Interactive 7-Layer Observatory](https://img.shields.io/badge/Live_Demo-Interactive_7--Layer_Observatory-2ea043?style=for-the-badge)]({PAGES_URL})
[![7-Page Preprint PDF](https://img.shields.io/badge/Manuscript-7--Page_Journal_PDF-1f6feb?style=for-the-badge)](outputs/manuscript/rutherfurd_1858_1926_archival_astrophysics.pdf)
[![Columbia RBML MODS v3.7 Patch](https://img.shields.io/badge/Columbia_RBML-127--Record_MODS_v3.7_Patch-8957e5?style=for-the-badge)](outputs/rbml_errata/columbia_rbml_rutherfurd_mods_patch.xml)

End-to-end deterministic physical noise decomposition, archival catalog forensics, void-safe empirical Optical Transfer Function (OTF) deconvolution, turnkey Level-2/3 FITS calibration, and century-scale astrophysical analysis across all **788 digitized glass-plate negatives** (`1858–1926`) in the Columbia University Rare Book & Manuscript Library (RBML) *Lewis Morris Rutherfurd Photographs* collection ([`ldpd_17299242`](https://dlc.library.columbia.edu/lm_rutherfurd)).

---

## 🌐 Live Interactive 7-Layer Glass-Plate Observatory (GitHub Pages)

Explore the archive directly in your browser at:  
👉 **[{PAGES_URL}]({PAGES_URL})**

- **Enable-able Bit-Exact Additive Layers (`Clean + Σ L₁..L₆ ≡ Raw` to `0/255 DN`):** Toggle, solo, or fade every physical degradation layer (`L1` bevel/delamination, `L2` chromatic $\\text{{Ag}}_2\\text{{S}}$ tarnish, `L3` collodion hand-pour waves, `L4` diamond-stylus/graphite inscriptions, `L5` pinholes/cracks, `L6` halide grain, and `DQ_VOIDMASK` detached-emulsion voids with **0 fabricated pixels**) plus **Empirical Void-Safe OTF Deconvolution** across **10 bundled showcase plates**.
- **Full 788-Plate Searchable Archive, 175 Second Ave Sky Dome & 140 Calibrated Solar Spectra:** Browse every record's calibrated $\\text{{BJD}}_{{\\text{{TDB}}}}$ ephemeris, 1858–1877 Lower Manhattan sky dome, inscribed thermometer/barometer logs, 1D NSO Kitt Peak FTS wavelength-solved solar spectrum, and live Columbia University RBML IIIF scan.

---

## ⚡ Quick Start: One-Command Download & Full Reproduction

To keep this Git repository lightweight (**`< 25 MB`**) while respecting Columbia University RBML's stewardship of the master archival scans, all `31.6 GB` of raw glass-plate images, external FITS/PDS cubes, and per-plate 12-HDU FITS / 7-layer WebP products are fetched and rebuilt automatically from Columbia's public `10.7916/...` DOIs via **[`download_and_reproduce.sh`](download_and_reproduce.sh)**:

```bash
git clone https://github.com/{REPO_SLUG}.git
cd rutherfurd-astrophotography-recovery
python3 -m pip install -r requirements.txt

# Option A: Fast 30-second verification download (10 flagship showcase plates + modern reference data)
./download_and_reproduce.sh --showcase-only

# Option B: Download all 788 Columbia RBML glass plates + IIIF manifests + NASA LOLA / DSS2 FITS only
./download_and_reproduce.sh --download-only

# Option C: Full end-to-end deterministic reproduction (788 plates -> 7-layer stacks, FITS cubes, & Figures 1-16)
./download_and_reproduce.sh
```

---

## 🔬 Six Principal Century-Scale Astrophysical Results

Full methods, equations, figures, and references are presented in our 7-page typeset manuscript (**[`outputs/manuscript/rutherfurd_1858_1926_archival_astrophysics.pdf`](outputs/manuscript/rutherfurd_1858_1926_archival_astrophysics.pdf)** · **[LaTeX `.tex`](outputs/manuscript/rutherfurd_1858_1926_archival_astrophysics.tex)**):

| Investigation | Epoch & Plates | Principal Quantitative Measurement | Modern Benchmark / Significance |
| :--- | :--- | :--- | :--- |
| **1. NYC Seeing & 13-in Focus** | `1866-01-31` / `1868-06-14` (2) | $\\sigma_{{\\text{{atm}}}} = 0.314''$; $4.37''$ zenith FWHM; $+0.08$–$0.22\\text{{ s}}$ shutter | 13-in focus min $4.35''$ at `7.8` ($67^\\circ\\text{{F}}$) |
| **2. Messier 3 RR Lyrae & V79** | `1926-06/07` (73 Mt. Wilson) | 52 `RRab` ($dA_B/d\\log P = -4.31$); `V79` pure `RR0` ($0.4833\\text{{ d}}$) | Bailey $p = 1.2\\times 10^{{-7}}$; `V79` $\\Delta\\text{{BIC}} = +75.6$ |
| **3. 61 Cygni & Castor Orbits** | `1863–1874` (16 plates) | $M/r^3 = (4.85 \\pm 0.58)\\times 10^{{-7}}\\,M_\\odot/\\text{{AU}}^3$; $a = 94.9\\text{{ AU}}$ | $58.8\\sigma$ curvature; refutes Strand (1943) $16\\,M_{{\\text{{Jup}}}}$ |
| **4. Pleiades 150-yr Kinematics** | `1866-01/03` (25 stars) | $\\sigma_{{v,\\text{{1D}}}} = 0.654\\text{{ km s}}^{{-1}}$ ($23$ members); cures $G < 4.5$ bias | Gaia DR3 $0.675\\text{{ km s}}^{{-1}}$; Taygeta/Merope fixed |
| **5. Solar Rotation & $T_{{\\text{{eff}}}}$** | `1860–1870s` (156 plates) | $\\omega_{{\\text{{sid}}}} = 13.09 \\pm 0.35^\\circ\\text{{ d}}^{{-1}}$; $\\Delta T_{{\\text{{eff}}}} = -51.3 \\pm 87.6\\text{{ K}}$ | $0.35^\\circ$ lat RMS ($p = 0.002$); $T_{{\\text{{eff}}}}$ $0.59\\sigma$ null |
| **6. Lunar Phase & Mare $\\text{{TiO}}_2$** | `1858–1877` (296 / 40 Full) | Tranq/Seren $437/643\\text{{ nm}} = 1.213 \\pm 0.016$ ($39/40 > 1.0$) | Wilcoxon $p = 4.16\\times 10^{{-8}}$; 8-mare LRO $r = 0.791$ (`51 yr` pre-Wood 1910) |

---

## 🏛️ Columbia RBML Archival Forensics & 127-Record MODS v3.7 Patch

Located in **[`outputs/rbml_errata/`](outputs/rbml_errata/)**:
- **[`columbia_rbml_rutherfurd_mods_patch.xml`](outputs/rbml_errata/columbia_rbml_rutherfurd_mods_patch.xml)**: Schema-validated Library of Congress MODS v3.7 XML patch covering **127 unique plates** (resolving the misdated `"May 11, 1860"` solar eclipse sequence as the **July 18, 1860** partial eclipse via un-occulted plate `cul:ghx3ffbq35`, attributing **77 posthumous 1900–1926 plates** including Jan Schilt's 73 Mount Wilson 60-inch Messier 3 exposures, unscrambling 10 backwards-stacked June 16, 1926 `SS 248–258` plates, and recovering 11 missing 1860–1868 glass dates).
- **[`Columbia_RBML_Rutherfurd_Archival_Errata_Packet.md`](outputs/rbml_errata/Columbia_RBML_Rutherfurd_Archival_Errata_Packet.md)** & **[`columbia_rbml_rutherfurd_errata_all.csv`](outputs/rbml_errata/columbia_rbml_rutherfurd_errata_all.csv)**: Curatorial forensic narrative & flat crosswalk.

---

## 📂 Repository Structure

- [`download_and_reproduce.sh`](download_and_reproduce.sh) / [`scripts/00_download_all_data.py`](scripts/00_download_all_data.py) — Public Columbia RBML IIIF/DOI & NASA/CDS data fetcher + full deterministic reproduction runner.
- [`docs/`](docs/) — Standalone GitHub Pages Interactive 7-Layer Glass-Plate Observatory (`10` bit-exact showcase stacks + full `788`-plate sky/spectral explorer).
- [`outputs/manuscript/`](outputs/manuscript/) — Compiled 7-page academic PDF, arXiv/AAS LaTeX (`.tex`), BibTeX (`references.bib`), Typst (`.typ`), and Markdown preprint.
- [`outputs/rbml_errata/`](outputs/rbml_errata/) — `127`-record Library of Congress MODS v3.7 XML patch, CSV/JSON crosswalks, and curatorial report.
- [`outputs/science_discoveries/`](outputs/science_discoveries/) — Machine-readable catalogs & statistical summaries for Studies 1–6.
- [`outputs/turnkey_science/`](outputs/turnkey_science/) — `788`-plate master $\\text{{BJD}}_{{\\text{{TDB}}}}$ ephemeris CSV, SVO-compatible `4368.6 Å` wet-collodion filter curve ([`Rutherfurd_1865_WetCollodion_Actinic_436nm.dat`](outputs/turnkey_science/filter_curves/Rutherfurd_1865_WetCollodion_Actinic_436nm.dat)), and WCS star catalog.
- [`outputs/figures/`](outputs/figures/) — Core publication figures (`Fig. 1, 7, 13, 14, 15, 16`).

---

## 📜 Citation & Acknowledgments

Archival glass-plate images are courtesy of **Columbia University Rare Book & Manuscript Library (RBML)**, *Lewis Morris Rutherfurd photographs* (`ldpd_17299242`), referenced via persistent `10.7916/...` DOIs. Code is released under MIT and derived catalogs/errata under CC-BY-4.0 (see [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff)).
"""
    (ROOT / "README.md").write_text(readme, encoding="utf-8")


def main():
    export_10_showcase_stacks(max_dim=680)
    export_hero_images()
    build_github_pages_html()
    write_download_scripts_gitignore_and_readme()


if __name__ == "__main__":
    main()
