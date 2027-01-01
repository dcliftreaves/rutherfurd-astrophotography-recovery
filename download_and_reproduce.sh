#!/usr/bin/env bash
# ==============================================================================
# Deterministic Download & Full Reproduction Pipeline
# Repository: https://github.com/dcliftreaves/rutherfurd-astrophotography-recovery
#
# Keeps the Git repository < 25 MB while downloading all 788 archival glass-plate
# scans directly from Columbia University RBML's public IIIF / persistent DOIs
# (`10.7916/...`) and regenerating every 7-layer WebP stack, 12-HDU FITS cube,
# blind-solved NSO FTS solar spectrum, WCS astrometric solution, and figure.
#
# Usage:
#   ./download_and_reproduce.sh                  # Full 788-plate download + full pipeline
#   ./download_and_reproduce.sh --download-only  # Download all 788 plates & modern FITS/PDS only
#   ./download_and_reproduce.sh --showcase-only  # Fast 10-plate showcase download check
# ==============================================================================
set -euo pipefail

MODE="full"
if [[ "${1:-}" == "--download-only" ]]; then
  MODE="download_only"
elif [[ "${1:-}" == "--showcase-only" ]]; then
  MODE="showcase"
fi

if [[ "$MODE" == "showcase" ]]; then
  echo "[1/1] Fetching 10 flagship showcase plates + modern reference FITS/PDS..."
  python3 scripts/00_download_all_data.py --mode showcase
  exit 0
fi

echo "[1/7] Downloading all 788 Columbia RBML glass plates + IIIF manifests + modern reference FITS/PDS..."
python3 scripts/00_download_all_data.py --mode all

if [[ "$MODE" == "download_only" ]]; then
  echo "Done (--download-only). All 788 archival scans & reference datasets are ready in data/."
  exit 0
fi

echo "[2/7] Running Second Ave environment model, 7-layer bit-conserving decomposition & void masks (788 plates)..."
python3 scripts/03_environment_and_forward_model.py
python3 scripts/11_iterative_v2_clean_and_isolate_noise.py
python3 scripts/14_export_exact_additive_noise_layers_788.py
python3 scripts/19_zero_inpaint_sync_and_archival_packaging.py

echo "[3/7] Executing blind NSO Kitt Peak FTS spectroscopy, 3D space-motion astrometry, & LOLA lunar altimetry..."
python3 scripts/16_blind_solve_all_166_spectra.py
python3 scripts/17_multiepoch_astrometry_parallax_and_1926_solve.py
python3 scripts/18_selenographic_3d_stereo_elevation_vs_lola.py

echo "[4/7] Running void-safe empirical OTF deconvolution & building 12-HDU Turnkey researcher calibrations..."
python3 scripts/20_empirical_deconvolution_788.py
python3 scripts/21_turnkey_level2_calibrations_and_packaging.py
python3 scripts/22_make_fig13_and_verify_turnkey.py

echo "[5/7] Reproducing all 6 century-scale astrophysical investigations & Figures 14-16..."
python3 scripts/23_stellar_dynamical_and_m3_evolution_science.py
python3 scripts/24_solar_rotation_teff_and_lunar_phase_science.py
python3 scripts/25_sirius_1865_seeing_rbml_v2_and_bundle.py

echo "[6/7] Rebuilding full 788-plate local Interactive Glass-Plate Observatory..."
python3 scripts/06_build_interactive_observatory.py

echo "[7/7] Running turnkey researcher verification quickstart..."
python3 examples/quickstart_rutherfurd_turnkey.py
echo "Complete! All 788 7-layer stacks, FITS cubes, MODS v3.7 errata, figures, and discovery catalogs reproduced."
