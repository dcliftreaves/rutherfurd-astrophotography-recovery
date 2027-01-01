# Columbia Rutherfurd glass plates, 1858–1926

[![Live Interactive 7-Layer Observatory](https://img.shields.io/badge/Live_Demo-Interactive_7--Layer_Observatory-2ea043?style=for-the-badge)](https://dcliftreaves.github.io/rutherfurd-astrophotography-recovery/)
[![Preprint PDF](https://img.shields.io/badge/Manuscript-Preprint_PDF-1f6feb?style=for-the-badge)](outputs/manuscript/rutherfurd_1858_1926_archival_astrophysics.pdf)
[![Columbia RBML MODS v3.7 Patch](https://img.shields.io/badge/Columbia_RBML-127--Record_MODS_v3.7_Patch-8957e5?style=for-the-badge)](outputs/rbml_errata/columbia_rbml_rutherfurd_mods_patch.xml)

This project examines 788 digitized records from [Columbia University RBML’s Lewis Morris Rutherfurd Photographs collection](https://dlc.library.columbia.edu/lm_rutherfurd). It provides additive image layers, proposed catalog corrections and six exploratory studies.

**Timing warning.** For 40 of the 73 M3 plates, the [reconstructed sequence](outputs/science_discoveries/m3_1926_unscrambled_73plate_chronology.csv) and [master ephemeris](outputs/turnkey_science/rutherfurd_788_turnkey_master_ephemeris.csv) disagree on the observing night even after accounting for midnight UTC. Check logbooks before using these dates for period work.

## Image products and limits

- The [interactive viewer](https://dcliftreaves.github.io/rutherfurd-astrophotography-recovery/) has ten bundled examples and a searchable catalog. The clean image plus six layers reconstructs a resized, normalized eight-bit image. Ten examples passed a pixel-by-pixel check. Labels such as tarnish and grain describe proposed origins of the signal.
- The master table has 788 rows and 538 estimated barycentric dates. Some times are assumptions. The pipeline builds 12 showcase FITS cubes with 12 HDUs each and provides 140 resampled solar spectra.
- The modeled wet-collodion response and derived fluxes require calibration against independent data. The image processing cannot recover missing emulsion.

## Download and processing

Use Python 3.10 or later. The downloader retrieves JPEG derivatives and external references. The reviewed JPEG set occupied about 1.04 GB. Intermediate products need additional space. The runner uses checked-in results including the errata and does not rebuild the manuscript. Check download warnings before using the outputs.

```bash
git clone https://github.com/dcliftreaves/rutherfurd-astrophotography-recovery.git
cd rutherfurd-astrophotography-recovery
python3 -m pip install -r requirements.txt

# Option A: Showcase download (10 flagship showcase plates + modern reference data)
./download_and_reproduce.sh --showcase-only

# Option B: Download all 788 Columbia RBML glass plates + IIIF manifests + NASA LOLA / DSS2 FITS only
./download_and_reproduce.sh --download-only

# Option C: Run the analysis pipeline and build showcase FITS cubes
./download_and_reproduce.sh
```

---

## Exploratory results

See the [revised preprint](outputs/manuscript/rutherfurd_1858_1926_archival_astrophysics.pdf) and [machine-readable results](outputs/science_discoveries/). The following qualifications apply to the original figure labels and catalogs.

| Study | Estimate | Interpretation |
| --- | --- | --- |
| Sirius and focus | 0.314″ transverse motion and 4.37″ zenith-equivalent width | Instrumental blur and motion may contribute. The inscription gives the 7.8 focus setting. |
| M3, May–June 1926 | 52 selected RRab stars give a period–amplitude slope of −4.31 | V79 favors 0.4833 over 0.3583 days in a fixed-period comparison. The free search peaks at 0.4963 days. Secondary pulsation remains possible. |
| 61 Cygni, 1871–1874 | Ten relative positions give a fitted semimajor axis of 94.9 AU under a mass constraint | The reported 95% limit at 4.9 years is about 899 Jupiter masses. These plates cannot rule out Strand’s proposed 16-Jupiter-mass companion. |
| Pleiades | 0.654 km/s for 23 members versus 0.675 km/s from Gaia | The estimators differ and the reference stars overlap. Independent validation is needed before inferring a Gaia bias. |
| Solar rotation and temperature | 13.09 ± 0.35 degrees/day from three selected tracks and −51.3 ± 87.6 K from six line pairs | The rotation fit uses a restricted range. The temperature estimate is consistent with zero change. |
| Lunar contrast | Median ratio 1.213 across 40 plates on 26 dates | The historical image and modern RGB mosaic show repeatable contrast. Its relationship to titanium abundance remains uncalibrated. |

## 🏛️ Columbia RBML Archival Forensics & 127-Record MODS v3.7 Patch

Located in **[`outputs/rbml_errata/`](outputs/rbml_errata/)**:
- **[`columbia_rbml_rutherfurd_mods_patch.xml`](outputs/rbml_errata/columbia_rbml_rutherfurd_mods_patch.xml)**: Schema-validated Library of Congress MODS v3.7 XML patch proposing changes for **127 unique plates** (reassessing the misdated `"May 11, 1860"` solar eclipse sequence as the **July 18, 1860** partial eclipse via un-occulted plate `cul:ghx3ffbq35`, attributing **77 posthumous 1900–1926 plates** including Jan Schilt's 73 Mount Wilson 60-inch Messier 3 exposures, proposing a revised order for 10 backwards-stacked June 16, 1926 `SS 248–258` plates, and suggesting 11 missing 1860–1868 glass dates).
- **[`Columbia_RBML_Rutherfurd_Archival_Errata_Packet.md`](outputs/rbml_errata/Columbia_RBML_Rutherfurd_Archival_Errata_Packet.md)** & **[`columbia_rbml_rutherfurd_errata_all.csv`](outputs/rbml_errata/columbia_rbml_rutherfurd_errata_all.csv)**: Curatorial forensic narrative & flat crosswalk.

---

## 📂 Repository Structure

- [`download_and_reproduce.sh`](download_and_reproduce.sh) / [`scripts/00_download_all_data.py`](scripts/00_download_all_data.py) — Public Columbia RBML IIIF/DOI & NASA/CDS data fetcher + processing runner.
- [`docs/`](docs/) — Standalone GitHub Pages Interactive 7-Layer Glass-Plate Observatory (`10` normalized showcase stacks + full `788`-plate sky/spectral explorer).
- [`outputs/manuscript/`](outputs/manuscript/) — Compiled preprint PDF, arXiv/AAS LaTeX (`.tex`), BibTeX (`references.bib`), Typst (`.typ`), and Markdown preprint.
- [`outputs/rbml_errata/`](outputs/rbml_errata/) — `127`-record Library of Congress MODS v3.7 XML patch, CSV/JSON crosswalks, and curatorial report.
- [`outputs/science_discoveries/`](outputs/science_discoveries/) — Machine-readable catalogs & statistical summaries for Studies 1–6.
- [`outputs/turnkey_science/`](outputs/turnkey_science/) — `788`-plate master $\text{BJD}_{\text{TDB}}$ ephemeris CSV, SVO-compatible `4368.6 Å` wet-collodion filter curve ([`Rutherfurd_1865_WetCollodion_Actinic_436nm.dat`](outputs/turnkey_science/filter_curves/Rutherfurd_1865_WetCollodion_Actinic_436nm.dat)), and WCS star catalog.
- [`outputs/figures/`](outputs/figures/) — Core publication figures (`Fig. 1, 7, 13, 14, 15, 16`).

---

## 📜 Citation & Acknowledgments

Archival glass-plate images are courtesy of **Columbia University Rare Book & Manuscript Library (RBML)**, *Lewis Morris Rutherfurd photographs* (`ldpd_17299242`), referenced via persistent `10.7916/...` DOIs. Code is released under MIT and derived catalogs/errata under CC-BY-4.0 (see [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff)).
