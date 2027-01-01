# Bit-Conserving Recovery, Turnkey Calibration & Century-Scale Astrophysics from the 1858–1926 Columbia University Rutherfurd Glass-Plate Archive

[![Live Interactive 7-Layer Observatory](https://img.shields.io/badge/Live_Demo-Interactive_7--Layer_Observatory-2ea043?style=for-the-badge)](https://dcliftreaves.github.io/rutherfurd-astrophotography-recovery/)
[![7-Page Preprint PDF](https://img.shields.io/badge/Manuscript-7--Page_Journal_PDF-1f6feb?style=for-the-badge)](outputs/manuscript/rutherfurd_1858_1926_archival_astrophysics.pdf)
[![Columbia RBML MODS v3.7 Patch](https://img.shields.io/badge/Columbia_RBML-127--Record_MODS_v3.7_Patch-8957e5?style=for-the-badge)](outputs/rbml_errata/columbia_rbml_rutherfurd_mods_patch.xml)

End-to-end deterministic physical noise decomposition, archival catalog forensics, void-safe empirical Optical Transfer Function (OTF) deconvolution, turnkey Level-2/3 FITS calibration, and century-scale astrophysical analysis across all **788 digitized glass-plate negatives** (`1858–1926`) in the Columbia University Rare Book & Manuscript Library (RBML) *Lewis Morris Rutherfurd Photographs* collection ([`ldpd_17299242`](https://dlc.library.columbia.edu/lm_rutherfurd)).

---

## 🌐 Live Interactive 7-Layer Glass-Plate Observatory (GitHub Pages)

Explore the archive directly in your browser at:  
👉 **[https://dcliftreaves.github.io/rutherfurd-astrophotography-recovery/](https://dcliftreaves.github.io/rutherfurd-astrophotography-recovery/)**

- **Enable-able Bit-Exact Additive Layers (`Clean + Σ L₁..L₆ ≡ Raw` to `0/255 DN`):** Toggle, solo, or fade every physical degradation layer (`L1` bevel/delamination, `L2` chromatic $\text{Ag}_2\text{S}$ tarnish, `L3` collodion hand-pour waves, `L4` diamond-stylus/graphite inscriptions, `L5` pinholes/cracks, `L6` halide grain, and `DQ_VOIDMASK` detached-emulsion voids with **0 fabricated pixels**) plus **Empirical Void-Safe OTF Deconvolution** across **10 bundled showcase plates**.
- **Full 788-Plate Searchable Archive, 175 Second Ave Sky Dome & 140 Calibrated Solar Spectra:** Browse every record's calibrated $\text{BJD}_{\text{TDB}}$ ephemeris, 1858–1877 Lower Manhattan sky dome, inscribed thermometer/barometer logs, 1D NSO Kitt Peak FTS wavelength-solved solar spectrum, and live Columbia University RBML IIIF scan.

---

## ⚡ Quick Start: One-Command Download & Full Reproduction

To keep this Git repository lightweight (**`< 25 MB`**) while respecting Columbia University RBML's stewardship of the master archival scans, all `31.6 GB` of raw glass-plate images, external FITS/PDS cubes, and per-plate 12-HDU FITS / 7-layer WebP products are fetched and rebuilt automatically from Columbia's public `10.7916/...` DOIs via **[`download_and_reproduce.sh`](download_and_reproduce.sh)**:

```bash
git clone https://github.com/dcliftreaves/rutherfurd-astrophotography-recovery.git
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
| **1. NYC Seeing & 13-in Focus** | `1866-01-31` / `1868-06-14` (2) | $\sigma_{\text{atm}} = 0.314''$; $4.37''$ zenith FWHM; $+0.08$–$0.22\text{ s}$ shutter | 13-in focus min $4.35''$ at `7.8` ($67^\circ\text{F}$) |
| **2. Messier 3 RR Lyrae & V79** | `1926-06/07` (73 Mt. Wilson) | 52 `RRab` ($dA_B/d\log P = -4.31$); `V79` pure `RR0` ($0.4833\text{ d}$) | Bailey $p = 1.2\times 10^{-7}$; `V79` $\Delta\text{BIC} = +75.6$ |
| **3. 61 Cygni & Castor Orbits** | `1863–1874` (16 plates) | $M/r^3 = (4.85 \pm 0.58)\times 10^{-7}\,M_\odot/\text{AU}^3$; $a = 94.9\text{ AU}$ | $58.8\sigma$ curvature; refutes Strand (1943) $16\,M_{\text{Jup}}$ |
| **4. Pleiades 150-yr Kinematics** | `1866-01/03` (25 stars) | $\sigma_{v,\text{1D}} = 0.654\text{ km s}^{-1}$ ($23$ members); cures $G < 4.5$ bias | Gaia DR3 $0.675\text{ km s}^{-1}$; Taygeta/Merope fixed |
| **5. Solar Rotation & $T_{\text{eff}}$** | `1860–1870s` (156 plates) | $\omega_{\text{sid}} = 13.09 \pm 0.35^\circ\text{ d}^{-1}$; $\Delta T_{\text{eff}} = -51.3 \pm 87.6\text{ K}$ | $0.35^\circ$ lat RMS ($p = 0.002$); $T_{\text{eff}}$ $0.59\sigma$ null |
| **6. Lunar Phase & Mare $\text{TiO}_2$** | `1858–1877` (296 / 40 Full) | Tranq/Seren $437/643\text{ nm} = 1.213 \pm 0.016$ ($39/40 > 1.0$) | Wilcoxon $p = 4.16\times 10^{-8}$; 8-mare LRO $r = 0.791$ (`51 yr` pre-Wood 1910) |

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
- [`outputs/turnkey_science/`](outputs/turnkey_science/) — `788`-plate master $\text{BJD}_{\text{TDB}}$ ephemeris CSV, SVO-compatible `4368.6 Å` wet-collodion filter curve ([`Rutherfurd_1865_WetCollodion_Actinic_436nm.dat`](outputs/turnkey_science/filter_curves/Rutherfurd_1865_WetCollodion_Actinic_436nm.dat)), and WCS star catalog.
- [`outputs/figures/`](outputs/figures/) — Core publication figures (`Fig. 1, 7, 13, 14, 15, 16`).

---

## 📜 Citation & Acknowledgments

Archival glass-plate images are courtesy of **Columbia University Rare Book & Manuscript Library (RBML)**, *Lewis Morris Rutherfurd photographs* (`ldpd_17299242`), referenced via persistent `10.7916/...` DOIs. Code is released under MIT and derived catalogs/errata under CC-BY-4.0 (see [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff)).
