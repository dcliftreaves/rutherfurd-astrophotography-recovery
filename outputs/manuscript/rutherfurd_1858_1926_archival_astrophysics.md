# Image Recovery and Exploratory Measurements from the Columbia Rutherfurd Glass-Plate Archive, 1858–1926

**Author:** D. Clift-Reaves  
**Preprint & Archival Errata Release:** `v2.0` (December 31, 2026)  
**Typeset PDF & LaTeX Sources:** `outputs/manuscript/rutherfurd_1858_1926_archival_astrophysics.pdf` · `rutherfurd_1858_1926_archival_astrophysics.tex` · `references.bib`

---

## Abstract

We examined 788 digitized records in the Columbia University Rutherfurd collection and propose 127 catalog amendments for curatorial review. Seven additive layers reconstruct a normalized, quantized image of each plate. Tests on ten examples recovered these values exactly. We report a period–amplitude relation in Messier 3 and a repeatable lunar contrast difference. Exposure dates, photographic response and plate geometry limit the physical interpretation of these measurements.

---

## 1. Introduction

Between 1858 and 1877, working from a private garden observatory behind his townhouse at 175 Second Avenue (corner of East 11th Street; $\phi = 40.7306^\circ\text{ N}, \lambda = 73.9866^\circ\text{ W}$) in Lower Manhattan, Lewis Morris Rutherfurd (1816–1892) pioneered quantitative astrophotography and solar diffraction spectroscopy (Rutherfurd 1865, 1872). Recognizing that visually corrected achromats suffered severe chromatic defocus at blue-violet wet-collodion wavelengths ($370$–$510\text{ nm}$), Rutherfurd constructed the world's first dedicated $11.25\text{-inch}$ ($286\text{ mm}, f \approx 3.88\text{ m}, 53.15''\text{ mm}^{-1}$) actinic photographic refractor in December 1864, followed in June 1868 by a $13\text{-inch}$ ($330\text{ mm}, f \approx 5.18\text{ m}, 39.82''\text{ mm}^{-1}$) photographic corrector objective, precision ruling engines for interference gratings, and a glass-circle screw measuring micrometer later reduced by Gould (1866/1888), Jacoby (1892), and Davis (1897).

Following Rutherfurd's donation of his instruments and plates to Columbia College (1883–1890), additional dry-plate series—including 1892 Carbutt-A exposures by Joseph T. Monell and 1926 Mount Wilson Observatory exposures measured at Columbia by Jan Schilt (1928)—were housed within the collection. Columbia University's Rare Book & Manuscript Library (RBML) digitized all 788 surviving glass negatives under open persistent DOIs (`ldpd_17299242`). Here we present a strictly bit-conserving physical recovery architecture, a 127-record MODS v3.7 forensic catalog patch, turnkey 12-HDU FITS researcher products, and six century-scale astrophysical investigations.

---

## 2. Archival Forensics and 127-Record MODS v3.7 Remediation

We compared catalog entries with inscriptions, sky geometry and object identifications. The proposed MODS amendments pass XML schema validation. Curators should review the historical evidence for each amendment before adoption.

| Erratum Category | Plates | Severity | Primary Forensic & Ephemeris Evidence |
| :--- | :---: | :---: | :--- |
| **Posthumous Creator Attribution (`1900–1926` Mt. Wilson / Lick)** | 67 | `HIGH` | Gaia DR3 WCS ($27.14''/\text{mm}$ = Mt. Wilson 60-in; Jan Schilt 1926) |
| **Posthumous + Reversed June 16, 1926 Stack (`SS 248–258`)** | 10 | `HIGH` | Glass slide inscriptions vs. reversed titles; RR Lyr roughness $p = 0.002$ |
| **July 18, 1860 Partial Solar Eclipse Misdated `"May 11, 1860"`** | 10 | `HIGH` | Two-circle chord fit ($R_M/R_\odot = 1.036$) + `cul:ghx3ffbq35` source |
| **J. T. Monell April 6, 1892 Carbutt-A Dry Plates (`RBML 29`)** | 6 | `MEDIUM` | Box provenance + commercial pre-cut gelatin dry-plate geometry |
| **Newly Recovered Cycle-10 Solar Glass Dates (`May 23–29, 1860`)** | 5 | `MEDIUM` | Diamond-stylus bottom-margin date & NYC LMT timestamp recovery |
| **Rutherfurd Micrometer Apparatus (`E. D. Bassford` Stand)** | 4 | `MEDIUM` | Mirror-inverted pedestal nameplate optical-density recovery |
| **13-Inch Objective Commissioning & Focus Plates (`1868`)** | 3 | `HIGH/MED` | June 14, 1868 $\varepsilon$ Lyr focus V-curve (`7.8` at $67^\circ\text{F}$) + Vega tests |
| **Lunar Phase Ephemeris & Century/Decade ISO Date Typos** | 6 | `HIGH` | New-Moon/below-horizon rejections + `1959/1970/1897` ISO fixes |
| **Misfiled Quiet-Sun Minimum Pair in Box Perseus (`Feb 3, 1866`)** | 2 | `HIGH` | Paired 12:00 & 12:12 NYC LMT spotless solar discs in stellar box |
| **61 Cygni Typos, Nighttime `[Sun?]`, Sirius Transit & Targets** | 14 | `HIGH/MED` | Barometer continuity, NSO FTS solve, Jan 31, 1866 Sirius drift |
| **Total Schema-Validated MODS v3.7 Patch Records** | **127** | --- | **100% XML schema well-formed (`ET.parse` verified)** |

---

## 3. Bit-Conserving Decomposition, Empirical Deconvolution, and Turnkey FITS

The raw term in the following identity denotes a normalized image quantized to eight bits per channel after resizing to at most 1,500 pixels on the long edge. The six nonnegative layers represent candidate borders, chromatic stains, broad gradients, annotations, defects and fine texture, respectively. Exact reconstruction tests the arithmetic of the partition. It cannot establish the chemical identity of a stain, restore the original scan or guarantee conservation of incident flux.
We use empirical response functions to sharpen the images and set masked pixels to zero. The exported quality mask derives from a dilated display mask and zero clean values. Check the original scan near mask boundaries. Narrower profiles alone cannot establish improved photometric accuracy.
The pipeline produces 12 showcase FITS cubes with 12 HDUs each. Of 788 ephemeris rows, 538 contain estimated barycentric dates. Some rely on assumed times and an approximate light-time correction. The modeled wet-collodion passband has an effective wavelength of 436.9 nm. Its applicability varies with the emulsion and instrument.

---

## 4. Image motion and focus

The January 31, 1866 Sirius trails measure 345.87, 692.21 and 692.98 pixels, consistent with the inscribed one- and two-minute exposures. We estimate 0.314″ transverse image motion and a zenith-equivalent width of 4.37″ under an assumed airmass scaling. Instrumental blur and motion may contribute. The exposure ratios alone cannot establish absolute shutter accuracy.
The June 14, 1868 focus sequence contains 17 measured images with a minimum width of 4.35″. The inscription identifies 7.8 as the preferred setting.

---

## 5. Century-Scale Stellar Dynamics and Globular Cluster Evolution

The reconstructed M3 sequence assigns 33, 23 and 17 plates to May 11, June 16 and June 17, 1926. For 40 of 73 plates the master table disagrees even after allowing for the UTC date rollover. The cadence fit uses known variable periods. Timing and phase estimates remain provisional pending logbook verification.

For 52 selected RRab stars the slope of amplitude against log period is −4.314 (r = −0.657, mean period 0.5673 days). Changing the faint cutoff from 15.88 to 16.00 gives 62 stars and a slope of −3.618. For V79, 72 measurements favor the fixed 0.483299-day model over the 0.358300-day alternative (R² of 0.7721 and 0.3485, respectively). A separate single-harmonic search peaks at 0.4963 days. Neither comparison excludes a secondary mode. A two-mode fit and alias tests are needed.

The 61 Cygni orbit fit uses ten relative positions from 1871–1874 and modern Gaia measurements. The estimated semimajor axis of 94.9 AU depends on a total-mass constraint of 1.33 ± 0.06 solar masses. At 4.9 years the reported 95 percent sensitivity limit is about 899 Jupiter masses. These observations cannot exclude the 16-Jupiter-mass companion proposed by Strand.

For 23 selected Pleiades members the fitted one-dimensional dispersion is 0.654 km/s. The Gaia comparison gives 0.675 km/s using a different estimator. Applying the Gaia dispersion estimator to the historical motions gives 0.819 km/s before correcting for noise. The plate transformation uses the same matched stars. Independent reference stars and a common error model are needed to assess bright-star biases.

---

## 6. 19th-Century Solar and Lunar Physics

Three candidate sunspot tracks on July 17–18, 1860 give a mean sidereal rate of 13.09 ± 0.35 degrees per day. The search admitted rates from 11.5 to 16.5 degrees per day and assumed a systematic floor of 0.35 degrees per day. Orientation errors may affect all tracks.

The six spectral line pairs give −51.3 ± 87.6 K. The uncertainty is the standard error across six pairs. The result is consistent with zero change. Shared calibration errors and uncertain plate response limit the comparison.

The lunar study measures disk contrast on 296 plates. For 40 near-full Moon plates from 26 dates, we compare the historical image with the red channel of a modern RGB mosaic, normalizing to Mare Serenitatis. The median ratio for Mare Tranquillitatis is 1.2128. Thirty-nine plates exceed unity, as do all 26 date medians. Illumination, image registration, photographic response and the spectral calibration of the modern mosaic could influence this contrast. A quantitative titanium interpretation requires independent radiometric and compositional validation.

---

## 7. Data Availability and Reproducibility

Columbia University RBML provides the source records through persistent DOIs. The repository includes analysis scripts, catalogs and proposed amendments. Treat the physical interpretations and timing estimates as exploratory until independent calibration and chronology checks are complete.
