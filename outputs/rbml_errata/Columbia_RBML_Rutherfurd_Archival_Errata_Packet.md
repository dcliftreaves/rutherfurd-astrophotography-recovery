# Archival Errata & Astrophysical Forensics Packet: Lewis Morris Rutherfurd Photographs (`cul-4362131` / `lm_rutherfurd`)

**Prepared for:** Rare Book & Manuscript Library (RBML) & Digital Library Collections, Columbia University Libraries  
**Collection Audited:** *Lewis Morris Rutherfurd photographs* (`https://dlc.library.columbia.edu/lm_rutherfurd`, **788 digitized glass-plate records**)  
**Machine-Ingestible Deliverables:** `columbia_rbml_rutherfurd_errata_all.csv`, `columbia_rbml_rutherfurd_errata_all.json`, and Library of Congress MODS v3.7 patch `columbia_rbml_rutherfurd_mods_patch.xml`  
**Methodology:** Automated topocentric ephemeris cross-verification from Rutherfurd's 175 Second Avenue observatory ($40.7306^\circ\text{ N}, 73.9866^\circ\text{ W}$), geometric solar/lunar limb circle-fitting, blind NSO/Kitt Peak FTS solar wavelength calibration ($140$ plates), Gaia DR3 proper-motion & Mount Wilson WCS astrometry, and optical-density contrast recovery of diamond/graphite glass inscriptions.

---

## Executive Summary of Identified Catalog Errata (`v2.0` Release)

Across all **788 records**, forensic audit identified **127 actionable catalog amendments** across **127 unique records** (`columbia_rbml_rutherfurd_mods_patch.xml`, `127` validated `<mods>` elements):

| Erratum Category | Amendments | Severity | Recommended Cataloging Action |
| :--- | :---: | :---: | :--- |
| **Posthumous Creator Attribution (1900–1926 Plate)** | 67 | `HIGH` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Posthumous Creator Attribution + Reversed June 16, 1926 Catalog Stack Fix (`SS 248`–`SS 258`)** | 10 | `HIGH` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Ephemeris Date Correction (July 18, 1860 Solar Eclipse Sequence Nos. 1–10)** | 10 | `HIGH` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Box-Attributed Non-Rutherfurd Creator (J. T. Monell 1892 Carbutt-A Dry Plates)** | 6 | `MEDIUM` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Missing Glass Date & Timestamp Recovery on Cycle-10 Solar Plates (`May 23–29, 1860`)** | 5 | `MEDIUM` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Instrument & Provenance Identification ([Apparatus])** | 4 | `MEDIUM` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Historic 13-Inch Photographic Objective First-Summer Commissioning & Focus Plates (`1868`)** | 3 | `HIGH`/`MEDIUM` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Handwriting & Lunar Ephemeris Date Correction** | 3 | `HIGH` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Catalog Century/Decade Date Typo Correction** | 3 | `HIGH` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Misfiled Quiet-Sun Cycle-Minimum Solar Pair in Box Perseus (`Feb 3, 1866`)** | 2 | `HIGH` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Deciphered '[illegible]' Scientific Inscription** | 2 | `MEDIUM` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Meteorological Inscription Transcription Fix** | 2 | `LOW` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Astronomical Target Transcription Fix** | 2 | `MEDIUM`/`LOW` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Handwriting & Meteorological Sequence Date Correction (61 Cygni)** | 2 | `HIGH` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Missing Glass Date & Binary Exposure-Ladder Recovery (`Castor`, `Dec 18, 1863`)** | 1 | `HIGH` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Archival Box Misfiling & Missing Date (`Jan 31, 1866` Sirius Meridian Transit in `RBML 37`)** | 1 | `HIGH` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Archival Box Misfiling (`Aug 4, 1876` Double Moon in Solar Spectrum Box)** | 1 | `LOW` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Object Misidentification ([Sun?] at Night -> Full Moon / Lunar Eclipse)** | 1 | `HIGH` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **Object Misidentification & Box Date-Contamination Source ([Solar Eclipse] -> May 11, 1860 [Sun])** | 1 | `HIGH` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |
| **19th-Century Astronomical Day Reckoning Note** | 1 | `MEDIUM` | Apply `columbia_rbml_rutherfurd_mods_patch.xml` / CSV crosswalk |

---

## 1. Smoking-Gun Resolution of the 11 "May 11, 1860" `[Solar Eclipse]` Records (`RBML 22`)

Eleven glass negatives in **`Box no. Sun and eclipse No 6 (RBML 22)`** carry `origin_info_date_created_ssm = 1860-05-11` (`May 11, 1860`) and title `[Solar Eclipse]`. Combined ephemeris, limb-chord geometry, and raw scan inspection resolves both the true date **and** how the error entered Columbia's catalog:

1. **The Smoking-Gun Contamination Source (`cul:ghx3ffbq35` = Authentic `May 11, 1860` Un-Occulted `[Sun]`):** Columbia's catalog note on `cul:ghx3ffbq35` states: *"in the middle of the other similar solar eclipse images; Transcribed from slide: [illegible]"*. Direct visual inspection of the $8958 \times 7216$ glass scan proves `cul:ghx3ffbq35` has **zero lunar occultation bite**—it is a full $360^\circ$ un-occulted solar disc showing Cycle-10 sunspots, diamond-etched **`May 11 . 1860`** along the bottom edge! Stored in the middle of the 10 undated eclipse plates in `RBML 22`, its `May 11, 1860` date cross-contaminated the 10 eclipse records while `[Solar Eclipse]` cross-contaminated `cul:ghx3ffbq35`.
2. **Complete 10-Plate `July 18, 1860` Morning Partial Solar Eclipse Sequence (`No. 1`–`No. 10`, Including Missing `No. 2` = `cul:cz8w9gj53d`):** On May 11, 1860 the Moon was near Last Quarter ($98.71^\circ$ from the Sun; $0.000$ eclipse globally). Two-circle limb fitting across the **10 true eclipse negatives** recovers the complete `07:24–08:47 AM NYC LMT` **July 18, 1860** partial solar eclipse chord curve ($0.158 \to 0.272 \to 0.482 \to 0.290$, $R_M/R_\odot = 1.036 \pm 0.007$ vs. $0.489$ theoretical peak at $08\text{:}10\text{ LMT}$). Moreover, unnumbered plate **`cul:cz8w9gj53d`** ($\text{mag} = 0.272$, occultation PA $= -110.0^\circ$) falls strictly between `No. 1` (`cul:mcvdnck1z4`, $\text{mag} = 0.158$, PA $= -123.3^\circ$) and `No. 3` (`cul:9zw3r22h41`, $\text{mag} = 0.363$, PA $= -109.5^\circ$), proving it is the missing **Exposure `No. 2`**!
3. **Pre-Eclipse Afternoon Plate (`cul:msbcc2fzzk`, `July 17, 1860 | 2 20`):** Prior to 1925, the *astronomical day* ran noon-to-noon, so `July 17` at `2:20 PM` marked the start of the astronomical day encompassing the morning eclipse of civil `July 18, 1860`.

---

## 2. Three ISO Century/Decade Date Typos, Nighttime `[Sun?]`, & Lunar Ephemeris Fixes

- **`cul:2rbnzs7r0j`** (`DOI:10.7916/s8dv-zp83`, *Box no. Moon No 73 (RBML 09), Item no. 14*):  
  - **Current:** `Mar 9, 1858 (1858-03-09)` $\rightarrow$ **Proposed:** `March 9, 1859 (1859-03-09)`  
  - **Evidence:** Direct visual inspection of the 8209×8240 glass scan shows Rutherfurd's diamond-stylus inscription clearly reads 'March 9. 1859 . 35 S' (matching companion plate cul:pg4f4qrpjp 'March 9, 1859 | 30 S' in the same box RBML 09). Ephemeris confirmation: on March 9, 1858 evening (20:30 LMT) the Moon was a waning crescent at -75.1° below the NYC horizon, whereas on March 9, 1859 evening it was a 27.2% waxing crescent at +31.2° altitude matching the photographed phase!
- **`cul:d51c5b042c`** (`DOI:10.7916/p9b1-qr63`, *Box no. Moon No 56 (RBML 2), Item no. 11*):  
  - **Current:** `Textual: Feb 19, 187[0] | ISO: 1970-02-19` $\rightarrow$ **Proposed:** `Feb 19, 187[0] (ISO: 1870-02-19)`  
  - **Evidence:** Normalized ISO date field carries a 100-year century typo ('1970-02-19') contradicting Columbia's own textual date 'Feb 19, 187[0]' in Moon No 56 (RBML 2). On Feb 19, 1870 the waning gibbous Moon (82% illuminated) matched the plate phase.
- **`cul:dv41ns20kp`** (`DOI:10.7916/w9c3-cq15`, *Box no. Sun and eclipse No 6 (RBML 22), Item no. 2*):  
  - **Current:** `[Sun?] (Feb 16, 1859, inscribed 'Transcribed from slide: 11 P M')` $\rightarrow$ **Proposed:** `[Moon — Full Moon preceding Total Lunar Eclipse of Feb 17, 1859]`  
  - **Evidence:** Inscribed '11 P M' on 1859-02-16: Sun altitude in Manhattan was -57.1° (deep night!), whereas the Full Moon (99.9% illuminated, 30 min after companion Moon plate cul:gmsbcc2pg2 and hours before the Feb 17, 1859 Total Lunar Eclipse!) stood high overhead at Alt 59.7°, Az 149.7°.
- **`cul:fn2z34tvkt`** (`DOI:10.7916/11xt-4160`, *Box no. 61 Cygni No 20 (RBML 38), Item no. 11*):  
  - **Current:** `Nov 22, 1870 (1870-11-22)` $\rightarrow$ **Proposed:** `Nov 22, 1873 (1873-11-22)`  
  - **Evidence:** Inscribed '61 Cygni / No 11 / Bar 30.392 / Att. ther 38 / Exp 37 / Tele 40': falls sequentially between No. 10 (Nov 20, 1873) and Nos. 12 & 13 (Nov 22, 1873, cul:c2fqz619fk & cul:41ns1rnhn7), sharing identical barometer (30.392 inHg) and temperatures (38/37/40 °F).
- **`cul:gmsbcc2pg2`** (`DOI:10.7916/0g6e-vx37`, *Box no. Moon No 73 (RBML 09), Item no. 7*):  
  - **Current:** `Feb 16, 1959 (1959-02-16)` $\rightarrow$ **Proposed:** `Feb 16, 1859 (1859-02-16, 10:30 PM LMT)`  
  - **Evidence:** Cataloged as 'Feb 16, 1959 (1959-02-16)' — a 100-year transcription typo. Direct scan inspection of the glass margin in Moon No 73 (RBML 09) reads 'Feby 16 . 10 1/2 P M 1859', proving this is Rutherfurd's Full Moon exposure taken 30 minutes before companion plate cul:dv41ns20kp ('Feb 16, 1859 | 11 P M') on the night of the Feb 17, 1859 Total Lunar Eclipse!
- **`cul:gxd2547n7b`** (`DOI:10.7916/f3w7-x735`, *Box no. 61 Cygni No 20 (RBML 38), Item no. 17*):  
  - **Current:** `June 12 1874 | Note: 61 Cygni June 12, 1871 / No 17` $\rightarrow$ **Proposed:** `June 2, 1874 (1874-06-02) | 61 Cygni June 2, 1874 / No 17`  
  - **Evidence:** Inscribed 'No 17 / Bar 29.950 / Att ther 71 / Ext 69': immediately follows No. 16 (June 2, 1874, cul:gmsbcc2pg4) with identical barometer (29.950 inHg) and thermometers (71/69 °F), preceding Nos. 18-20 (June 13, 1874, Bar 30.300, Ther 59 °F).
- **`cul:mkkwh710x7`** (`DOI:10.7916/myeg-s680`, *Box no. Pleiades, Procyon, e Orionis, Praesepe No 33 (RBML 36), Item no. 36*):  
  - **Current:** `Textual: [Feb?] 27, 1867 | ISO: 1897-02-27` $\rightarrow$ **Proposed:** `Feb 27, 1867 (ISO: 1867-02-27)`  
  - **Evidence:** Normalized ISO date field carries a 30-year typo ('1897-02-27') contradicting Columbia's textual date '[Feb?] 27, 1867' and Rutherfurd's diamond inscription 'No 17 / Pliades [sic] / 27 . 1867 / 6 8 00 - 6 12 00 ST'. Gaia DR3 proper-motion astrometry confirms epoch 1867.16.
- **`cul:wm37pvmmvq`** (`DOI:10.7916/3p0g-a824`, *Box no. Moon No 42 (RBML 4), Item no. 18*):  
  - **Current:** `Nov [29?], 1864 (1864-11-29) | open 6 1/2 secs / Hazy` $\rightarrow$ **Proposed:** `Nov 19, 1864 (1864-11-19) | Transcribed from slide: Nov 19. 1864 open 6 1/2 secs / Hazy`  
  - **Evidence:** Ephemeris audit flagged Nov 29, 1864 as an unobservable New Moon (0.81% illumination, 10.3° from Sun), whereas the plate shows a ~60% Waning Gibbous/Last Quarter Moon. Direct scan inspection confirms the date digit reads 'Nov 19. 1864' with exposure note 'open 6 1/2 secs / Hazy' (on Nov 19, 1864 the waning gibbous/last-quarter Moon matched the imaged phase).
- **`cul:zw3r2287kc`** (`DOI:10.7916/fxna-gt88`, *Box no. Moon No 68 (RBML 28), Item no. 18*):  
  - **Current:** `March 11, 1861 (1861-03-11) | 25 S / 8 1/2ap elongation` $\rightarrow$ **Proposed:** `March 12, 1862 (1862-03-12) | Transcribed from slide: March 12 1862  25, S . / 8 1/2 ap elongator`  
  - **Evidence:** Ephemeris audit flagged March 11, 1861 as an unobservable New Moon (0.42% illumination, 7.4° from Sun), whereas the plate shows an ~84% Waxing Gibbous Moon. Direct scan inspection reveals Rutherfurd etched 'March 12 1862  25, S . / 8 1/2 ap elongator' (referring to his focal-plane amplifying/Barlow lens 'elongator', matching companion 1862 lunar plates in RBML 28!).

---

## 3. Deciphered `[illegible]` Inscriptions, Instrument Identification & Box Misfilings

- **`cul:00000006wq`** (`DOI:10.7916/atq6-ma47`): `Transcribed from slide: [measurement marks] / 13 / [illegible] / F` $\rightarrow$ **`Transcribed from slide: [measurement marks] / 13 / 'Iron / 'F`** — High-resolution (9216×7014) handwriting inspection + blind NSO FTS solar wavelength calibration (R ≈ 23,000, line-centroid RMS = 0.19 Å) proves the cursive label beneath the central line reads "'Iron", pointing directly to the solar Fe I 4918.99 / 4920.51 Å doublet adjacent to "'F" (H-beta 4861.33 Å).
- **`cul:0vt4b8h2d5`** (`DOI:10.7916/k7rz-bk97`): `[Apparatus] (no instrument description)` $\rightarrow$ **`[Apparatus: Rutherfurd Glass-Circle Screw Measuring Micrometer on E. D. Bassford (Cooper Institute, N.Y.) Stand]`** — Optical-density inversion & mirror-reversal correction of the pedestal nameplate on cul:0vt4b8h2d5/cul:w6m905qpnv reveals 'E. D. BASSFORD / N.Y. / COOPER INSTITUTE' (Edward D. Bassford's House-Furnishing Bazaar at Cooper Union, 3 blocks from Rutherfurd's 11th St & 2nd Ave observatory), supporting Rutherfurd's precision glass-circle screw micrometer.
- **`cul:1vhhmgqwcf`** (`DOI:10.7916/3jx9-vp55`): `Transcribed from slide: Castor / 2 S / 11.40 P.M., Ther 28 Nar 30.55` $\rightarrow$ **`Transcribed from slide: Castor / 2 S / 11.40 P.M., Ther 28 Bar 30.55`** — Rutherfurd's standard barometric pressure notation ('Bar 30.55' inches of mercury = 1034.5 hPa).
- **`cul:2rbnzs7r0k`** (`DOI:10.7916/gc0s-9k51`): `[untitled] | Transcribed from slide: Y [gamma] Levnis [?] / 4 1/2 sec 10 52 PM` $\rightarrow$ **`[Gamma Leonis (Algieba)] | Transcribed from slide: Y [gamma] Leonis / 4 1/2 sec 10 52 PM`** — Cursive 'γ Leonis' (Gamma Leonis / Algieba visual binary, 4.5s exposure at 10:52 PM, companion to cul:15dv41p124).
- **`cul:3bk3j9kn3j`** (`DOI:10.7916/wtve-qr06`): `Box: Solar Spectrum | Title: [Double Moon] (Aug 4, 1876)` $\rightarrow$ **`Cross-reference to Lunar series (stereoscopic/double-exposure Moon plate housed in Solar Spectrum box)`** — Confirmed visually as a double-exposure lunar negative ('Aug 4, 1876 / 12, 05') physically housed inside the unnumbered Solar Spectrum box.
- **`cul:7m0cfxpwsv`** (`DOI:10.7916/ax45-rk76`): `Transcribed from slide: 61 Cygni / No. 7, / Bar 30.328 / Tjer Att 33[degree symbol] / " aut. 32[degree symbol] / " au tele 33[degree symbol] / [illegible] 7.9 / 1 Ex 00h, 40m, 50s / 2 " 00, 45, 55 / (5 m) / Measured October 1874; Starfield measurements described in "The Rutherfurd Photographic Measures of Sixty-five Stars near 61 Cygni" by Herman S. Davis in the Annals of the New York Academy of Sciences, 1897 v. 10. https://archive.org/details/annalsofnewyo10189798newy/page/72/mode/2up` $\rightarrow$ **`Transcribed from slide: 61 Cygni / No. 7, / Bar 30.328 / Ther Att 33[degree symbol] / " aut. 32[degree symbol] / " au tele 33[degree symbol] / [illegible] 7.9 / 1 Ex 00h, 40m, 50s / 2 " 00, 45, 55 / (5 m) / Measured October 1874; Starfield measurements described in "The Rutherfurd Photographic Measures of Sixty-five Stars near 61 Cygni" by Herman S. Davis in the Annals of the New York Academy of Sciences, 1897 v. 10. https://archive.org/details/annalsofnewyo10189798newy/page/72/mode/2up`** — Rutherfurd's standard attached barometer thermometer notation ('Ther Att 33°' F).
- **`cul:dbrv15f31x`** (`DOI:10.7916/ne3h-jr42`): `[Apparatus] (no instrument description)` $\rightarrow$ **`[Apparatus: Rutherfurd Glass-Circle Screw Measuring Micrometer on E. D. Bassford (Cooper Institute, N.Y.) Stand]`** — Optical-density inversion & mirror-reversal correction of the pedestal nameplate on cul:0vt4b8h2d5/cul:w6m905qpnv reveals 'E. D. BASSFORD / N.Y. / COOPER INSTITUTE' (Edward D. Bassford's House-Furnishing Bazaar at Cooper Union, 3 blocks from Rutherfurd's 11th St & 2nd Ave observatory), supporting Rutherfurd's precision glass-circle screw micrometer.
- **`cul:dv41ns20km`** (`DOI:10.7916/25bf-fe97`): `Transcribed from slide: 13 / [illegible] / E / [measurement marks]` $\rightarrow$ **`Transcribed from slide: 13 / [Iron] / F / [measurement marks]`** — Blind NSO/Kitt Peak FTS solar cross-correlation (r = 0.890 across 4824.8-5068.2 A) proves this plate records Rutherfurd Section 13 centered on Fraunhofer F (H-beta 4861.33 A), identical in bandpass to cul:00000006wq ('13 / Iron / F'); cursive 'F' was misread as 'E'.
- **`cul:pc866t1q0d`** (`DOI:10.7916/2c90-c198`): `[Apparatus] (no instrument description)` $\rightarrow$ **`[Apparatus: Rutherfurd Glass-Circle Screw Measuring Micrometer on E. D. Bassford (Cooper Institute, N.Y.) Stand]`** — Optical-density inversion & mirror-reversal correction of the pedestal nameplate on cul:0vt4b8h2d5/cul:w6m905qpnv reveals 'E. D. BASSFORD / N.Y. / COOPER INSTITUTE' (Edward D. Bassford's House-Furnishing Bazaar at Cooper Union, 3 blocks from Rutherfurd's 11th St & 2nd Ave observatory), supporting Rutherfurd's precision glass-circle screw micrometer.
- **`cul:vdncjsxtv6`** (`DOI:10.7916/4b7v-b692`): `Box: Solar Spectrum No 79 (RBML 37) | Title: Sirius Crossing the Meridian` $\rightarrow$ **`Reclassify as Stellar Meridian-Drift Astrometric Plate (Jan 31, 1866; 2m, 1m & 2m trails of Sirius), not Solar Spectrum`** — Visual recovery reveals three parallel diagonal meridian star-drift trails inscribed 'Sirius crossing meridian / Jan'y 31 1866 / 2m, 1m & 2m', misfiled inside Solar Spectrum No 79.
- **`cul:w6m905qpnv`** (`DOI:10.7916/8jnw-f121`): `[Apparatus] (no instrument description)` $\rightarrow$ **`[Apparatus: Rutherfurd Glass-Circle Screw Measuring Micrometer on E. D. Bassford (Cooper Institute, N.Y.) Stand]`** — Optical-density inversion & mirror-reversal correction of the pedestal nameplate on cul:0vt4b8h2d5/cul:w6m905qpnv reveals 'E. D. BASSFORD / N.Y. / COOPER INSTITUTE' (Edward D. Bassford's House-Furnishing Bazaar at Cooper Union, 3 blocks from Rutherfurd's 11th St & 2nd Ave observatory), supporting Rutherfurd's precision glass-circle screw micrometer.
- **`cul:wstqjq2ks4`** (`DOI:10.7916/7ywx-h408`): `[Orionis?] | Transcribed from slide: Q Orionis [?] / 3m x 3` $\rightarrow$ **`[Theta Orionis (Orion's Sword / Trapezium)] | Transcribed from slide: θ [Theta] Orionis Feb 24. 1865 3 m x 3`** — Rutherfurd's Greek letter 'θ' (Theta) was misread as 'Q'. The circled triple-exposure star pattern matches Orion's Sword (θ¹/θ² Orionis & ι Orionis), deliberately exposed on a dark New Moon night (Feb 24, 1865, 0.98% Moon).

---

## 4. Posthumous (`1900–1926`, 77 Plates) & J. T. Monell (`1892`, 6 Plates) Creator Attributions

After excluding the three ISO century/decade typos (`cul:gmsbcc2pg2` = 1859, `cul:d51c5b042c` = 1870, `cul:mkkwh710x7` = 1867), **77 plates** were genuinely exposed **8–34 years after Lewis Morris Rutherfurd's death (May 30, 1892)**, plus **6 April 6, 1892 commercial dry plates** in J. T. Monell's box:
- **73 plates in `Box no. Negatives of Clock measured by Dr C H Landry (crossed out) (RBML 10)`** (`June–July 1926`, `[Messier. SS207]`–`[Messier. SS287]`): Blind Gaia DR3 WCS plate-solving across **all 73/73 plates** proves they image globular cluster **Messier 3 (`NGC 5272`)** at $27.14''/\text{mm}$ ($f = 7.60\text{ m}$), identifying them as **Jan Schilt's (`1894–1982`) 1926 Mount Wilson Observatory 60-inch $f/5$ Newtonian reflector campaign**.
- **4 posthumous `1900–1901` plates in `Box no. Photographs by J. T Monelle 1892 (RBML 29)`**: `cul:bzkh189b1g` (`Sept 27, 1900`, Pleiades), `cul:w0vt4b8qvj` (`Sept 27, 1900`, inscribed `Mt. Hamilton Sid. t.` = Lick Observatory), `cul:x69p8czhw9` (`Sept 28, 1900`, `Mt. Hamilton sid. t.` = Lick Observatory), and `cul:p8cz8w9qnr` (`Feb 13, 1901`, Pleiades).
- **6 `April 6, 1892` Carbutt-A gelatin dry plates in `RBML 29`** (`cul:280gb5mtkt`, `cul:8cz8w9grw7`, `cul:n8pk0p2wh8`, `cul:pnvx0k6nhs`, `cul:r4xgxd2d8w`, `cul:vdncjsxtv5`): Exposed by **Joseph T. Monell** at Columbia College Observatory using the 13-inch refractor Rutherfurd had donated in 1883.

---

## 5. `v2.0` Additions: Reversed June 16, 1926 `SS 248–258` Stack (`RBML 10`) & 11 Newly Recovered `1860–1868` Glass Dates

- **10 Reversed June 16, 1926 `[Messier. SS248]`–`[Messier. SS258]` Titles in `RBML 10` (`cul:zw3r2287k9` through `cul:6m905qfzkv`):** Direct comparison of Columbia's `title_display_ssm` (`[Messier. SS258]` down to `[Messier. SS248]`) against the physical glass inscriptions transcribed in `lib_untyped_notes_ssm` (`"SS 248 1926 June 16"` on `cul:zw3r2287k9` ascending through `"SS 258"` on `cul:6m905qfzkv`) reveals that a 10-plate stack from June 16, 1926 was numbered backwards during cataloging. Unscrambling the 10 plates to their true glass-inscribed order reduces intra-night RR Lyrae von Neumann light-curve roughness across 78 variable stars from `0.1883` to `0.1332` (exact permutation shuffle null $p = 0.002$). Both the corrected `[Messier. SS###]` titles and the missing `<dateCreated encoding="w3cdtf">1926-06-16</dateCreated>` date are now patched in `columbia_rbml_rutherfurd_mods_patch.xml`.
- **11 Newly Recovered `1860–1868` Missing Glass Dates, Commissioning Plates & Misfiled Quiet-Sun Plates:**
  - **`cul:c866t1g8hh`** (`[Castor?]` $\rightarrow$ `1863-12-18`, `"Castor Dec 18 . 1863 . 6 to 15 S / Corrector"`, 19-image stepped binary exposure ladder).
  - **`cul:m37pvmd39v`** (`[Lyrae?]` $\rightarrow$ `1868-06-14`, `"E Lyrae for focus 13 in Photo / June 14 1868 best at 7.8. / Ther 67°"`, Rutherfurd's historic first-summer 13-inch photographic objective through-focus calibration on $\varepsilon^1/\varepsilon^2$ Lyrae) and companion 1868 13-inch Vega commissioning tests **`cul:70rxwdc0s6`** & **`cul:hhmgqnkj7m`**.
  - **`cul:02v6wwq6h8` & `cul:mcvdnck1z5`** (`Box Perseus` $\rightarrow$ `1866-02-03` `12:00` & `12:12` NYC LMT quiet-Sun Solar Cycle 10/11 minimum full-disc solar pair).
  - **`cul:kkwh70s5s2` (`1860-05-23 12:49`), `cul:zkh18938wz` (`1860-05-25 10:39`), `cul:2jm63xsrzg` (`1860-05-28 10:29`), `cul:tb2rbp018k` (`1860-05-29 12:18:30`), & `cul:m63xsj42sc` (`1860-05-29 12:54:00`)**: Five undated `[Sun?]` negatives with diamond-stylus 1860 dates and local mean timestamps recovered directly from the bottom glass margins.

All **127** affected PIDs, DOIs, CSV rows, and Library of Congress MODS v3.7 XML elements are included in `outputs/rbml_errata/`.
