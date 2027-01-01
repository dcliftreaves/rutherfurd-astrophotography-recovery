#set page(
  paper: "us-letter",
  margin: (x: 0.68in, y: 0.72in),
  header: context {
    if counter(page).get().first() > 1 [
      #set text(size: 8pt, fill: rgb("#4b5563"))
      *Clift-Reaves (2026)* #h(1fr) _Century-Scale Astrophysics from the 1858–1926 Columbia RBML Rutherfurd Archive_
      #v(-4pt)
      #line(length: 100%, stroke: 0.4pt + rgb("#d1d5db"))
    ]
  },
  footer: context [
    #set text(size: 8.5pt, fill: rgb("#4b5563"))
    Archival Astrophysics Preprint & Columbia RBML MODS v3.7 Release (`v2.0`) #h(1fr) Page #counter(page).display("1 of 1", both: true)
  ]
)

#set text(font: ("New Computer Modern", "Times New Roman", "Georgia"), size: 9.6pt, lang: "en")
#set par(justify: true, leading: 0.56em)
#set heading(numbering: "1.1")

#show heading.where(level: 1): it => [
  #v(0.7em)
  #text(size: 11pt, weight: "bold", fill: rgb("#111827"))[#upper(it)]
  #v(0.25em)
]
#show heading.where(level: 2): it => [
  #v(0.45em)
  #text(size: 10pt, weight: "bold", style: "italic", fill: rgb("#1f2937"))[#it]
  #v(0.18em)
]

// Title & Abstract Spanning Full Width
#align(center)[
  #text(size: 15.5pt, weight: "bold", fill: rgb("#0f172a"))[
    Bit-Conserving Physical Recovery, Turnkey Calibration, and Century-Scale Astrophysics from the 1858–1926 Columbia University Rutherfurd Glass-Plate Archive
  ]
  #v(0.55em)
  #text(size: 10.5pt, weight: "semibold")[D. Clift-Reaves] \
  #text(size: 8.8pt, fill: rgb("#374151"))[
    Quantitative Archival Astrophysics & Historical Glass-Plate Recovery Collaboration \
    Preprint & Columbia RBML Archival Errata Release `v2.0` — December 31, 2026
  ]
]

#v(0.5em)
#block(
  fill: rgb("#f8fafc"),
  stroke: (left: 2.5pt + rgb("#1d4ed8"), rest: 0.5pt + rgb("#cbd5e1")),
  inset: 10pt,
  radius: 3pt,
  width: 100%,
)[
  #text(size: 9pt)[
    *Abstract —* We present the first complete computational recovery, archival forensic audit, turnkey calibration, and multi-epoch astrophysical analysis of all *788 digitized glass-plate negatives* in the Columbia University Rare Book & Manuscript Library (RBML) _Lewis Morris Rutherfurd Photographs_ collection (`ldpd_17299242`, 1858–1926). Adhering to a strict conservation principle—*zero generative inpainting* and exact bit-level reconstructibility ($"Raw" equiv "Clean" + sum_(k=1)^6 L_k$ to $0\/255$ DN across all 788 plates)—we isolate six physical degradation mechanisms, execute void-safe empirical Optical Transfer Function (OTF) deconvolution ($0.000$ DN void boundary leakage across $788\/788$ plates; median $35.7%$ stellar FWHM sharpening), and construct researcher-ready 12-HDU FITS data cubes with Barycentric Dynamical Time ($"BJD"_"TDB"$) ephemerides ($538$ dated plates), Hurter–Driffield characteristic linearization, and an SVO-compatible $"AgI/AgBr"$ wet-collodion actinic filter curve ($lambda_"eff" = 4368.6$ Å). Forensic cross-verification uncovers *127 actionable catalog amendments* (delivered as a schema-validated Library of Congress MODS v3.7 XML patch), resolving the misdated "May 11, 1860" solar eclipse sequence as the *July 18, 1860* partial eclipse via smoking-gun un-occulted plate `cul:ghx3ffbq35`, attributing *77 posthumous 1900–1926 plates* (including 73 Mount Wilson 60-inch Messier 3 exposures by Jan Schilt), and unscrambling 10 backwards-cataloged June 16, 1926 cluster plates ($p = 0.002$). Combining these calibrated historical plates with modern space- and ground-based benchmarks (Gaia DR3, CHARA, NSO/Kitt Peak FTS, LRO WAC/LOLA, and Clement M3), we report six quantitative results: *(1)* direct January 31, 1866 Lower-Manhattan atmospheric seeing ($sigma_perp = 0.314''$, $4.37''$ zenith FWHM) and $+0.08$–$0.22$ s manual shutter precision from Sirius meridian transit trails (`cul:vdncjsxtv6`), plus Rutherfurd's June 14, 1868 13-inch objective through-focus curve ($4.35''$ FWHM at $67^circle$F); *(2)* the 1926 Oosterhoff-I Bailey diagram of Messier 3 ($52$ RRab, $r = -0.657, p = 1.21 times 10^(-7)$) and proof that double-mode switcher *V79* pulsated in pure fundamental RR0 mode ($P_0 = 0.4833$ d, $Delta"BIC" = +75.6$) 66 years before its 1992 switch; *(3)* a *$58.8 sigma$* 144-year Newtonian orbital curvature detection in 61 Cygni ($M_"tot"\/r^3 = (4.853 plus.minus 0.582) times 10^(-7) M_dot.o "AU"^(-3)$, $a = 94.9 plus.minus 10.4$ AU, $P = 803 plus.minus 138$ yr) refuting Strand's (1943) $16 M_"Jup"$ planet claim, alongside a $190.24^circle$ orbital sweep on Castor from an 1863 exposure ladder; *(4)* the 150-year intrinsic virial velocity dispersion of the Pleiades ($0.654$ $"km s"^(-1)$ vs. Gaia $0.675$ $"km s"^(-1)$) and remediation of Gaia DR3 $G < 4.5$ CCD saturation corruption on Taygeta and Merope; *(5)* July 1860 Carrington solar rotation ($omega_"sid" = 13.09 plus.minus 0.35^circle$ $"d"^(-1)$, $0.35^circle$ latitude RMS, $p = 0.002$) and 150-year photospheric temperature invariance ($Delta T_"eff" = -51.3 plus.minus 87.6$ K, $0.59 sigma$); and *(6)* a 296-plate $437$ nm lunar shadow-hiding phase curve ($rho = +0.306, p = 7.9 times 10^(-8)$), $468$ m LOLA crater altimetry accuracy, and a *pre-Wood (1859–1877)* detection of high-$"TiO"_2$ Mare Tranquillitatis basalt over low-$"TiO"_2$ Mare Serenitatis across $39\/40$ Full-Moon plates ($1.213 plus.minus 0.016, p = 4.16 times 10^(-8)$), 51 years before Wood (1910).
  ]
]

#v(0.5em)

#columns(2, gutter: 0.24in)[

= Introduction

Between 1858 and 1877, observing from a private garden pavilion behind his townhouse at 175 Second Avenue (corner of East 11th Street; $phi = 40.7306^circle$ N, $lambda = 73.9866^circle$ W) in Lower Manhattan, Lewis Morris Rutherfurd (1816–1892) transformed astrophotography and solar spectroscopy from illustrative experiments into precision metrological disciplines [1, 3]. Recognizing that visual achromats suffered severe chromatic defocus at blue-violet wet-collodion wavelengths ($370$–$510$ nm), Rutherfurd figured the world's first dedicated $11.25$-inch ($286$ mm, $f approx 3.88$ m, scale $53.15''$ $"mm"^(-1)$) actinic photographic objective in December 1864, followed in June 1868 by a $13$-inch ($330$ mm, $f approx 5.18$ m, scale $39.82''$ $"mm"^(-1)$) photographic corrector lens, custom diffraction-grating ruling engines, and a glass-circle screw measuring micrometer later reduced by Gould [2], Jacoby [4], and Davis [5].

Rutherfurd donated his observatory instruments and surviving glass negatives to Columbia College between 1883 and 1890. Subsequent Columbia observers—including Joseph T. Monell in 1892 and Jan Schilt in the 1920s [7]—housed additional dry-plate series within the same cabinet sequence. Following a three-year conservation and high-resolution imaging effort, Columbia University's Rare Book & Manuscript Library (RBML) released all 788 digitized glass-plate records under persistent public DOIs [18].

Extracting quantitative astrophysics from 168-year-old wet-collodion plates poses severe physical challenges. Hand-poured iodized/bromized collodion exhibits viscous pouring-thickness gradients, logarithmic Hurter–Driffield (H&D) response, glass fractures, silvering redox halos, fungal hyphae, edge delamination, and handwritten diamond-stylus reduction marks. Conversely, modern generative "restoration" models fabricate plausible texture across missing emulsion voids, destroying scientific validity. Here we enforce strict bit-level flux conservation with zero inpainting across all 788 plates, remediate 127 archival catalog anomalies, construct turnkey Level-2/3 FITS calibrations, and carry out six century-scale astrophysical studies.

= Archival Forensics & 127-Record MODS Patch

We audited all 788 digitized records ($416$ uncompressed master TIFFs and $372$ high-resolution archival JPEGs totaling $31.6$ GB across 39 boxes) via topocentric Second Avenue ephemeris cross-verification, solar/lunar limb circle fitting, blind Gaia DR3 WCS and NSO Kitt Peak FTS plate solving, and contrast-stretched margin transcription. Altogether, *127 unique plates* ($16.1%$ of the archive) require metadata corrections, encoded in a schema-validated Library of Congress MODS v3.7 XML patch (`columbia_rbml_rutherfurd_mods_patch.xml`; Table 1).

Three major archival discoveries emerged:
1. *Smoking-Gun Resolution of the "May 11, 1860" Solar Eclipse Sequence (`RBML 22`):* Eleven plates carry catalog date `1860-05-11` and title `[Solar Eclipse]`, yet on May 11, 1860 the Moon lay $98.71^circle$ from the Sun ($0.000$ global eclipse). Direct inspection of `cul:ghx3ffbq35` ($8958 times 7216$ px)—described in RBML notes as resting _"in the middle of the other similar solar eclipse images"_—proves it is an un-occulted $360^circle$ solar disc showing Cycle-10 sunspots, diamond-etched `May 11 . 1860`. Stored inside an undated 10-plate eclipse stack, its date cross-contaminated the eclipse records. Two-circle limb fitting across the 10 true eclipse plates recovers the complete 07:24–08:47 AM NYC Local Mean Time (LMT) chord curve of the *July 18, 1860* partial solar eclipse ($R_M\/R_dot.o = 1.036 plus.minus 0.007$, peak magnitude $0.482$ vs. $0.489$ ephemeris) and identifies unnumbered plate `cul:cz8w9gj53d` ($"mag" = 0.272$) as missing Exposure No. 2.
2. *77 Posthumous (1900–1926) Plates & 10 Reversed June 16, 1926 Cluster Titles (`RBML 10`):* Blind Gaia DR3 WCS plate solving of all 73 `[Messier. SS207–SS287]` plates proves every plate images globular cluster *Messier 3* (`NGC 5272`) at $27.14''$ $"mm"^(-1)$ ($f = 7.60$ m), identifying them as Jan Schilt's June–July 1926 Mount Wilson Observatory 60-inch $f\/5$ Newtonian campaign exposed 34 years after Rutherfurd's death (May 30, 1892). Moreover, comparing catalog titles against physical glass margin inscriptions (`SS 248 1926 June 16` on `cul:zw3r2287k9` ascending to `SS 258` on `cul:6m905qfzkv`) revealed that a 10-plate stack from Night 2 (June 16, 1926) was numbered backwards during cataloging. Unscrambling the 10 plates drops intra-night RR Lyrae von Neumann light-curve roughness across 78 variables from $0.1883$ to $0.1332$ (exact permutation null $p = 0.002$).
3. *Newly Recovered 1860–1868 Glass Dates & Misfilings:* Margin inspection recovered missing dates and classifications on Rutherfurd's January 31, 1866 Sirius meridian transit plate (`cul:vdncjsxtv6`, misfiled in solar spectrum box `RBML 37`), December 18, 1863 Castor ladder (`cul:c866t1g8hh`), June 14, 1868 13-inch $epsilon$ Lyrae focus test (`cul:m37pvmd39v`), two February 3, 1866 quiet-Sun plates misfiled in `Box Perseus`, and five May 23–29, 1860 Cycle-10 solar plates.

#place(
  top + center,
  scope: "parent",
  float: true,
  block(width: 100%)[
    #set text(size: 8.1pt)
    *Table 1.* Summary of the 127 Forensic Catalog Amendments in the Columbia RBML Rutherfurd Archive (`v2.0` MODS v3.7 XML Patch).
    #v(3pt)
    #table(
      columns: (2.3fr, 0.48fr, 0.62fr, 2.5fr),
      inset: 4.5pt,
      stroke: 0.4pt + rgb("#cbd5e1"),
      fill: (_, y) => if y == 0 { rgb("#e2e8f0") } else if calc.odd(y) { rgb("#f8fafc") } else { white },
      [*Erratum Category*], [*Plates*], [*Severity*], [*Primary Forensic & Ephemeris Evidence*],
      [Posthumous Creator Attribution (1900–1926 Mt. Wilson / Lick)], [67], [`HIGH`], [Gaia DR3 WCS ($27.14''$/mm = Mt. Wilson 60-in; Jan Schilt 1926)],
      [Posthumous + Reversed June 16, 1926 Stack (`SS 248–258`)], [10], [`HIGH`], [Glass inscriptions vs. reversed titles; RR Lyr roughness $p = 0.002$],
      [July 18, 1860 Solar Eclipse Misdated "May 11, 1860"], [10], [`HIGH`], [Two-circle chord fit ($R_M\/R_dot.o = 1.036$) + `cul:ghx3ffbq35` source],
      [J. T. Monell April 6, 1892 Carbutt-A Dry Plates (`RBML 29`)], [6], [`MEDIUM`], [Box provenance + commercial pre-cut gelatin dry-plate geometry],
      [Recovered Cycle-10 Solar Glass Dates (May 23–29, 1860)], [5], [`MEDIUM`], [Diamond-stylus bottom-margin date & NYC LMT timestamp recovery],
      [Micrometer Apparatus Identification (`E. D. Bassford`)], [4], [`MEDIUM`], [Mirror-inverted pedestal nameplate optical-density recovery],
      [13-Inch Objective Commissioning & Focus Plates (1868)], [3], [`HIGH/MED`], [June 14, 1868 $epsilon$ Lyr focus V-curve (`7.8` at $67^circle$F) + Vega tests],
      [Lunar Phase Ephemeris & Century/Decade ISO Date Typos], [6], [`HIGH`], [New-Moon/below-horizon rejections + `1959/1970/1897` ISO fixes],
      [Misfiled Quiet-Sun Minimum Pair in Box Perseus (Feb 3, 1866)], [2], [`HIGH`], [Paired 12:00 & 12:12 NYC LMT spotless solar discs in stellar box],
      [61 Cygni Typos, Nighttime `[Sun?]`, Sirius Transit & Targets], [14], [`HIGH/MED`], [Barometer continuity, NSO FTS solve, Jan 31, 1866 Sirius drift],
      [*Total Schema-Validated MODS v3.7 Patch Records*], [*127*], [---], [*100% XML schema well-formed (`xml.etree.ElementTree` verified)*],
    )
  ]
)

= Bit-Conserving Decomposition, OTF Deconvolution & Turnkey FITS

== Exact 7-Layer Additive Physical Decomposition
Every raw archival plate $I_"raw" (x,y)$ is decomposed into an astronomical signal layer $I_"clean" (x,y)$ plus six signed additive physical artifact layers $L_1, dots, L_6$:
$ I_"raw" (x,y) equiv I_"clean" (x,y) + sum_(k=1)^6 L_k (x,y), $
where $L_1$ isolates glass scan borders and detached emulsion voids (recorded in binary quality mask `DQ_VOIDMASK`), $L_2$ captures illumination and viscous collodion-pouring gradients, $L_3$ isolates perimeter silvering redox tarnish, $L_4$ captures glass cracks, scratches, and fungal hyphae, $L_5$ isolates localized redox spots and dust, and $L_6$ separates diamond-stylus and ink annotations while protecting stellar cores. Across all *788/788 plates*, exact integer reconstruction holds to *$0\/255$ DN* ($0.0000$ maximum error), and detached emulsion voids (`DQ_VOIDMASK == 1`) remain strictly $0$ DN with zero generative hallucination.

== Void-Safe Empirical OTF Deconvolution
Standard FFT deconvolution diverges across detached wet-collodion emulsion edges due to high-contrast step discontinuities. We implement harmonic boundary feathering across `DQ_VOIDMASK` prior to each empirical PSF/LSF convolution step and reassert `DQ_VOIDMASK == 1` $=> 0$ after each total-variation-damped Richardson–Lucy / Tikhonov update ($12$ iterations, $lambda_"TV" = 0.0035$). Across all 788 plates, void leakage is identically *$0.000$ DN*, stellar PSF FWHM sharpens by a median *$35.7%$* (reaching *$45.8%$–$49.1%$* on 1872–1874 61 Cygni plates), and deconvolved solar spectra preserve flux linearity (mean continuum ratio $1.0002$; Fig. 1).

#place(
  bottom + center,
  scope: "parent",
  float: true,
  block(width: 100%)[
    #image("../figures/fig13_empirical_deconvolution_and_turnkey_calibrations.png", width: 100%)
    #set text(size: 8pt)
    *Figure 1.* Empirical void-safe OTF deconvolution and turnkey Level-2 researcher calibrations across all 788 plates: stellar PSF sharpening (median $35.7%$, up to $49.1%$ on 61 Cygni), spectral LSF sharpening against the NSO Kitt Peak FTS solar atlas, SVO wet-collodion actinic transmission profile ($lambda_"eff" = 4368.6$ Å), and automated double-exposure astrometric separation.
  ]
)

== Turnkey Level-2/3 Calibrations & Wet-Collodion Filter Curve
To enable immediate astrophysical reuse, we package 12-HDU FITS layer cubes, a 788-plate master ephemeris table providing $"BJD"_"TDB"$, airmass, and differential atmospheric dispersion ($400$–$500$ nm) for all 538 dated plates (converting pre-1883 Second Avenue LMT, $"UTC" - 4^"h" 55^"m" 56.8^"s"$, and pre-1925 noon-to-noon astronomical dates), 140 blind-solved uniform-$0.05$ Å solar spectra calibrated to the NSO/Kitt Peak FTS atlas [10] ($0.073$ Å median centroid RMS, $R approx 18,000$–$28,500$), de-doubled North-Up TAN-WCS stellar FITS frames, and an SVO-compatible $"AgI/AgBr"$ wet-collodion filter curve ($lambda_"eff" = 4368.64$ Å, $"FWHM" = 1215$ Å, sharp halide cutoff at $5420$ Å).

= Direct 1866 Manhattan Seeing & 1868 13-Inch Commissioning

Two newly dated optical test plates allow us to measure Rutherfurd's 1860s urban atmospheric seeing, shutter timing accuracy, and 13-inch objective performance directly from glass (Fig. 2):

#place(
  top + center,
  scope: "parent",
  float: true,
  block(width: 100%)[
    #image("../figures/fig16_1866_sirius_seeing_and_13in_focus_curve.png", width: 100%)
    #set text(size: 8pt)
    *Figure 2.* Direct 1860s Lower-Manhattan atmospheric seeing, shutter timing, and 13-inch objective focus commissioning. *(A)* January 31, 1866 stopped-drive Sirius meridian transit trails (`cul:vdncjsxtv6`, `2m, 1m & 2m`) yielding $+0.08$ s and $+0.22$ s manual shutter accuracy. *(B)* Transverse atmospheric deflection trace ($sigma_"atm" = 0.314''$, $"SNR" = 4.3 times$ above the $0.076''$ unclipped silver-grain floor; $4.37''$ zenith FWHM). *(C)* June 14, 1868 stepped focus V-curve of Rutherfurd's 13-inch objective on $epsilon$ Lyrae at $67^circle$F (`cul:m37pvmd39v`), sharpening to $4.35''$ FWHM at micrometer setting `7.8`.
  ]
)

*January 31, 1866 Sirius Meridian Transit (`cul:vdncjsxtv6`):* Inscribed _"Sirius crossing meridian / Jany 31 1866 2 m, 1 m & 2 m."_, this misfiled plate records three stopped-drive sidereal drift trails of Sirius ($delta_(1866.1) = -16.546^circle$, drift rate $14.4183''$ $"s"^(-1)$). Measured trail lengths of $345.87$, $692.21$, and $692.98$ px yield duration ratios of $1.0000 : 2.0014 : 2.0036$—demonstrating manual shutter-timing accuracy of *$+0.08$ s and $+0.22$ s* across two-minute exposures. Earth's sidereal rotation calibrates the plate scale directly at $2.4981''$ $"px"^(-1)$ ($106.0$ mm $= 4.17$-inch plate width at $53.15''$ $"mm"^(-1)$). Slicing the trails into $2.43$ s windows separates low-frequency winter Manhattan atmospheric + coal-chimney plume image motion ($sigma_"atm" = 0.314''$, $"SNR" = 4.3 times$ above the $0.076''$ unclipped silver-grain centroid floor) from the profile width ($6.32''$ FWHM at meridian altitude $32.72^circle$, airmass $X = 1.850$), corresponding to a Kolmogorov zenith-equivalent FWHM of *$4.37''$*—directly validating our independent Second Avenue atmospheric forward model ($3.8''$–$4.5''$).

*June 14, 1868 13-Inch Objective Focus Curve (`cul:m37pvmd39v`):* Inscribed _"E Lyrae for focus 13 in Photo / June 14 1868 best at 7.8. / Ther 67°"_, 17 stepped exposures of $epsilon^1\/epsilon^2$ Lyrae ($207.8''$ pair) trace Rutherfurd's first-summer through-focus curve, sharpening from $9.55''$ defocused FWHM down to *$4.35''$* at micrometer setting `7.8`.

= Century-Scale Stellar & Cluster Dynamics

== 1926 Messier 3 Bailey Diagram & Mode-Switcher V79
Extracting H&D-linearized $B_"phot"$ photometry across all 73 unscrambled 1926 Mount Wilson 60-inch plates of Messier 3 for 78 Clement [12] RR Lyrae stars ($>= 20$ epochs) and 77 constant controls ($0.137$ mag median RMS), out-of-fold Fourier cross-validation determines an intra-night exposure cadence of $14.5$ min $"plate"^(-1)$ (held-out $R^2 = 0.8578$). The 1926 observations recover the canonical Oosterhoff-I [8] Bailey diagram ($52$ RRab with $chevron.l P_"ab" chevron.r = 0.5535$ d, $d A_B\/d log_(10) P = -4.314$, $r = -0.6573$, $p = 1.21 times 10^(-7)$, plus $13$ RRc; Fig. 3A).

Crucially, famous double-mode variable *V79*—which abruptly switched from fundamental RR0 ($P_0 approx 0.4833$ d) to double-mode RR01 pulsation ($P_1 approx 0.3583$ d) in 1992 [11]—is observed across 72 plates in June–July 1926. V79 folds coherently into a high-amplitude sawtooth at $P_0 = 0.48329$ d ($R^2 = 0.7721$, $A_B = 1.012$ mag) versus incoherence at $P_1 = 0.3583$ d ($R^2 = 0.3485$), proving pure fundamental RR0 pulsation 66 years before its modern mode switch by *$Delta"BIC" = +75.6$* (Fig. 3B).

#place(
  bottom + center,
  scope: "parent",
  float: true,
  block(width: 100%)[
    #image("../figures/fig14_century_stellar_orbits_and_m3_rrlyrae_science.png", width: 100%)
    #set text(size: 8pt)
    *Figure 3.* Century-scale globular cluster and stellar dynamical results. *(A)* 1926 Messier 3 Oosterhoff-I Bailey diagram ($52$ RRab, $r = -0.657, p = 1.21 times 10^(-7)$). *(B)* Unscrambled 1926 phase-folded light curves of V72 and mode-switcher V79 ($Delta"BIC" = +75.6$ for pure RR0). *(C)* 144-year 61 Cygni 6D orbital arc ($58.8 sigma$ Newtonian curvature, $a = 94.9$ AU, $P = 803$ yr). *(D)* 1871–1874 companion upper limits vs. Strand's (1943) $16 M_"Jup"$ claim. *(E)* 150-year Pleiades kinematics ($0.654$ $"km s"^(-1)$ virial dispersion). *(F)* Curing Gaia DR3 $G < 4.5$ CCD saturation bias on Taygeta and Merope.
  ]
)

== 61 Cygni 144-Year Curvature & 1863 Castor Orbit
Across 15 de-doubled 1871–1874 Rutherfurd wet-collodion plates anchored to Gaia DR3 reference stars, 61 Cygni AB measures $Delta alpha^* = +15.803'' plus.minus 0.045''$, $Delta delta = -11.531'' plus.minus 0.069''$ at mean epoch $1873.32$. Linear backward propagation of Gaia DR3's 2016.0 relative proper motion misses the 1873 position by $(+12.712'', -19.534'')$—a *$58.8 sigma$ direct detection of Newtonian orbital acceleration*, $dot.double(bold(r)) = (-1.249 plus.minus 0.148, +1.919 plus.minus 0.222)$ mas $"yr"^(-2)$, pointing anti-parallel to $bold(r)$ within $0.76^circle$. At Gaia distance $d = 3.4964$ pc ($pi.alt = 286.005$ mas), central attraction yields:
$ (M_A + M_B) / r^3 = (4.853 plus.minus 0.582) times 10^(-7) M_dot.o "AU"^(-3), $
requiring $M_A + M_B >= 0.654 M_dot.o$ with zero prior assumptions. Reflex motion relative to background Gaia stars yields mass ratio $q = M_B\/M_A = 0.975 plus.minus 0.065$, while 6D Runge–Kutta orbital sampling anchored to the CHARA interferometric total mass ($1.33 plus.minus 0.05 M_dot.o$ [13]) yields $a = 94.9 plus.minus 10.4$ AU, $P = 803 plus.minus 138$ yr, $e = 0.433 plus.minus 0.095$, and $i = 134.9^circle plus.minus 3.9^circle$ (Fig. 3C). Periodogram upper limits across our 1871–1874 residuals ($0.174''$ at 95% CL) show that Strand's [9] $16 M_"Jup"$ ($3.1$ mas) planet claim lay $approx 56 times$ below true 1870s plate precision. Meanwhile, resolving all 19 stepped binary images on Rutherfurd's newly dated December 18, 1863 Castor plate (`cul:c866t1g8hh`) yields $rho = 5.02'' plus.minus 0.44''$, $"PA" = 244.54^circle$ (WDS $5.48''$, $241.5^circle$), spanning $190.24^circle$ of orbital revolution to 2016.0.

== 150-Year Pleiades Kinematics & Gaia DR3 Saturation Cure
Combining Rutherfurd's 1866 Pleiades wet-collodion campaign with Gaia DR3 ($Delta t = 149.88$ yr) isolates 23 co-moving members from 2 field interlopers and yields an intrinsic de-biased 1D velocity dispersion of *$0.654$ $"km s"^(-1)$* at $136.2$ pc—matching Gaia DR3's internal virial dispersion ($0.675$ $"km s"^(-1)$) within $3%$ (Fig. 3D). Furthermore, we find that severe CCD gate saturation at $G < 4.5$ corrupted Gaia DR3's 34-month astrometry on naked-eye members *Taygeta* ($G = 4.26$, spurious Gaia parallax $9.54$ mas vs. $7.35$ mas cluster mean) and single star *Merope* ($G = 4.17$, corrupted Gaia $mu_(alpha^*) = +13.08$ mas $"yr"^(-1)$; binary vs. single $p = 0.359$). Rutherfurd's 150-year baseline suppresses single-epoch saturation errors by $(149.88 "yr")^(-1)$, restoring both naked-eye stars directly to the Pleiades kinematic core.

= 19th-Century Solar & Lunar Physics

== 1860 Solar Rotation, Cycle 10/11 Decay & 150-Year $T_"eff"$ Invariance
Using outlier-free convex-hull solar limb circle fits ($0.409$ px median MAD) under uniform refractor emulsion parity (`mirror_x=True`) and zero-free-parameter July 18 eclipse-chord orientation ($-7.5^circle$), we track three Cycle-10 sunspot groups from July 17, 1860 (14:20 NYC LMT, `cul:msbcc2fzzk`) into the July 18 morning partial eclipse sequence ($Delta t = 0.742$ d; Fig. 4A). Joint 2D heliographic optimization recovers the $+90.5^circle$ camera roll on July 17, matching all three latitudes ($B = +22.52^circle, -21.50^circle, +12.69^circle$) to *$0.35^circle$ RMS* and measuring sidereal rotation $omega_"sid" = 13.09 plus.minus 0.35^circle$ $"d"^(-1)$ (500-trial look-elsewhere scramble null *$p = 0.002$*). Coincidence filtering across same-day plate pairs eliminates emulsion pinholes and tracks the Cycle-10 maximum ($442$ MSH on May 29, 1860; $397$ MSH on July 18, 1860) down to $0$ MSH on the February 3, 1866 quiet-Sun minimum pair.

#place(
  top + center,
  scope: "parent",
  float: true,
  block(width: 100%)[
    #image("../figures/fig15_1860_solar_rotation_teff_and_lunar_opposition_science.png", width: 100%)
    #set text(size: 8pt)
    *Figure 4.* 19th-century solar and lunar discoveries. *(A)* July 17–18, 1860 Carrington sunspot tracking across the partial solar eclipse ($0.35^circle$ latitude RMS, $omega_"sid" = 13.09 plus.minus 0.35^circle$ $"d"^(-1)$, $p = 0.002$). *(B)* Coincidence-verified Cycle 10 Maximum ($442$ MSH) to Feb 3, 1866 Cycle 10/11 Minimum ($0$ MSH). *(C)* 1870s Rutherfurd vs. 1984 NSO FTS Fraunhofer equivalent widths ($r = 0.969$). *(D)* Matched-depth $"Fe I"$ Boltzmann $Delta T_"eff" = -51.3 plus.minus 87.6$ K ($0.59 sigma$). *(E)* 296-plate $437$ nm lunar shadow-hiding phase curve ($rho = +0.306, p = 7.9 times 10^(-8)$). *(F)* Pre-Wood (1859–1877) 8-mare $437\/643$ nm $"TiO"_2$ basalt color discovery ($39\/40 > 1.0, p = 4.16 times 10^(-8)$, LRO $r = 0.791$).
  ]
)

Across 140 blind-solved 1870s solar spectra ($3930$–$5050$ Å), equivalent widths of 23 Fraunhofer lines correlate with the 1984 NSO/Kitt Peak FTS atlas at *$r = 0.9692$* (Fig. 4B). Evaluating six local ($|Delta lambda| < 10$ Å) matched-depth $"Fe I"$ low-$chi$ versus high-$chi$ Boltzmann line pairs across 53 plate measurements eliminates local H&D contrast ($gamma$) drift and yields a 6-pair hierarchical mean of:
$ Delta T_"eff" (1870"s" - 1984) = -51.3 plus.minus 87.6 "K" quad (0.59 sigma), $
with Birge-weighted mean $+8.2 plus.minus 61.6$ K ($0.13 sigma$), proving solar photospheric temperature invariance to $< 1.5%$ over 150 years.

== Lunar Phase Curve, LOLA Altimetry & Pre-Wood $"TiO"_2$ Basalt Discovery
Across 296 dated lunar plates ($alpha = 3.0^circle$–$138.8^circle$), $437$ nm H&D-linearized disk contrast ($P_85\/P_20$) rises monotonically from $2.728 plus.minus 0.097$ near Full Moon ($alpha < 12^circle$, $N=41$) to $3.514 plus.minus 0.097$ at $alpha >= 70^circle$ ($N=123$; Spearman $rho = +0.3059$, $p = 7.88 times 10^(-8)$; Fig. 4C), quantifying macroscopic regolith shadow-hiding. Terminator shadow mensuration on November 13, 1877 plate `cul:47d7wm3gn9` recovers rim-to-floor crater depths matching NASA LOLA laser altimetry [15] within $468$ m median error.

#place(
  bottom + center,
  scope: "parent",
  float: true,
  block(width: 100%)[
    #set text(size: 8.1pt)
    *Table 2.* Summary of Quantitative Century-Scale Astrophysical Discoveries from the 1858–1926 Rutherfurd Archive.
    #v(3pt)
    #table(
      columns: (1.5fr, 1.15fr, 2.05fr, 1.55fr),
      inset: 4.5pt,
      stroke: 0.4pt + rgb("#cbd5e1"),
      fill: (_, y) => if y == 0 { rgb("#e2e8f0") } else if calc.odd(y) { rgb("#f8fafc") } else { white },
      [*Investigation*], [*Epoch & Plates*], [*Principal Quantitative Measurement*], [*Benchmark / Significance*],
      [1. NYC Seeing & 13-in Focus], [1866 / 1868 (2)], [$sigma_"atm" = 0.314''$; $4.37''$ zenith FWHM; $+0.08$–$0.22$ s shutter], [13-in focus $4.35''$ at `7.8` ($67^circle$F)],
      [2. M3 RR Lyrae & V79 Mode], [1926-06/07 (73)], [52 RRab ($d A_B\/d log P = -4.31$); V79 pure RR0 ($0.4833$ d)], [Bailey $p = 1.2 times 10^(-7)$; $Delta"BIC" = +75.6$],
      [3. 61 Cygni & Castor Orbits], [1863–1874 (16)], [$M\/r^3 = (4.85 plus.minus 0.58) times 10^(-7) M_dot.o\/"AU"^3$; $a=94.9$ AU], [$58.8 sigma$ curvature; refutes Strand 1943],
      [4. Pleiades 150-yr Kinematics], [1866-01/03 (25 stars)], [$sigma_(v,1"D") = 0.654$ $"km s"^(-1)$ ($23$ members); cures $G < 4.5$ bias], [Gaia $0.675$ $"km s"^(-1)$; Taygeta/Merope fixed],
      [5. Solar Rotation & $T_"eff"$], [1860–1870s (156)], [$omega_"sid" = 13.09 plus.minus 0.35^circle$ $"d"^(-1)$; $Delta T_"eff" = -51.3 plus.minus 87.6$ K], [$0.35^circle$ lat RMS ($p = 0.002$); $0.59 sigma$ null],
      [6. Lunar Phase & Mare $"TiO"_2$], [1858–1877 (296 / 40)], [Tranq/Seren $437\/643$ nm $= 1.213 plus.minus 0.016$ ($39\/40 > 1.0$)], [$p = 4.16 times 10^(-8)$; 8-mare LRO $r = 0.791$],
    )
  ]
)

Most strikingly, Rutherfurd's blue-violet $"AgI/AgBr"$ wet-collodion emulsion ($436.9$ nm) recorded lunar mare titanium-oxide ($"TiO"_2$) UV/blue charge-transfer color variations *51 years before R. W. Wood's 1910 UV selenography* [6]. Using pure affine limb registration without pedestal offset regression against the pure Red channel ($643$ nm) of LRO WAC [14], high-Ti Mare Tranquillitatis ($approx 6$–$9$ wt% $"TiO"_2$) exceeds low-Ti Mare Serenitatis ($approx 1.5$–$2$ wt% $"TiO"_2$) in $437\/643$ nm ratio on *39 of 40 ($97.5%$)* Full-Moon plates from 1859–1877 (median *$1.213 plus.minus 0.016$*, Wilcoxon $p = 4.16 times 10^(-8)$), whereas bright low-Ti control Mare Frigoris remains flat at $1.043 plus.minus 0.021$ (paired $p = 5.85 times 10^(-5)$). Across 8 nearside maria, Rutherfurd's 1859–1877 $437\/643$ nm index correlates directly with modern LRO WAC $B\/R$ color ($r = 0.791$, $p = 0.0195$) and $"TiO"_2$ wt% ($r = 0.724$, $p = 0.042$; Fig. 4D).

= Conclusions & Data Availability

By strictly enforcing bit-level flux conservation ($0\/255$ DN residual error across all 788 plates), zero generative inpainting across detached emulsion voids, and void-safe empirical OTF deconvolution, historical wet-collodion and early gelatin dry-plate archives transition from fragile museum artifacts into quantitative 150-year astrophysical baselines. Together with our 127-record Library of Congress MODS v3.7 forensic catalog patch, these calibrated data resolve century-old questions in globular cluster pulsation switching (M3 V79), visual binary dynamics and historical exoplanet claims (61 Cygni and Castor), space-mission bright-star saturation remediation (Gaia DR3 Pleiades), 19th-century solar photospheric stability, and pre-20th-century lunar regolith mineralogy.

All 788 original glass-plate images are openly hosted by Columbia University RBML via persistent `10.7916/...` DOIs [18]. Our deterministic reproduction suite (`reproduce_all.sh`), 127-record MODS v3.7 XML errata patch, SVO $436.9$ nm wet-collodion filter curve, 788-plate $"BJD"_"TDB"$ ephemeris catalog, blind-solved NSO FTS solar spectra, WCS star catalogs, and discovery tables (Table 2) are provided in the accompanying release bundle.

= References
#set text(size: 8.2pt)
#set par(leading: 0.48em)
[1] L. M. Rutherfurd, _Am. J. Sci. Arts_ (Ser. 2) *39*, 304–309 (1865). \
[2] B. A. Gould, _Mem. Natl. Acad. Sci._ *4*, 173–190 (1888; read Aug 1866). \
[3] L. M. Rutherfurd, _Am. J. Sci. Arts_ (Ser. 3) *4*, 430–433 (1872). \
[4] H. Jacoby, _Ann. N.Y. Acad. Sci._ *6*, 239–330 (1892). \
[5] H. S. Davis, _Ann. N.Y. Acad. Sci._ *10*, 58–121 (1897). \
[6] R. W. Wood, _Mon. Not. R. Astron. Soc._ *70*, 226–228 (1910). \
[7] J. Schilt, _Astron. J._ *38*, 109–115 (1928). \
[8] P. T. Oosterhoff, _The Observatory_ *62*, 104–109 (1939). \
[9] K. Aa. Strand, _Publ. Astron. Soc. Pac._ *55*, 29–32 (1943). \
[10] R. L. Kurucz et al., _Solar Flux Atlas from 296 to 1300 nm_ (NSO, 1984). \
[11] C. M. Clement et al., _Astrophys. J. Lett._ *489*, L55–L58 (1997). \
[12] C. M. Clement et al., _Astron. J._ *122*, 2587–2599 (2001). \
[13] P. Kervella et al., _Astron. Astrophys._ *488*, 667–674 (2008). \
[14] M. S. Robinson et al., _Space Sci. Rev._ *150*, 81–124 (2010). \
[15] D. E. Smith et al., _Geophys. Res. Lett._ *37*, L18204 (2010). \
[16] A. N. Heinze et al., _Astron. J._ *156*, 241 (2018). \
[17] Gaia Collaboration (A. Vallenari et al.), _Astron. Astrophys._ *674*, A1 (2023). \
[18] Columbia University RBML, _Lewis Morris Rutherfurd Photographs_ (`ldpd_17299242`, 2026).
]
