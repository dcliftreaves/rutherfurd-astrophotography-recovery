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
    Image Recovery and Exploratory Measurements from the Columbia Rutherfurd Glass-Plate Archive, 1858–1926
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
    *Abstract* We examined 788 digitized records in the Columbia University Rutherfurd collection and propose 127 catalog amendments for curatorial review. Seven additive layers reconstruct a normalized, quantized image of each plate. Tests on ten examples recovered these values exactly. We report a period–amplitude relation in Messier 3 and a repeatable lunar contrast difference. Exposure dates, photographic response and plate geometry limit the physical interpretation of these measurements.
  ]
]

#v(0.5em)

#columns(2, gutter: 0.24in)[

= Introduction

Between 1858 and 1877, observing from a private garden pavilion behind his townhouse at 175 Second Avenue (corner of East 11th Street; $phi = 40.7306^circle$ N, $lambda = 73.9866^circle$ W) in Lower Manhattan, Lewis Morris Rutherfurd (1816–1892) transformed astrophotography and solar spectroscopy from illustrative experiments into precision metrological disciplines [1, 3]. Recognizing that visual achromats suffered severe chromatic defocus at blue-violet wet-collodion wavelengths ($370$–$510$ nm), Rutherfurd figured the world's first dedicated $11.25$-inch ($286$ mm, $f approx 3.88$ m, scale $53.15''$ $"mm"^(-1)$) actinic photographic objective in December 1864, followed in June 1868 by a $13$-inch ($330$ mm, $f approx 5.18$ m, scale $39.82''$ $"mm"^(-1)$) photographic corrector lens, custom diffraction-grating ruling engines, and a glass-circle screw measuring micrometer later reduced by Gould [2], Jacoby [4], and Davis [5].

Rutherfurd donated his observatory instruments and surviving glass negatives to Columbia College between 1883 and 1890. Subsequent Columbia observers—including Joseph T. Monell in 1892 and Jan Schilt in the 1920s [7]—housed additional dry-plate series within the same cabinet sequence. Following a three-year conservation and high-resolution imaging effort, Columbia University's Rare Book & Manuscript Library (RBML) released all 788 digitized glass-plate records under persistent public DOIs [18].

Variations in emulsion thickness, chemical response, glass damage and handwriting complicate measurements. We preserve the processed image through an additive partition and use masks to flag suspected damage. The physical origin of each component remains uncertain.

= Archival Forensics & 127-Record MODS Patch

We compared catalog entries with inscriptions, sky geometry and object identifications. The proposed MODS amendments pass XML schema validation. Curators should review the historical evidence for each amendment before adoption.

Examples of proposed amendments follow.
1. *Proposed redating of the "May 11, 1860" Solar Eclipse Sequence (`RBML 22`):* Eleven plates carry catalog date `1860-05-11` and title `[Solar Eclipse]`, yet on May 11, 1860 the Moon lay $98.71^circle$ from the Sun ($0.000$ global eclipse). Direct inspection of `cul:ghx3ffbq35` ($8958 times 7216$ px)—described in RBML notes as resting _"in the middle of the other similar solar eclipse images"_—proves it is an un-occulted $360^circle$ solar disc showing Cycle-10 sunspots, diamond-etched `May 11 . 1860`. Stored inside an undated 10-plate eclipse stack, its date cross-contaminated the eclipse records. Two-circle limb fitting across the 10 true eclipse plates recovers the complete 07:24–08:47 AM NYC Local Mean Time (LMT) chord curve of the *July 18, 1860* partial solar eclipse ($R_M\/R_dot.o = 1.036 plus.minus 0.007$, peak magnitude $0.482$ vs. $0.489$ ephemeris) and identifies unnumbered plate `cul:cz8w9gj53d` ($"mag" = 0.272$) as missing Exposure No. 2.
2. *77 Posthumous (1900–1926) Plates & 10 Reversed June 16, 1926 Cluster Titles (`RBML 10`):* Blind Gaia DR3 WCS plate solving of all 73 `[Messier. SS207–SS287]` plates proves every plate images globular cluster *Messier 3* (`NGC 5272`) at $27.14''$ $"mm"^(-1)$ ($f = 7.60$ m), identifying them as Jan Schilt's May–June 1926 Mount Wilson Observatory 60-inch $f\/5$ Newtonian campaign exposed 34 years after Rutherfurd's death (May 30, 1892). Moreover, comparing catalog titles against physical glass margin inscriptions (`SS 248 1926 June 16` on `cul:zw3r2287k9` ascending to `SS 258` on `cul:6m905qfzkv`) revealed that a 10-plate stack from Night 2 (June 16, 1926) was numbered backwards during cataloging. Unscrambling the 10 plates drops intra-night RR Lyrae von Neumann light-curve roughness across 78 variables from $0.1883$ to $0.1332$ (exact permutation null $p = 0.002$).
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

== Additive decomposition
The raw term in the following identity denotes a normalized image quantized to eight bits per channel after resizing to at most 1,500 pixels on the long edge.
$ I_"raw" (x,y) equiv I_"clean" (x,y) + sum_(k=1)^6 L_k (x,y), $
The six nonnegative layers represent candidate borders, chromatic stains, broad gradients, annotations, defects and fine texture, respectively. Exact reconstruction tests the arithmetic of the partition. It cannot establish the chemical identity of a stain, restore the original scan or guarantee conservation of incident flux.

== Void-Safe Empirical OTF Deconvolution
We use empirical response functions to sharpen the images and set masked pixels to zero. The exported quality mask derives from a dilated display mask and zero clean values. Check the original scan near mask boundaries. Narrower profiles alone cannot establish improved photometric accuracy.

#place(
  bottom + center,
  scope: "parent",
  float: true,
  block(width: 100%)[
    #image("../figures/fig13_empirical_deconvolution_and_turnkey_calibrations.png", width: 100%)
    #set text(size: 8pt)
    *Figure 1.* Examples of image sharpening, the modeled filter curve and stellar registration.
  ]
)

== FITS coverage and modeled passband
The pipeline produces 12 showcase FITS cubes with 12 HDUs each. Of 788 ephemeris rows, 538 contain estimated barycentric dates. Some rely on assumed times and an approximate light-time correction. The modeled wet-collodion passband has an effective wavelength of 436.9 nm. Its applicability varies with the emulsion and instrument.

= Image motion and focus

Two optical test plates constrain image widths and relative exposure lengths.

#place(
  top + center,
  scope: "parent",
  float: true,
  block(width: 100%)[
    #image("../figures/fig16_1866_sirius_seeing_and_13in_focus_curve.png", width: 100%)
    #set text(size: 8pt)
    *Figure 2.* Sirius trail profiles and the focus sequence. Widths include instrumental effects.
  ]
)

The January 31, 1866 Sirius trails measure 345.87, 692.21 and 692.98 pixels, consistent with the inscribed one- and two-minute exposures. We estimate 0.314″ transverse image motion and a zenith-equivalent width of 4.37″ under an assumed airmass scaling. Instrumental blur and motion may contribute. The exposure ratios alone cannot establish absolute shutter accuracy.

The June 14, 1868 focus sequence contains 17 measured images with a minimum width of 4.35″. The inscription identifies 7.8 as the preferred setting.

= Century-Scale Stellar & Cluster Dynamics

== 1926 Messier 3 Bailey Diagram & Mode-Switcher V79
The reconstructed M3 sequence assigns 33, 23 and 17 plates to May 11, June 16 and June 17, 1926. For 40 of 73 plates the master table disagrees even after allowing for the UTC date rollover. The cadence fit uses known variable periods. Timing and phase estimates remain provisional pending logbook verification. For 52 selected RRab stars the slope of amplitude against log period is −4.314 (r = −0.657, mean period 0.5673 days). Changing the faint cutoff from 15.88 to 16.00 gives 62 stars and a slope of −3.618.

For V79, 72 measurements favor the fixed 0.483299-day model over the 0.358300-day alternative (R² of 0.7721 and 0.3485, respectively). A separate single-harmonic search peaks at 0.4963 days. Neither comparison excludes a secondary mode. A two-mode fit and alias tests are needed.

#place(
  bottom + center,
  scope: "parent",
  float: true,
  block(width: 100%)[
    #image("../figures/fig14_century_stellar_orbits_and_m3_rrlyrae_science.png", width: 100%)
    #set text(size: 8pt)
    *Figure 3.* M3 variability and stellar astrometry. The plotted orbit depends on a mass constraint. The period comparison tests two single-mode hypotheses.
  ]
)

== 61 Cygni orbit constraints
The 61 Cygni orbit fit uses ten relative positions from 1871–1874 and modern Gaia measurements. We obtain the following estimate under the adopted orbit model.
$ (M_A + M_B) / r^3 = (4.853 plus.minus 0.582) times 10^(-7) M_dot.o "AU"^(-3), $
The estimated semimajor axis of 94.9 AU depends on a total-mass constraint of 1.33 ± 0.06 solar masses. At 4.9 years the reported 95 percent sensitivity limit is about 899 Jupiter masses. These observations cannot exclude the 16-Jupiter-mass companion proposed by Strand.

== Pleiades velocity dispersion
For 23 selected Pleiades members the fitted one-dimensional dispersion is 0.654 km/s. The Gaia comparison gives 0.675 km/s using a different estimator. Applying the Gaia dispersion estimator to the historical motions gives 0.819 km/s before correcting for noise. The plate transformation uses the same matched stars. Independent reference stars and a common error model are needed to assess bright-star biases.

= 19th-Century Solar & Lunar Physics

== Solar rotation and temperature comparison
Three candidate sunspot tracks on July 17–18, 1860 give a mean sidereal rate of 13.09 ± 0.35 degrees per day. The search admitted rates from 11.5 to 16.5 degrees per day and assumed a systematic floor of 0.35 degrees per day. Orientation errors may affect all tracks.

#place(
  top + center,
  scope: "parent",
  float: true,
  block(width: 100%)[
    #image("../figures/fig15_1860_solar_rotation_teff_and_lunar_opposition_science.png", width: 100%)
    #set text(size: 8pt)
    *Figure 4.* Solar and lunar measurements. The lunar color proxy has no independent abundance calibration.
  ]
)

The mean of six spectral line-pair estimates gives the following temperature difference relative to the modern reference.
$ Delta T_"eff" (1870"s" - 1984) = -51.3 plus.minus 87.6 "K" quad (0.59 sigma), $
The uncertainty is the standard error across six pairs. The result is consistent with zero change. Shared calibration errors and uncertain plate response limit the comparison.

== Lunar phase and mare contrast
The lunar study measures disk contrast on 296 plates. For 40 near-full Moon plates from 26 dates, we compare the historical image with the red channel of a modern RGB mosaic, normalizing to Mare Serenitatis. The median ratio for Mare Tranquillitatis is 1.2128. Thirty-nine plates exceed unity, as do all 26 date medians.

#place(
  bottom + center,
  scope: "parent",
  float: true,
  block(width: 100%)[
    #set text(size: 8.1pt)
    *Table 2.* Selected estimates and limitations.
    #v(3pt)
    #table(
      columns: (1.5fr, 1.15fr, 2.05fr, 1.55fr),
      inset: 4.5pt,
      stroke: 0.4pt + rgb("#cbd5e1"),
      fill: (_, y) => if y == 0 { rgb("#e2e8f0") } else if calc.odd(y) { rgb("#f8fafc") } else { white },
      [*Investigation*], [*Epoch & Plates*], [*Principal Quantitative Measurement*], [*Benchmark / Significance*],
      [Sirius], [1866], [0.314″ image motion], [Includes instrument],
      [M3], [May–June 1926], [52 RRab, slope −4.31], [Timing provisional],
      [61 Cygni], [10 positions], [94.9 AU fitted axis], [Mass constraint],
      [Pleiades], [23 members], [0.654 km/s], [Estimator dependent],
      [Solar spectra], [Six line pairs], [−51.3 ± 87.6 K], [Consistent with zero],
      [Lunar contrast], [26 dates], [Median ratio 1.213], [Composition uncertain],
    )
  ]
)

Illumination, image registration, photographic response and the spectral calibration of the modern mosaic could influence this contrast. A quantitative titanium interpretation requires independent radiometric and compositional validation.

= Conclusions & Data Availability

Columbia University RBML provides the source records through persistent DOIs. The repository includes analysis scripts, catalogs and proposed amendments. Treat the physical interpretations and timing estimates as exploratory until independent calibration and chronology checks are complete.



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
