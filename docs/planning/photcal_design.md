# `photcal`: zero points for LBCgo mosaics (design)

Status: 2026-12-31. P1 and P3–P5 approved by the PI; P2 revised after the PI's
comment that AB is preferred (§3.1). Steps 1, 2, 4 and 5 (§6) are done:
`LBCgo/photcal.py`, `LBCgo/photref.py`, the pipeline options and their tests. Implements task D6 of
`astromatic_path_plan.md` §6.1, and D2/D5 in part. Prototypes: NGC 891
(`v4_ngc891/lbc_photcal.py`, `08`–`10`, Johnson-Kron-Cousins) and J1717+2814
(`calibrate_J1717.py`, SDSS; kept with the data in
`Data/LBT/FinalImages/J1717+2814/scripts/`).

## 1. Goal

For each mosaic in ADU/s, find the zero point and color term from stars in the
field, write them to the header, and report how far to trust them:

    m = -2.5 log10(F) + PHOTZP + PHOTCTRM * (color - PHOTCOL0)

F is the flux within a 12" diameter aperture. `PHOTZP` includes the extinction
at the airmass of the mosaic and its SCAMP flux scale, so every mosaic needs
its own.

Out of scope: correcting illumination patterns (D3; measured and reported
here), standard-star fields, extinction coefficients, science catalogs,
Galactic extinction.

## 2. Evidence (one-off checks, 2026-12-31)

**The zero points now in the headers close.** Applied to 12" fluxes measured
directly, without an aperture correction, they give (LBC − catalog, mag):

| Field | Reference | Offset |
|---|---|---|
| J1717 u, g, r, i | SDSS DR17 | −0.006, −0.007, −0.003, −0.006 |
| NGC 891 B, V | DR3 GSPC | −0.003, −0.006 |
| NGC 891 B, V, I | PS1 → JKC | −0.014, 0.000, −0.018 |

The sign error fixed on 2026-12-12 would show here as 0.10–0.18 mag.

**Gaia DR4 synthetic photometry (GSPC) reaches fainter than DR3.** Stars with
a good flag within 0.25 deg:

| Field, band | DR3 | DR4 | 95% of DR4 brighter than | DR4 − DR3 |
|---|---|---|---|---|
| J1717 u | 74 | 152 | 18.4 | +0.013 |
| J1717 g / r / i | 400 | 854 / 1096 / 1154 | 20.2 / 19.9 / 19.4 | ≤ 0.003 |
| NGC 891 U | 104 | 315 | 17.7 | −0.014 |
| NGC 891 B / V / I | 445 / 489 / 489 | 1009 / 1154 / 1154 | 19.8 / 19.2 / 17.9 | ≤ 0.001 |

It therefore overlaps the unsaturated LBC stars. Free fits to the NGC 891
`def` mosaics:

| Band | Stars DR3 → DR4 | ZP (DR4) | ZP in header | Color term (DR4) | in header | Landolt secondaries |
|---|---|---|---|---|---|---|
| U | 1 → 85 | 26.006 ± 0.010 | 25.931 ± 0.07 | +0.087 ± 0.025 | −0.089 | – |
| B | 54 → 255 | 27.632 ± 0.002 | 27.630 | −0.147 ± 0.006 | −0.138 | −0.150 ± 0.011 |
| V | 33 → 298 | 27.621 ± 0.001 | 27.616 | −0.102 ± 0.003 | −0.071 | −0.095 ± 0.009 |
| I | 0 → 20 | 27.573 ± 0.004 | 27.594 | −0.032 ± 0.014 | −0.026 | −0.110 ± 0.018 |

- B and V agree with the headers to 0.005 mag, and their color terms with the
  Landolt secondaries. The PS1 → JKC step is no longer needed there.
- U gets a direct calibration for the first time. The offset from the
  provisional value is about 1σ. U from XP spectra is still the weakest band.
- I has only 20 stars. The color term agrees with SA98, not with the
  secondaries, so that disagreement stays open.
- Errors are statistical only.

**References agree with each other to about 0.01 mag in g, r, i** (J1717,
illumination corrected, relative to SDSS): GSPC DR3 −0.003, −0.004, −0.003;
PS1 +0.008, −0.004, +0.013. In u, GSPC DR3 is off by −0.034.

## 3. Decisions

| # | Question | Decision |
|---|---|---|
| P1 | Order of references | GSPC DR4 → GSPC DR3 → PS1 (g, r, i, z, or B, V, I by an in-field transformation). SDSS, where it covers the field, is a cross-check, and is preferred for u. |
| P2 | Photometric system | g, r, i, z → SDSS. U-, B-, V-, R-, I-BESSEL → JKC (Vega). Every mosaic also gets an AB zero point, `PHOTZPAB` (§3.1). The user can override the system. |
| P3 | System for `SDT_Uspec` | SDSS u. The color term is +0.011 ± 0.005 (u−g) against SDSS in J1717, i.e. nearly none. (NGC 891 used JKC U, with +0.09 in U−B.) |
| P4 | When it runs | A separate call, `go_photcal(...)`, and `go_register(photcal=True)`. Off by default until validated on more fields. |
| P5 | Illumination | Measure and report the pattern; never change pixels. |

### 3.1 AB magnitudes and the Bessel filters

A system is a set of passbands plus a zero point. JKC is tied to its passbands
and, by definition, to Vega. AB only changes the zero point, so for a given
passband AB and Vega magnitudes differ by a constant, whatever the star's
color. There is no conflict, and both are written:

    m_AB = -2.5 log10(F) + PHOTZPAB + PHOTCTRM * (color - PHOTCOL0)

- **`PHOTZPAB` is always AB**, for every filter, so AB users need one keyword.
  `PHOTZPAB = PHOTZP + PHOTABOF`.
- **`PHOTZP` is in the standard system named by `PHOTSYS`:** SDSS or JKC. For
  the Bessel filters it stays Vega because the calibrators (GSPC JKC, Landolt)
  are defined that way. It also keeps the meaning of the existing NGC 891
  headers.
- **The color term is the same for both.** Its color is always in the
  standard system (e.g. B−V in Vega), never in AB.
- **`PHOTABOF`** is one constant per band from a small table with its source:
  - JKC: Willmer (2018, ApJS 236, 47), Table 3, for the Bessell & Murphy
    (2012) passbands: 0.768, −0.134, −0.017, 0.168, 0.408 in U, B, V, R, I.
    Blanton & Roweis (2007, AJ 133, 734), Table 1, give 0.79, −0.09, 0.02,
    0.21, 0.45, for other passbands and another Vega spectrum. This ~0.04 mag
    uncertainty affects `PHOTZPAB` only, which is why AB is derived and
    `PHOTZP` is not. `PHOTZPER` does not include it.
  - SDSS: nominally AB, except u (−0.04) and z (+0.02), from the DR17 flux
    calibration page, which calls these good to no better than 0.01 mag.

## 4. Module

`LBCgo/photcal.py`, next to `refcat.py` and `quicklook.py`. Existing pieces are
reused: `find_astromatic_tool`, the space-safe staging of `go_sextractor`, and
the services, cone cache and proper motions of `refcat.py`.

| Function | Does |
|---|---|
| `photref.query_gspc`, `query_ps1`, `query_sdss` | Catalog in a cone, cached in the target directory as ECSV with cone and release recorded |
| `photref.reference_catalogs` | Each catalog in the requested system; drops blends (Gaia neighbors within 6"), variables, RUWE ≥ 1.4, g−r outside 0.2–1.3 |
| `calibrate_mosaic` | Fits every catalog, adopts one, compares the rest |
| `mosaic_photometry` | SExtractor on the mosaic with its weight map, plus a core flag from zero- or low-weight pixels |
| `aperture_correction` | Curve of growth, returned as **the magnitude to add** to reach 12" (negative), so no caller has to know a sign |
| `fit_zeropoint` | Clipped fit with free or fixed color term, bootstrap errors |
| `fit_illumination` | Quadratic surface with zero mean; range and rms only |
| `write_photometry` | Header keywords |
| `go_photcal` | Runs the above for a list of mosaics |

**Outputs, per mosaic:** the keywords of the NGC 891 and J1717 mosaics
(`PHOTZP`, `PHOTZPER`, `PHOTCTRM`, `PHOTCTER`, `PHOTCOL`, `PHOTCOL0`,
`PHOTBAND`, `PHOTSYS`, `PHOTAPER`, `PHOTREF`, `PHOTPROV`, `PHOTNSTR`,
`PHOTRMS`) plus the new `PHOTZPAB` and `PHOTABOF`; `<mosaic>.photcal.ecsv` with one row per reference tried; and a QA
PDF (color, magnitude, field position, curve of growth) if matplotlib is
installed.

**Color term:** fitted if there are ≥ 30 stars and its error is below 0.05
(similar colors give a larger one). Otherwise fixed to a value per filter from a small table in
`conf/`, with provenance under `calibration/`. If that has no entry either, it
is set to 0 ± 0.1 and the result marked provisional.
The catalog errors of the color, and their covariance with the band being
calibrated, are taken out of the fit (BCES, Akritas & Bershady 1996). Without
that, they pull the term toward +1 if the band comes first in the color and −1
if second. Stars with an error ≥ 0.05 mag in any of the bands are not used.

**`PHOTZPER`:** the statistical error, the spread between references and the
spatial structure, in quadrature. The bootstrap error alone (0.001–0.002 mag)
is far too optimistic.

**Failure:** calibration never stops a reduction or removes a mosaic. No
network, no catalog or fewer than 10 usable stars gives an `LBCgoWarning` and
no `PHOTZP`; one from an earlier run stays, with a warning. Between 10 and 30 stars, or a U band without SDSS, sets
`PHOTPROV = T`.

## 5. Traps found in the prototypes

- **Aperture-correction sign.** GSPC and PS1 agreed because both used the same
  wrong magnitudes. Only a closure test catches this.
- **Saturated stars** have zero-weight cores in the mosaic, so `FLUX_MAX` and
  `SATURATE` miss them. The core flag is required.
- **Filter names** come out truncated in mosaic headers (`SDT_Uspe`).
  Normalize them in one place.
- **Gaia epochs:** DR4 positions are for J2017.5, DR3 for J2016.0. The
  prototype hard-codes J2016.0, as does `refcat.GAIA_EPOCH`; read the epoch
  from the catalog. `source_id` is not stable between releases.
- **Services:** none of the TAP mirrors in `refcat.py` (GAVO, IRSA, NOIRLab)
  lists a GSPC table, and the ESA archive returned many 503 errors on
  2026-12-31. Needs retries and the cache; a second source is still to be
  found.
- **Paths with spaces** break SExtractor's configuration arguments.

## 6. Order of work

1. **Core, no network:** photometry, aperture correction, fit, keywords.
   Synthetic mosaic with planted stars of known magnitude, a known zero point
   and color term, a range of seeing, saturated cores and a tilted
   illumination.
   *Done when* applying the header to 12" fluxes recovers the planted
   magnitudes within the expected noise over several seeds, and flipping the
   correction's sign makes the test fail.
   *Done.* Closure is within 0.01 mag for seeing of 0.7–1.6". On the real
   mosaics (DR4 GSPC; read only), new minus header is −0.008, −0.008, −0.007
   (J1717 g, r, i), −0.022 (u), −0.003, +0.003, −0.013 (NGC 891 B, V, I) and
   +0.074 (U, against the provisional value); against SDSS, J1717 agrees to
   0.004 in all four bands.
2. **Catalogs:** the three queries, cache and fallback, tested on small saved
   responses; one optional live test.
   *Done*, in `photref.py`, with a live test behind `LBCGO_NETWORK_TESTS=1`.
   With the queried catalogs, new minus header is −0.001, −0.006, −0.007,
   −0.006 for J1717 u, g, r, i, and +0.001, +0.005, −0.009 for NGC 891 B, V, I
   (U: +0.054, provisional). Zero points from the other catalogs are within
   0.013 mag of the one adopted, except J1717 i from PS1 (+0.021) and u from
   GSPC (−0.024).
3. **Real data, reading the mosaics only:** J1717 and NGC 891.
   *Done when* J1717 g, r, i and NGC 891 B, V agree with the headers within
   0.01 mag, J1717 u within 0.03, NGC 891 I within 0.03 and U within 0.1, and
   closure is ≤ 0.02 mag in all.
4. **Pipeline:** `go_photcal`, the `go_register` option, a zero-point column in
   the quick look, documentation.
   *Done.* `go_photcal`, `go_register(photcal=True)` and `lbcgo(photcal=True)`,
   all off by default (P4). The last calibrates after all filters, so the bands
   of a target share one query, made with a 2' margin. Run on copies of the
   eight J1717 and NGC 891 mosaics, new minus header is as in step 2, the
   pixels are unchanged, and each field is queried once (about 90 s including
   the fits). `lbcgo(photcal=True)` was run from raw data on J1500+4836: u, g
   and r were calibrated in one call (13 min); i needed a second one without
   chip 4, whose astrometry failed (since fixed; astromatic plan, A9). Against SDSS the header zero points give
   −0.012, −0.023, −0.007, +0.010 in u, g, r, i. The table of color terms in `conf/` is not made; until then
   `color_terms` gives them by hand.
5. **Tutorial** in `docs/` (PI request, 2026-12-31): photometry of a mosaic
   from start to finish, i.e. calibrate it, read the QA, measure sources, and
   turn fluxes into standard and AB magnitudes with the color term and errors.
   Every command is run on a real mosaic before it goes in.
   *Done* ahead of steps 3 and 4 at the PI's request: `docs/photometry.rst`,
   on J1717 g and r; `go_photcal` was added with step 4.

One pull request per step.

## 7. Open points

- **Patterns across the field.** In J1500+4836 g, stars are brighter at the
  edge than in the center by 0.05 (SDSS) to 0.08 mag (PS1). The adopted GSPC
  has 64 stars, too few to measure it, so `calibrate_mosaic` now uses the
  largest catalog for that. The fitted surface is saved in `.photcal.ecsv`, to
  see whether a filter's pattern repeats from field to field; if so, correct
  the flat (D3).
- **Bright I stars.** In NGC 891 I the 23 stars with I < 18 are 0.026 mag
  fainter in the mosaic than in PS1, against +0.002 at 18–19. Perhaps
  nonlinearity near saturation; the effect on the zero point is ~0.001 mag.
- **Flux errors.** SExtractor's `FLUXERR_APER` is too small in mosaics: empty
  apertures in J1717 g, r give 1.4 times more noise at 2", 1.9 at 4" and 2.5
  at 6". The tutorial measures it; `mosaic_photometry` could.
- **Per-exposure, per-chip zero points** (D2, D4). `photcal` works on finished
  mosaics, so it can't correct SCAMP's flux scale per exposure or chip-to-chip
  offsets. PI, 2026-12-31: mosaics first; per chip later, if it proves
  necessary. It would start as a diagnostic, after step 2.
- The NGC 891 I-band color term. Part of the puzzle is solved: the PS1 → I
  transformation used g−r, which levels off for red stars (errors up to
  0.07 mag at V−I > 1.75) and gave +0.05. With r−i it gives −0.020 ± 0.003,
  like GSPC DR4 (−0.032 ± 0.014) and SA98 (−0.026). Only the Landolt
  secondaries (−0.110 ± 0.018) disagree. More unsaturated I stars (short exposures or
  another field) would settle it.
- Whether to replace the provisional U zero points in the NGC 891 headers with
  the DR4 values. Separate from this module; needs the PI's go-ahead.
- z and Y: no LBC test case yet, and Y is outside the GSPC SDSS bands.
- Whether `refcat.py` should move to Gaia DR4 for astrometry. Separate task.
