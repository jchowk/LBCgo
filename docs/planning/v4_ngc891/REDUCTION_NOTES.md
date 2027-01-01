# NGC 891 LBC reduction and LBCgo extended-source test (2026-12-11)

Data: LBT/LBC, 2014-11-20 (PI howk, `ND_edgeon`). NGC 891: LBCB `SDT_Uspec`
6×200 s, `B-BESSEL` 3×150 s; LBCR `I-BESSEL` 6×200 s, `V-BESSEL` 3×150 s.
SA98 standard field: 4×U, 4×B, 4×V, 4×I. LBCgo `origin/main` (2aa7b81) +
one local patch (below; now LBCgo PR #35), run from a snapshot of the
repository.

NGC 891 lies entirely on **chip 2**: the D25 ellipse covers ~50% of the
chip's binned pixels and runs over ~70% of its length. Chips 1, 3, 4 are
galaxy-free. The field is crowded (b ≈ −17°): ~100 Gaia stars project onto
the galaxy body, and the source mask covers ~50% of the galaxy-free chips.

## 1. Bug found in the basic reduction (affects all LBC raw data)

Raw LBC frames have `BITPIX=16, BZERO=32768, BLANK=0`. astropy maps the
stored value 0 (= **32768 ADU**) to NaN. Any pixel that happens to read exactly
32768 becomes NaN: ~10–20 per science chip (here on NGC 891 itself in I) and
hundreds per flat at 30–40 kADU levels.

* `make_flatfield` rejects every frame with a NaN (`np.average(...) <= 55000`
  is False for NaN). **All B flats were rejected on chips 1 and 4, and B was
  skipped entirely.** The I and V flats silently lost frames.
* Fix used here: `ignore_blank=True` in the three raw `CCDData.read` calls
  (`lbcproc.py` lines 191, 340, 664). After the fix B gets 7 flats, I 18, V 4,
  U 3, and the chips have no NaNs. A NaN-safe level check would also be wise.

Other notes from stage 1:
* The I flat combines 18 frames from **five nights (Oct 18 – Dec 29)**; the
  Nov 20 I flats are all saturated. `make_flatfield` has no epoch selection.
* The V flat has only 4 usable frames (the rest saturated).

## 2. Astrometry: the galaxy is not a problem with the current defaults

Three treatments, each with joint SCAMP against Gaia DR3:
`def` = LBCgo defaults (SExtractor `BACK_SIZE 32`, `DEBLEND_MINCONT 1e-4`);
`leg` = old-style detection (`BACK_SIZE 256`, `DEBLEND_MINCONT 0.005`);
`ext` = SExtractor on a median-filter-flattened, sky-subtracted detection image
(`subtracted_image=`, `BACK_TYPE MANUAL`).

| | U | B | V | I |
|---|---|---|---|---|
| Gaia on galaxy body detected, def | 0.75 | 0.96 | 0.94 | 0.82 |
| … leg | 0.59 | 0.45 | 0.39 | 0.32 |
| … ext | 0.74 | 0.97 | 0.95 | 0.84 |
| chip-2 match rms (def, clean stars) | 27 mas | 24 mas | 27 mas | 60 mas |
| chip-2 WCS difference ext − def (rms) | 2 mas | 6 mas | 7 mas | 8 mas |
| worst-chip WCS difference leg − def (rms) | 9 mas | 12 mas | 9 mas | 20 mas |

* No chip in any band or variant is flagged; per-chip offsets from Gaia are
  ≤ 30 mas. Chip 2 has the *lowest* match rms in every band.
* The tuned defaults already recover the stars on the galaxy body. Even the
  legacy settings, which lose most of them, change the WCS by only ≤ 20 mas,
  because chip 2 still has 250+ off-galaxy Gaia stars and the joint
  focal-plane solution is shared across chips. A field where the galaxy fills
  a whole chip would be harder (not tested).
* The flattened detection image gives a small gain in clean on-body detections
  (V 0.63→0.73, B 0.71→0.76) but no measurable change in the solution. It is
  worth having in Stage C but not needed for astrometry.

Side issue (not galaxy-related): the I-band SCAMP `ASTRRMS` is 65/177 mas
(x/y), against ≈ 40 mas in U/B/V, close to the 0.2″ flag threshold. Chip
`SATURATE` = 65536 is above what overscan-subtracted, flat-fielded data
reach, so SExtractor never sets `FLAGS & 4` and bleeding stars enter SCAMP.
Rejecting LBCgo's saturation mask bit with SCAMP `IMAFLAGS_MASK 0x1`
(`scripts/05_*`) brought y down to 102 mas but raised x to 106 mas, halved
the matches, and made the clean per-chip rms slightly worse. So that is not
the fix as configured. Setting a realistic post-reduction `SATURATE` is the
better route (not tested).

## 3. Sky subtraction: this is where the galaxy matters

Coadds compared (all with the `def` or `ext` astrometry):

| name | sky treatment |
|---|---|
| `def` | SWarp `BACK_SIZE 512` (LBCgo default) |
| `def1024` | SWarp `BACK_SIZE 1024` |
| `ext` | per-exposure focal-plane sky model (order-2 polynomial in focal-plane coordinates shared by the 4 chips + one offset per chip) fitted outside an 8.5′×2.5′ (semi-axes) ellipse and an iterative source mask; SWarp `SUBTRACT_BACK N` |
| `ext_big` | same, 10′×4′ ellipse |
| `ext_o1` | same, order-1 polynomial |
| `ext_mesh` | `ext` + masked 256-px mesh on the residuals, held at 0 in cells inside the galaxy mask |
| `ext_bigmesh` | 10′×4′ ellipse + masked mesh (**recommended**) |

Minor-axis profiles (|major| < 150″), relative to each coadd's level in the
2–3× mask annulus, in units of the sky rms of 0.9″ pixels:

| | radius where profile reaches 0.1σ | most negative value at 80–220″ |
|---|---|---|
| U def / def1024 / ext / ext_big | 93″ / 129″ / 309″ / 309″ | −0.74 / −0.17 / +0.29 / +0.33 |
| B | 123″ / 159″ / 357″ / 357″ | −0.52 / −0.23 / +0.59 / +0.72 |
| V | 117″ / 165″ / 351″ / 351″ | −0.75 / −0.37 / +0.74 / +0.84 |
| I | 147″ / 177″ / 357″ / 363″ | −0.31 / −0.52 / +1.27 / +1.60 |

* **SWarp's mesh truncates NGC 891 at 100–150″ off the plane and digs a
  negative moat** (−0.3 to −0.75σ per 0.9″ pixel) at 110–200″. 1024 px moves
  the truncation out by ~40″ and does not remove the moat. The same mesh also
  over-subtracts the halos of bright stars (grey rings in
  `qa/mosaics_*.png`).
* **The focal-plane model keeps the light** out to ~300–360″ (≈ 15–17 kpc at
  9.7 Mpc) with no moat.
* **Colour test** (`qa/summary_minor_axis.pdf`, right panel): with the
  focal-plane model the I/B, V/B and U/B count-rate ratios are smooth and
  nearly flat from 30″ to 210–270″ (I/B 6.7→5.5, V/B 2.4→1.7, U/B 0.17).
  Sky systematics in two cameras with different flats would not keep a
  constant colour, so the outer light is galaxy light (thick disk/halo plus
  PSF wings). With the mesh the ratios fall apart beyond ~120″.
* Sensitivity: the order-1 model is clearly inadequate in I (large residual
  gradient). The 10′×4′ mask gives 0.1–0.4σ *more* light at 80–220″ than
  8.5′×2.5′, so the smaller mask lets some galaxy light into the sky fit. The
  masked mesh removes most of the extra I-band structure (fringes/flat; far-field
  rms 0.18 → 0.14 ADU s⁻¹, the same as SWarp 512) without touching the profile.
* `ext_bigmesh` (recommended) reaches 0.1σ at 309/375/351/363″ (U/B/V/I),
  stays positive at 80–220″ (+0.28/+0.67/+0.76/+1.52σ), and keeps the same
  colours to 270″. Its far-field rms equals SWarp 512's in I (0.144 vs 0.142)
  and is 10–25% higher in U/B/V, where the 512 mesh also removes real
  stellar halos and large-scale flat residuals.
* The zero level is set by pixels 5–7.5′ off the plane along the minor axis.
  If the halo extends that far, all of these profiles are still slightly
  over-subtracted. Only offset sky frames would settle that.
* Remaining artifacts in the focal-plane coadds: faint steps along the chip-2
  edges where the dithers overlap (per-chip offsets uncertain at the ±few-ADU
  level), and the saturated-star bleed trail on chip 3.

## 4. Recommendations for LBCgo

1. **Fix the BLANK/NaN bug** (`ignore_blank=True` on raw reads; NaN-safe flat
   level check). High priority: it silently drops flats on any LBC dataset.
2. **Stage C as planned works.** The per-exposure focal-plane model is the
   right default for "one chip holds a big galaxy". Suggested defaults from
   this test: order 2; galaxy ellipse ≈ 1.5×D25 along the major axis and
   ≥ 3×D25 along the minor axis for edge-ons; source mask with 1.5σ on 16×
   binned pixels; then a masked 256-px mesh on the residuals that is frozen
   (0) inside the galaxy mask. Diagnostics to keep: masked fraction per chip
   (chip 2 here: 50% galaxy, ~22% usable) and the colour-ratio profile.
3. `go_register` needs a way to pass **a per-chip `subtracted_image`**
   (`sextractor_args` is a single dict for all files). A suffix convention
   (e.g. `<base>_<chip>.det.fits`) would do.
4. Keep SWarp `BACK_SIZE 512` only for point-source work. When an extended
   target is declared, the docstring should say plainly that 512 *and* 1024
   truncate galaxies with sizes ≳ 2′ off the plane.
5. Optional: epoch selection for flats; a realistic `SATURATE` after
   overscan/flat.

## 5. Point sources: def vs ext_bigmesh (checked 2026-12-11)

Both coadds use the same chips, resampling, clipped combination and
weights, and astrometry that agrees to ≤ 10 mas. They differ in two ways:

* **Flux scale.** Each coadd has its own SCAMP run, and SCAMP's relative
  photometry sets each exposure's `FLXSCALE` from the catalogs it is given.
  The mean ext/def `FLXSCALE` ratio is 1.003 (U), 0.974 (B), 1.003 (V) and
  0.983 (I). That matches the ratio of aperture fluxes of ~400 stars (3″
  aperture, local annulus) to 0.0002, with only 0.1–0.2% star-to-star scatter.
  This is a normalization, not a sky effect: calibrate each coadd's zero point
  on its own (SA98 or Gaia) and never mix them. Neither SCAMP normalization
  has been verified (Stage D).
* **Background.** The difference image has little structure at small scales
  (2.5–7% of the pixel noise after removing a 15-px median), so pixel noise
  and the PSF are the same. The noise of a 3″ aperture with a local annulus
  is 8–12% higher in `ext_bigmesh` for U/B/V, where the 512-px mesh removes
  sky structure on 10–60″ scales (flat/illumination residuals, stellar
  halos). It is 12% *lower* in I, where the 256-px masked mesh removes the
  fringe/flat residuals better. Without a local sky, `ext_bigmesh` keeps the
  galaxy light and the stellar halos (8–36 ADU s⁻¹ more under a 3″
  aperture). Fluxes then scatter by 1.6–2.6% between the two coadds.

So for photometry with a local background the two are equivalent up to the
zero point. `def` is slightly better in U/B/V and `ext_bigmesh` better in
I. `def` remains the more convenient choice for automated catalogs that
assume a flat zero background, but it carries negative moats around the
galaxy and the bright stars.

## 6. Photometric zero points (prototype; 2026-12-11)

Prototype module `scripts/lbc_photcal.py` (written to move into LBCgo later),
driver `scripts/08_zeropoints.py`, adopted values from
`scripts/09_adopted_zeropoints.py`. Results are in `qa/photcal/`:
`zeropoints.ecsv` has every fit, `adopted_zeropoints.ecsv` the adopted
values, `ps1_to_jkc.ecsv` the transformations, and `zp_<coadd>.pdf` the
diagnostics (residuals vs colour and magnitude, curve of growth, residual map).

Definition (Johnson–Kron–Cousins, i.e. the Landolt system):

    m = −2.5 log10 F + ZP + c (colour − colour0)

* F is the flux in a 12″-diameter aperture, in coadd units (ADU s⁻¹). In
  practice it is measured in an aperture of about 3×FWHM and corrected to 12″
  with a curve of growth, which makes magnitudes brighter by 0.05–0.14 mag.
  (Until 2026-12-12 `08_zeropoints.py` applied this correction with the wrong
  sign, so every ZP was too small by 2 × apcor; see `ZP_CONCERNS_2026-12-11.md`,
  kept with the data in `Data/LBT/FinalImages/NGC891/`.
  The values below are the corrected ones.)
* colour0 = 0.8 for B−V, 1.0 for V−I and 0.5 for U−B.
* ZP holds the extinction at the coadd's airmass and the coadd's own SCAMP
  flux normalisation, so it differs between `def` and `ext_bigmesh`.

**Adopted values for NGC 891.** B, V and I use Pan-STARRS1 stars converted
to JKC, with colour terms from SA98. Errors include 0.015 mag for the
position-dependent structure seen in the residual maps.

| coadd | ZP | c (SA98) | stars | rms | GSPC − PS1 |
|---|---|---|---|---|---|
| B def / ext_bigmesh | 27.630 / 27.603 ± 0.015 | −0.138 (B−V) | 416 / 425 | 0.040 | −0.002 / +0.001 |
| V def / ext_bigmesh | 27.616 / 27.620 ± 0.015 | −0.071 (B−V) | 555 / 556 | 0.021 | 0.000 / +0.002 |
| I def / ext_bigmesh | 27.594 / 27.576 ± 0.015 | −0.026 (V−I) | 341 / 343 | 0.028 | (GSPC saturated) |
| U def / ext_bigmesh | 25.931 / 25.935 ± 0.07 (**provisional**) | −0.09 ± 0.14 (U−B) | — | — | — |

How the pipeline works and what it checks:

* **References.** Gaia DR3 GSPC JKC photometry (Montegriffo et al. 2023) is
  the base. In the deep NGC 891 frames only 40–55 GSPC stars stay
  unsaturated in B and V, and none in I or U. Pan-STARRS1 reaches fainter, so
  its g, r, i are converted to B, V, I with quadratics in g−r fitted to the
  GSPC stars of the same field, restricted to 0.3 < g−r < 1.2 (rms
  0.019/0.012/0.009 mag; coefficients in `ps1_to_jkc.ecsv`). Outside that
  range the g→B conversion fails for red, reddened stars. Where both
  references work they agree to ≤ 0.002 mag.
* **Colour terms.** They come from SA98. In NGC 891 a free GSPC fit gives
  steeper terms in B (−0.20 vs −0.14) and V (−0.11 vs −0.07), possibly
  because the NGC 891 field stars are reddened (E(B−V) ≈ 0.07). The ZPs at
  the pivot colours are unaffected, but stars 0.5 mag away from the pivot
  could be off by ~0.02–0.03 mag. A wider-colour standard field would pin
  this down.
* **Saturation.** LBCgo gives saturated input pixels zero weight, so in the
  coadd a saturated star has a hole in its core, and `FLUX_MAX`/`SATURATE`
  do *not* flag it. The module therefore builds a flag image from the coadd
  weight map and rejects stars with a zero- or low-weight pixel within ±1″ of
  the centre. Without this the GSPC fits in NGC 891 had 0.25–1.2 mag scatter.
  Saturation limits in 150–200 s: B, V ≈ 16–17; I ≈ 17; U ≈ 16.5.
* **Two coadds, one count rate.** Each ZP is also converted to the rate
  actually detected per exposure (`zp_rate`, using `FLXSCALE·EXPTIME` from
  `.mos.inputs.ecsv`). `def` and `ext_bigmesh` agree to ≤ 0.002 mag in B, V
  and I, as they must. That confirms the 1.7–2.6% offset between the coadds
  (§5) comes only from SCAMP's normalisation.
* **SA98.** The standard frames were dithered onto each chip in turn, so the
  coadd is a ring. Results: V 27.517 (516 stars, rms 0.018), B 27.498 (383,
  0.028), I 27.464 (522, 0.060), U 25.653 (89, 0.076). Only 9–12 Landolt
  (2009) stars are unsaturated even in 2–3 s; they cluster in the field
  centre and give V 0.034 mag fainter and U 0.075 mag brighter than GSPC.
  The V residual map has a ±0.03 mag left–right gradient, so the Landolt
  offset reflects where those few stars sit, not GSPC. The U difference
  includes very different colour terms (Landolt +0.05, GSPC −0.23); GSPC U
  from XP spectra is the least reliable synthetic band.
* **Spatial structure.** Residuals averaged over a 3×3 grid have an rms of
  1.1–1.7% in NGC 891 and up to 3.6% in SA98 I. This is LBCgo's Stage D
  chip-to-chip/illumination problem, and it sets the 0.015 mag systematic
  error. A star flat (D3) would remove it.
* **Transfer from SA98 fails.** Comparing count-rate ZPs, NGC 891 is brighter
  than SA98 by +0.14 (B), +0.12 (V) and +0.12 mag (I) for ΔX = 0.34. That
  implies 0.35–0.43 mag/airmass, several times what Mt Graham sees. Likely
  causes: (a) shutter timing in the 2.2–3.3 s standard exposures, if the true
  exposure is ~0.2–0.4 s shorter than `EXPTIME`; (b) changing transparency.
  B and V (taken simultaneously by the two cameras) both dip 4–5% in one
  NGC 891 exposure, so some of (b) is real. Standards taken this way cannot
  calibrate the science field; the in-field calibration is the robust route.
* **U-band.** There is no unsaturated in-field reference (GSPC U stars
  saturate; PS1 has no u). The provisional ZP takes the SA98 U value (mean
  of GSPC and Landolt), adds the NGC 891 − SA98 offset measured in B (same
  camera and shutter), and adds (k_U − k_B)ΔX with an *assumed*
  k_U − k_B = 0.25 ± 0.10. Error ≈ 0.07 mag. Shorter U exposures, or a
  catalogue with u fainter than 17 (e.g. SDSS, not available here), would
  fix this.
* **I-band SCAMP flux scales:** see §5; they scatter by 8% without matching
  the simultaneous U frames.

Header keywords (added 2026-12-11 with `scripts/10_write_zp_headers.py`, after
your OK; image data checked unchanged by checksum) in the 8 NGC 891 coadds:
`PHOTZP`, `PHOTZPER`, `PHOTCTRM`, `PHOTCTER`, `PHOTCOL`, `PHOTCOL0`,
`PHOTBAND`, `PHOTSYS`, `PHOTAPER` (12″), `PHOTREF`, `PHOTPROV` (T for U),
`PHOTNSTR`, `PHOTRMS`. The SA98 coadds have no keywords. **Rewritten
2026-12-12** after the aperture-correction sign fix in 08 (08–10 rerun;
new HISTORY card; the old tables and header values are kept as
`qa/photcal/*_pre-signfix.*`).

Open points (from `ZP_CONCERNS_2026-12-11.md`, which compares these coadds
with Landolt-calibrated WIYN secondary standards, 17–23 mag):

* **I colour term.** The headers have −0.026 (V−I), from SA98; the secondaries
  give −0.110 ± 0.018. A star at V−I ≈ 0.5 moves by ~0.05 mag. B and V agree
  better (−0.150 ± 0.011 and −0.095 ± 0.009, against −0.138 and −0.071).
* **PS1→JKC in I** has a colour slope of about +0.1 to +0.15 mag per mag of
  V−I relative to Landolt, in the LBT and the WIYN data alike, so it comes
  from the transformation. An I colour term fitted to PS1 has the wrong sign.
  *Update 2026-12-31:* the wrong sign came from converting with g−r, which
  levels off for red stars. `LBCgo.photcal` converts R and I with r−i and
  gets −0.020 ± 0.003, close to SA98. The disagreement with the secondaries
  (−0.110) remains.
* **I zero point.** The refit gives 27.550 (`def`) and 27.499 (`ext_bigmesh`),
  0.04 and 0.08 mag below the headers, with 2–3 times the rms of B and V. Use
  a ±0.05 mag systematic in I until this is understood. The LBT − WIYN
  differences in I also grow toward faint stars (−0.06 at I ≈ 18–19, −0.23 at
  I ≈ 22–23); the cause is not known.
  *Update 2026-12-31:* `photcal` gives 27.585 ± 0.019 (`def`), 0.009 below
  the header. Its error does not include the disagreement with the
  secondaries, so the ±0.05 mag still applies.
* **U** is still the provisional transfer from SA98. Its colour-term error
  (±0.14 per mag of U−B) alone is ±0.18 mag for a hot star at U−B ≈ −0.8.
  *Update 2026-12-31:* Gaia DR4 GSPC reaches fainter than DR3 and has ~100
  unsaturated U stars in the field. With them `photcal` gives
  25.985 ± 0.040 (`def`) and a colour term of +0.045 ± 0.025, both consistent
  with the transfer. Still provisional (U from XP spectra, no SDSS here); the
  headers keep the transferred value.
* **No test covers the aperture correction.** GSPC and PS1 agreed with each
  other because both were fitted with the same biased magnitudes. A test must
  apply the ZP to the 12″ fluxes and recover the catalogue magnitudes.
  *Update 2026-12-31:* done for `LBCgo.photcal` (`tests/test_photcal.py`),
  where a flipped sign makes the test fail. The prototype here has no test.

Suggested LBCgo design (once this moves into the package): a `photcal`
module run after `go_swarp`, per coadd:
1. SExtractor photometry with a weight-derived core flag;
2. curve-of-growth aperture correction;
3. GSPC first, PS1→JKC (transformation fitted in-field) when GSPC is
   saturated or sparse;
4. colour term from a standard or rich field, or fitted when the colour range
   allows;
5. write `PHOTZP`, `PHOTZPER`, `PHOTCTRM`, `PHOTCOL`, `PHOTSYS` and `PHOTREF`
   plus a QA PDF.

Tests can reuse the synthetic-field approach in `tests/`.

## 7. Products, layout and re-running

Location: `Data/LBT/FinalImages/NGC891/` (moved from `Data/LBT/Work/ngc891/`
on 2026-12-11).

* **Final coadds (top level):**
  * `NGC891.<cam>.<filter>.ext_bigmesh.mos.fits` for extended light;
  * `NGC891.<cam>.<filter>.def.mos.fits` (LBCgo default) for point-source
    catalogues (see §5);
  * each with a `.weight.fits` map, `.mos.inputs.ecsv` and `.mos.swarp.xml`
    provenance (input-chip paths there refer to the working tree, which no
    longer exists), and zero-point keywords (§6).
* **QA:** `qa/` holds astrometry_summary, gaia_on_galaxy, wcs_differences,
  sky_*.ecsv, profiles_*.pdf/.ecsv, mosaics_*.png and summary_minor_axis.pdf.
  `qa/photcal/` holds the zero points; `qa/photcal/cache/` the reference and
  SExtractor catalogues, SA98's included.
* **Raw data:** `Data/LBT/Raw/2014.11/`. The NGC 891 night is at the top
  level, the SA98 frames in `Standards/`, and the I/V flats of 2014-10-18,
  -23, -30 and 2014-12-22, -29 in `extra_flats/`. `scripts/raw_frames.txt`
  lists the 81 frames used; the month holds others that were not.
* **Scripts (`scripts/`):** locations are in `paths.py`. Raw data default to
  `../../Raw/2014.11` relative to this directory (override with
  `NGC891_RAW`). A full re-run builds its working tree in `reduction/`
  (override with `NGC891_WORK`). Order:
  1. `01_basic_reduction.py`;
  2. `02_register_variants.py`, `04_sky_sensitivity.py` (all coadd
     variants, in `reduction/NGC891/mosaics/`);
  3. `07_register_standards.py` (SA98);
  4. `03_assess.py`, `06_summary_figure.py`;
  5. copy the adopted coadds to the top level;
  6. `08_zeropoints.py`, `09_adopted_zeropoints.py`,
     `10_write_zp_headers.py`.

  08–10 run on the top-level coadds as they are. Without SA98 coadds, 08
  reuses the SA98 results already in `qa/photcal/zeropoints.ecsv` (a table
  without `meta['apcor_sign_fixed']` is from before the sign fix, and 08
  shifts its SA98 zp/zp_rate by +2 × apcor before reusing them). Every
  script takes an LBCgo checkout as an optional first argument; the run used
  `origin/main` 2aa7b81 plus the raw-read fix of PR #35. Prototypes:
  `lbc_extsky.py` (sky model) and `lbc_photcal.py` (zero points); copies
  are also in the LBCgo repo under `docs/planning/v4_ngc891/`. The raw frames
  must be available offline in Dropbox before a re-run.
* Removed on 2026-12-11 (macOS Trash, `~/.Trash/ngc891_reduction_20261211/`):
  the other coadd variants, the per-chip working files, the intermediates,
  the master flats, the logs and the SA98 coadds. The scripts regenerate all
  of them. The 2018 astromatic stubs from the old `Work/ngc891/` were also
  removed.
* Matplotlib note: PNGs written with your style (`Geneva`) lose the tick
  labels and titles at some sizes (Agg and the system `Geneva.ttf`). The PDFs
  are fine.
