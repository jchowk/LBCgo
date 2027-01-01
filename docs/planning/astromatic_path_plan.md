# LBCgo astromatic path: robustness, validation and extended targets

Status: working plan (written 2026-10-09). Companion to the master plan,
`docs/planning/registration_migration_plan.md` ("plan" below), whose §2
decisions apply here. This document plans the work on the **astromatic
path** (SExtractor → SCAMP → SWarp, `LBCgo/lbcregister.py`), which stays
the working path until the native back-end is built.

## 1. Scope and order of work

PI direction (2026-10-09): make the current astromatic approach robust to
the errors we know about and able to combine extended-source fields; the
static distortion model is the last item, because it is the most time
consuming (plan §1.1, D8).

| Stage | Content | Section | Status |
|---|---|---|---|
| Phase 0 | Astromatic path brought to its best state on synthetic tests | §2 | done (record below) |
| A | Robustness to known failure modes; first real-data checks | §3 | open (A1, A4–A6, A13, A15, A16, A18 done) |
| B | Validation harness and baseline numbers on V1–V6 | §4 | open |
| C | Extended-target mode (science sky model feeding SExtractor and SWarp) | §5 | open (SExtractor hook done; V4 prototype and defaults, §5.1) |
| D | Photometric flatness across the mosaic and flux calibration (Gaia) | §6 | open |
| later | Static distortion model, native back-end | plan §6 | deferred |

A and B interleave: the harness is how A's fixes are checked on real data.
Order within them: the items that stop a real-data run (A1–A4), then the
harness on V3 (typical field), then the remaining A items as V3–V6 expose
them, then C on V4. Stage D (added 2026-12-01 from the J1619+3342 and
J1435+3604 re-reductions) can start with its diagnostics (D1, D2) on
existing reductions; its star flat (D3) needs the rich V1/V2 data of
Stage B. Its rank against B and A2 is for the PI to set.

Execution: real-data runs happen on the PI's machine (data volume; cloud
sessions cannot reach Gaia/VizieR, plan §10). Code and synthetic tests can
be written in cloud sessions.

## 2. Phase 0 record (done)

### 2.1 Housekeeping
- [x] `lbcproc.py:20` → `from .lbcregister import *`; confirm `import LBCgo`
      works without `PYTHONPATH` hacks; run tests.
- [x] `pyproject.toml`: `requires-python = ">=3.11"`, `numpy>=2`,
      `astropy>=6.1.4`, `ccdproc>=2.5`; add `scipy`. (New deps added in later
      phases.) Update README/`docs/installation.rst`.
- [x] Accept both astromatic executable names (`sex`/`source-extractor`,
      `swarp`/`SWarp`; `lbcregister.find_astromatic_tool`, used by
      `go_sextractor`, `go_scamp`, `go_scamp_joint`, `go_swarp` and
      `lbcproc.check_external_dependencies`). Ubuntu/Debian apt installs
      `source-extractor` and `SWarp`; SCAMP is `scamp` everywhere.

### 2.2 Weight and mask maps (shared by both back-ends)
- [x] In `go_flatfield`/`go_extractchips`, write per-chip mask + weight
      (implemented in `LBCgo/masks.py`; the bad-pixel list is an optional
      user `badpix_file`, none is shipped yet):
  - saturation: raw ADU ≥ 0.9 × `SATURATE` (must be flagged *before* flat
    division, i.e. carry a mask through `go_overscan` → `go_flatfield`);
  - bad columns: static per-chip bad-pixel list in `conf/` (start from the
    FIXPIX ToDo; derive from flats: pixels deviating > Nσ in the normalized
    master flat);
  - vignetting: normalized flat < 0.5 (tunable) → mask; else weight ∝ flat²
    / sky variance (background-limited inverse variance in flattened units).
- [x] Unit tests with synthetic chips (known bad column, saturated star):
      `tests/test_masks.py`.
- Gain/read noise for the weights come from `LBCgo/detector.py`
  (`conf/lbc_detector.ecsv`, header fallback; weight headers record
  `GAINSRC`). The detector work is recorded separately in
  `docs/detector_gain_rdnoise.md`.

### 2.3 SExtractor
- [x] Pass `-WEIGHT_TYPE MAP_WEIGHT -WEIGHT_IMAGE <weight>`; `-FLAG_IMAGE`
      from the mask. (`go_sextractor` picks up the `<base>.weight.fits` /
      `<base>.mask.fits` sidecars automatically; absent sidecars → unweighted
      run. With a flag image, `IMAFLAGS_ISO`/`NIMAFLAGS_ISO` are added to a
      staged copy of the param file: SExtractor fails if they are requested
      without a `FLAG_IMAGE`, so they cannot be in the default param file.)
- [x] Alignment run (default): `-BACK_SIZE 32 -BACK_FILTERSIZE 3`,
      `-DEBLEND_MINCONT 1e-4`, `-DETECT_THRESH 5`, drop the odd
      `-ANALYSIS_THRESH 8`. Make all of these function arguments.
      (`ANALYSIS_THRESH` now follows `DETECT_THRESH` unless given; the conf
      file defaults were changed to match; `go_register(sextractor_args=…)`
      forwards overrides.)
- [~] Extended-target mode: `go_sextractor(subtracted_image=…)` runs on a
      supplied background-subtracted image with `BACK_TYPE MANUAL`,
      `BACK_VALUE 0`. **Pending:** the producer of that image (Stage C, §5).
- Found while implementing:
  - SExtractor does not honour quotes and splits option values at spaces;
    with a package or data path containing a space (e.g. a Dropbox folder)
    `-c` was silently dropped ("not found, using internal defaults") or the
    run failed. `go_sextractor` now stages symlinks in a temp directory in
    that case.
  - The conv/nnw/param files were validated but never passed to `sex`
    (the config's relative `default.conv` only resolved if the cwd held it);
    now passed explicitly.
  - Executable names: `sex`/`source-extractor`, `swarp`/`SWarp` accepted
    via `find_astromatic_tool` (SExtractor, SCAMP, SWarp call sites and
    `check_external_dependencies`).
  - SExtractor merges `<image>.head` into the catalog header by default, so
    a second run in the same directory started SCAMP from the earlier
    solution, right or wrong. `go_sextractor` now passes a `HEADER_SUFFIX`
    that matches no file (2027-01-01).
  - Synthetic check (SExtractor 2.28.2): with the old settings
    (`DEBLEND_MINCONT 0.005`, mesh 64) two stars 40–50 px from a galaxy core
    stay merged into the galaxy segment; with the new defaults both are
    recovered. A zero-weight bad column yields no detections.

### 2.4 SCAMP: one joint run per filter directory
SCAMP's focal-plane modes need one catalog per **exposure** with one
extension per chip. Implemented in `lbcregister.py` (`go_scamp_joint`,
default in `go_register`; `scamp_joint=False` restores per-chip solutions).
**Status: done and validated end to end on a simulated Gaia field with
SCAMP 2.15.0 (conda-forge); the 2.14.1 binary in `/usr/local/bin` is broken
(see below).**
- [x] `merge_ldac(chip_cats, output) -> exposure_cat`: concatenates the
      (`LDAC_IMHEAD`, `LDAC_OBJECTS`) pairs in chip order (astropy `fits`);
      written as `<base>_exp.cat`.
- [x] Run SCAMP **once** on all exposure catalogs of the filter directory:
      `MOSAIC_TYPE LOOSE` in every iteration (changed 2026-11-30 from
      "iteration 1 `LOOSE`, later `FIX_FOCALPLANE`": on J1619+3342 LBCR
      i-band `FIX_FOCALPLANE` raised the internal rms from ~0.03″ to
      0.3–0.7″; see the J1619 testbed issue log);
      `STABILITY_TYPE INSTRUMENT`; `ASTRINSTRU_KEY FILTER` (drop CFHT's
      `QRUNID`); `-MOSAIC_TYPE` restored (also in the per-chip `go_scamp`);
      the no-op `replace()` deleted (`astrometric_method` is ignored, kept for
      compatibility); `DISTORT_DEGREES 3` kept. SCAMP runs with the catalog
      directory as cwd and relative names (spaces in paths break its option
      parser too); a non-zero exit status raises `RuntimeError` (it was
      silently ignored before).
- [x] `split_head(exposure_head, chip_heads)`: splits the multi-section
      `.head` (sections separated by `END`) into `<base>_<chip>.head`.
- [x] Parse SCAMP output into `astrometry_qa.ecsv` (one row per exposure
      chip: internal/reference rms in arcsec, `FLXSCALE`, `XY_Contrast`,
      reference-match dof, `bad`/`reason`; SCAMP version, reference catalog
      and epoch mode in the table metadata). Per-chip rms comes from the
      `.head` (`ASTIRMS`/`ASTRRMS`, deg), per-exposure numbers from the XML
      `Fields` table — SCAMP's XML has **no per-chip rows**, and
      `AstromSigma_*`/`AstromNDets_*` exist only per field group. Thresholds
      (`max_ref_rms=0.2″`, `min_xy_contrast=2`) are untuned placeholders.
- [x] Proper motions (SCAMP 2.15.0, recorded in the QA metadata):
      `ASTREFEPOCH_TYPE FIELDS_AVERAGE` (what `go_scamp_joint` sets) applies
      Gaia DR3 proper motions from VizieR at the header epoch. Test: 3
      simulated exposures with real Gaia DR3 stars moved by their PM to
      2012.0 (rms PM 12.7, max 50 mas/yr): residual vs truth with
      `FIELDS_AVERAGE` median (−1, +2) mas, same rms as the zero-PM case
      (23/70 mas, limited by the simulation); with `ORIGINAL` the
      high-PM stars sit at a median (−48, −35) mas. Real chip headers had
      only `MJD_OBS`/`DATE_OBS` (underscores), so SCAMP used epoch 0.0;
      fixed in A5. **Superseded (2026-11-30):** VizieR's `/viz-bin/`
      interface, which SCAMP's catalog client uses, is gone, so
      `go_scamp_joint` now queries Gaia DR3 itself (`LBCgo/refcat.py`) and
      passes a local `ASTREF_CATALOG FILE`; SCAMP 2.15.0 ignores proper
      motions and `OBSDATE` in such a file, so `refcat` propagates the
      positions to the mean field epoch (J1619 issue log, items 4–6).
- Validation numbers (2016.0 epoch, no PM, 3 exposures × 2 chips, ~100
  Gaia stars/chip): median residual vs truth (−1, 0) mas; rms 23 (RA) / 69
  (Dec) mas, dominated by the simulation's centroiding of ~90 faint stars.
  QA caveat: SCAMP reports internal rms per instrument and reference rms per
  exposure, so the per-chip rows repeat those values; they are not
  independent per-chip fits.
- **Bugs found while validating:**
  - *Merged catalogs crashed SCAMP* (SIGSEGV/SIGBUS). Cause 1: chip
    catalogs all carry `FITSEXT = 1`, `FITSNEXT = 1`; SCAMP needs them to
    index extensions in the merged file. Cause 2: an astropy round trip of
    `LDAC_IMHEAD` rewrites SExtractor's space-padded 80-character cards as
    NUL-padded, which SCAMP also faults on. `merge_ldac` now works on raw
    FITS bytes and renumbers `FITSFILE/FITSEXT/FITSNEXT` only.
  - Any code that rewrites an LDAC catalog with astropy must preserve the
    space padding.
- **Environment:** `/usr/local/bin/scamp` 2.14.1 (arm64) lacks an
  `LC_RPATH` for `libcurl` and was unstable; it is superseded by the
  conda-forge `astromatic-scamp` 2.15.0 (stable: 12/12 repeated runs and the
  full joint run). See the install notes in the session report.
- SWarp 2.41.5 accepts the SCAMP heads (`CTYPE TAN` + 20 `PV` terms); output
  scale 0.2251″/px for a 0.5 % scale error in the simulation. `astropy.wcs`
  ignores `PV` on `TAN`; astropy consumers must rewrite `CTYPE` to `TPV`
  (as done in the validation script). `go_swarp` path handling was fixed in §2.5.

### 2.5 SWarp
Implemented in `go_swarp` (`go_register(swarp_args=dict(...))` forwards
overrides); the packaged `swarp.lbc.conf` defaults were changed to match.
- [x] Background: `go_swarp(subtract_back=True, back_size=512)` by default
      (was 1024 until 2026-11-30: on J1619+3342 i-band 1024 left
      flat-field residuals of ~0.5% of sky with steps at chip edges; 512
      tiles the chips, removes 1/3 of that, and keeps >= 95% of the light
      of disks with h <= 5"; see the J1619 testbed log, item 16)
      (standalone use, since `register/sky.py` (§5) does not exist yet);
      `subtract_back=False` gives `-SUBTRACT_BACK N` for use once the sky is
      removed upstream or for extended targets.
- [x] `-WEIGHT_TYPE MAP_WEIGHT` with the §2.2 `<base>.weight.fits` sidecars
      (SWarp finds them by suffix and fails if only some exist, so weights
      are used only when *every* input has one; otherwise unweighted with a
      message); `-FSCALE_KEYWORD FLXSCALE` when any SCAMP `.head` carries it
      (SWarp merges the `.head` into the header first); `-COMBINE_TYPE
      CLIPPED` default (`CLIP_SIGMA 4`, `CLIP_AMPFRAC 0.3`), `combine_type=
      'MEDIAN'` (also `WEIGHTED`, `AVERAGE`) optional.
- [x] Paths with spaces: SWarp's option parser splits on whitespace, so
      `go_swarp` now builds an argument list and, if any path has a space,
      runs in a temporary directory with symlinked inputs/`.head`/weights/
      config and moves the products back. A non-zero SWarp exit raises
      `RuntimeError`.
- Check (SWarp 2.38.0, synthetic 400² field with a galaxy, a star, a
  half-flux exposure with `FLXSCALE 2`, a cosmic ray, a zero-weight column,
  space in the path): flux scaling reproduces the true galaxy profile
  (`SUBTRACT_BACK N`: r≈120 px level 374 vs 380 true); the cosmic ray is
  rejected by both `CLIPPED` and `MEDIAN`; `BACK_SIZE 128` removes more
  galaxy light than 1024 (centre 1784 vs 1847, and both below the unsubtracted
  2018, as the mesh also removes the galaxy's own pedestal on this small
  frame). Real-data comparison belongs to the harness (§4).
- **Not verified:** that real SCAMP `FLXSCALE` values are sensible for LBC
  data (Stage A, §3).

## 3. Stage A — robustness to known failure modes

Collected from `LBCgo/00ToDo.md`, the README limitations, and the open
checks of Phase 0. Each item gets a synthetic unit test where possible and
is checked on the dataset named.

Stops a real-data run:
- [x] **A1. Invalid header cards.** `ccdproc.ImageFileCollection` parses
      every card, so one bad card (e.g. `PA_PNT = nan` in the 2010-03 LBCB
      frames) kills the scan. Read only the needed keywords with
      `fits.getheader`, as `calibration/make_inputs.py` (`_scan_headers`)
      does, wherever `lbcproc.py` or `lbcregister.py` (`go_swarp` also
      builds a collection) scan frames. Test with a 2010-03 frame.
      Done: `LBCgo/headers.py` (`HeaderCollection`, the subset of the
      `ImageFileCollection` API LBCgo uses, reading only the requested
      keywords; `clean_header`/`read_primary_header`). All scans in
      `lbcproc.py` and `go_swarp` use it; the raw primary headers copied by
      `go_overscan`, `make_flatfield` and `make_bias` drop unparsable cards
      (recorded in HISTORY), since `writeto` refuses them. Not dropped: a
      bad card in a *chip* header, which `CCDData.read` turns into the
      string `'nan'` itself. Tested on synthetic frames with the card
      (`tests/test_headers.py`, end to end through `lbcgo`). **Still to do:**
      a run on a real 2010-03 frame. Found on the way: the object-name
      regex escaping in `make_targetdirectories` was escaped again by
      ccdproc ≥ 2.5, so names with `+`/`-` (e.g. `J1419+4207`) never
      reached their filter directory; removed.
- [ ] **A2. Missing or switched-off chips.** Co-pointing or single-chip
      files raise `IndexError` (the code assumes all files have the same
      chips); 2011 data have chip 3 off (V5). Use `LBCCHIP1..4` / the
      extensions actually present per file; carry the chip list per
      exposure through overscan, flat, extraction, `merge_ldac` and the QA
      table; QA flags the absent chip.
- [x] **A3. Saturated flats.** A filter whose flats are all saturated stops
      the whole run, even if other filters are fine. Skip that filter with
      a warning (and its science frames, or process them unflattened only
      on request). Done (2026-12-02): `make_flatfield` returns the flat's
      path, or None with an `LBCgoWarning` giving the reason (no sky flats;
      all rejected on the reference chip; or all rejected on some chip);
      `lbcgo` then skips the filter with a warning naming its science
      frames, and does not fall back on an older per-chip-normalized
      master. Unflattened processing on request: not done (no need seen).
- [x] **A4. Flat normalization box.** `make_flatfield` normalizes on a
      hard-coded `data[500:1500, 2000:2500]`; derive the region from the
      chip shape (also needed for partial readouts, A6). Done:
      `lbcproc.flat_norm_section`, the central half of the chip in each
      axis (rows 1152:3456, columns 512:1536 of a trimmed chip). The old
      box was rows 500:1500 × columns 2000:2048 of a 4608 × 2048 chip, a
      48-px strip at the chip edge, so real flats were normalized on
      that strip.

Correctness on real data:
- [x] **A5. Epoch for proper motions.** SCAMP's `FIELDS_AVERAGE` needs the
      epoch from `DATE-OBS`/`MJD-OBS`; LBC headers have `MJD_OBS`
      (underscore). Check what real chip headers carry after
      `go_extractchips`; if needed write `MJD-OBS` (and `DATE-OBS`) into the
      chip headers. Verify on V3 that high-proper-motion stars match.
      Done (PR #30): `go_extractchips` writes `MJD-OBS`/`DATE-OBS` from
      `MJD_OBS`/`DATE_OBS`; SCAMP then shows the field epochs (J1619:
      2013.4 and 2014.5). `go_scamp_joint` falls back to `ASTREFEPOCH_TYPE
      ORIGINAL` with a warning if an epoch is missing or outside 2005–now.
      Positions are propagated to the mean field epoch by `refcat` (SCAMP
      ignores proper motions in a local catalog).
- [x] **A6. Partial readouts / test images.** Detect frames whose size or
      `TRIMSEC` differs from the full 2304 × 4608 layout; skip them with a
      message (or process consistently with A4).
      Checked on J1619 2013-06-06: the sky-flat exposure tests (one
      extension, a 2304 × 257 window on chip 2, `LBCOBNAM=SkyFlatTest_*`)
      are excluded by `lbcgo`'s `SkyFlatTest` filter (and their
      `OBJECT=Flat` keeps them out of `make_flatfield`). Done (2026-12-01)
      for unlabelled ones: `lbcproc.partial_readouts` flags frames whose
      first chip's shape differs from the run's usual shape for that
      camera (and unreadable frames); `lbcgo` skips them with one
      `LBCgoWarning`. Frames with fewer but full-size chips are not
      partial readouts; they are A2's.
- [ ] **A7. Unmatched flats.** Object frames with no flat in their filter,
      or flats with no object frames, need explicit handling (skip with a
      message, or accept a user-supplied master flat). Partly done with A3:
      object frames without flats are skipped with a warning; flats without
      object frames were already ignored. Left: a user-supplied master.
- [ ] **A8. Flats and outputs keyed by camera and observing run.**
      (Was "V-BESSEL shared by both cameras"; generalized after J1619,
      issue log items 1 and 3a; decided 2026-12-01.)
      - *Camera:* `make_flatfield` selects flats by filter only and writes
        `flat.<filter>.fits`; r-SLOAN, V-BESSEL and others exist for both
        cameras. A joint run stacks both cameras' flats; separate runs in
        one `image_directory` reuse the first camera's flat without a
        word. Key flat selection and names on (camera, filter), camera from
        `detector.lbc_channel`: `flat.<lbcb|lbcr>.<filter>.fits`. The
        target directories need the camera too: SCAMP groups an instrument
        by `ASTRINSTRU_KEY FILTER`, so two cameras' chips in one
        `<object>/<filter>/` would be solved as one instrument and co-added.
        (Mosaic names already carry the camera, A16.)
      - *Observing run:* `make_flatfield` stacks every flat of the filter in
        `raw_directory`. LBCB chip ratios changed by 2–3% between 2013 and
        2014 (J1619 g `FLTRELn` 0.861/1/0.939/0.954 → 0.886/1/0.961/0.985);
        the gain changes of the detector table explain at most a third of
        that (chip 1 +1.0%, chip 3 +0.6%, chip 4 +0.1% of +2.9/+2.3/+3.3%).
        Pooling within a run is safe (2014 g flats from three nights agree
        to ≤ 0.1%). Rule: flats within ±30 days of a science frame belong
        to its run; give each science frame the master of its run. If a
        run has no flats in a filter, fall back to the nearest flats with a
        warning (observers occasionally take none). Record the date range
        of the flats in the master header (and warn when it exceeds the
        window).
      - Tests: synthetic r flats from both cameras; flats from two epochs
        with different chip ratios.
- [x] **A9. Bad astrometric fits.** `astrometry_qa.ecsv` sets `bad`/
      `reason`, but `go_register` only prints the count. Decided
      (2026-12-01): leave flagged chips out of the SWarp input by default,
      with a warning and a record in the mosaic header and
      `.mos.inputs.ecsv` (option to keep them). The per-chip check against
      the reference stars (`chip_astrometry_qa`, PR #30) is what makes this
      safe to automate. Warnings must not drown in LBCgo's per-file output
      (see the logging item in `LBCgo/00ToDo.md`). Still to do: tune
      `max_ref_rms`/`min_xy_contrast` and the per-chip thresholds on more
      fields. Resolves the ToDo "Auto-identify bad astrometric fits".
      Done (2026-12-02): `go_swarp` leaves flagged chips out
      (`astrometry_flags`), warns once with each chip and reason, records
      them in `ASTRNEXC`/`HISTORY` and the inputs table's `excluded`; no
      mosaic if all are flagged; `keep_bad_chips=True` in `lbcgo`,
      `go_register`, `go_swarp`. Threshold tuning on more fields remains.
      **One misplaced chip (2027-01-01).** In J1500+4836 i, chip 4 was lost
      in all three exposures and the per-exposure `ref_rms` flagged all 12
      chips, so there was no mosaic.
      - Cause: in iteration 1 SCAMP matched chip 4 in two exposures
        (contrast 7) but missed by ~20″ in 114344 (contrast 2.4). Through the
        distortion shared by the exposures (`STABILITY_TYPE INSTRUMENT`) the
        error moved chip 4 in all of them: 33″, 100″, 300″ in iterations 2–4.
        r has the same weak exposure (contrast 2.8) and recovers. The data
        are good. (Differences between the `CRPIX` of the raw header and of
        the `.head` mean nothing by themselves: SCAMP moves `CRVAL` to the
        field center.)
      - Recovery (`recover_chips=True` in `go_scamp_joint`): chips that fail
        `chip_astrometry_qa` are placed by `align_chip_to_reference` (peak of
        the detection − star offsets over rotations of ±3°), and the field is
        solved again from there. Pattern matching stays on: with `MATCH N`
        the solution diverged. If chips still fail, it is solved without the
        detections of those not found, then also without the one found with
        the fewest stars (SCAMP can lose it again, and the others with it),
        and last without all that are still misplaced. A chip with few stars
        but a good match (`few_matches` only, ≥ 10 stars) is never left out.
        A new solution is kept only if it is better (`_better_solution`:
        fewer chips fail, or the others match Gaia > 10% better); fields
        where every chip passes are not touched. The search uses the
        brightest 1500 detections, so crowded fields stay at ~10 s and
        0.5 GB per chip.
      - QA (`merge_chip_qa`): `ref_rms` and `low_contrast` no longer flag a
        chip that passes its own check (≥ 10 stars, `match_rms` ≤
        `max_ref_rms`) if another chip of the solution is misplaced; they are kept
        in the column `waived`. New column `recovery`: `realigned` or
        `left_out`.
      - Result: i with four chips, chip 4 at 0.041–0.048″ against Gaia
        (68–71 stars), chips 1–3 at 0.032–0.056″; u, g and r unchanged.
- [ ] **A10. Flux scale and unit.** Check that SCAMP `FLXSCALE` values are
      sensible on V3 (compare with the ratio of matched-star fluxes and
      with `EXPTIME`), and make the coadd unit ADU/s (PI preference, plan
      §11 item 4), recorded as `BUNIT`.
      Partly done (PR #30): on J1619 `FLXSCALE` ≈ 1/EXPTIME × a relative
      transparency factor of 0.94–1.04, so the co-add is in ADU/s;
      `_finalize_mosaic` writes `BUNIT = 'ADU/s'`, `EXPTIME = 1`,
      `TEXPTIME`, an effective `GAIN` and provenance. Still to do: the
      comparison with the ratio of matched-star fluxes. SCAMP's
      `FLXSCALE` is per exposure, so it cannot absorb chip-to-chip flux
      offsets (Stage D).
- [ ] **A11. Mask thresholds.** Tune `badpix_threshold`/`vignette_threshold`
      on real LBCB/LBCR flats (defaults 0.2 / 0.5 are untested on real
      data). Tune per camera: the LBCR corrector's larger field was designed
      to remove the vignetting seen in LBCB (plan §3.3), so expect the
      threshold to matter mainly for LBCB. Optionally ship a per-chip
      bad-pixel list derived from flats (the FIXPIX ToDo).
- [ ] **A12. Few reference stars (V6).** Check how SCAMP and the QA behave
      with few Gaia stars per chip; the joint solution should carry
      star-poor chips.
- [x] **A13. `go_scrub` is a no-op** (`rm data/` lacks `-r`, no glob
      expansion, works relative to the cwd). Fix with `shutil`/`pathlib`
      on `image_directory`, so `lbcgo(clean=True)` does what it says.
      Done: `go_scrub(image_directory)` removes the `_over`/`_zero`/`_flat`
      files and their sidecars from `<image_directory>/data/`, then
      `data/` if empty. Not `rmtree`: `data/` can also be the raw
      directory (`raw_directory='./data'`) or a target directory
      (`OBJECT = 'data'`). A `data` symlink is left alone. The `rm astro*pdf` step is gone:
      the pattern matched none of SCAMP's check plots (`astr_*`,
      `fgroups`, `distort`, …), so they were always kept, and they are QA
      output.
- [ ] **A14. Chip 3/4 readout layout** (low priority; PI expects it to
      hold). Confirm from raw headers of
      both cameras that chips 3 and 4 have the same readout layout as chips
      1–2 (`NAXIS1/2 = 2304/4608`, `TRIMSEC [51:2098,…]`, `BIASSEC
      [2099:2304,…]`), i.e. that chip 4's 90° rotation is on the sky only
      and `go_overscan`'s `overscan_axis=1` is right for all chips. Record
      chip 4's CD matrix for plan §6.3.2. Also verify the positions of all
      four chips relative to chip 2 from their headers (plan §11 item 2).
- [x] **A15. Tool failures were swallowed.** `go_swarp`, `go_scamp`,
      `go_scamp_joint` and `go_sextractor` printed `Oops: …` and returned
      None when a tool could not be started, so a run carried on without
      its mosaic, solutions or catalogs; SExtractor's exit status was not
      checked at all. Done (2026-12-01): a failure to start and a non-zero
      exit raise `RuntimeError` for all four.
- [x] **A16. Where the final products go.** Before PR #30, `go_swarp`
      wrote `<object>.<filter>.mos.fits` to Python's current directory;
      PR #30 put it next to the input chips, among the working files.
      Decided and done (2026-12-01): `go_register` writes the mosaic, its
      weight map and provenance sidecars to the target directory
      `<image_directory>/<object>/` (with the quick look), named
      `<object>.<camera>.<filter>.mos.fits` (camera `lbcb`/`lbcr`, from
      `INSTRUME`/`DETECTOR` or the file prefix; `lbcb+lbcr` if mixed);
      working files stay in `<object>/<filter>/`. Standalone `go_swarp`
      keeps its default next to the inputs (`output_directory` to change
      it). No links into the raw directory (raw data stays read-only).
- [ ] **A17. Common output grid across bands (opt-in).** Per-band mosaics
      have their own median pixel scale and footprint. Option (off by
      default, since bands and cameras are often reduced at different
      times): one grid per target (fixed scale, union of the footprints)
      given to SWarp as the output header, so colour work needs no
      resampling. Re-runs must reuse the stored grid.
- [x] **A18. One Gaia query per target.** Each band directory queried and
      cached Gaia separately. Done (2026-12-01): `go_register` caches the
      raw query in `<object>/refcat_gaiadr3.fits` for all bands (the
      epoch-propagated LDAC stays per band); a cache that does not cover a
      band is re-queried over the cone enclosing both when they overlap
      (≤ 1.5× the larger), so it only grows. The SExtractor version is now
      recorded too (`astrometry_qa.ecsv` metadata, mosaic `SEXVERS`).
- [x] **Raw `BLANK = 0` turned 32768-ADU pixels into NaN** (found on V4,
      2026-12-11). Raw frames are uint16 with `BZERO 32768` and `BLANK 0`;
      astropy maps the stored 0 (physical 32768) to NaN, and one NaN made
      `make_flatfield` reject the frame (every B flat on chips 1 and 4 of the
      2014-11-20 data, so B was skipped). Fixed in PR #35:
      `headers.read_raw_chip` with `ignore_blank=True` for all raw reads,
      and a NaN-safe flat level check; tests in `tests/test_raw_blank.py`.

## 4. Stage B — validation harness and baseline

The harness (`LBCgo/register/qa.py`) is written against the astromatic
outputs first and is reused unchanged for the native back-end (plan §7).
It needs its own Gaia DR3 access for the absolute residuals:
build `register/refcat.py` (plan §6.3.1: query, cache, epoch propagation,
quality cuts) now rather than in the native phase. The cached catalog can
also be handed to SCAMP as a file (`ASTREF_CATALOG FILE`), which makes runs
reproducible and lets them run without network access.

Datasets (PI to provide paths; see plan §10):
| ID | Content | Purpose |
|----|---------|---------|
| V1 | Many (≥ 20–50) moderately rich, galaxy-free LBCB exposures; selection criteria in plan §6.3.2 "Calibration data" | distortion calibration + astrometry accuracy |
| V2 | Same for LBCR | as V1 |
| V3 | Typical science field (e.g. J1419+4207 OB: 3 dithers × U, g / r, i) | end-to-end regression |
| V4 | NGC 891 (LBCB, `SDT_Uspec` and others) | extended-target mode |
| V5 | Data with chip 3 off (2011) | missing-chip handling |
| V6 | A field with few Gaia stars (high latitude, short exposures) | failure modes |

Metrics written to an ECSV + PDF/PNG figures:
- **Absolute astrometry**: rms and median residual vs Gaia (mas) per
  chip/exposure; residual vector map across the focal plane (systematics).
- **Internal astrometry**: rms of positions of sources matched across
  exposures (including non-Gaia, fainter sources) after registration.
- **Photometry**: per-exposure flux scale; star flux ratio coadd vs
  per-exposure average; agreement native vs SWarp coadd (target < 0.5 %).
- **Image quality**: stellar FWHM in coadd vs median input (target
  ≤ 3 % broadening).
- **Noise**: sky rms in coadd vs prediction from weights; pixel-to-pixel
  correlation (resampling kernel effect).
- **Sky**: mean level and gradient in masked empty regions; for V4, minor-
  and major-axis surface-brightness profiles of NGC 891 compared between
  methods; no negative "moat" around the galaxy.
- **Runtime / peak memory** per stage.

Run order: V3 (typical field; shakes out Stage A), V5 (missing chip), V6
(few stars), V1/V2 (astrometric accuracy over many exposures; the same
data later calibrate the distortion), V4 (NGC 891, before and after
Stage C).

- [x] `register/refcat.py` with a mocked query in tests; add `astroquery`
      to the dependencies. Done as `LBCgo/refcat.py` (PR #30), already used
      by SCAMP (see §2.4): ESA archive with GAVO/IRSA/NOIRLab fallbacks,
      cached cone, RUWE/5–6-parameter cuts, propagation to the field epoch.
- [ ] `register/qa.py`: metrics above from the chip images, the SCAMP
      `.head` files and the SWarp coadd; ECSV + figures.
- [ ] Real-data tests marked `@pytest.mark.realdata`, skipped unless
      `LBCGO_TESTDATA` is set (plan §9).
- [ ] Baseline: the astromatic path runs end-to-end on V1–V6 (or fails with
      a clear message and a QA flag); numbers recorded in
      `docs/planning/baseline_results.md`. Note which plan §7 targets the
      astromatic path already meets (internal ≤ 0.05″, absolute < 0.1″, no
      coherent residual pattern > 10 mas): that sets the priority of the
      native astrometry.

## 5. Stage C — extended-target mode on the astromatic path

Goal: combine fields with a large galaxy (worst case NGC 891, V4) without
over-subtracting its light and without losing the point sources needed
for alignment. Switched on by the user (D4). The sky model
(`LBCgo/register/sky.py`) is shared with the native back-end; here it
feeds SExtractor and SWarp.

Sky model design (moved from plan §6.2):

Default mode (most fields):
- Source mask: `sep.extract` at 1.5σ with a 2–3× dilated segmentation map
  (iterate twice: mask → re-estimate rms → re-detect).
- Model per chip: 2-D polynomial of order ≤ 2 fitted to unmasked pixels
  (sigma-clipped, on a 16×-binned image), or `photutils.Background2D` with a
  very large box (≥ 512 px) as an alternative. Subtract before resampling.

Extended-target mode (`extended_target=True|dict`):
- Galaxy mask: user ellipse, else HyperLEDA (`astroquery.vizier` or
  HyperLEDA query) D25 ellipse scaled × 2 (configurable).
- Model **per exposure across the focal plane**: one 2-D polynomial
  (order ≤ 2) in focal-plane coordinates shared by all chips, plus one
  additive offset per chip, fitted to unmasked pixels of all chips together.
  (Rationale: in the NGC 891 case chips 1, 3, 4 and the outer parts of chip 2
  are galaxy-free; dithers are too small to sample the sky under the galaxy.)
- Diagnostics: fraction of each chip masked; warn if > 60 % of the focal
  plane is masked (sky then unconstrained → recommend offset sky frames).
- Optional: inter-exposure additive offset matching in overlaps (Montage-like
  rectification) to remove residual exposure-to-exposure sky differences.
- Ghosts (LBCB, Giallongo et al. 2008): with the U-LBC interference filter
  (header `FILTER = 'SDT_Uspec'`, so this applies to the NGC 891 U data),
  mask each bright star's ghost (ring 75 px + diffuse 200 px component,
  shifted radially outward, 2.8 % of the star's flux) before fitting the
  sky; the ~0.15 % sky ghost near the field centre is part of the sky model
  or flat, not a source. Not needed for Bessel U, B, V or G, R.

References: Watkins et al. 2024 (masking + parametric modelling vs dithered
stacking); Borlaff et al. 2019 (over-subtraction of extended outskirts);
Trujillo & Fliri 2016; Akhlaghi & Ichikawa 2015.

Wiring into the astromatic path:
- `go_register(extended_target=None | True | dict(ra, dec, a, b, pa))`.
  Per exposure: build the masks, fit the focal-plane sky model, write
  sky-subtracted chips (`<base>_<chip>.skysub.fits`, with the weight/mask
  sidecars and the SCAMP `.head` named to match, since SWarp finds them by
  suffix).
- Two images, two purposes: the **coadd input** is science − sky only; the
  **alignment detection image** additionally has smooth galaxy light
  flattened (median filter, box ≈ 5 × FWHM, as plan §6.1 step 1) so stars on
  the galaxy body are detected. Feed the latter to
  `go_sextractor(subtracted_image=…)` (`BACK_TYPE MANUAL`, `BACK_VALUE 0`;
  hook already in place, §2.3).
- SWarp on the sky-subtracted chips with `subtract_back=False`.
- The ellipse: user-supplied first (works offline); HyperLEDA D25 × 2 as a
  cached network lookup.
- Default (non-extended) mode keeps SWarp's 512-px background; whether
  `sky.py`'s default per-chip model should replace it is decided from the
  harness numbers (V3).

Tasks:
- [ ] `register/sky.py`: masks (ellipse, iterative source mask), per-chip
      and focal-plane polynomial models, diagnostics (masked fraction,
      warning > 60 %). Add `sep` to the dependencies (plan §8; LGPL note
      in the README).
- [ ] Synthetic tests: four-chip focal plane with a tilted sky, a Sérsic
      galaxy across chip 2 and stars on it; the model recovers the sky
      without a moat; stars on the galaxy body are detected.
- [ ] Wire into `go_register`, `go_sextractor`, `go_swarp` as above.
- [ ] Ghost masks for `SDT_Uspec` (above).
- [ ] V4 acceptance (plan §7 row): no negative moat; sky in a masked
      annulus consistent with 0 within 1σ of the pixel-noise-limited mean;
      ≥ 90 % of Gaia stars projected onto the galaxy body detected and
      matched; major/minor-axis profiles compared with the default mode.
- [ ] (Optional, low-surface-brightness work.) Electronic cross-talk
      ~3 × 10⁻⁵ (Giallongo et al. 2008): a saturated star imprints ~2 ADU
      ghosts in the other chips/channels. Either correct it (needs the
      coefficient matrix) or mask those positions in extended-target mode.

Resolves the ToDo items "Alignment in presence of extended sources" and
"Background estimation in presence of extended sources" for the astromatic
path.

### 5.1 V4 results: NGC 891, 2014-11-20 (run 2026-12-11)

Full record: `docs/planning/v4_ngc891/REDUCTION_NOTES.md` (prototype code and
driver scripts alongside). Data: LBCB U-spec 6×200 s and B 3×150 s, LBCR I
6×200 s and V 3×150 s. NGC 891 lies wholly on chip 2 (D25 covers ~50% of the
chip); chips 1, 3, 4 are galaxy-free; crowded field (b ≈ −17°).

- **Astrometry is unaffected by the galaxy with the current defaults**
  (`BACK_SIZE 32`, `DEBLEND_MINCONT 1e-4`, §2.3). 75–96% of the Gaia stars
  projected on the galaxy body are detected, against 32–59% with
  `BACK_SIZE 256`/`DEBLEND_MINCONT 0.005`. The WCS of all detection variants
  agree to ≤ 20 mas rms, and chip 2 has the lowest match rms in every band.
  The flattened detection image (`subtracted_image=`) raises clean on-body
  detections a little but does not change the solution. The V4 acceptance
  item "≥ 90% of Gaia stars on the body detected" is met in B and V (0.96,
  0.94), not quite in U and I (0.75, 0.82).
- **SWarp's mesh truncates the galaxy.** `BACK_SIZE 512` cuts the
  minor-axis profile at 100–150″ and leaves a negative moat (−0.3 to −0.75σ
  per 0.9″ pixel) at 110–200″; 1024 moves the truncation out ~40″ and keeps
  the moat. The mesh also over-subtracts the halos of bright stars.
- **The focal-plane sky model works.** Prototype in
  `docs/planning/v4_ngc891/lbc_extsky.py`: per exposure, an order-2 polynomial
  in tangent-plane coordinates shared by the four chips plus one offset per
  chip, fitted outside the galaxy ellipse and an iterative source mask on 16×
  binned pixels. It keeps the light to ~300–360″ with no moat. The I/B, V/B
  and U/B count-rate ratios stay constant to 210–270″, so this is galaxy
  light, not sky error. Recommended defaults from the sensitivity runs:
  - order 2 (order 1 fails in I);
  - galaxy mask ≈ 1.5×D25 along the major axis and ≥ 3×D25 along the minor
    axis for edge-on galaxies (8.5′×2.5′ semi-axes let galaxy light into the
    fit; 10′×4′ did not);
  - then a masked 256-px mesh on the residuals, held at 0 inside the galaxy
    mask. This brings the I-band far-field rms back to SWarp-512's level.
- Masked fraction on chip 2: 50% galaxy, ~22% of pixels usable, so the
  ">60% masked" warning would not have fired.
- Remaining: faint steps at the chip-2 edges where per-chip offsets are
  uncertain at the few-ADU level; the zero is set 5–7.5′ off the plane, which
  only offset sky frames can confirm.

Tasks added:
- [ ] `go_register`: pass a **per-chip** `subtracted_image` (today
      `sextractor_args` is one dict for every file). A suffix convention such
      as `<base>_<chip>.det.fits` would do.
- [ ] `go_swarp` docstring: state that 512 *and* 1024 truncate galaxies
      larger than ~2′ off the plane, and point to extended-target mode.

## 6. Stage D — photometric flatness and flux calibration

Added 2026-12-01 from the re-reductions of J1619+3342 (2013.06, 2014.06)
and J1435+3604 (2014.06) (issue log items 3, 9, 11, 17). The mosaic-wide
flat normalization (PR #30) removed chip-to-chip steps of up to 14%, but
stars still measure 1–5% differently from chip to chip:

- Same sign pattern on both cameras and in g, r, i: chips 2 and 3 measure
  stars fainter, chips 1 and 4 brighter. Chip 2 − chip 1: i 0.015, r
  0.031, g 0.051 mag (J1619), growing toward the blue; U-spec does not
  follow the trend (but U is an extrapolation of the Gaia colour fit).
- Partly field-dependent: J1435 i chip 2 +0.045 mag vs J1619 +0.011 with
  the same flat; g and r reproduce between the fields.
- Separate from the residual *sky* steps (≲ 2.6%, mostly additive or
  illumination; SWarp's background mesh removes them).
- Reading: illumination of the twilight flats (scattered light, a sky
  gradient), possibly with a field-dependent scattered-light part; chip 2
  is the central chip. SCAMP's `FLXSCALE` is per exposure and cannot absorb
  per-chip offsets.

Tasks:
- [ ] **D1. Diagnostics before a fix.** (a) Rule out measurement: repeat
      the per-chip zero points with a large fixed aperture (`MAG_APER`,
      ≳ 5 × FWHM) instead of `MAG_AUTO` (chip 4 has the sharpest PSF). (b)
      Fit a smooth function of focal-plane position as well as per-chip
      constants: a smooth (radial) term means an illumination correction is
      needed; per-chip constants alone would leave gradients within chips.
      (c) Per camera, filter, run, and across fields.
- [ ] **D2. Zero-point record.** Per filter and run, an ECSV with one row
      per (exposure, chip): zero point, error, N stars, colour terms,
      seeing, airmass; first with Gaia G + BP−RP (as in the issue log,
      `qa_chip_zeropoints.py`). Grows into a calibration product under
      `calibration/`, as for gain/read noise. Report it in the quick look.
- [ ] **D3. Illumination correction ("star flat").** Per camera, filter and
      run, from many dithered exposures (the V1/V2 fields of Stage B): a
      multiplicative focal-plane map applied with the flat. Keep it
      separate from the additive sky (Stage C, `register/sky.py`).
- [ ] **D4. Per-field correction.** For the field-dependent part: a per-chip
      factor from Gaia stars in the field, written as a chip `FLXSCALE`
      factor in the `.head` before SWarp (or folded into the zero point).
- [ ] **D5. Absolute calibration from Gaia XP synthetic photometry.**
      LBC passbands per camera (filter × CCD QE × optics × standard
      atmosphere); GaiaXPy (`generate`/`calibrate`, or GSPC for SDSS-like
      bands); XP spectra exist for G ≲ 17.65, so check the overlap with
      unsaturated LBC stars; extinction from airmass. g, r, i, z, V, B lie
      inside XP's 330–1050 nm; U-spec and U-Bessel are marginal (flag them),
      Y is outside. Output: per-chip or per-exposure `MAGZERO`/`PHOTZP` in
      the `.head` and mosaic header. References in `references/`
      (Gaia Collaboration 2023 synthetic photometry; BEST star photometry).
      Resolves the ToDo "BESTstars / Gaia XRP spectra for photometric
      calibration".

### 6.1 Findings from the NGC 891 run (V4, 2026-12-11)

Zero points for the NGC 891 coadds with a prototype,
`docs/planning/v4_ngc891/lbc_photcal.py`; results and caveats in
`REDUCTION_NOTES.md` §6. Bearing on D1–D5:

- **Saturated stars are invisible to `FLUX_MAX`/`SATURATE` in coadds.** The
  mask step gives saturated input pixels zero weight, so a saturated star has
  a hole in its core in the coadd. Photometry must flag sources with zero- or
  low-weight pixels within ~1″ of the centre (the prototype builds a flag
  image from the weight map). Without this, Gaia-based zero points scattered
  by 0.25–1.2 mag. The same applies to the per-chip zero points of D1/D2.
- **Overlap of Gaia XP with unsaturated stars (D5).** In 150–200 s
  exposures, stars saturate at B, V ≈ 16–17, I ≈ 17 and U ≈ 16.5, while XP
  (and GSPC) stop at G ≈ 17.65. Only 40–55 GSPC stars survive in B and V,
  none in I or U. A bridge to a fainter catalogue was needed: Pan-STARRS1
  g, r, i → JKC B, V, I with quadratics in g−r fitted *in-field* to the GSPC
  stars (0.3 < g−r < 1.2; rms 0.019/0.012/0.009). It agrees with GSPC to
  ≤ 0.002 mag where both exist. Gaia DR3 GSPC (JKC already standardised to
  Landolt) worked as the reference without synthesising LBC passbands. D5's
  own passbands would remove the colour-term step.
- **U-spec has no in-field route** (GSPC U saturates; PS1 has no u). It
  needs short U exposures or a catalogue with u ≳ 17. SA98 GSPC and Landolt
  U zero points also differ by 0.07 mag with very different colour terms.
  *Update 2026-12-31:* Gaia DR4 GSPC gives ~100 unsaturated U stars, so there
  is now a provisional in-field route (`photcal_design.md` §2).
- **Standard fields taken in 2–3 s do not transfer.** SA98 → NGC 891
  count-rate zero points differ by 0.12–0.14 mag for ΔX = 0.34 (implied
  k = 0.35–0.43; corrected 2026-12-12 for the aperture-correction sign).
  Likely causes are shutter timing at short `EXPTIME` plus changing
  transparency. In-field calibration is the robust path. Only 9–12
  Landolt stars stay unsaturated even in 2–3 s.
- **Consistency between references does not validate a zero point.** Until
  2026-12-12 the prototype driver (`08_zeropoints.py`) added the aperture
  correction instead of subtracting it, so the zero points were too small by
  2 × apcor: 0.10–0.18 mag in B, V and I, and 0.27 mag in U, whose transfer
  from SA98 combines three of them. GSPC and PS1 still agreed, since both used the
  same biased magnitudes. Independent Landolt-calibrated stars exposed it.
- **I band is not settled:** the SA98 colour term (−0.026 in V−I) disagrees
  with Landolt secondaries (−0.110 ± 0.018), and PS1→JKC has its own colour
  slope in I. Use ±0.05 mag systematic (`REDUCTION_NOTES.md` §6, open points).
  *Update 2026-12-31:* the PS1 slope came from converting with g−r; with r−i
  (`photcal`) PS1 agrees with SA98, but not with the secondaries.
- **SCAMP `FLXSCALE` is not a transparency measure.** In LBCR I it scattered
  by 8% across six exposures without tracking the simultaneous LBCB U frames
  (1.6%); B and V dip together (4–5%) in one exposure, which is real. Coadds
  of the same data with different SCAMP runs differ in normalisation by up to
  2.6% (B). Every coadd needs its own zero point; a count-rate zero point
  (`ZP + 2.5 log10⟨1/(FLXSCALE·EXPTIME)⟩`) is comparable across coadds.
- **Spatial structure:** residuals in a 3×3 grid have rms 1.1–1.7% (NGC 891)
  and up to 3.6% (SA98 I). This is consistent with the chip-to-chip pattern
  above, and confirms that D3/D4 are needed before ≤ 1% photometry.
- **`SATURATE` in chip headers** stays 65536 after overscan and flat, above
  what reduced data reach, so SExtractor never sets `FLAGS & 4` and bleeding
  stars enter SCAMP. In I, SCAMP's `ASTRRMS` was 65/177 mas (x/y), close to
  the 0.2″ flag threshold. Rejecting the saturation mask bit with SCAMP
  `IMAFLAGS_MASK 0x1` cut y to 102 mas but raised x to 106 mas and halved the
  matches, so it is not the fix as configured. Setting a realistic
  `SATURATE` is untested.

Tasks added:
- [ ] **D6. `photcal` module** (after `go_swarp`, per coadd):
      1. SExtractor photometry with a weight-derived core flag;
      2. curve-of-growth aperture correction;
      3. GSPC first, PS1→JKC (fitted in-field) when GSPC is saturated or
         sparse;
      4. colour term from a standard or rich field, or fitted;
      5. header keywords `PHOTZP`, `PHOTZPER`, `PHOTCTRM`, `PHOTCTER`,
         `PHOTCOL`, `PHOTCOL0`, `PHOTBAND`, `PHOTSYS`, `PHOTAPER`, `PHOTREF`,
         `PHOTPROV`, `PHOTNSTR`, `PHOTRMS` (as written into the V4 coadds),
         plus a QA PDF.

      Start from `docs/planning/v4_ngc891/lbc_photcal.py`. Tests: synthetic
      field with planted stars, saturated cores and a known ZP; applying
      the ZP to the stars' total-aperture fluxes must recover their catalogue
      magnitudes (this catches the aperture-correction sign error above).
- [ ] Reference-catalogue access: astroquery's VizieR endpoint (`/viz-bin/`)
      and TAPVizieR were unreachable in 2026-12. The prototype uses VizieR's
      plain ASU interface on mirrors and the MAST catalogs API for PS1.
- [ ] A3/A-series: set chip `SATURATE` to the reduced-data level in
      `go_overscan`/`go_flatfield` (and the coadd's in `_finalize_mosaic`).

## 7. Later: distortion model and native back-end

Plan §6.3.2 (static per-chip distortion, D2) and the rest of plan §6. To be
carved out into its own planning document when that work starts; the V1/V2
data and the Stage B baseline are its inputs.
