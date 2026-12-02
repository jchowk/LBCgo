Items marked (A*), (D*) are planned in `docs/planning/astromatic_path_plan.md`.

- [x] Work out how to handle only saturated flats (A3). A filter with no usable flat (none, or all saturated) is skipped with a warning naming its science frames; the other filters are still reduced.

- [ ] Flats keyed by camera and observing run (A8). Select and name master flats by (camera, filter): `flat.<lbcb|lbcr>.<filter>.fits`; today r-SLOAN, V-BESSEL, … flats of both cameras are stacked together, or a second camera reuses the first's `flat.<filter>.fits` silently. Give each science frame the flats of its run (within ±30 days); if a run has none in that filter, use the nearest with a warning. Record the flats' date range in the master header. Target directories need the camera too (SCAMP would solve two cameras in one `<object>/<filter>/` as one instrument).

- [ ] Too much output: per-file progress messages bury the warnings that matter. Move progress messages to `logging` (quiet by default), collect all `LBCgoWarning`s of a run into a summary printed at the end, and write that summary to a run log in `image_directory`.

- [ ] Common output grid for all bands of a target, opt-in (A17).

- [ ] To investigate: frame selection by image quality. The quick look reports seeing per exposure; consider an optional flag (e.g. FWHM > 1.3 × band median). Later, possibly an interactive display of the mean stellar profiles of all exposures (asymmetry) with FWHM and recommended exclusions, where the user selects/deselects exposures.

- [ ] Per-chip photometric flatness and flux calibration (Stage D): diagnostics (fixed aperture vs MAG_AUTO; smooth focal-plane term vs per-chip constants), a per-chip zero-point record, an illumination correction ("star flat"), a per-field per-chip Gaia correction, and Gaia XP synthetic photometry. Stars measure 1–5% differently from chip to chip after the mosaic-wide flat (J1619, J1435).

- [x] Chips flagged by the astrometric QA are left out of the mosaic, with one warning and a record in the header and `.mos.inputs.ecsv`; `keep_bad_chips=True` keeps them (A9). Still to tune the QA thresholds on more fields.
- [x] Partial readouts not labelled `SkyFlatTest` are skipped (`lbcproc.partial_readouts`) (A6).
- [x] Tool launch failures and non-zero exits raise instead of being printed and swallowed (A15).
- [x] Mosaics go to `<image_directory>/<object>/` as `<object>.<camera>.<filter>.mos.fits`; working files stay in `<object>/<filter>/` (A16).
- [x] One Gaia query cache per target, shared by its bands; SExtractor version recorded (A18).

- [ ] Identify high background images?

- [x] Make `lbcproc.py` robust to invalid FITS header cards. (Done: `LBCgo/headers.py`; still to run on a real 2010-03 frame.) `ImageFileCollection` (ccdproc) parses every card in each header, so one bad card kills the whole scan. Known case: the 2010-03-18 LBCB frames (20 files, e.g. `lbcb.20100318.223618.fits.gz`) have an unquoted `PA_PNT = nan`, giving `VerifyError: Unparsable card (PA_PNT)`. `calibration/make_inputs.py` already works around this by reading only the needed keywords with `fits.getheader` (`_scan_headers`). Goal: do the same (or equivalent) wherever `lbcproc.py` / `lbcregister.py` build an `ImageFileCollection` from raw frames, and test with a 2010.03 frame.

- [ ] `lbcgo(bias_proc=True)` makes `zero.fits` but never subtracts it: the `go_bias` call in the filter loop is a `print('')` placeholder. Recorded as a strict xfail, `tests/test_lbcgo.py::test_lbcgo_bias_proc_subtracts_bias`; remove the mark when fixed.

- [ ] FIXPIX
- [x] Auto-identify bad astrometric fits. (Per-chip QA against Gaia in PR #30; flagged chips left out of the mosaic, A9.)

- [ ] (A2) DOCUMENTATION: co-pointing files (with one chip) will cause issues. Code assumes all files have same number of chips when processing. (ERROR: IndexError: list index out of range).

- [ ] Alignment in presence of extended sources.
- [ ] Background estimation in presence of extended sources.

- [ ] BESTstars / Gaia XRP spectra for photometric calibration. (Stage D5.)
- [ ] Update to use SourceExtractor++
- [ ] Consider whether MONTAGE is better than SCAMP+SWARP

- [x] `go_scrub` is a no-op: `rm data/` lacks `-r`, and `rm astro*pdf` via `Popen` has no shell glob expansion. It also works relative to the cwd; should take `image_directory`. Fixing it means `lbcgo(clean=True)` will actually delete `data/`.

- [x] `make_flatfield` normalizes on a hard-coded box (`data[500:1500, 2000:2500]`) sized for full chips; a smaller ROI/readout gives an empty or off-chip region. Derive the box from the chip shape.

- [ ] SCAMP schedule (PR #30 follow-up): `MOSAIC_TYPE LOOSE` in every iteration was chosen on one real field (J1619+3342 LBCR i/r, LBCB g/U, 2013+2014), where `FIX_FOCALPLANE` lost whole chips. Before treating it as settled:
  - Run LOOSE vs FIX_FOCALPLANE (and the hybrid) on further real fields (other epochs, star densities, dither patterns) with the per-chip QA, to find the failure scale of each.
  - Test a lower `DISTORT_DEGREES` after the first pass (reviewer's question) on real data. The synthetic field has no distortion, so it can't answer this.
  - Give the synthetic test field distortion and non-rigidity between exposures, so it can show the real-data failure mode.
  - Synthetic spread to compare against (SCAMP 2.15, seeds 1-8): LOOSE per-chip rms up to 0.037", old schedule up to 0.025".
- [ ] Background mesh default: `BACK_SIZE 1024` keeps extended light but leaves flat-field residuals (~0.5% of sky, arcminute structure with steps at chip edges) in the mosaic. 512 is now the default (PR #31; removes about a third of the residual). Still to do: a masked focal-plane sky model (`register/sky.py`, Stage C) and an illumination correction (Stage D3). Keep stars (photometric response) and sky (additive) separate.
