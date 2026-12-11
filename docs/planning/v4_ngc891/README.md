# NGC 891 (validation field V4): prototypes and driver scripts

Reference material from the 2026-12-11 reduction of the LBT/LBC NGC 891 data
(2014-11-20), the extended-target test case of
`docs/planning/astromatic_path_plan.md` (§5.1 and §6.1 summarise the
findings). **Not part of the installed package**; kept as the starting point
for Stage C (`register/sky.py`) and D6 (`photcal`).

* `lbc_extsky.py`: per-exposure focal-plane sky model (order-2 polynomial
  shared by the 4 chips + per-chip offsets) fitted outside a galaxy ellipse
  and an iterative source mask; masked 256-px residual mesh; detection image
  for `go_sextractor(subtracted_image=…)`.
* `lbc_photcal.py`: zero points for coadds.
  * SExtractor photometry with a weight-derived core flag (saturated stars
    have zero-weight cores in LBCgo coadds);
  * curve-of-growth aperture correction;
  * Gaia DR3 GSPC (JKC) and Pan-STARRS1 → JKC references;
  * robust ZP + colour-term fit;
  * catalogue access by VizieR ASU mirrors and the MAST API.
* `01`–`10_*.py`: the driver scripts as run, with locations in `paths.py`
  and the frame list in `raw_frames.txt`. They expect the data layout
  described in `REDUCTION_NOTES.md` §7 and are kept for reference. The full
  products live with the data (`Data/LBT/FinalImages/NGC891/`), not here.
* `conf/scamp.lbc.imaflags.conf`: the SCAMP configuration with
  `IMAFLAGS_MASK 0x1` used in the saturation test (§2 of the notes).
* `REDUCTION_NOTES.md`: the full record (bug found, astrometry, sky
  subtraction, point sources, zero points).
