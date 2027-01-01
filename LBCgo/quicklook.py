"""Quick-look QA of the mosaics of one target (one panel per filter).

After a reduction, `make_quicklook` finds the SWarp mosaic of each filter
subdirectory of a target directory (``*.mos.fits`` in the target directory
with that ``FILTER``, as `go_register` writes them, or in the filter
directory itself, as older runs did) and writes, in the target directory:

- ``<target>.quicklook.pdf``: per filter, the binned mosaic (top) and a map
  of the source-masked sky in 128-pixel cells in units of the per-pixel
  noise (bottom; chip steps and flat-field residuals show up here). Titles
  give the exposure count, the seeing per exposure, the astrometry QA and
  the zero point, if the mosaic has one (`LBCgo.photcal.go_photcal`).
- ``<target>.quicklook.ecsv``: the same numbers as a table.

The figure needs matplotlib, which is not an LBCgo requirement; without it
only the table is written. The sky statistic follows the J1619+3342
background-mesh study: the rms (and 2-98% range) over the well-covered area
of the cell medians, after masking sources above 3 sigma (grown by 2 pix).
"""

import os
import warnings
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.table import Table
from astropy.wcs import WCS, FITSFixedWarning
from astropy.wcs.utils import proj_plane_pixel_scales
from scipy import ndimage

from .exceptions import LBCgoWarning

__all__ = ['make_quicklook', 'summarize_filter', 'sky_cells',
           'exposure_seeing', 'astrometry_summary', 'find_mosaic']

# Display order of filters (blue to red); others follow alphabetically.
FILTER_ORDER = ['SDT_Uspec', 'U-BESSEL', 'B-BESSEL', 'g-SLOAN', 'V-BESSEL',
                'r-SLOAN', 'R-BESSEL', 'i-SLOAN', 'I-BESSEL', 'z-SLOAN',
                'Y-FAN']

SKY_CELL = 128        # sky cell [mosaic pix]; 29" at 0.225"/pix
GOOD_WEIGHT = 0.7     # well covered: weight > GOOD_WEIGHT x median weight
DISPLAY_BIN = 4       # block size of the displayed image


def _mosaic_of(path, filter_directory):
    """True if the mosaic at `path` was made from `filter_directory`.

    Its ``.inputs.ecsv`` sidecar (written by go_swarp) lists the input
    chips: the mosaic belongs to the filter directory holding them. Without
    the sidecar, its ``FILTER`` must name the directory; LBC chip headers
    truncate ``FILTER`` to 8 characters (``SDT_Uspec`` -> ``SDT_Uspe``),
    and SWarp may copy that, so an 8-character value matches as a prefix.
    """
    inputs = Path(os.path.splitext(str(path))[0] + '.inputs.ecsv')
    if inputs.exists():
        try:
            files = Table.read(inputs)['file']
            return len(files) > 0 and (filter_directory / str(files[0])).exists()
        except Exception:
            pass
    try:
        value = str(fits.getheader(path).get('FILTER', '')).strip()
    except Exception:
        return False
    name = filter_directory.name
    return bool(value) and (value == name or
                            (len(value) == 8 and name.startswith(value)))


def find_mosaic(filter_directory):
    """Newest mosaic of a filter directory (not a weight map), or None.

    Looks in the filter directory itself (mosaics of older runs) and in its
    parent, the target directory, where `go_register` writes them, for a
    ``*.mos.fits`` made from this directory's chips (`_mosaic_of`).
    """
    # Absolute: Path('.').parent and Path('.').name are useless
    filter_directory = Path(os.path.abspath(filter_directory))
    mosaics = [p for p in filter_directory.glob('*.mos.fits')
               if not p.name.endswith('.weight.fits')]
    if filter_directory.is_dir():
        mosaics += [p for p in filter_directory.parent.glob('*.mos.fits')
                    if not p.name.endswith('.weight.fits')
                    and _mosaic_of(p, filter_directory)]
    if not mosaics:
        return None
    return max(mosaics, key=lambda p: p.stat().st_mtime)


def _weight_file(mosaic):
    """go_swarp's weight name for a mosaic: <name>.weight.fits."""
    return Path(os.path.splitext(str(mosaic))[0] + '.weight.fits')


def _pixel_scale(header):
    """Mean pixel scale [arcsec] from a FITS header's celestial WCS."""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', FITSFixedWarning)
        w = WCS(header).celestial
    # Celestial WCS units are degrees (astropy normalizes CUNIT)
    return float(np.mean(proj_plane_pixel_scales(w)) * 3600)


def _catalog_pixel_scale(catalog):
    """Native pixel scale [arcsec] of the image a SExtractor catalog measured.

    Read from the image header SExtractor copies into ``LDAC_IMHEAD`` (cards
    come back with trailing blanks stripped, so they are re-padded to 80
    characters); failing that, from the chip image next to the catalog
    (``<name>.fits``). Returns None when neither gives a celestial WCS.
    """
    catalog = Path(catalog)

    def _scale(header):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                if WCS(header).has_celestial:
                    return _pixel_scale(header)
        except Exception:
            pass
        return None

    try:
        cards = fits.getdata(catalog, 'LDAC_IMHEAD').field(0)[0]
        scale = _scale(fits.Header.fromstring(
            ''.join(str(c).ljust(80) for c in np.ravel(cards))))
        if scale is not None:
            return scale
    except Exception:
        pass
    # Only now open the chip image (its headers carry harmless but noisy
    # VerifyWarnings, e.g. BLANK on float data)
    chip = catalog.with_suffix('.fits')
    if not chip.exists():
        return None
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            with fits.open(chip) as hdul:
                for hdu in hdul:
                    scale = _scale(hdu.header)
                    if scale is not None:
                        return scale
    except Exception:
        pass
    return None


def exposure_seeing(filter_directory, pixel_scale=None):
    """Seeing per exposure from the per-chip SExtractor catalogs.

    Per chip: median ``FWHM_IMAGE`` of bright (``MAGERR_AUTO`` < 0.02),
    unflagged sources on the stellar locus (``FLUX_RADIUS`` within 10% of
    its median), converted to arcsec with that chip's native pixel scale
    (`_catalog_pixel_scale`). ``pixel_scale`` [arcsec] is only a fallback
    for catalogs whose image WCS cannot be read (with an `LBCgoWarning`);
    without it such catalogs are skipped. Per exposure: median over chips.

    Returns a Table (exposure, fwhm, nchip, nstar), empty if no catalogs.
    """
    rows = {}
    fallback = []
    for cat in sorted(Path(filter_directory).glob('*_[1-4].cat')):
        try:
            t = Table.read(cat, hdu='LDAC_OBJECTS')
        except Exception:
            continue
        t = t[(t['FLAGS'] == 0) & (t['MAGERR_AUTO'] < 0.02) &
              (t['FWHM_IMAGE'] > 1)]
        if len(t) < 3:
            continue
        t = t[np.abs(t['FLUX_RADIUS'] / np.median(t['FLUX_RADIUS']) - 1) < 0.1]
        if len(t) == 0:
            continue
        scale = _catalog_pixel_scale(cat)
        if scale is None:
            if pixel_scale is None:
                continue
            scale = pixel_scale
            fallback.append(cat.name)
        exposure = cat.name.rsplit('_', 1)[0]
        rows.setdefault(exposure, []).append(
            (np.median(t['FWHM_IMAGE']) * scale, len(t)))
    if fallback:
        warnings.warn(f'quick look: no image WCS for {len(fallback)} '
                      f'catalog(s) in {filter_directory} (e.g. '
                      f'{fallback[0]}); seeing uses {pixel_scale:.3f}"/pix',
                      LBCgoWarning)
    out = Table(names=['exposure', 'fwhm', 'nchip', 'nstar'],
                dtype=['U64', float, int, int])
    for exposure in sorted(rows):
        fw, n = zip(*rows[exposure])
        out.add_row((exposure, np.median(fw), len(fw), sum(n)))
    out['fwhm'].unit = 'arcsec'
    return out


def astrometry_summary(filter_directory):
    """Chips, flagged chips and match rms from ``astrometry_qa.ecsv``.

    Returns a dict (n_chips, n_bad, rms_median, rms_max [arcsec]); counts are
    0 and rms NaN when the file or its columns are missing.
    """
    out = dict(n_chips=0, n_bad=0, rms_median=np.nan, rms_max=np.nan)
    qa_file = Path(filter_directory) / 'astrometry_qa.ecsv'
    if not qa_file.exists():
        return out
    qa = Table.read(qa_file)
    out['n_chips'] = len(qa)
    if 'bad' in qa.colnames:
        bad = qa['bad']
        out['n_bad'] = int(np.sum(bad.filled(False) if hasattr(bad, 'filled')
                                  else bad))
    if 'match_rms' in qa.colnames:
        rms = np.asarray(qa['match_rms'], dtype=float)
        if np.any(np.isfinite(rms)):
            out['rms_median'] = float(np.nanmedian(rms))
            out['rms_max'] = float(np.nanmax(rms))
    return out


def sky_cells(image, weight=None, cell=SKY_CELL, nsigma=3.0, grow=2,
              good_weight=GOOD_WEIGHT, min_fraction=0.5):
    """Source-masked sky medians in ``cell``-pixel cells.

    Pixels count when their weight is above ``good_weight`` x the median
    positive weight (all finite, nonzero pixels without a weight map) and
    they are not within ``grow`` pixels of a pixel more than ``nsigma``
    sigma above the sky. A cell needs ``min_fraction`` of such pixels.

    Returns ``(cells, sigma)``: the cell medians minus their median, in units
    of the per-pixel noise ``sigma`` (NaN for unusable cells), and sigma.
    """
    image = np.asarray(image, dtype=np.float32)
    if weight is None:
        good = np.isfinite(image) & (image != 0)
    else:
        weight = np.asarray(weight)
        pos = weight > 0
        if not np.any(pos):
            raise ValueError('weight map has no positive pixels')
        good = weight > good_weight * np.median(weight[pos])
    good &= np.isfinite(image)
    _, med, sig = sigma_clipped_stats(image[good], sigma=3, maxiters=10)
    src = good & (image - med > nsigma * sig)
    if grow > 0:
        src = ndimage.binary_dilation(src, iterations=grow)
    use = good & ~src

    ny, nx = image.shape[0] // cell, image.shape[1] // cell
    if ny == 0 or nx == 0:
        raise ValueError(f'image {image.shape} is smaller than one '
                         f'{cell}-pixel cell')
    crop = np.s_[:ny * cell, :nx * cell]
    data = np.where(use[crop], image[crop], np.nan).reshape(ny, cell, nx, cell)
    frac = use[crop].reshape(ny, cell, nx, cell).mean(axis=(1, 3))
    with warnings.catch_warnings():
        # all-NaN cells are expected (off the footprint)
        warnings.simplefilter('ignore', RuntimeWarning)
        cells = np.nanmedian(data, axis=(1, 3))
    cells[frac < min_fraction] = np.nan
    if np.all(np.isnan(cells)):
        return cells, sig
    return (cells - np.nanmedian(cells)) / sig, sig


def _binned(image, weight, nbin=DISPLAY_BIN):
    """Block-mean image for display; uncovered pixels are NaN."""
    image = np.where(weight > 0, image, np.nan) if weight is not None \
        else np.asarray(image, dtype=float)
    ny, nx = image.shape[0] // nbin, image.shape[1] // nbin
    blocks = image[:ny * nbin, :nx * nbin].reshape(ny, nbin, nx, nbin)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.nanmean(blocks, axis=(1, 3))


def summarize_filter(filter_directory):
    """QA numbers and display arrays for one filter directory.

    Returns None when the directory holds no mosaic; otherwise a dict with
    the table row (``row``), the per-exposure seeing table (``seeing``), the
    binned image (``display``) and the sky-cell map (``cells``).
    """
    filter_directory = Path(filter_directory)
    mosaic = find_mosaic(filter_directory)
    if mosaic is None:
        return None
    with fits.open(mosaic) as hdul:
        image = hdul[0].data.astype(np.float32)
        header = hdul[0].header
    wfile = _weight_file(mosaic)
    weight = fits.getdata(wfile).astype(np.float32) if wfile.exists() else None

    scale = _pixel_scale(header)
    seeing = exposure_seeing(filter_directory, scale)
    astro = astrometry_summary(filter_directory)
    cells, sigma = sky_cells(image, weight)
    finite = cells[np.isfinite(cells)]
    lo, hi = (np.percentile(finite, [2, 98]) if finite.size
              else (np.nan, np.nan))

    row = dict(
        filter=filter_directory.name,
        mosaic=mosaic.name,
        ncombine=int(header.get('NCOMBINE', len(seeing))),
        fwhm_median=(float(np.median(seeing['fwhm'])) if len(seeing)
                     else np.nan),
        fwhm_exposures=' '.join(f'{v:.2f}' for v in seeing['fwhm']),
        n_chips=astro['n_chips'], n_chips_bad=astro['n_bad'],
        astrom_rms_median=astro['rms_median'],
        astrom_rms_max=astro['rms_max'],
        sky_sigma=float(sigma),
        sky_cell_rms=float(np.std(finite)) if finite.size else np.nan,
        sky_cell_range=float(hi - lo),
        n_sky_cells=int(finite.size),
        back_size=header.get('SWBACKSZ', -1),
        pixel_scale=scale,
        zp=float(header.get('PHOTZP', np.nan)),
        e_zp=float(header.get('PHOTZPER', np.nan)),
        zp_ab=float(header.get('PHOTZPAB', np.nan)),
        zp_system=str(header.get('PHOTSYS', '')),
        zp_provisional=bool(header.get('PHOTPROV', False)),
    )
    return dict(row=row, seeing=seeing, display=_binned(image, weight),
                cells=cells)


def _filter_key(name):
    """Sort key: FILTER_ORDER first, then alphabetical."""
    return ((FILTER_ORDER.index(name), '') if name in FILTER_ORDER
            else (len(FILTER_ORDER), name))


def _title(row):
    """Multi-line panel title from a summary row."""
    lines = [f"{row['filter']}  ({row['ncombine']} exp)"]
    if row['fwhm_exposures']:
        lines.append(f"FWHM {row['fwhm_exposures'].replace(' ', '/')}\"")
    if row['n_chips']:
        lines.append(f"astrom: {row['n_chips_bad']}/{row['n_chips']} chips "
                     f"bad, rms≤{row['astrom_rms_max']:.2f}\"")
    if np.isfinite(row['zp']):
        lines.append(f"ZP {row['zp']:.3f} ± {row['e_zp']:.3f} "
                     f"{row['zp_system']}"
                     + (' (provisional)' if row['zp_provisional'] else ''))
    return '\n'.join(lines)


def _plot(target, results, output):
    """Two-row figure (images, sky cells), one column per filter."""
    from matplotlib.figure import Figure
    from astropy.visualization import ZScaleInterval

    n = len(results)
    fig = Figure(figsize=(3.6 * n + 0.6, 8.4))
    axes = fig.subplots(2, n, squeeze=False)
    for k, res in enumerate(results):
        row = res['row']
        ax = axes[0, k]
        disp = res['display']
        fin = disp[np.isfinite(disp)]
        vmin, vmax = (ZScaleInterval().get_limits(fin) if fin.size
                      else (0, 1))
        ax.imshow(disp, origin='lower', cmap='gray_r', vmin=vmin, vmax=vmax,
                  interpolation='nearest')
        ax.set_title(_title(row), fontsize=9)
        ax.set_xticks([])
        ax.set_yticks([])

        ax = axes[1, k]
        im = ax.imshow(res['cells'], origin='lower', cmap='RdBu_r',
                       vmin=-0.5, vmax=0.5, interpolation='nearest')
        ax.set_title(f"sky {SKY_CELL}-pix cells: rms "
                     f"{row['sky_cell_rms']:.3f}σ, 2–98% "
                     f"{row['sky_cell_range']:.2f}σ", fontsize=9)
        ax.set_xticks([])
        ax.set_yticks([])
        fig.colorbar(im, ax=ax, orientation='horizontal', fraction=0.05,
                     pad=0.03, label='cell median / σ_pix')
    fig.suptitle(f'{target}: LBCgo quick look', fontsize=12)
    fig.tight_layout()
    # Whatever the user's matplotlibrc: black labels need a light background
    fig.savefig(output, transparent=False)


def make_quicklook(target_directory, output_directory=None, verbose=True):
    """Quick-look figure and table for every mosaic of one target.

    Parameters
    ----------
    target_directory : str or Path
        A ``<image_directory>/<object>/`` directory as made by
        `make_targetdirectories`; each filter subdirectory with a mosaic
        (`find_mosaic`) gets a column.
    output_directory : str or Path or None, optional
        Where to write ``<object>.quicklook.pdf/.ecsv``. Default: the target
        directory.
    verbose : bool, optional
        Print the summary table. Default: True

    Returns
    -------
    dict or None
        Paths written (``table``, and ``figure`` unless matplotlib is
        missing), or None when the target has no mosaics.
    """
    target_directory = Path(target_directory)
    target = target_directory.resolve().name
    outdir = Path(output_directory) if output_directory else target_directory

    fdirs = sorted((d for d in target_directory.iterdir() if d.is_dir()),
                   key=lambda d: _filter_key(d.name))
    results = [r for r in (summarize_filter(d) for d in fdirs) if r]
    if not results:
        warnings.warn(f'quick look: no mosaics under {target_directory}',
                      LBCgoWarning)
        return None

    table = Table(rows=[r['row'] for r in results])
    for col in ('fwhm_median', 'astrom_rms_median', 'astrom_rms_max',
                'pixel_scale'):
        table[col].unit = 'arcsec'
    table['back_size'].unit = 'pix'
    for col in ('zp', 'e_zp', 'zp_ab'):
        table[col].unit = 'mag'
    table.meta['target'] = target
    try:
        from .lbcregister import _lbcgo_commit
        import LBCgo
        table.meta['lbcgo_version'] = LBCgo.__version__
        table.meta['lbcgo_commit'] = _lbcgo_commit()
    except Exception:
        pass
    out = dict(table=outdir / f'{target}.quicklook.ecsv')
    table.write(out['table'], overwrite=True)

    try:
        import matplotlib  # noqa: F401
    except ImportError:
        warnings.warn('quick look: matplotlib not installed; wrote only '
                      f"{out['table']}", LBCgoWarning)
    else:
        out['figure'] = outdir / f'{target}.quicklook.pdf'
        _plot(target, results, out['figure'])

    if verbose:
        print(f'Quick look for {target}:')
        table['filter', 'ncombine', 'fwhm_median', 'n_chips_bad',
              'astrom_rms_max', 'sky_cell_rms', 'sky_cell_range',
              'zp', 'e_zp', 'zp_provisional'].pprint(
                  max_width=-1)
        for path in out.values():
            print(f'  wrote {path}')
    return out
