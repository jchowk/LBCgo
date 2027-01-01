"""
Tests for go_sextractor(), go_scamp(), go_swarp(), and go_register()
in lbcregister.py.

All subprocess calls (Popen) are mocked — no external binaries required.
shutil.which is mocked to control binary-presence checks.
"""

import pytest
import numpy as np
from astropy.io import fits
from astropy.table import Table
from pathlib import Path
from unittest.mock import patch, MagicMock

from conftest import write_lbc_file, NX_SCIENCE, NY


@pytest.fixture(autouse=True)
def no_env_tools(monkeypatch, tmp_path_factory):
    """Tool lookup sees only the mocked PATH, not the real env binaries."""
    empty = str(tmp_path_factory.mktemp('empty_bin'))
    monkeypatch.setattr('LBCgo.lbcregister._env_bin_dir', lambda: empty)


@pytest.fixture(autouse=True)
def no_gaia_query(monkeypatch):
    """Never query the Gaia archive in these tests: go_scamp_joint's local
    reference catalog is replaced by a stub file in the catalog directory."""
    def fake_build(chip_files, directory, **kw):
        path = Path(directory) / 'refcat_gaiadr3.ldac'
        path.write_bytes(b'stub')
        return str(path)
    monkeypatch.setattr('LBCgo.refcat.build_scamp_refcat', fake_build)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def make_mock_process():
    """A mock subprocess that completes immediately."""
    mock = MagicMock()
    mock.wait.return_value = 0
    return mock


def make_mock_votable():
    """Mock astropy votable result consumed by go_scamp after last iteration."""
    mock_vot = MagicMock()
    mock_array = MagicMock()
    # AstromSigma_Reference.data must be a 2D array
    mock_array.__getitem__ = MagicMock(
        return_value=MagicMock(data=np.array([[0.05, 0.05]])))
    mock_vot.get_first_table.return_value.array = mock_array
    return mock_vot


# ---------------------------------------------------------------------------
# Binary-not-found guard (SExtractor, SCAMP, SWarp)
# ---------------------------------------------------------------------------

def _run_sextractor(tmp_path):
    from LBCgo.lbcregister import go_sextractor
    go_sextractor('dummy.fits')


def _run_scamp(tmp_path):
    from LBCgo.lbcregister import go_scamp
    go_scamp('dummy.fits')


def _run_swarp(tmp_path):
    from LBCgo.lbcregister import go_swarp
    f = write_lbc_file(tmp_path, 'img_1.fits', imagetyp='object',
                       filter_name='g-SLOAN', nx=NX_SCIENCE)
    go_swarp([str(f)])


@pytest.mark.parametrize('run, name', [(_run_sextractor, 'SExtractor'),
                                       (_run_scamp, 'SCAMP'),
                                       (_run_swarp, 'SWarp')],
                         ids=['sextractor', 'scamp', 'swarp'])
def test_raises_if_no_binary(tmp_path, run, name):
    """RuntimeError naming the tool if its binary is absent."""
    with patch('shutil.which', return_value=None):
        with pytest.raises(RuntimeError, match=name):
            run(tmp_path)


# ---------------------------------------------------------------------------
# go_sextractor — Popen called with correct command
# ---------------------------------------------------------------------------

def test_sextractor_calls_popen(tmp_path):
    """go_sextractor must call Popen with a command starting with 'sex'."""
    from LBCgo.lbcregister import go_sextractor
    f = tmp_path / 'test_1.fits'
    f.touch()
    mock_proc = make_mock_process()
    with patch('shutil.which', return_value='/usr/bin/sex'), \
         patch('LBCgo.lbcregister.Popen', return_value=mock_proc) as mp:
        go_sextractor(str(f), verbose=False)
    assert mp.called, "Popen was not called"
    cmd = mp.call_args[0][0]   # shlex.split result
    assert Path(cmd[0]).name == 'sex', f"Expected command 'sex', got '{cmd[0]}'"


def test_sextractor_catalog_name_in_command(tmp_path):
    """The output catalog path (*_1.cat) must appear in the SExtractor command."""
    from LBCgo.lbcregister import go_sextractor
    f = tmp_path / 'test_1.fits'
    f.touch()
    mock_proc = make_mock_process()
    with patch('shutil.which', return_value='/usr/bin/sex'), \
         patch('LBCgo.lbcregister.Popen', return_value=mock_proc) as mp:
        go_sextractor(str(f), verbose=False)
    cmd_str = ' '.join(mp.call_args[0][0])
    assert 'test_1.cat' in cmd_str, \
        f"Expected catalog 'test_1.cat' in command, got: {cmd_str}"


def test_sextractor_missing_paramfile_returns_none(tmp_path):
    """go_sextractor must return None if the parameter file does not exist."""
    from LBCgo.lbcregister import go_sextractor
    with patch('shutil.which', return_value='/usr/bin/sex'), \
         patch('os.path.exists', return_value=False):
        result = go_sextractor(str(tmp_path / 'test.fits'),
                               paramfile='/nonexistent/file.param',
                               verbose=False)
    assert result is None


# ---------------------------------------------------------------------------
# go_scamp — minimum iterations
# ---------------------------------------------------------------------------

def test_scamp_forces_min_two_iterations(tmp_path, capsys):
    """Passing num_iterations=1 must be silently upgraded to 2."""
    from LBCgo.lbcregister import go_scamp
    mock_proc = make_mock_process()
    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen', return_value=mock_proc) as mp, \
         patch('LBCgo.lbcregister.votable.parse',
               return_value=make_mock_votable()):
        go_scamp(str(tmp_path / 'test_1.fits'),
                 num_iterations=1, verbose=False)

    captured = capsys.readouterr()
    assert 'WARNING' in captured.out, \
        "Expected WARNING about minimum iterations"
    assert mp.call_count >= 2, \
        f"Expected at least 2 Popen calls, got {mp.call_count}"


def test_scamp_calls_popen_n_times(tmp_path):
    """Popen must be called exactly num_iterations times."""
    from LBCgo.lbcregister import go_scamp
    mock_proc = make_mock_process()
    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen', return_value=mock_proc) as mp, \
         patch('LBCgo.lbcregister.votable.parse',
               return_value=make_mock_votable()):
        go_scamp(str(tmp_path / 'test_1.fits'),
                 num_iterations=3, verbose=False)
    assert mp.call_count == 3, \
        f"Expected 3 Popen calls for 3 iterations, got {mp.call_count}"


def test_scamp_uses_gaia_dr3_by_default(tmp_path):
    """Default astrometric catalog must be GAIA-DR3."""
    from LBCgo.lbcregister import go_scamp
    mock_proc = make_mock_process()
    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen', return_value=mock_proc) as mp, \
         patch('LBCgo.lbcregister.votable.parse',
               return_value=make_mock_votable()):
        go_scamp(str(tmp_path / 'test_1.fits'), verbose=False)
    all_cmds = ' '.join(' '.join(c[0][0]) for c in mp.call_args_list)
    assert 'GAIA-DR3' in all_cmds, \
        f"Expected 'GAIA-DR3' in scamp commands, got: {all_cmds}"


# ---------------------------------------------------------------------------
# go_swarp — mixed-filter guard
# ---------------------------------------------------------------------------

def test_swarp_raises_on_mixed_filters(tmp_path):
    """ValueError must be raised when input files have different FILTER keywords."""
    from LBCgo.lbcregister import go_swarp
    f1 = write_lbc_file(tmp_path, 'img1_1.fits',
                        imagetyp='object', filter_name='g-SLOAN',
                        nx=NX_SCIENCE)
    f2 = write_lbc_file(tmp_path, 'img2_1.fits',
                        imagetyp='object', filter_name='r-SLOAN',
                        nx=NX_SCIENCE)
    with patch('shutil.which', return_value='/usr/bin/swarp'):
        with pytest.raises(ValueError, match="filter"):
            go_swarp([str(f1), str(f2)])


# ---------------------------------------------------------------------------
# go_swarp — output filename derived from header
# ---------------------------------------------------------------------------

def test_swarp_output_filename_from_header(tmp_path):
    """SWARP output filename must be derived from OBJECT and FILTER headers."""
    from LBCgo.lbcregister import go_swarp
    f1 = write_lbc_file(tmp_path, 'img1_1.fits',
                        imagetyp='object', filter_name='g-SLOAN',
                        object_name='NGC891', nx=NX_SCIENCE)
    mock_proc = make_mock_process()
    conf = tmp_path / 'swarp.conf'
    conf.write_text('')
    with patch('shutil.which', return_value='/usr/bin/swarp'), \
         patch('LBCgo.lbcregister.Popen', return_value=mock_proc) as mp, \
         patch('astropy.io.fits.setval'):
        go_swarp([str(f1)], configfile=str(conf), verbose=False)
    cmd_str = ' '.join(mp.call_args[0][0])
    assert 'NGC891' in cmd_str, \
        f"Expected object name 'NGC891' in swarp command: {cmd_str}"
    assert '.mos.fits' in cmd_str, \
        f"Expected '.mos.fits' in swarp command: {cmd_str}"


def test_swarp_weight_filename(tmp_path):
    """SWARP weight output filename must be *.mos.weight.fits."""
    from LBCgo.lbcregister import go_swarp
    f1 = write_lbc_file(tmp_path, 'img1_1.fits',
                        imagetyp='object', filter_name='g-SLOAN',
                        object_name='NGC891', nx=NX_SCIENCE)
    mock_proc = make_mock_process()
    conf = tmp_path / 'swarp.conf'
    conf.write_text('')
    with patch('shutil.which', return_value='/usr/bin/swarp'), \
         patch('LBCgo.lbcregister.Popen', return_value=mock_proc) as mp, \
         patch('astropy.io.fits.setval'):
        go_swarp([str(f1)], configfile=str(conf), verbose=False)
    cmd_str = ' '.join(mp.call_args[0][0])
    assert '.mos.weight.fits' in cmd_str, \
        f"Expected '.mos.weight.fits' in swarp command: {cmd_str}"


# ---------------------------------------------------------------------------
# go_register — chip selection
# ---------------------------------------------------------------------------

def test_register_lbc_chips_true_uses_all_four(tmp_path):
    """go_register with lbc_chips=True must run sextractor on all 4 chip files."""
    from LBCgo.lbcregister import go_register

    flt_dir = tmp_path / 'NGC891' / 'g-SLOAN'
    flt_dir.mkdir(parents=True)
    for chip in range(1, 5):
        write_lbc_file(flt_dir, f'lbcb.20230101.000001_{chip}.fits',
                       imagetyp='object', filter_name='g-SLOAN',
                       object_name='NGC891', nx=NX_SCIENCE)

    mock_proc = make_mock_process()
    with patch('shutil.which', return_value='/usr/bin/sex'), \
         patch('LBCgo.lbcregister.Popen', return_value=mock_proc) as mp:
        go_register([str(flt_dir) + '/'],
                    lbc_chips=True,
                    do_sextractor=True,
                    do_scamp=False,
                    do_swarp=False,
                    verbose=False)

    # One Popen call per chip file for sextractor
    assert mp.call_count == 4, \
        f"Expected 4 sextractor calls (one per chip), got {mp.call_count}"


def test_register_subset_chips(tmp_path):
    """go_register with lbc_chips=[1,2] must run sextractor on only 2 files."""
    from LBCgo.lbcregister import go_register

    flt_dir = tmp_path / 'NGC891' / 'g-SLOAN'
    flt_dir.mkdir(parents=True)
    for chip in range(1, 5):
        write_lbc_file(flt_dir, f'lbcb.20230101.000001_{chip}.fits',
                       imagetyp='object', filter_name='g-SLOAN',
                       object_name='NGC891', nx=NX_SCIENCE)

    mock_proc = make_mock_process()
    with patch('shutil.which', return_value='/usr/bin/sex'), \
         patch('LBCgo.lbcregister.Popen', return_value=mock_proc) as mp:
        go_register([str(flt_dir) + '/'],
                    lbc_chips=[1, 2],
                    do_sextractor=True,
                    do_scamp=False,
                    do_swarp=False,
                    verbose=False)

    assert mp.call_count == 2, \
        f"Expected 2 sextractor calls (chips 1 and 2), got {mp.call_count}"


# ---------------------------------------------------------------------------
# go_sextractor — Phase 0 (astromatic plan §2.3): weights, flags, tunables, tool names
# ---------------------------------------------------------------------------

def _run_sextractor(tmp_path, which=lambda n: '/usr/bin/' + n, **kwargs):
    """Run go_sextractor on tmp_path/test_1.fits with Popen mocked; return cmd."""
    from LBCgo.lbcregister import go_sextractor
    f = tmp_path / 'test_1.fits'
    f.touch()
    mock_proc = make_mock_process()
    with patch('shutil.which', side_effect=which), \
         patch('LBCgo.lbcregister.Popen', return_value=mock_proc) as mp:
        go_sextractor(str(f), verbose=False, **kwargs)
    return mp.call_args[0][0]


def _opt(cmd, flag):
    """Value following ``flag`` in a command list."""
    return cmd[cmd.index(flag) + 1]


def test_sextractor_alignment_defaults(tmp_path):
    """Defaults: thresh 5/5 (no stray 8), mesh 32, filter 3, mincont 1e-4."""
    cmd = _run_sextractor(tmp_path)
    assert _opt(cmd, '-DETECT_THRESH') == '5.0'
    assert _opt(cmd, '-ANALYSIS_THRESH') == '5.0'
    assert _opt(cmd, '-BACK_SIZE') == '32'
    assert _opt(cmd, '-BACK_FILTERSIZE') == '3'
    assert float(_opt(cmd, '-DEBLEND_MINCONT')) == 1e-4


def test_sextractor_tunables_are_arguments(tmp_path):
    cmd = _run_sextractor(tmp_path, detect_thresh=3, analysis_thresh=2,
                          back_size=64, back_filtersize=5,
                          deblend_mincont=0.005)
    assert _opt(cmd, '-DETECT_THRESH') == '3'
    assert _opt(cmd, '-ANALYSIS_THRESH') == '2'
    assert _opt(cmd, '-BACK_SIZE') == '64'
    assert _opt(cmd, '-BACK_FILTERSIZE') == '5'
    assert float(_opt(cmd, '-DEBLEND_MINCONT')) == 0.005


def test_sextractor_uses_weight_and_flag_sidecars(tmp_path):
    for kind in ('weight', 'mask'):
        (tmp_path / f'test_1.{kind}.fits').touch()
    cmd = _run_sextractor(tmp_path)
    assert _opt(cmd, '-WEIGHT_TYPE') == 'MAP_WEIGHT'
    assert _opt(cmd, '-WEIGHT_IMAGE').endswith('test_1.weight.fits')
    assert _opt(cmd, '-FLAG_IMAGE').endswith('test_1.mask.fits')


def test_sextractor_no_sidecars_runs_unweighted(tmp_path):
    cmd = _run_sextractor(tmp_path)
    assert '-WEIGHT_TYPE' not in cmd
    assert '-FLAG_IMAGE' not in cmd


def test_sextractor_sidecars_can_be_disabled(tmp_path):
    for kind in ('weight', 'mask'):
        (tmp_path / f'test_1.{kind}.fits').touch()
    cmd = _run_sextractor(tmp_path, use_weight=False, use_flags=False)
    assert '-WEIGHT_TYPE' not in cmd
    assert '-FLAG_IMAGE' not in cmd


def test_sextractor_flag_columns_added_only_with_flag_image(tmp_path):
    """IMAFLAGS_ISO must be requested iff a FLAG_IMAGE is passed (SExtractor
    fails otherwise)."""
    (tmp_path / 'test_1.mask.fits').touch()
    captured = {}

    def grab(cmd, **kw):
        with open(_opt(cmd, '-PARAMETERS_NAME')) as fh:
            captured['param'] = fh.read()
        return make_mock_process()

    from LBCgo.lbcregister import go_sextractor
    f = tmp_path / 'test_1.fits'
    f.touch()
    with patch('shutil.which', return_value='/usr/bin/sex'), \
         patch('LBCgo.lbcregister.Popen', side_effect=grab):
        go_sextractor(str(f), verbose=False)
    lines = [ln.split('#')[0].strip() for ln in captured['param'].splitlines()]
    assert 'IMAFLAGS_ISO(1)' in lines and 'NIMAFLAGS_ISO(1)' in lines


def test_sextractor_subtracted_image_mode(tmp_path):
    """Extended-target mode runs on the subtracted image with BACK_TYPE MANUAL
    but still names the catalog after the original chip file."""
    sub = tmp_path / 'test_1.sub.fits'
    cmd = _run_sextractor(tmp_path, subtracted_image=str(sub))
    assert Path(cmd[1]).name == sub.name  # may be a staged symlink
    assert _opt(cmd, '-BACK_TYPE') == 'MANUAL'
    assert _opt(cmd, '-BACK_VALUE') == '0'
    assert _opt(cmd, '-CATALOG_NAME').endswith('test_1.cat')


def test_sextractor_path_with_spaces_is_staged(tmp_path):
    """SExtractor cannot read paths with spaces; inputs are symlinked into a
    space-free directory and the catalog is moved back."""
    from LBCgo.lbcregister import go_sextractor
    d = tmp_path / 'with space'
    d.mkdir()
    f = d / 'test_1.fits'
    f.touch()
    seen = {}

    def fake_sex(cmd, **kw):
        assert all(' ' not in a for a in cmd), cmd
        seen['image'] = cmd[1]
        Path(_opt(cmd, '-CATALOG_NAME')).write_text('cat')
        return make_mock_process()

    with patch('shutil.which', return_value='/usr/bin/sex'), \
         patch('LBCgo.lbcregister.Popen', side_effect=fake_sex):
        go_sextractor(str(f), verbose=False)
    assert (d / 'test_1.cat').read_text() == 'cat'


def test_sextractor_accepts_source_extractor_name(tmp_path):
    """Debian/Ubuntu install the binary as 'source-extractor'."""
    only = lambda n: '/usr/bin/source-extractor' if n == 'source-extractor' else None
    cmd = _run_sextractor(tmp_path, which=only)
    assert Path(cmd[0]).name == 'source-extractor'


def test_find_astromatic_tool_alternate_names():
    from LBCgo.lbcregister import find_astromatic_tool
    with patch('shutil.which',
               side_effect=lambda n: '/x/SWarp' if n == 'SWarp' else None):
        assert find_astromatic_tool('swarp') == '/x/SWarp'
    with patch('shutil.which', return_value=None):
        assert find_astromatic_tool('scamp') is None


def test_register_passes_sextractor_args(tmp_path):
    from LBCgo.lbcregister import go_register
    d = tmp_path / 'NGC891' / 'g'
    d.mkdir(parents=True)
    write_lbc_file(d, 'lbcb.20230101.000001_1.fits', imagetyp='object',
                   filter_name='g-SLOAN', object_name='NGC891',
                   nx=NX_SCIENCE)
    with patch('shutil.which', return_value='/usr/bin/sex'), \
         patch('LBCgo.lbcregister.Popen',
               return_value=make_mock_process()) as mp:
        go_register([str(d) + '/'], lbc_chips=[1], do_scamp=False,
                    do_swarp=False, verbose=False,
                    sextractor_args=dict(detect_thresh=3))
    assert _opt(mp.call_args[0][0], '-DETECT_THRESH') == '3'


# ---------------------------------------------------------------------------
# Joint SCAMP — Phase 0 (astromatic plan §2.4)
# ---------------------------------------------------------------------------

FIXTURES = Path(__file__).parent / 'fixtures' / 'scamp'


def _write_ldac(path, n_objects, chip_marker):
    """Minimal FITS_LDAC catalog: primary + (LDAC_IMHEAD, LDAC_OBJECTS).

    The IMHEAD is one row holding the header as 80-character cards padded
    with spaces, like SExtractor writes it (including FITSEXT/FITSNEXT).
    """
    from astropy.io import fits
    cards = [fits.Card('FITSFILE', 'chip_%d.fits' % chip_marker, 'File name').image,
             fits.Card('FITSEXT', 1, 'FITS Extension number').image,
             fits.Card('FITSNEXT', 1, 'Number of FITS image extensions').image,
             fits.Card('CHIPNO', chip_marker, 'test marker').image,
             'END'.ljust(80)]
    imhead = fits.BinTableHDU.from_columns(
        [fits.Column(name='Field Header Card', format='%dA' % (80 * len(cards)),
                     array=np.array([''.join(cards)]))], name='LDAC_IMHEAD')
    objs = fits.BinTableHDU.from_columns(
        [fits.Column(name='NUMBER', format='J', array=np.arange(n_objects))],
        name='LDAC_OBJECTS')
    fits.HDUList([fits.PrimaryHDU(), imhead, objs]).writeto(path, overwrite=True)


def _imhead_cards(hdu):
    """The 80-character cards of an LDAC_IMHEAD HDU, as raw bytes."""
    raw = hdu.data.tobytes()
    return [raw[i:i + 80] for i in range(0, len(raw), 80)]


def test_group_chips_by_exposure_orders_chips():
    from LBCgo.lbcregister import group_chips_by_exposure
    files = ['d/a_2.fits', 'd/b_1.fits', 'd/a_1.fits', 'd/b_2.fits']
    g = group_chips_by_exposure(files)
    assert g == {'d/a': ['d/a_1.fits', 'd/a_2.fits'],
                 'd/b': ['d/b_1.fits', 'd/b_2.fits']}


def test_group_chips_rejects_non_chip_name():
    from LBCgo.lbcregister import group_chips_by_exposure
    with pytest.raises(ValueError):
        group_chips_by_exposure(['d/not_a_chip.fits'])


def test_merge_ldac_concatenates_pairs_in_order(tmp_path):
    from astropy.io import fits
    from LBCgo.lbcregister import merge_ldac
    cats = []
    for chip, n in ((1, 3), (2, 5), (4, 2)):
        c = tmp_path / f'x_{chip}.cat'
        _write_ldac(c, n, chip)
        cats.append(str(c))
    out = merge_ldac(cats, str(tmp_path / 'x_exp.cat'))
    with fits.open(out) as h:
        assert [x.name for x in h] == ['PRIMARY'] + ['LDAC_IMHEAD', 'LDAC_OBJECTS'] * 3
        assert [len(h[i].data) for i in (2, 4, 6)] == [3, 5, 2]
        for ext, i in enumerate((1, 3, 5), start=1):
            cards = _imhead_cards(h[i])
            keyed = {c[:8].decode().strip(): fits.Card.fromstring(c.decode())
                     for c in cards if c[:8].strip() not in (b'END', b'')}
            assert keyed['CHIPNO'].value == (1, 2, 4)[ext - 1]
            # SCAMP needs FITSEXT/FITSNEXT to describe the merged file
            assert keyed['FITSEXT'].value == ext
            assert keyed['FITSNEXT'].value == 3
            assert keyed['FITSFILE'].value == 'x_exp.fits'
            # Every other byte is carried over untouched. (Re-writing the
            # table through astropy turns SExtractor's space padding into
            # NULs, which makes SCAMP fault.)
            with fits.open(cats[ext - 1]) as src:
                for new, old in zip(cards, _imhead_cards(src[1])):
                    if new[:8].strip() not in (b'FITSFILE', b'FITSEXT', b'FITSNEXT'):
                        assert new == old


def test_split_head_writes_one_file_per_section(tmp_path):
    from LBCgo.lbcregister import split_head
    head = tmp_path / 'e.head'
    head.write_text('CRPIX1  = 1\nEND\nCRPIX1  = 2\nEND\n')
    outs = [str(tmp_path / 'a_1.head'), str(tmp_path / 'a_2.head')]
    split_head(str(head), outs)
    assert Path(outs[0]).read_text() == 'CRPIX1  = 1\nEND\n'
    assert Path(outs[1]).read_text() == 'CRPIX1  = 2\nEND\n'


def test_split_head_section_count_mismatch(tmp_path):
    from LBCgo.lbcregister import split_head
    head = tmp_path / 'e.head'
    head.write_text('CRPIX1  = 1\nEND\n')
    with pytest.raises(ValueError, match='sections'):
        split_head(str(head), [str(tmp_path / 'a_1.head'),
                               str(tmp_path / 'a_2.head')])


def _qa_from_fixture(tmp_path, monkeypatch, **kw):
    """QA table from a real SCAMP 2.14.1 XML/head (3 exposures, 2 chips)."""
    import shutil
    from LBCgo.lbcregister import scamp_qa_table
    for n in range(3):
        shutil.copy(FIXTURES / 'lbcb.20140101.000000_exp.head',
                    tmp_path / f'lbcb.20140101.00000{n}_exp.head')
    shutil.copy(FIXTURES / 'scamp.xml', tmp_path / 'scamp.xml')
    monkeypatch.chdir(tmp_path)
    groups = {f'lbcb.20140101.00000{n}': [f'lbcb.20140101.00000{n}_1.fits',
                                          f'lbcb.20140101.00000{n}_2.fits']
              for n in range(3)}
    return scamp_qa_table('scamp.xml', groups, **kw)


def test_qa_table_values_from_real_scamp_output(tmp_path, monkeypatch):
    qa = _qa_from_fixture(tmp_path, monkeypatch)
    assert len(qa) == 6
    assert list(qa['chip'][:2]) == [1, 2]
    # ASTRRMS is in degrees in the .head; the table is in arcsec
    assert qa['ref_rms_x'][0] == pytest.approx(1.204308070295e-05 * 3600)
    assert qa['xy_contrast'][0] == pytest.approx(4.794, abs=1e-3)
    assert qa.meta['scamp_version'] == '2.14.1'
    assert qa.meta['astref_catalog'] == 'GAIA-DR3'
    assert not any(qa['bad'])


def test_qa_flags_by_threshold(tmp_path, monkeypatch):
    qa = _qa_from_fixture(tmp_path, monkeypatch, max_ref_rms=0.01,
                          min_xy_contrast=10.0)
    assert all(qa['bad'])
    assert all('ref_rms' in r and 'low_contrast' in r for r in qa['reason'])


def test_qa_flags_missing_reference_match(tmp_path, monkeypatch):
    import re
    _qa_from_fixture(tmp_path, monkeypatch)
    head = tmp_path / 'lbcb.20140101.000000_exp.head'
    head.write_text(re.sub(r'(ASTRRMS[12]=)\s*\S+', r'\1 0.0', head.read_text()))
    from LBCgo.lbcregister import scamp_qa_table
    groups = {'lbcb.20140101.000000': ['lbcb.20140101.000000_1.fits',
                                       'lbcb.20140101.000000_2.fits']}
    qa = scamp_qa_table('scamp.xml', groups)
    assert all(qa['reason'] == 'no_ref_match')


def _joint_setup(tmp_path, n_exp=2, chips=(1, 2), mjd_obs=59945.25):
    """Chip images + catalogs for go_scamp_joint. `mjd_obs` goes into
    every chip's primary header as MJD-OBS (None: leave it out)."""
    from conftest import write_lbc_file
    files = []
    for k in range(n_exp):
        for chip in chips:
            name = f'lbcb.20230101.00000{k}_{chip}.fits'
            path = write_lbc_file(tmp_path, name, imagetyp='object',
                                  filter_name='g-SLOAN', object_name='X',
                                  nx=NX_SCIENCE)
            if mjd_obs is not None:
                with fits.open(path, mode='update') as hdul:
                    hdul[0].header['MJD-OBS'] = mjd_obs
            _write_ldac(tmp_path / name.replace('.fits', '.cat'), 4, chip)
            files.append(str(tmp_path / name))
    return files


def test_joint_scamp_single_run_per_iteration(tmp_path):
    """One SCAMP call per iteration over all exposure catalogs, with the
    focal-plane / instrument options set and the chip heads split out."""
    from LBCgo.lbcregister import go_scamp_joint
    files = _joint_setup(tmp_path, n_exp=2)

    def fake_scamp(cmd, **kw):
        for cat in [c for c in cmd if c.endswith('_exp.cat')]:
            head = cat.replace('.cat', '.head')
            (Path(kw['cwd']) / head).write_text('CRPIX1  = 1\nEND\nCRPIX1  = 2\nEND\n')
        return make_mock_process()

    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen', side_effect=fake_scamp) as mp, \
         patch('LBCgo.lbcregister.scamp_qa_table',
               return_value=Table({'bad': [False]})):
        go_scamp_joint(files, num_iterations=3, verbose=False, qa_file=None)
    assert mp.call_count == 3
    cmds = [c[0][0] for c in mp.call_args_list]
    assert [_opt(c, '-MOSAIC_TYPE') for c in cmds] == \
        ['LOOSE', 'LOOSE', 'LOOSE']
    for c in cmds:
        assert sum(a.endswith('_exp.cat') for a in c) == 2
        assert _opt(c, '-STABILITY_TYPE') == 'INSTRUMENT'
        assert _opt(c, '-ASTRINSTRU_KEY') == 'FILTER'
        assert _opt(c, '-ASTREFEPOCH_TYPE') == 'FIELDS_AVERAGE'
    for f in files:
        assert Path(f.replace('.fits', '.head')).exists()


def test_joint_scamp_raises_on_scamp_failure(tmp_path):
    from LBCgo.lbcregister import go_scamp_joint
    files = _joint_setup(tmp_path, n_exp=1)
    crashed = MagicMock()
    crashed.wait.return_value = -10
    crashed.returncode = -10
    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen', return_value=crashed):
        with pytest.raises(RuntimeError, match='status -10'):
            go_scamp_joint(files, verbose=False)


def test_joint_scamp_requires_catalogs(tmp_path):
    from LBCgo.lbcregister import go_scamp_joint
    with patch('shutil.which', return_value='/usr/bin/scamp'):
        with pytest.raises(FileNotFoundError):
            go_scamp_joint([str(tmp_path / 'a_1.fits')], verbose=False)


def test_register_uses_joint_scamp_by_default(tmp_path):
    from LBCgo.lbcregister import go_register
    files = _joint_setup(tmp_path, n_exp=2)
    with patch('LBCgo.lbcregister.go_scamp_joint') as joint, \
         patch('LBCgo.lbcregister.go_scamp') as legacy:
        go_register([str(tmp_path) + '/'], lbc_chips=[1, 2],
                    do_sextractor=False, do_swarp=False, verbose=False)
    assert joint.call_count == 1 and legacy.call_count == 0
    assert len(joint.call_args[0][0]) == 4


def test_register_legacy_per_chip_scamp(tmp_path):
    from LBCgo.lbcregister import go_register
    _joint_setup(tmp_path, n_exp=2)
    with patch('LBCgo.lbcregister.go_scamp_joint') as joint, \
         patch('LBCgo.lbcregister.go_scamp') as legacy:
        go_register([str(tmp_path) + '/'], lbc_chips=[1, 2],
                    do_sextractor=False, do_swarp=False,
                    scamp_joint=False, verbose=False)
    assert joint.call_count == 0 and legacy.call_count == 4


def test_scamp_legacy_passes_mosaic_type(tmp_path):
    """The per-iteration MOSAIC_TYPE is no longer dead code."""
    from LBCgo.lbcregister import go_scamp
    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen',
               return_value=make_mock_process()) as mp, \
         patch('LBCgo.lbcregister.votable.parse',
               return_value=make_mock_votable()):
        go_scamp(str(tmp_path / 'test_1.fits'), num_iterations=3, verbose=False)
    mos = [_opt(c[0][0], '-MOSAIC_TYPE') for c in mp.call_args_list]
    assert mos == ['LOOSE', 'LOOSE', 'LOOSE']


# ---------------------------------------------------------------------------
# go_swarp — astromatic plan §2.5 options (weights, flux scale, combine type, background)
# ---------------------------------------------------------------------------

def _swarp_cmd(tmp_path, names=('img1_1.fits',), sidecars=(), heads=(),
               **kwargs):
    """Run go_swarp with a mocked Popen and return (cmd list, Popen kwargs)."""
    from LBCgo.lbcregister import go_swarp
    files = [str(write_lbc_file(tmp_path, n, imagetyp='object',
                                filter_name='g-SLOAN', nx=NX_SCIENCE))
             for n in names]
    for n in sidecars:
        (tmp_path / n).write_bytes(b'')
    for n, txt in heads:
        (tmp_path / n).write_text(txt)
    # The packaged config lives under a path with a space on this machine,
    # which would trigger staging; use a space-free copy unless overridden.
    if 'configfile' not in kwargs:
        conf = tmp_path / 'swarp.conf'
        conf.write_text('')
        kwargs['configfile'] = str(conf)
    with patch('shutil.which', return_value='/usr/bin/swarp'), \
         patch('LBCgo.lbcregister.Popen',
               return_value=make_mock_process()) as mp, \
         patch('astropy.io.fits.setval'):
        go_swarp(files, verbose=False, **kwargs)
    return mp.call_args[0][0], mp.call_args[1]


def test_swarp_defaults_clipped_background_512(tmp_path):
    cmd, _ = _swarp_cmd(tmp_path)
    assert _opt(cmd, '-COMBINE_TYPE') == 'CLIPPED'
    assert _opt(cmd, '-SUBTRACT_BACK') == 'Y'
    assert _opt(cmd, '-BACK_SIZE') == '512'
    # No weight sidecar and no head -> unweighted, unscaled
    assert _opt(cmd, '-WEIGHT_TYPE') == 'NONE'
    assert _opt(cmd, '-FSCALE_KEYWORD') == 'NONE'


def test_swarp_uses_weight_maps_when_all_present(tmp_path):
    cmd, _ = _swarp_cmd(tmp_path, names=('a_1.fits', 'a_2.fits'),
                        sidecars=('a_1.weight.fits', 'a_2.weight.fits'))
    assert _opt(cmd, '-WEIGHT_TYPE') == 'MAP_WEIGHT'
    assert _opt(cmd, '-WEIGHT_SUFFIX') == '.weight.fits'


def test_swarp_unweighted_if_any_weight_missing(tmp_path):
    cmd, _ = _swarp_cmd(tmp_path, names=('a_1.fits', 'a_2.fits'),
                        sidecars=('a_1.weight.fits',))
    assert _opt(cmd, '-WEIGHT_TYPE') == 'NONE'


def test_swarp_fscale_from_head(tmp_path):
    head = 'FLXSCALE=              1.0231 / relative flux scale\nEND\n'
    cmd, _ = _swarp_cmd(tmp_path, heads=[('img1_1.head', head)])
    assert _opt(cmd, '-FSCALE_KEYWORD') == 'FLXSCALE'
    cmd, _ = _swarp_cmd(tmp_path, heads=[('img1_1.head', head)],
                        use_fscale=False)
    assert _opt(cmd, '-FSCALE_KEYWORD') == 'NONE'


def test_swarp_options_forwarded(tmp_path):
    cmd, _ = _swarp_cmd(tmp_path, combine_type='median',
                        subtract_back=False, clip_sigma=3.0)
    assert _opt(cmd, '-COMBINE_TYPE') == 'MEDIAN'
    assert _opt(cmd, '-SUBTRACT_BACK') == 'N'
    assert '-BACK_SIZE' not in cmd
    assert _opt(cmd, '-CLIP_SIGMA') == '3.0'


def test_swarp_rejects_bad_combine_type(tmp_path):
    from LBCgo.lbcregister import go_swarp
    with pytest.raises(ValueError, match="combine_type"):
        go_swarp(['x_1.fits'], combine_type='SUM')


def test_swarp_nonzero_exit_raises(tmp_path):
    from LBCgo.lbcregister import go_swarp
    f = write_lbc_file(tmp_path, 'img1_1.fits', imagetyp='object',
                       filter_name='g-SLOAN', nx=NX_SCIENCE)
    bad = make_mock_process()
    bad.wait.return_value = 1
    with patch('shutil.which', return_value='/usr/bin/swarp'), \
         patch('LBCgo.lbcregister.Popen', return_value=bad):
        with pytest.raises(RuntimeError, match="SWarp"):
            go_swarp([str(f)], verbose=False)


def _fake_swarp(cmd, **kw):
    """Stand-in for SWarp: write a small valid mosaic, weight and XML where
    the command says."""
    for flag in ('-IMAGEOUT_NAME', '-WEIGHTOUT_NAME'):
        hdr = fits.Header()
        for k, v in [('EXPTIME', 200.0), ('GAIN', 1.75), ('RDNOISE', 11.0),
                     ('SATURATE', 65536.0)]:
            hdr[k] = v
        fits.PrimaryHDU(np.zeros((4, 4), 'f4'), hdr).writeto(
            cmd[cmd.index(flag) + 1], overwrite=True)
    if '-XML_NAME' in cmd:
        Path(cmd[cmd.index('-XML_NAME') + 1]).write_text(
            '<PARAM name="Version" datatype="char" value="2.41.5"/>')
    return make_mock_process()


def test_swarp_stages_paths_with_spaces(tmp_path):
    spaced = tmp_path / 'with space'
    spaced.mkdir()
    conf = spaced / 'swarp.conf'
    spaced.mkdir(exist_ok=True)
    conf.write_text('')
    from LBCgo.lbcregister import go_swarp
    f = write_lbc_file(spaced, 'img1_1.fits', imagetyp='object',
                       filter_name='g-SLOAN', nx=NX_SCIENCE)
    out = {}

    def fake_popen(cmd, **kw):
        out['cmd'], out['kw'] = cmd, kw
        return _fake_swarp(cmd)

    with patch('shutil.which', return_value='/usr/bin/swarp'), \
         patch('LBCgo.lbcregister.Popen', side_effect=fake_popen):
        go_swarp([str(f)], configfile=str(conf), verbose=False)
    assert out['kw']['cwd'] is not None
    assert not any(' ' in c for c in out['cmd'])
    # Products land next to the inputs (item 8), XML brought out of staging
    for name in ('NGC891.g.mos.fits', 'NGC891.g.mos.weight.fits',
                 'NGC891.g.mos.swarp.xml', 'NGC891.g.mos.inputs.ecsv'):
        assert (spaced / name).exists(), name


def test_register_forwards_swarp_args(tmp_path):
    from LBCgo.lbcregister import go_register
    with patch('LBCgo.lbcregister.go_swarp') as gs:
        write_lbc_file(tmp_path, 'o_1.fits', imagetyp='object',
                       filter_name='g-SLOAN', nx=NX_SCIENCE)
        go_register(str(tmp_path), lbc_chips=[1], do_sextractor=False,
                    do_scamp=False, swarp_args=dict(combine_type='MEDIAN'),
                    verbose=False)
    assert gs.call_args[1]['combine_type'] == 'MEDIAN'


# ---------------------------------------------------------------------------
# Epoch guard: no proper-motion propagation to a missing/bogus epoch (A5)
# ---------------------------------------------------------------------------

def _scamp_epoch_type(files):
    """Run go_scamp_joint with SCAMP mocked; return ASTREFEPOCH_TYPE used."""
    from LBCgo.lbcregister import go_scamp_joint

    def fake_scamp(cmd, **kw):
        for cat in [c for c in cmd if c.endswith('_exp.cat')]:
            head = cat.replace('.cat', '.head')
            (Path(kw['cwd']) / head).write_text(
                'CRPIX1  = 1\nEND\nCRPIX1  = 2\nEND\n')
        return make_mock_process()

    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen', side_effect=fake_scamp) as mp, \
         patch('LBCgo.lbcregister.scamp_qa_table',
               return_value=Table({'bad': [False]})):
        go_scamp_joint(files, num_iterations=2, verbose=False, qa_file=None)
    return {_opt(c[0][0], '-ASTREFEPOCH_TYPE') for c in mp.call_args_list}


def test_joint_scamp_valid_epoch_keeps_fields_average(tmp_path):
    files = _joint_setup(tmp_path, n_exp=2, mjd_obs=56449.39)
    assert _scamp_epoch_type(files) == {'FIELDS_AVERAGE'}


@pytest.mark.parametrize('mjd_obs', [None, 0.0, -678941.0, 99999.0])
def test_joint_scamp_bad_epoch_disables_propagation(tmp_path, mjd_obs):
    """Missing, zero (SCAMP's epoch 0.0), pre-LBC or future MJD-OBS: warn
    and use ASTREFEPOCH_TYPE ORIGINAL (no proper-motion propagation)."""
    from LBCgo.exceptions import LBCgoWarning
    files = _joint_setup(tmp_path, n_exp=2, mjd_obs=mjd_obs)
    with pytest.warns(LBCgoWarning, match='implausible MJD-OBS'):
        assert _scamp_epoch_type(files) == {'ORIGINAL'}


def test_check_field_epochs_flags_only_bad_chips(tmp_path):
    from LBCgo.lbcregister import check_field_epochs
    files = _joint_setup(tmp_path, n_exp=1, mjd_obs=56837.32)
    with fits.open(files[1], mode='update') as hdul:
        hdul[0].header['MJD-OBS'] = 0.0
    assert check_field_epochs(files) == [files[1]]


def test_joint_scamp_uses_local_gaia_file(tmp_path):
    """GAIA-DR3 goes to SCAMP as a local file (VizieR's viz-bin is gone)."""
    from LBCgo.lbcregister import go_scamp_joint
    files = _joint_setup(tmp_path, n_exp=1)

    def fake_scamp(cmd, **kw):
        for cat in [c for c in cmd if c.endswith('_exp.cat')]:
            (Path(kw['cwd']) / cat.replace('.cat', '.head')).write_text(
                'CRPIX1  = 1\nEND\nCRPIX1  = 2\nEND\n')
        return make_mock_process()

    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen', side_effect=fake_scamp) as mp, \
         patch('LBCgo.lbcregister.scamp_qa_table',
               return_value=Table({'bad': [False]})):
        go_scamp_joint(files, num_iterations=2, verbose=False, qa_file=None)
    for c in mp.call_args_list:
        cmd = c[0][0]
        assert _opt(cmd, '-ASTREF_CATALOG') == 'FILE'
        assert _opt(cmd, '-ASTREFCAT_NAME') == 'refcat_gaiadr3.ldac'


def test_joint_scamp_server_catalog_when_local_refcat_off(tmp_path):
    from LBCgo.lbcregister import go_scamp_joint
    files = _joint_setup(tmp_path, n_exp=1)

    def fake_scamp(cmd, **kw):
        for cat in [c for c in cmd if c.endswith('_exp.cat')]:
            (Path(kw['cwd']) / cat.replace('.cat', '.head')).write_text(
                'CRPIX1  = 1\nEND\nCRPIX1  = 2\nEND\n')
        return make_mock_process()

    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen', side_effect=fake_scamp) as mp, \
         patch('LBCgo.lbcregister.scamp_qa_table',
               return_value=Table({'bad': [False]})):
        go_scamp_joint(files, num_iterations=2, verbose=False, qa_file=None,
                       local_refcat=False)
    cmd = mp.call_args_list[0][0][0]
    assert _opt(cmd, '-ASTREF_CATALOG') == 'GAIA-DR3'
    assert '-ASTREFCAT_NAME' not in cmd


# ---------------------------------------------------------------------------
# Mosaic header units / provenance and output location (testbed items 8, 10)
# ---------------------------------------------------------------------------

def _mosaic_inputs(tmp_path, exptime=200.0, fscale_per_s=True, nexp=2):
    """Chip images (+ .head with FLXSCALE, + weight with GAIN) for go_swarp."""
    files = []
    for k in range(nexp):
        for chip in (1, 2):
            name = f'lbcr.2013060{k}.000000_{chip}.fits'
            f = write_lbc_file(tmp_path, name, imagetyp='object',
                               filter_name='i-SLOAN', object_name='J1619+3342',
                               nx=NX_SCIENCE, exptime=exptime)
            with fits.open(f, mode='update') as h:
                h[0].header['MJD-OBS'] = 56449.0 + k
                h[0].header['SATURATE'] = 60000.0
            fs = (1.0 / exptime) * (1 + 0.02 * k) if fscale_per_s else 1.0 + 0.02 * k
            (tmp_path / name.replace('.fits', '.head')).write_text(
                fits.Card('FLXSCALE', fs, 'flux scale').image + '\n' +
                'END'.ljust(80) + '\n')
            w = fits.PrimaryHDU(np.ones((NY, NX_SCIENCE), 'f4'))
            w.header['GAIN'] = 1.8 + 0.1 * chip
            w.writeto(tmp_path / name.replace('.fits', '.weight.fits'))
            files.append(str(f))
    return files


def _run_swarp(files, **kw):
    from LBCgo.lbcregister import go_swarp
    with patch('shutil.which', return_value='/usr/bin/swarp'), \
         patch('LBCgo.lbcregister.Popen', side_effect=_fake_swarp) as mp:
        go_swarp(files, verbose=False, **kw)
    return mp.call_args[0][0]


def test_swarp_writes_mosaic_next_to_inputs(tmp_path, monkeypatch):
    """Standalone go_swarp: the default name, with the camera, next to the
    inputs, never in the current directory."""
    d = tmp_path / 'combined' / 'i-SLOAN'
    d.mkdir(parents=True)
    monkeypatch.chdir(tmp_path)               # cwd is NOT the input dir
    files = _mosaic_inputs(d)
    cmd = _run_swarp(files, configfile=str(tmp_path / 'swarp.conf'))
    assert (d / 'J1619+3342.lbcr.i.mos.fits').exists()
    assert (d / 'J1619+3342.lbcr.i.mos.weight.fits').exists()
    assert (d / 'J1619+3342.lbcr.i.mos.swarp.xml').exists()
    assert not (tmp_path / 'J1619+3342.lbcr.i.mos.fits').exists()


def test_mosaic_header_per_second_units(tmp_path):
    files = _mosaic_inputs(tmp_path, exptime=200.0, fscale_per_s=True)
    (tmp_path / 'swarp.conf').write_text('BACK_FILTERSIZE 3\n'
                                         'RESAMPLING_TYPE LANCZOS3\n')
    _run_swarp(files, configfile=str(tmp_path / 'swarp.conf'))
    h = fits.getheader(tmp_path / 'J1619+3342.lbcr.i.mos.fits')
    assert h['BUNIT'] == 'ADU/s'
    assert h['EXPTIME'] == 1.0
    assert h['TEXPTIME'] == pytest.approx(400.0)        # 2 exposures
    assert h['NCOMBINE'] == 2 and h['NINPUT'] == 4
    # median gain of (1.9, 2.0, 1.9, 2.0) x TEXPTIME
    assert h['GAIN'] == pytest.approx(1.95 * 400.0)
    # lowest SATURATE x FLXSCALE = 60000 / 200
    assert h['SATURATE'] == pytest.approx(300.0)
    assert 'RDNOISE' not in h
    assert h['MJD-OBS'] == 56449.0 and h['MJD-END'] == 56450.0
    assert h['SWCOMBIN'] == 'CLIPPED' and h['SWBACKSZ'] == 512
    assert h['SWBACKFS'] == 3 and h['SWRESAMP'] == 'LANCZOS3'
    assert h['SWVERS'] == '2.41.5' and h['SWFSCALE']
    assert 'LBCGOVER' in h
    t = Table.read(tmp_path / 'J1619+3342.lbcr.i.mos.inputs.ecsv')
    assert len(t) == 4 and set(t['chip']) == {1, 2}
    np.testing.assert_allclose(sorted(set(t['flxscale'])),
                               [1 / 200., 1.02 / 200.])


def test_mosaic_header_adu_without_per_second_scaling(tmp_path):
    files = _mosaic_inputs(tmp_path, exptime=200.0, fscale_per_s=False)
    _run_swarp(files, configfile=str(tmp_path / 'swarp.conf'),
               use_fscale=False)
    h = fits.getheader(tmp_path / 'J1619+3342.lbcr.i.mos.fits')
    assert h['BUNIT'] == 'ADU'
    assert h['EXPTIME'] == pytest.approx(200.0)
    assert h['GAIN'] == pytest.approx(1.95 * 2)          # x NCOMBINE
    assert h['SATURATE'] == pytest.approx(60000.0)
    assert not h['SWFSCALE']


def test_mosaic_header_astrometry_provenance(tmp_path):
    files = _mosaic_inputs(tmp_path)
    qa = Table({'ref_rms_x': [0.03, 0.04], 'ref_rms_y': [0.02, 0.05],
                'bad': [False, True]})
    qa.meta.update(astref_catalog='GAIA-DR3', refcat_epoch=2013.96,
                   refcat_service='GAVO', scamp_version='2.15.0',
                   sextractor_version='2.28.2')
    qa.write(tmp_path / 'astrometry_qa.ecsv')
    _run_swarp(files, configfile=str(tmp_path / 'swarp.conf'))
    h = fits.getheader(tmp_path / 'J1619+3342.lbcr.i.mos.fits')
    assert h['ASTRRMS1'] == pytest.approx(0.035)
    assert h['ASTRNBAD'] == 1
    assert h['ASTREFEP'] == pytest.approx(2013.96)
    assert h['ASTREFSV'] == 'GAVO' and h['SCAMPVER'] == '2.15.0'
    assert h['SEXVERS'] == '2.28.2'


# ---------------------------------------------------------------------------
# Tool lookup: the running env's binaries before PATH (testbed item 12)
# ---------------------------------------------------------------------------

def _fake_bin(directory, name):
    exe = Path(directory) / name
    exe.write_text('#!/bin/sh\n')
    exe.chmod(0o755)
    return str(exe)


def test_find_tool_prefers_env_bin_over_path(tmp_path, monkeypatch):
    from LBCgo.lbcregister import find_astromatic_tool
    env_bin = tmp_path / 'envbin'
    env_bin.mkdir()
    mine = _fake_bin(env_bin, 'swarp')
    monkeypatch.setattr('LBCgo.lbcregister._env_bin_dir', lambda: str(env_bin))
    with patch('shutil.which', return_value='/other/env/bin/swarp'):
        assert find_astromatic_tool('swarp') == mine


def test_find_tool_falls_back_to_path_absolute(tmp_path, monkeypatch):
    from LBCgo.lbcregister import find_astromatic_tool
    with patch('shutil.which',
               side_effect=lambda n: '/usr/local/bin/scamp' if n == 'scamp'
               else None):
        assert find_astromatic_tool('scamp') == '/usr/local/bin/scamp'


def test_find_tool_ignores_non_executable_env_file(tmp_path, monkeypatch):
    from LBCgo.lbcregister import find_astromatic_tool
    env_bin = tmp_path / 'envbin'
    env_bin.mkdir()
    (env_bin / 'scamp').write_text('not executable')
    monkeypatch.setattr('LBCgo.lbcregister._env_bin_dir', lambda: str(env_bin))
    with patch('shutil.which', return_value=None):
        assert find_astromatic_tool('scamp') is None


# ---------------------------------------------------------------------------
# SCAMP iteration schedule and per-chip astrometric QA (testbed item 15)
# ---------------------------------------------------------------------------

def test_scamp_iterations_after_first_share_tolerances():
    """Later iterations keep iteration 2's tolerances (tighter ones sent
    LBCB chip 4 to wrong matches)."""
    from LBCgo.lbcregister import scamp_iteration_settings
    first = scamp_iteration_settings(0)
    later = [scamp_iteration_settings(i) for i in range(1, 6)]
    assert first['aheader_suffix'] == '.ahead'
    assert float(first['position_maxerr']) > float(later[0]['position_maxerr'])
    assert all(s == later[0] for s in later)
    assert all(s['mosaic_type'] == 'LOOSE' for s in [first] + later)
    assert later[0]['position_maxerr'] == '0.1'
    assert later[0]['crossid_radius'] == '5.0'


def _qa_chip(directory, name, ra0, dec0, head_shift_arcsec=0.0, nstar=40,
             seed=0, pv=False):
    """A chip image (TAN WCS in PC form), its SExtractor-like catalog of
    `nstar` stars, a reference table of the same stars, and a SCAMP-like
    .head (CD form) offset by `head_shift_arcsec` in Dec."""
    from astropy.wcs import WCS
    rng = np.random.default_rng(seed)
    nx, ny = 400, 800
    scale = 0.224 / 3600
    hdr = fits.Header()
    hdr['CTYPE1'], hdr['CTYPE2'] = 'RA---TAN', 'DEC--TAN'
    hdr['CRVAL1'], hdr['CRVAL2'] = ra0, dec0
    hdr['CRPIX1'], hdr['CRPIX2'] = nx / 2, ny / 2
    hdr['PC1_1'], hdr['PC2_2'] = -scale, scale
    hdr['CDELT1'], hdr['CDELT2'] = 1.0, 1.0
    path = Path(directory) / name
    fits.HDUList([fits.PrimaryHDU(),
                  fits.ImageHDU(np.zeros((ny, nx), 'f4'), hdr)]).writeto(path)
    x = rng.uniform(20, nx - 20, nstar)
    y = rng.uniform(20, ny - 20, nstar)
    sky = WCS(hdr).pixel_to_world(x, y)
    cat = fits.BinTableHDU.from_columns(
        [fits.Column(name='XWIN_IMAGE', format='D', array=x + 1),
         fits.Column(name='YWIN_IMAGE', format='D', array=y + 1),
         fits.Column(name='FLAGS', format='I', array=np.zeros(nstar, int)),
         fits.Column(name='MAGERR_AUTO', format='E',
                     array=np.full(nstar, 0.01))], name='LDAC_OBJECTS')
    card = fits.Card('FITSEXT', 1).image + 'END'.ljust(80)
    imhead = fits.BinTableHDU.from_columns(
        [fits.Column(name='Field Header Card', format='160A',
                     array=np.array([card]))], name='LDAC_IMHEAD')
    fits.HDUList([fits.PrimaryHDU(), imhead, cat]).writeto(
        str(path).replace('.fits', '.cat'))
    cards = [('CRVAL1', ra0), ('CRVAL2', dec0 - head_shift_arcsec / 3600),
             ('CRPIX1', nx / 2), ('CRPIX2', ny / 2), ('CD1_1', -scale),
             ('CD1_2', 0.0), ('CD2_1', 0.0), ('CD2_2', scale)]
    if pv:
        cards += [('PV1_1', 1.0), ('PV2_1', 1.0)]
    Path(str(path).replace('.fits', '.head')).write_text(
        ''.join(fits.Card(k, v).image + '\n' for k, v in cards) +
        'END'.ljust(80) + '\n')
    return str(path), sky


def _refcat_from(sky, path):
    from LBCgo.refcat import write_scamp_refcat
    t = Table({'ra': sky.ra.deg, 'dec': sky.dec.deg,
               'ra_error': np.full(len(sky), 0.1),
               'dec_error': np.full(len(sky), 0.1),
               'pmra': np.zeros(len(sky)), 'pmdec': np.zeros(len(sky)),
               'pmra_error': np.full(len(sky), 0.1),
               'pmdec_error': np.full(len(sky), 0.1),
               'phot_g_mean_mag': np.full(len(sky), 18.0),
               'phot_g_mean_flux_over_error': np.full(len(sky), 500.)})
    return write_scamp_refcat(t, str(path))


def test_wcs_from_head_uses_head_and_pv(tmp_path):
    """The .head's CD/CRVAL replace the image WCS, and its PV terms are
    applied (TAN + PV read as TPV): a PV1_0 of 2" shifts positions by 2"."""
    from LBCgo.lbcregister import wcs_from_head
    f, sky = _qa_chip(tmp_path, 'e_1.fits', 244.8, 33.7, pv=True,
                      head_shift_arcsec=3.0)
    w = wcs_from_head(f)
    assert w.wcs.has_cd()
    c0 = w.pixel_to_world(199, 399)      # CRPIX (1-based) = 200, 400
    # .head CRVAL2 is 3" south of the image header's
    assert c0.dec.deg == pytest.approx(33.7 - 3.0 / 3600, abs=1e-7)
    head = Path(f.replace('.fits', '.head'))
    head.write_text(fits.Card('PV1_0', 2.0 / 3600).image + '\n' +
                    head.read_text())
    c1 = wcs_from_head(f).pixel_to_world(199, 399)
    assert c0.separation(c1).arcsec == pytest.approx(2.0, abs=0.01)


def test_chip_qa_flags_runaway_chip(tmp_path):
    """A chip whose .head is 20" off matches no reference stars and is
    flagged; the good chips of the exposure are not."""
    from LBCgo.lbcregister import chip_astrometry_qa
    from astropy.coordinates import SkyCoord
    chips, skies = [], []
    for chip, (ra, shift) in enumerate([(244.80, 0.0), (244.83, 0.0),
                                        (244.86, 0.0), (244.89, 20.0)],
                                       start=1):
        f, sky = _qa_chip(tmp_path, f'lbcb.20140629.075810_{chip}.fits', ra,
                          33.7, head_shift_arcsec=shift, seed=chip)
        chips.append(f); skies.append(sky)
    ref = _refcat_from(SkyCoord(np.concatenate([s.ra.deg for s in skies]),
                                np.concatenate([s.dec.deg for s in skies]),
                                unit='deg'), tmp_path / 'ref.ldac')
    qa = chip_astrometry_qa(chips, ref)
    qa.sort('chip')
    assert list(qa['n_match'][:3]) == [40, 40, 40]
    assert np.all(qa['match_rms'][:3] < 0.01)
    assert qa['n_match'][3] == 0
    assert list(qa['chip_bad']) == [False, False, False, True]
    assert 'few_matches' in qa['chip_reason'][3]


def test_merge_chip_qa_folds_flags(tmp_path):
    from LBCgo.lbcregister import merge_chip_qa
    qa = Table({'exposure': ['e', 'e'], 'chip': [1, 4],
                'bad': [False, False], 'reason': ['', '']})
    chip_qa = Table({'exposure': ['e', 'e'], 'chip': [1, 4],
                     'n_match': [180, 1], 'match_rms': [0.05, 0.4],
                     'match_dra': [0.0, 20.0], 'match_ddec': [0.0, -5.0],
                     'chip_bad': [False, True],
                     'chip_reason': ['', 'few_matches,match_rms']})
    out = merge_chip_qa(qa, chip_qa)
    assert list(out['bad']) == [False, True]
    assert out['reason'][1] == 'few_matches,match_rms'
    assert list(out['n_match']) == [180, 1]


def _exposure_qa(reasons, chip_bad, n_match=60, match_rms=0.05,
                 max_ref_rms=0.2):
    """merge_chip_qa for one exposure: `reasons` are SCAMP's flags."""
    from LBCgo.lbcregister import merge_chip_qa
    n = len(reasons)
    chips = list(range(1, n + 1))
    qa = Table({'exposure': ['e'] * n, 'chip': chips,
                'bad': [bool(r) for r in reasons], 'reason': reasons})
    qa.meta['max_ref_rms'] = max_ref_rms
    bad = np.array(chip_bad)
    return merge_chip_qa(qa, Table({
        'exposure': ['e'] * n, 'chip': chips,
        'n_match': np.where(bad, 1, n_match),
        'match_rms': np.where(bad, 0.35, match_rms),
        'match_dra': np.zeros(n), 'match_ddec': np.zeros(n),
        'chip_bad': bad,
        'chip_reason': ['match_rms' if b else '' for b in bad]}))


def test_merge_chip_qa_good_chips_survive_a_bad_one(tmp_path):
    """J1500+4836 i: one misplaced chip raises SCAMP's per-exposure rms;
    the chips that match the reference stars themselves are kept."""
    out = _exposure_qa(['ref_rms'] * 3 + ['ref_rms,low_contrast'],
                       [False, False, False, True])
    assert list(out['bad']) == [False, False, False, True]
    assert list(out['waived']) == ['ref_rms'] * 3 + ['']
    assert out['reason'][3] == 'ref_rms,low_contrast,match_rms'


@pytest.mark.parametrize('kw', [
    dict(chip_bad=[False, False]),                      # nothing explains it
    dict(chip_bad=[False, True], n_match=9),            # too few stars
    dict(chip_bad=[False, True], match_rms=0.15, max_ref_rms=0.1),
])
def test_merge_chip_qa_keeps_exposure_flag(kw):
    """The exposure-level flag stands unless another chip explains it and
    the chip's own match is good."""
    out = _exposure_qa(['ref_rms', 'ref_rms'], **kw)
    assert out['bad'][0] and out['reason'][0] == 'ref_rms'
    assert out['waived'][0] == ''


def test_merge_chip_qa_no_ref_match_is_not_waived():
    out = _exposure_qa(['no_ref_match', ''], [False, True])
    assert list(out['bad']) == [True, True]


# ---------------------------------------------------------------------------
# Recovery of misplaced chips: search for the position, new start, or left out
# ---------------------------------------------------------------------------

def _crowded_chip(directory, seed, shift, rotation, related=True):
    """LBC-sized chip 4 (90 deg on the sky) with 60 reference stars on it
    among 600 detections, a header WCS off by `shift` (px) and `rotation`
    (deg), and a cubic distortion of up to ~10 px. Returns the file, the
    reference catalog, and the stars' (pixel, sky) positions."""
    from astropy.wcs import WCS
    rng = np.random.default_rng(seed)
    nx, ny, scale = 2048, 4608, 0.224 / 3600
    hdr = fits.Header()
    hdr['CTYPE1'], hdr['CTYPE2'] = 'RA---TAN', 'DEC--TAN'
    hdr['CRVAL1'], hdr['CRVAL2'] = 225.17, 48.64
    hdr['CRPIX1'], hdr['CRPIX2'] = -1769.0, 2239.0
    hdr['CDELT1'] = hdr['CDELT2'] = 1.0
    hdr['PC1_1'] = hdr['PC2_2'] = 0.0
    hdr['PC1_2'] = hdr['PC2_1'] = scale
    path = Path(directory) / f'lbcr.20160209.00000{seed}_4.fits'
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU(
        np.zeros((ny, nx), 'u1'), hdr)]).writeto(path)
    # Reference stars over the chip and its surroundings, in the pixel
    # frame of the header WCS
    ref = rng.uniform([-1500, -1500], [nx + 1500, ny + 1500], (400, 2))
    sky = WCS(hdr).pixel_to_world(ref[:, 0], ref[:, 1])
    center = np.array([nx / 2, ny / 2])
    t = np.radians(rotation)
    rot = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
    pix = (ref - center) @ rot.T
    pix = pix * (1 + 4e-3 * np.sum((pix / 2500)**2, axis=1))[:, None] \
        + center + shift
    on = np.all((pix > 0) & (pix < [nx, ny]), axis=1)
    stars = pix[on] if related else rng.uniform(0, [nx, ny], (on.sum(), 2))
    det = np.vstack([stars + rng.normal(0, 0.1, stars.shape),
                     rng.uniform(0, [nx, ny], (540, 2))])
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(
        [fits.Column(name='XWIN_IMAGE', format='D', array=det[:, 0] + 1),
         fits.Column(name='YWIN_IMAGE', format='D', array=det[:, 1] + 1),
         fits.Column(name='FLAGS', format='I', array=np.zeros(len(det), int)),
         fits.Column(name='MAGERR_AUTO', format='E',
                     array=np.full(len(det), 0.01))],
        name='LDAC_OBJECTS')]).writeto(path.with_suffix('.cat'))
    refcat = _refcat_from(sky, Path(directory) / f'ref{seed}.ldac')
    return str(path), refcat, pix[on], sky[on]


@pytest.mark.parametrize('seed,shift,rotation', [
    (1, (-8, -75), -1.3), (2, (300, -250), 0.7), (3, (-500, 40), 2.5)])
def test_align_chip_finds_offset_and_rotation(tmp_path, seed, shift, rotation):
    """The header found puts the stars within SCAMP's first matching
    radius (7.5") of their positions; typically within 1"."""
    from LBCgo.lbcregister import align_chip_to_reference
    from astropy.wcs import WCS
    chip, refcat, pix, sky = _crowded_chip(tmp_path, seed, shift, rotation)
    hdr, info = align_chip_to_reference(chip, refcat)
    assert hdr is not None
    assert info['rotation'] == pytest.approx(rotation, abs=0.35)
    assert info['n_fit'] >= 0.9 * len(pix)
    assert info['fit_rms'] < 0.15
    assert hdr['CRVAL1'] == 225.17 and hdr['PV1_1'] == 1 and hdr['PV1_4'] == 0
    sep = WCS(hdr).pixel_to_world(pix[:, 0], pix[:, 1]).separation(sky).arcsec
    assert np.median(sep) < 1.0 and sep.max() < 7.5


@pytest.mark.parametrize('seed', [4, 5, 6])
def test_align_chip_rejects_unrelated_catalog(tmp_path, seed):
    from LBCgo.lbcregister import align_chip_to_reference
    chip, refcat, _, _ = _crowded_chip(tmp_path, seed, (0, 0), 0.0,
                                       related=False)
    assert align_chip_to_reference(chip, refcat)[0] is None


def test_align_chip_needs_significant_peak(tmp_path):
    """A true match is refused when its peak is below the significance
    asked for."""
    from LBCgo.lbcregister import align_chip_to_reference
    chip, refcat, _, _ = _crowded_chip(tmp_path, 1, (-8, -75), -1.3)
    hdr, info = align_chip_to_reference(chip, refcat, max_false_alarm=1e-300)
    assert hdr is None and info['n_peak'] > 10


def test_align_chip_uses_brightest_sources_only(tmp_path):
    """In a crowded field the search is limited to the brightest sources:
    it still finds the chip, and the faint rest is not used."""
    from LBCgo.lbcregister import align_chip_to_reference
    chip, refcat, pix, _ = _crowded_chip(tmp_path, 1, (-8, -75), -1.3)
    cat = chip.replace('.fits', '.cat')
    t = Table.read(cat, hdu=1)
    # The true stars come first in the catalog; make them the brightest
    t['MAG_AUTO'] = np.where(np.arange(len(t)) < len(pix), 18.0, 22.0)
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU(
        t, name='LDAC_OBJECTS')]).writeto(cat, overwrite=True)
    hdr, info = align_chip_to_reference(chip, refcat, max_sources=200)
    full = align_chip_to_reference(chip, refcat)[1]
    assert hdr is not None and info['n_fit'] >= 0.9 * len(pix)
    assert info['background'] < 0.7 * full['background']


def test_reject_detections_flags_only_given_chips(tmp_path):
    from LBCgo.lbcregister import merge_ldac, _reject_detections
    cats = [_qa_chip(tmp_path, f'e_{c}.fits', 244.8, 33.7, seed=c)[0]
            .replace('.fits', '.cat') for c in (1, 2, 3)]
    merged = merge_ldac(cats, str(tmp_path / 'e_exp.cat'))
    before = Path(merged).read_bytes()
    _reject_detections(merged, [2])
    with fits.open(merged) as hdul:
        assert [set(hdul[2 * i].data['FLAGS']) for i in (1, 2, 3)] == \
            [{0}, {0x80}, {0}]
    after = Path(merged).read_bytes()
    assert sum(a != b for a, b in zip(before, after)) == 40   # one per star


def test_start_headers_keep_user_ahead_sections(tmp_path):
    from LBCgo.lbcregister import _write_start_headers, read_head_sections
    base = str(tmp_path / 'e')
    chips = [base + f'_{c}.fits' for c in (1, 2, 3)]
    _write_start_headers(base, chips, {chips[2]: fits.Header({'CRPIX1': 3.})},
                         '.start')
    assert [h.get('CRPIX1') for h in read_head_sections(base + '_exp.start')] \
        == [None, None, 3.0]
    (tmp_path / 'e_exp.ahead').write_text(
        'CRPIX1  = 10.0\nEND\nEND\nCRPIX1  = 30.0\nEND\n')
    _write_start_headers(base, chips, {chips[2]: fits.Header({'CRPIX1': 3.})},
                         '.start')
    assert [h.get('CRPIX1') for h in read_head_sections(base + '_exp.start')] \
        == [10.0, None, 3.0]


def _chip_table(n_match, match_rms, reasons):
    return Table({'n_match': n_match, 'match_rms': match_rms,
                  'chip_bad': [bool(r) for r in reasons],
                  'chip_reason': reasons})


def test_misplaced_spares_sparse_chip_with_good_match():
    from LBCgo.lbcregister import _misplaced
    qa = _chip_table([60, 15, 3, 15, 0], [0.04, 0.04, 0.04, 0.3, np.nan],
                     ['', 'few_matches', 'few_matches',
                      'few_matches,match_rms', 'few_matches,match_rms'])
    assert list(_misplaced(qa)) == [False, False, True, True, True]


@pytest.mark.parametrize('rms,n,reasons,better', [
    (0.03, 60, ['', '', '', 'match_rms'], True),     # others improve
    (0.0475, 60, ['', '', '', 'match_rms'], False),  # by 5% only
    (0.03, 50, ['', '', '', 'match_rms'], False),    # by losing stars
    (0.05, 60, ['', '', '', ''], True),              # fewer failures
    (0.03, 60, ['', 'match_rms', '', ''], False),    # a good chip is lost
])
def test_better_solution_without_a_chip(rms, n, reasons, better):
    from LBCgo.lbcregister import _better_solution
    old = _chip_table([60] * 4, [0.05] * 3 + [0.3], ['', '', '', 'match_rms'])
    new = _chip_table([n] * 4, [rms] * 4, reasons)
    assert _better_solution(old, new, [False, False, False, True]) is better


def _recovery_run(tmp_path, misplaced, not_found=(), sparse=(), **kw):
    """go_scamp_joint on four chips with a simulated SCAMP.

    `misplaced(started, rejected)` gives the chips SCAMP puts 20" off, from
    the chips with a starting header and those with rejected detections.
    The position search finds nothing for the chips `not_found` and raises
    for them if they are negative; those in `sparse` have only 15 stars.
    Returns the QA table, the chip files and the number of SCAMP calls."""
    from LBCgo.lbcregister import go_scamp_joint, read_head_sections
    from astropy.coordinates import SkyCoord
    files, skies = [], []
    for c in (1, 2, 3, 4):
        f, sky = _qa_chip(tmp_path, f'lbcr.20160209.113734_{c}.fits',
                          225.0 + 0.04 * c, 48.6, seed=c,
                          nstar=15 if c in sparse else 40)
        fits.setval(f, 'MJD-OBS', value=57427.0, ext=0)
        files.append(f); skies.append(sky)
    good = [Path(f.replace('.fits', '.head')).read_text() for f in files]
    ref = _refcat_from(SkyCoord(np.concatenate([s.ra.deg for s in skies]),
                                np.concatenate([s.dec.deg for s in skies]),
                                unit='deg'), tmp_path / 'ref.ldac')
    base = tmp_path / 'lbcr.20160209.113734_exp'
    state = {}

    def fake_scamp(cmd, **kwargs):
        suffix = _opt(cmd, '-AHEADER_SUFFIX')
        if suffix != '.head':           # first iteration
            start = Path(str(base) + suffix)
            started = {c for c, h in enumerate(
                read_head_sections(start), start=1) if len(h)} \
                if start.exists() else set()
            with fits.open(str(base) + '.cat') as hdul:
                rejected = {c for c in (1, 2, 3, 4)
                            if np.all(hdul[2 * c].data['FLAGS'] & 0x80)}
            state['off'] = misplaced(started, rejected)
        text = ''
        for c, head in enumerate(good, start=1):
            h = fits.Header.fromstring(head, sep='\n')
            h['CRVAL2'] += 20 / 3600 * (c in state['off'])
            text += h.tostring(sep='\n', endcard=True, padding=False) + '\n'
        Path(str(base) + '.head').write_text(text)
        (tmp_path / 'scamp.xml').write_text(str(sorted(state['off'])))
        return make_mock_process()

    def fake_qa(xmlfile, groups, max_ref_rms=0.2, **kwargs):
        reason = 'ref_rms' if Path(xmlfile).read_text() != '[]' else ''
        t = Table({'exposure': [base.name[:-4]] * 4, 'chip': [1, 2, 3, 4],
                   'bad': [bool(reason)] * 4, 'reason': [reason] * 4})
        t.meta['max_ref_rms'] = max_ref_rms
        return t

    from LBCgo.lbcregister import align_chip_to_reference

    def search(chip, refcat):
        c = int(chip[-6])
        if -c in not_found:
            raise MemoryError('too many pairs')
        if c in not_found:
            return None, dict(n_peak=0, background=0., n_fit=0)
        return align_chip_to_reference(chip, refcat)

    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen', side_effect=fake_scamp) as mp, \
         patch('LBCgo.lbcregister.align_chip_to_reference', search), \
         patch('LBCgo.lbcregister.scamp_qa_table', side_effect=fake_qa):
        before = [Path(f.replace('.fits', '.cat')).read_bytes() for f in files]
        qa = go_scamp_joint(files, num_iterations=2, verbose=False,
                            refcat_file=ref, **kw)
        assert before == [Path(f.replace('.fits', '.cat')).read_bytes()
                          for f in files]
    assert not list(tmp_path.glob('*.start'))
    with fits.open(str(base) + '.cat') as hdul:     # detections put back
        assert all(np.all(hdul[2 * c].data['FLAGS'] == 0)
                   for c in (1, 2, 3, 4))
    return qa, files, mp.call_count


def test_recovery_not_run_when_all_chips_pass(tmp_path):
    qa, _, calls = _recovery_run(tmp_path, lambda started, rejected: set())
    assert calls == 2 and not np.any(qa['bad'])
    assert list(qa['recovery']) == [''] * 4


def test_recovery_realigns_misplaced_chip(tmp_path):
    qa, _, calls = _recovery_run(
        tmp_path, lambda started, rejected: set() if 4 in started else {4})
    assert calls == 4 and not np.any(qa['bad'])
    assert list(qa['recovery']) == ['', '', '', 'realigned']
    assert np.all(qa['match_rms'] < 0.01)


@pytest.mark.parametrize('chip4', [4, -4])
def test_recovery_of_others_when_one_chip_is_not_found(tmp_path, chip4):
    """Chip 4 is not found (or its search fails) and pulls chip 3 off again
    as long as its detections are used: chip 3 is realigned, and only chip 4
    is left out."""
    from LBCgo.exceptions import LBCgoWarning

    def run():
        return _recovery_run(
            tmp_path, lambda started, rejected:
            {4} if 3 in started and 4 in rejected else {3, 4},
            not_found=(chip4,))
    if chip4 < 0:
        with pytest.warns(LBCgoWarning, match='Position search failed for '
                          r'lbcr.*_4\.fits: MemoryError'):
            qa, _, calls = run()
    else:
        qa, _, calls = run()
    assert calls == 6
    assert list(qa['bad']) == [False, False, False, True]
    assert list(qa['recovery']) == ['', '', 'realigned', 'left_out']


def test_recovery_of_others_when_scamp_loses_the_weakest(tmp_path):
    """Chips 3 and 4 are both found, but SCAMP loses chip 4, which has the
    fewest stars, again, and chip 3 with it. Only chip 4 is left out."""
    qa, _, calls = _recovery_run(
        tmp_path, lambda started, rejected:
        {4} if started == {3} and rejected == {4} else {3, 4}, sparse=(4,))
    assert calls == 6
    assert list(qa['bad']) == [False, False, False, True]
    assert list(qa['recovery']) == ['', '', 'realigned', 'left_out']


def test_recovery_does_not_leave_out_sparse_chip(tmp_path):
    """A chip with few stars but a good match keeps its solution (it is
    still flagged), although without it the solution would be accepted by
    the other chips."""
    qa, _, calls = _recovery_run(
        tmp_path, lambda started, rejected: {4} if rejected else set(),
        sparse=(4,))
    assert calls == 4           # one new start, nothing left out
    assert list(qa['reason']) == ['', '', '', 'few_matches']
    assert list(qa['recovery']) == [''] * 4
    assert qa['n_match'][3] == 15 and qa['match_rms'][3] < 0.01


def test_recovery_keeps_solution_if_leaving_out_gains_nothing(tmp_path):
    qa, _, calls = _recovery_run(tmp_path, lambda started, rejected: {4})
    assert calls == 6
    assert list(qa['bad']) == [False, False, False, True]
    assert list(qa['recovery']) == [''] * 4


def test_recovery_keeps_first_solution_if_not_better(tmp_path):
    """New solutions that lose other chips are thrown away: .head files and
    QA are those of the first solution, and good chips still pass."""
    from LBCgo.lbcregister import wcs_from_head
    qa, files, calls = _recovery_run(
        tmp_path, lambda started, rejected:
        {1, 2, 4} if started or rejected else {4})
    assert calls == 6
    assert list(qa['bad']) == [False, False, False, True]
    assert list(qa['waived']) == ['ref_rms'] * 3 + ['']
    assert list(qa['recovery']) == [''] * 4
    off = [wcs_from_head(f).wcs.crval[1] - 48.6 for f in files]
    assert np.allclose(off, [0, 0, 0, 20 / 3600], atol=1e-8)


def test_recovery_can_be_switched_off(tmp_path):
    qa, _, calls = _recovery_run(tmp_path, lambda started, rejected: {4},
                                 recover_chips=False)
    assert calls == 2
    assert list(qa['bad']) == [False, False, False, True]


# ---------------------------------------------------------------------------
# go_swarp: weight-map name for any output name; deterministic input order
# ---------------------------------------------------------------------------

def test_swarp_weight_name_for_any_output_name(tmp_path):
    """An output name without '.mos.fits' must not make SWarp write the
    weight map over the image."""
    files = _mosaic_inputs(tmp_path)
    for name in ('x.mos.bs512.fits', 'coadd.fits', 'J.i.mos.fits'):
        cmd = _run_swarp(files, configfile=str(tmp_path / 'swarp.conf'),
                         output_filename=str(tmp_path / name))
        image, weight = _opt(cmd, '-IMAGEOUT_NAME'), _opt(cmd, '-WEIGHTOUT_NAME')
        assert image != weight
        assert Path(weight).name == name[:-len('.fits')] + '.weight.fits'
        assert (tmp_path / name).exists()
        assert (tmp_path / (name[:-len('.fits')] + '.weight.fits')).exists()


def test_swarp_input_order_is_deterministic(tmp_path):
    """The same inputs in any order go to SWarp in the same (sorted)
    order."""
    import random
    files = _mosaic_inputs(tmp_path)
    shuffled = files[:]
    random.Random(3).shuffle(shuffled)
    assert shuffled != sorted(files)
    conf = str(tmp_path / 'swarp.conf')
    cmd1 = _run_swarp(sorted(files), configfile=conf)
    cmd2 = _run_swarp(shuffled, configfile=conf)
    ins = lambda c: [a for a in c if a.endswith('.fits') and 'lbcr.' in a
                         and '.mos.' not in a]
    assert ins(cmd1) == ins(cmd2) == sorted(files)


# ---------------------------------------------------------------------------
# Launch failures and non-zero exits raise (they used to be printed and
# swallowed, so a run carried on without catalogs, solutions or a mosaic)
# ---------------------------------------------------------------------------

def _launch_fails(*args, **kwargs):
    raise OSError(8, 'Exec format error')


def test_sextractor_launch_failure_raises(tmp_path):
    from LBCgo.lbcregister import go_sextractor
    f = tmp_path / 'test_1.fits'
    f.touch()
    with patch('shutil.which', return_value='/usr/bin/sex'), \
         patch('LBCgo.lbcregister.Popen', side_effect=_launch_fails):
        with pytest.raises(RuntimeError,
                           match='SExtractor could not be started.*Exec format'):
            go_sextractor(str(f), verbose=False)


def test_sextractor_nonzero_exit_raises(tmp_path):
    from LBCgo.lbcregister import go_sextractor
    f = tmp_path / 'test_1.fits'
    f.touch()
    bad = make_mock_process()
    bad.wait.return_value = 1
    with patch('shutil.which', return_value='/usr/bin/sex'), \
         patch('LBCgo.lbcregister.Popen', return_value=bad):
        with pytest.raises(RuntimeError, match='SExtractor exited with status 1'):
            go_sextractor(str(f), verbose=False)


def test_scamp_legacy_launch_failure_and_exit_raise(tmp_path):
    from LBCgo.lbcregister import go_scamp
    bad = make_mock_process()
    bad.wait.return_value = 2
    with patch('shutil.which', return_value='/usr/bin/scamp'):
        with patch('LBCgo.lbcregister.Popen', side_effect=_launch_fails):
            with pytest.raises(RuntimeError, match='SCAMP could not be started'):
                go_scamp(str(tmp_path / 'test_1.fits'), verbose=False)
        with patch('LBCgo.lbcregister.Popen', return_value=bad):
            with pytest.raises(RuntimeError, match='SCAMP exited with status 2'):
                go_scamp(str(tmp_path / 'test_1.fits'), verbose=False)


def test_joint_scamp_launch_failure_raises(tmp_path):
    from LBCgo.lbcregister import go_scamp_joint
    files = _joint_setup(tmp_path, n_exp=1)
    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen', side_effect=_launch_fails):
        with pytest.raises(RuntimeError, match='SCAMP could not be started'):
            go_scamp_joint(files, verbose=False)


def test_swarp_launch_failure_raises(tmp_path):
    from LBCgo.lbcregister import go_swarp
    f = write_lbc_file(tmp_path, 'img1_1.fits', imagetyp='object',
                       filter_name='g-SLOAN', nx=NX_SCIENCE)
    with patch('shutil.which', return_value='/usr/bin/swarp'), \
         patch('LBCgo.lbcregister.Popen', side_effect=_launch_fails):
        with pytest.raises(RuntimeError, match='SWarp could not be started'):
            go_swarp([str(f)], verbose=False)


def test_astromatic_version(tmp_path, monkeypatch):
    """Parsed from '<tool> -v' of the executable the pipeline would run;
    None when the tool is absent or prints no version."""
    from LBCgo import lbcregister
    exe = tmp_path / 'sex'
    exe.write_text('#!/bin/sh\necho "SExtractor version 2.28.2 (2025-01-01)"\n')
    exe.chmod(0o755)
    monkeypatch.setattr(lbcregister, 'find_astromatic_tool',
                        lambda tool: str(exe))
    assert lbcregister.astromatic_version('sex') == '2.28.2'
    exe.write_text('#!/bin/sh\necho nothing\n')
    assert lbcregister.astromatic_version('sex') is None
    monkeypatch.setattr(lbcregister, 'find_astromatic_tool', lambda tool: None)
    assert lbcregister.astromatic_version('sex') is None


def _joint_scamp_qa(tmp_path, **kw):
    from LBCgo import lbcregister
    tmp_path.mkdir(parents=True, exist_ok=True)
    files = _joint_setup(tmp_path, n_exp=1)

    def fake_scamp(cmd, **kwargs):
        for cat in [c for c in cmd if c.endswith('_exp.cat')]:
            (Path(kwargs['cwd']) / cat.replace('.cat', '.head')).write_text(
                'CRPIX1  = 1\nEND\nCRPIX1  = 2\nEND\n')
        return make_mock_process()

    with patch('shutil.which', return_value='/usr/bin/scamp'), \
         patch('LBCgo.lbcregister.Popen', side_effect=fake_scamp), \
         patch('LBCgo.lbcregister.scamp_qa_table',
               return_value=Table({'bad': [False]})):
        return lbcregister.go_scamp_joint(files, num_iterations=2,
                                          verbose=False, qa_file=None,
                                          local_refcat=False, **kw)


def test_joint_scamp_records_sextractor_version_only_when_given(tmp_path):
    """The version of the SExtractor that made the catalogs is recorded
    when the caller knows it; the installed one is not assumed (reused
    catalogs may come from another installation)."""
    qa = _joint_scamp_qa(tmp_path / 'a', sextractor_version='2.28.2')
    assert qa.meta['sextractor_version'] == '2.28.2'
    qa = _joint_scamp_qa(tmp_path / 'b')
    assert 'sextractor_version' not in qa.meta


def test_register_passes_sextractor_version_only_if_it_ran(tmp_path,
                                                           monkeypatch):
    from LBCgo import lbcregister
    _joint_setup(tmp_path, n_exp=1)
    monkeypatch.setattr(lbcregister, 'astromatic_version',
                        lambda tool: {'sex': '2.28.2'}.get(tool))
    with patch('LBCgo.lbcregister.go_scamp_joint') as joint, \
         patch('LBCgo.lbcregister.go_sextractor'):
        lbcregister.go_register([str(tmp_path)], lbc_chips=[1, 2],
                                do_swarp=False, verbose=False)
        assert joint.call_args[1]['sextractor_version'] == '2.28.2'
        lbcregister.go_register([str(tmp_path)], lbc_chips=[1, 2],
                                do_sextractor=False, do_swarp=False,
                                verbose=False)
        assert joint.call_args[1]['sextractor_version'] is None


def test_new_keywords_keep_old_positional_order():
    """New options are appended, so positional calls written before them
    keep their meaning."""
    import inspect
    from LBCgo.lbcregister import go_scamp_joint, go_swarp
    params = lambda f: list(inspect.signature(f).parameters)
    assert params(go_scamp_joint)[:10] == [
        'chip_files', 'astrometric_catalog', 'num_iterations', 'configfile',
        'astref_epoch', 'local_refcat', 'refcat_file', 'qa_file',
        'max_ref_rms', 'min_xy_contrast']
    assert params(go_scamp_joint)[10] == 'verbose'
    assert params(go_swarp)[:3] == ['inputfiles', 'output_filename',
                                    'configfile']
    assert params(go_swarp)[-3:] == ['output_directory', 'keep_bad_chips',
                                     'qa_file']


def test_register_shares_gaia_cache_per_target(tmp_path):
    """go_register points go_scamp_joint's Gaia cache at the target
    directory (<object>/), the parent of the filter directory; an explicit
    scamp_args value wins."""
    from LBCgo.lbcregister import go_register
    fdir = tmp_path / 'J1619+3342' / 'g-SLOAN'
    fdir.mkdir(parents=True)
    _joint_setup(fdir, n_exp=1)
    with patch('LBCgo.lbcregister.go_scamp_joint') as joint:
        go_register([str(fdir) + '/'], lbc_chips=[1, 2], do_sextractor=False,
                    do_swarp=False, verbose=False)
    assert joint.call_args[1]['refcat_cache_dir'] == str(tmp_path / 'J1619+3342')
    with patch('LBCgo.lbcregister.go_scamp_joint') as joint:
        go_register([str(fdir)], lbc_chips=[1, 2], do_sextractor=False,
                    do_swarp=False, verbose=False,
                    scamp_args={'refcat_cache_dir': str(tmp_path)})
    assert joint.call_args[1]['refcat_cache_dir'] == str(tmp_path)


# ---------------------------------------------------------------------------
# Mosaic name and location: <image_directory>/<object>/
# <object>.<camera>.<filter>.mos.fits
# ---------------------------------------------------------------------------

def test_mosaic_name_camera(tmp_path):
    from LBCgo.lbcregister import mosaic_name
    # From INSTRUME (LBC spellings), whatever the file name
    a = write_lbc_file(tmp_path, 'x_1.fits', filter_name='SDT_Uspec',
                       object_name='NGC 891')
    with fits.open(a, mode='update') as h:
        h[0].header['INSTRUME'] = 'LBC_BLUE'
    assert mosaic_name([str(a)]) == 'NGC891.lbcb.Uspec.mos.fits'
    # From the file-name prefix
    b = write_lbc_file(tmp_path, 'lbcr.20140629.000001_1.fits',
                       filter_name='V-BESSEL', object_name='J1435+3604')
    c = write_lbc_file(tmp_path, 'lbcb.20140629.000001_1.fits',
                       filter_name='V-BESSEL', object_name='J1435+3604')
    assert mosaic_name([str(b)]) == 'J1435+3604.lbcr.V.mos.fits'
    # Inputs from both cameras are named as such, not as one of them
    assert mosaic_name([str(b), str(c)]) == 'J1435+3604.lbcb+lbcr.V.mos.fits'
    # Unknown camera: left out
    d = write_lbc_file(tmp_path, 'img_1.fits', filter_name='g-SLOAN',
                       object_name='T')
    assert mosaic_name([str(d)]) == 'T.g.mos.fits'


def test_register_writes_mosaic_to_target_directory(tmp_path):
    """go_register: working files stay in <object>/<filter>/, the mosaic
    goes to <object>/; swarp_args can override."""
    from LBCgo.lbcregister import go_register
    target = tmp_path / 'J1619+3342'
    fdir = target / 'i-SLOAN'
    fdir.mkdir(parents=True)
    _mosaic_inputs(fdir)

    def run(**kw):
        with patch('shutil.which', return_value='/usr/bin/swarp'), \
             patch('LBCgo.lbcregister.Popen', side_effect=_fake_swarp):
            go_register([str(fdir)], lbc_chips=[1, 2], do_sextractor=False,
                        do_scamp=False, verbose=False,
                        swarp_args=dict(configfile=str(tmp_path / 'swarp.conf'),
                                        **kw))
    run()
    name = 'J1619+3342.lbcr.i.mos'
    for suffix in ('.fits', '.weight.fits', '.swarp.xml', '.inputs.ecsv'):
        assert (target / (name + suffix)).exists(), suffix
        assert not (fdir / (name + suffix)).exists(), suffix
    run(output_directory=str(fdir))
    assert (fdir / (name + '.fits')).exists()


def test_register_relative_filter_directory(tmp_path, monkeypatch):
    """A relative filter directory ('.' from inside it, 'i-SLOAN' from the
    target directory) still sends the mosaic and the Gaia cache to the
    target directory, not the current one."""
    from LBCgo.lbcregister import go_register
    target = tmp_path / 'J1619+3342'
    fdir = target / 'i-SLOAN'
    fdir.mkdir(parents=True)
    _mosaic_inputs(fdir)
    name = 'J1619+3342.lbcr.i.mos.fits'
    for cwd, arg in ((fdir, '.'), (target, 'i-SLOAN')):
        monkeypatch.chdir(cwd)
        with patch('shutil.which', return_value='/usr/bin/swarp'), \
             patch('LBCgo.lbcregister.Popen', side_effect=_fake_swarp), \
             patch('LBCgo.lbcregister.go_scamp_joint') as joint:
            go_register(arg, lbc_chips=[1, 2], do_sextractor=False,
                        verbose=False,
                        swarp_args=dict(configfile=str(tmp_path / 'swarp.conf')))
        assert joint.call_args[1]['refcat_cache_dir'] == str(target), arg
        assert (target / name).exists() and not (fdir / name).exists(), arg
        (target / name).unlink()


def test_mosaic_header_qa_read_from_filter_directory(tmp_path):
    """With the mosaic in the target directory, the astrometry QA (in the
    filter directory, next to the inputs) still reaches its header."""
    target = tmp_path / 'J1619+3342'
    fdir = target / 'i-SLOAN'
    fdir.mkdir(parents=True)
    files = _mosaic_inputs(fdir)
    qa = Table({'ref_rms_x': [0.03], 'ref_rms_y': [0.02], 'bad': [False]})
    qa.write(fdir / 'astrometry_qa.ecsv')
    _run_swarp(files, configfile=str(tmp_path / 'swarp.conf'),
               output_directory=str(target))
    h = fits.getheader(target / 'J1619+3342.lbcr.i.mos.fits')
    assert h['ASTRRMS1'] == pytest.approx(0.03) and h['ASTRNBAD'] == 0


# ---------------------------------------------------------------------------
# A9: chips with flagged astrometry are left out of the mosaic
# ---------------------------------------------------------------------------

def _qa_with_flags(fdir, flags):
    """astrometry_qa.ecsv for the _mosaic_inputs chips; `flags` maps
    (exposure, chip) -> reason for the bad ones."""
    rows = []
    for k in range(2):
        for chip in (1, 2):
            exp = f'lbcr.2013060{k}.000000'
            reason = flags.get((exp, chip), '')
            rows.append((exp, chip, 0.03, 0.02, bool(reason), reason))
    Table(rows=rows, names=['exposure', 'chip', 'ref_rms_x', 'ref_rms_y',
                            'bad', 'reason']).write(fdir / 'astrometry_qa.ecsv')


def test_astrometry_flags(tmp_path):
    from LBCgo.lbcregister import astrometry_flags
    files = _mosaic_inputs(tmp_path)
    assert astrometry_flags(files) == {}          # no QA file
    _qa_with_flags(tmp_path, {('lbcr.20130601.000000', 2): 'ref_rms,chip_rms'})
    assert astrometry_flags(files) == {files[3]: 'ref_rms,chip_rms'}


def test_swarp_leaves_out_flagged_chips(tmp_path):
    """A flagged chip is not given to SWarp; one warning names it and the
    reason; the header and the inputs table record it."""
    from LBCgo.exceptions import LBCgoWarning
    files = _mosaic_inputs(tmp_path)
    _qa_with_flags(tmp_path, {('lbcr.20130601.000000', 2): 'ref_rms'})
    with pytest.warns(LBCgoWarning,
                      match=r'1 chip.*lbcr\.20130601\.000000_2\.fits \(ref_rms\)'):
        cmd = _run_swarp(files, configfile=str(tmp_path / 'swarp.conf'))
    assert files[3] not in cmd and all(f in cmd for f in files[:3])
    mos = tmp_path / 'J1619+3342.lbcr.i.mos.fits'
    h = fits.getheader(mos)
    assert h['ASTRNEXC'] == 1 and h['ASTRNBAD'] == 1 and h['NINPUT'] == 3
    assert any('lbcr.20130601.000000_2.fits' in str(x) and 'ref_rms' in str(x)
               for x in h['HISTORY'])
    tab = Table.read(tmp_path / 'J1619+3342.lbcr.i.mos.inputs.ecsv')
    assert len(tab) == 3
    assert tab.meta['excluded'] == {'lbcr.20130601.000000_2.fits': 'ref_rms'}


def test_swarp_keep_bad_chips(tmp_path):
    import warnings
    from LBCgo.exceptions import LBCgoWarning
    files = _mosaic_inputs(tmp_path)
    _qa_with_flags(tmp_path, {('lbcr.20130601.000000', 2): 'ref_rms'})
    with warnings.catch_warnings():
        warnings.simplefilter('error', LBCgoWarning)
        cmd = _run_swarp(files, configfile=str(tmp_path / 'swarp.conf'),
                         keep_bad_chips=True)
    assert all(f in cmd for f in files)
    h = fits.getheader(tmp_path / 'J1619+3342.lbcr.i.mos.fits')
    assert h['ASTRNEXC'] == 0 and h['NINPUT'] == 4


def test_swarp_all_chips_flagged_makes_no_mosaic(tmp_path):
    from LBCgo.lbcregister import go_swarp
    from LBCgo.exceptions import LBCgoWarning
    files = _mosaic_inputs(tmp_path)
    _qa_with_flags(tmp_path, {(f'lbcr.2013060{k}.000000', c): 'ref_rms'
                              for k in range(2) for c in (1, 2)})
    with patch('shutil.which', return_value='/usr/bin/swarp'), \
         patch('LBCgo.lbcregister.Popen') as mp, \
         pytest.warns(LBCgoWarning, match='No mosaic.*all 4'):
        go_swarp(files, verbose=False, configfile=str(tmp_path / 'swarp.conf'))
    mp.assert_not_called()
    assert not list(tmp_path.glob('*.mos.*'))
    # A mosaic of an earlier run is left, and the warning says so
    (tmp_path / 'J1619+3342.lbcr.i.mos.fits').write_bytes(b'')
    with patch('shutil.which', return_value='/usr/bin/swarp'), \
         pytest.warns(LBCgoWarning, match='earlier run is left in place'):
        go_swarp(files, verbose=False, configfile=str(tmp_path / 'swarp.conf'))


def test_swarp_mixed_filters_checked_before_exclusion(tmp_path):
    """A flagged chip is still part of the same-filter check: leaving the
    odd one out must not hide a mixed input list."""
    from LBCgo.lbcregister import go_swarp
    g = write_lbc_file(tmp_path, 'a.20130600.000000_1.fits', imagetyp='object',
                       filter_name='g-SLOAN', nx=NX_SCIENCE)
    r = write_lbc_file(tmp_path, 'b.20130600.000000_1.fits', imagetyp='object',
                       filter_name='r-SLOAN', nx=NX_SCIENCE)
    Table(rows=[('a.20130600.000000', 1, True, 'ref_rms')],
          names=['exposure', 'chip', 'bad', 'reason']).write(
        tmp_path / 'astrometry_qa.ecsv')
    with patch('shutil.which', return_value='/usr/bin/swarp'), \
         pytest.raises(ValueError, match='filter'):
        go_swarp([str(g), str(r)], verbose=False)


def test_swarp_qa_file_option(tmp_path):
    """qa_file names the QA table to use (not the default name); None uses
    no QA. ASTRNEXC is written either way."""
    files = _mosaic_inputs(tmp_path)
    _qa_with_flags(tmp_path, {('lbcr.20130601.000000', 2): 'ref_rms'})
    (tmp_path / 'astrometry_qa.ecsv').rename(tmp_path / 'qa_run2.ecsv')
    _qa_with_flags(tmp_path, {('lbcr.20130600.000000', 1): 'old'})  # stale
    from LBCgo.exceptions import LBCgoWarning
    with pytest.warns(LBCgoWarning, match=r'lbcr\.20130601\.000000_2.*qa_run2'):
        cmd = _run_swarp(files, configfile=str(tmp_path / 'swarp.conf'),
                         qa_file='qa_run2.ecsv')
    assert files[3] not in cmd and files[0] in cmd
    cmd = _run_swarp(files, configfile=str(tmp_path / 'swarp.conf'),
                     qa_file=None)
    assert all(f in cmd for f in files)
    h = fits.getheader(tmp_path / 'J1619+3342.lbcr.i.mos.fits')
    assert h['ASTRNEXC'] == 0 and 'ASTRNBAD' not in h


def test_register_qa_file_for_swarp(tmp_path):
    """go_register gives go_swarp the QA of the solutions it uses: the
    joint run's qa_file; none after a legacy (per-chip) SCAMP run, whose
    stale joint QA is removed; the default for SWarp-only reruns."""
    from LBCgo.lbcregister import go_register
    fdir = tmp_path / 'J1619+3342' / 'i-SLOAN'
    fdir.mkdir(parents=True)
    _mosaic_inputs(fdir)

    def run(**kw):
        with patch('LBCgo.lbcregister.go_swarp') as sw, \
             patch('LBCgo.lbcregister.go_scamp_joint'), \
             patch('LBCgo.lbcregister.go_scamp'):
            go_register(str(fdir), lbc_chips=[1, 2], do_sextractor=False,
                        verbose=False, **kw)
        return sw.call_args[1]['qa_file']

    assert run() == 'astrometry_qa.ecsv'
    assert run(scamp_args={'qa_file': 'qa2.ecsv'}) == 'qa2.ecsv'
    assert run(do_scamp=False) == 'astrometry_qa.ecsv'
    _qa_with_flags(fdir, {('lbcr.20130601.000000', 2): 'ref_rms'})
    assert run(scamp_joint=False) is None
    assert not (fdir / 'astrometry_qa.ecsv').exists()


def test_register_passes_keep_bad_chips(tmp_path):
    from LBCgo.lbcregister import go_register
    fdir = tmp_path / 'J1619+3342' / 'i-SLOAN'
    fdir.mkdir(parents=True)
    _mosaic_inputs(fdir)
    for kw, expected in ((dict(), False), (dict(keep_bad_chips=True), True)):
        with patch('LBCgo.lbcregister.go_swarp') as sw:
            go_register(str(fdir), lbc_chips=[1, 2], do_sextractor=False,
                        do_scamp=False, verbose=False, **kw)
        assert sw.call_args[1]['keep_bad_chips'] is expected
