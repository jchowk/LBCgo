"""Test: does rejecting saturated sources (LBCgo mask bit 1, via SCAMP
IMAFLAGS_MASK) remove the inflated I-band SCAMP y rms?  Re-uses the 'def'
SExtractor catalogs (they carry IMAFLAGS_ISO from the mask sidecar)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import WORK_DIR as BASE_DIR, WORK_OBJ, add_lbcgo
_args = add_lbcgo(sys.argv)
from LBCgo import lbcregister as reg

OBJ = WORK_OBJ
conf = Path(__file__).resolve().parent / 'conf' / 'scamp.lbc.imaflags.conf'
for flt in _args or ['I-BESSEL']:
    src, wd = OBJ / f'{flt}.def', OBJ / f'{flt}.sat'
    wd.mkdir(exist_ok=True)
    for p in src.glob('*_[1-4].*'):
        if p.suffix in ('.fits', '.cat') and not (wd / p.name).exists():
            (wd / p.name).symlink_to(p.resolve() if p.suffix == '.cat' else p.readlink())
    chips = sorted(str(p) for p in wd.glob('*_[1-4].fits'))
    reg.go_scamp_joint(chips, configfile=str(conf), refcat_cache_dir=str(OBJ), verbose=False)
