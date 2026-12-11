"""Register and coadd the SA98 standard-star field with LBCgo defaults
(no extended source), then make the LBCgo quick look."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import WORK_DIR as BASE_DIR, add_lbcgo
add_lbcgo(sys.argv)
from LBCgo import lbcregister as reg
from LBCgo.quicklook import make_quicklook

dirs = sorted(str(p) for p in (BASE_DIR / 'SA98').iterdir() if p.is_dir())
reg.go_register(dirs, verbose=False)
make_quicklook(str(BASE_DIR / 'SA98'), verbose=False)
