"""Stage 1: overscan, flat, chip extraction for NGC 891 + SA98 with LBCgo
(origin/main snapshot); no registration yet, so registration variants can be
compared on the same flattened chips."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import RAW_DIR, RAW_LIST, WORK_DIR, add_lbcgo
add_lbcgo(sys.argv)                      # optional: LBCgo checkout to test
from LBCgo import lbcproc

# Working raw directory: links to the frames listed in raw_frames.txt (the
# archive month holds frames that were not used)
raw_links = WORK_DIR / 'raw'
raw_links.mkdir(parents=True, exist_ok=True)
frames = [ln.strip() for ln in RAW_LIST.read_text().splitlines()
          if ln.strip() and not ln.startswith('#')]
stubs = []
for rel in frames:
    src = RAW_DIR / rel
    if not src.exists():
        raise FileNotFoundError(src)
    if src.stat().st_size == 0:          # Dropbox online-only placeholder
        stubs.append(rel)
    link = raw_links / Path(rel).name
    if not link.exists():
        link.symlink_to(src)
if stubs:
    raise SystemExit(f'{len(stubs)} raw frames are Dropbox online-only placeholders '
                     f'(e.g. {stubs[0]}); make {RAW_DIR} available offline first.')
BASE_DIR = WORK_DIR

print('LBCgo from', lbcproc.__file__)
lbcproc.lbcgo(raw_directory=str(raw_links),
              image_directory=str(BASE_DIR),
              do_astrometry=False, clean=False, quicklook=False)
