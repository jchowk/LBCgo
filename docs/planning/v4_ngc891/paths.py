"""Locations used by the NGC 891 reduction scripts.

Layout of the project directory (BASE_DIR = the parent of scripts/):
  BASE_DIR/                  final coadds NGC891.<cam>.<filter>.<def|ext_bigmesh>.mos.*,
                             REDUCTION_NOTES.md, 00README.md
  BASE_DIR/qa/               QA tables and figures; qa/photcal/ zero points,
                             qa/photcal/cache/ reference and photometry catalogues
  BASE_DIR/scripts/          these scripts; raw_frames.txt lists the raw frames used
  WORK_DIR                   working tree a full re-run regenerates (raw links, chips,
                             registration variants, all coadds); default BASE_DIR/reduction,
                             override with the environment variable NGC891_WORK
  RAW_DIR                    raw LBT archive frames; default <LBT>/Raw/2014.11 relative to
                             BASE_DIR = <LBT>/FinalImages/NGC891, override with NGC891_RAW
"""
import os
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent
BASE_DIR = SCRIPTS.parent
QA_DIR = BASE_DIR / 'qa'
PHOTCAL_DIR = QA_DIR / 'photcal'
PHOTCAL_CACHE = PHOTCAL_DIR / 'cache'
FINAL_DIR = BASE_DIR                                   # the adopted coadds
RAW_DIR = Path(os.environ.get('NGC891_RAW', BASE_DIR.parents[1] / 'Raw' / '2014.11'))
WORK_DIR = Path(os.environ.get('NGC891_WORK', BASE_DIR / 'reduction'))
WORK_OBJ = WORK_DIR / 'NGC891'                         # per-filter chips and variants
WORK_MOS = WORK_OBJ / 'mosaics'                        # all coadd variants of a re-run
RAW_LIST = SCRIPTS / 'raw_frames.txt'


def add_lbcgo(argv):
    """Put the LBCgo checkout given as the first argument (if any) first on
    sys.path; return the remaining arguments."""
    import sys
    if len(argv) > 1 and Path(argv[1]).is_dir() and (Path(argv[1]) / 'LBCgo').is_dir():
        sys.path.insert(0, str(Path(argv[1]).resolve()))
        return argv[2:]
    return argv[1:]
