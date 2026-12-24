"""Where the data and the scripts are.

The environment variable BLINDDATE_DATA names the data folder (fill it with data/download.py). Every script takes its paths from here:
  DATA         that folder
  root(a)      a path given on the command line: relative to DATA, unless it is absolute. root('.') is DATA, root('rnd') the first random test
  arg()        the first command-line argument as a path in the data folder, or DATA itself if there is none
  code(name)   full path of one of the scripts in pilot/, whichever folder it is in
  WORK         working files of the figure scripts; GENERATED: scripts written by other scripts
Importing this module also lets the scripts import each other across the folders of pilot/."""
import os, sys

PILOT = os.path.dirname(os.path.abspath(__file__))
RESULTS = PILOT + '/results'
PAPER = os.path.normpath(PILOT + '/../paper')
FOLDERS = ('', 'fresh', 'tiebreak', 'eclipsing', 'limit', 'mf', 'trails', 'dss', 'figures/helpers')
for _d in FOLDERS:
    _p = os.path.normpath(os.path.join(PILOT, _d))
    if _p not in sys.path:
        sys.path.append(_p)

DATA = os.environ.get('BLINDDATE_DATA', '')
if not DATA:
    sys.exit('Set BLINDDATE_DATA to the data folder, for example:  export BLINDDATE_DATA=$HOME/blinddate-data   (data/README.md says how to fill it)')
DATA = os.path.abspath(os.path.expanduser(DATA))
if not os.path.isdir(DATA):
    sys.exit(f'BLINDDATE_DATA names a folder that does not exist: {DATA}')
WORK = DATA + '/figwork'
GENERATED = DATA + '/generated'


def root(a):
    return os.path.normpath(os.path.join(DATA, os.path.expanduser(a)))


def arg(n=1):
    return root(sys.argv[n]) if len(sys.argv) > n else DATA


def code(name):
    for d in FOLDERS:
        p = os.path.normpath(os.path.join(PILOT, d, name))
        if os.path.exists(p):
            return p
    raise FileNotFoundError(name)
