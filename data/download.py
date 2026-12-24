#!/usr/bin/env python3
"""Fill the folder named by BLINDDATE_DATA with the project's raw data, fetching only what is not there yet.

  export BLINDDATE_DATA=/path/to/data
  python3 data/download.py                      everything (about 6 GB, 80,000 files, several hours)
  python3 data/download.py eb fresh             only these sets (see --list)
  python3 data/download.py --only 'show/cut/*'  only files whose path matches the pattern
  python3 data/download.py --check              say what is there, missing or different; fetch and write nothing

Every file is compared with the SHA-256 in data/manifest/. Files that are there are never fetched again and never overwritten, unless --replace is given.
Stop it at any time; the next run goes on from there. Needs Python 3.9+ and curl, no packages."""
import argparse, collections, datetime, fnmatch, glob, gzip, json, os, shutil, sys, threading, time
from concurrent.futures import ThreadPoolExecutor, as_completed
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sources as SRC
from content import content_sha

Row = collections.namedtuple('Row', 'path kind size sha content recipe args')
SETS = {'m44': 'Praesepe plates of Barron et al., the three example plates, variable-star and asteroid catalogues, figures',
        'fresh': 'first fifty and thirty plates away from Praesepe', 'mf': 'the 10-inch MF telescope test', 'w2': '32 plates for the camera-distortion test',
        'rnd': 'first random test', 'tb': 'second random test', 'nw': 'third random test', 'eb': 'eclipsing binaries', 'dss': 'first-generation Digitized Sky Survey'}


def manifest(sets=None):
    for f in sorted(glob.glob(HERE + '/manifest/*.tsv.gz')):
        s = os.path.basename(f)[:-7]
        if sets and s not in sets:
            continue
        with gzip.open(f, 'rt') as z:
            next(z)
            for l in z:
                p, k, n, h, c, r, a = l.rstrip('\n').split('\t')
                yield Row(p, k, int(n), h, c, r, json.loads(a) if a else [])


class Folder:
    def __init__(self, root):
        self.root = root
        self.log = os.path.join(root, 'downloads.tsv')          # answers that have changed since the project fetched them
        self.lock = threading.Lock()
        self.known = {}
        if os.path.exists(self.log):
            with open(self.log) as o:
                for l in o:
                    p, h, *_ = l.rstrip('\n').split('\t')
                    self.known[p] = h

    def full(self, p):
        return os.path.join(self.root, p)

    def read(self, p):
        with open(self.full(p), 'rb') as f:
            return f.read()

    def state(self, r):
        """ok, newer (fetched here, and the archive's answer had changed), differs or missing"""
        f = self.full(r.path)
        if r.kind == 'link':
            return 'ok' if os.path.lexists(f) else 'missing'
        if not os.path.isfile(f):
            return 'missing'
        if r.content or os.path.getsize(f) == r.size or r.path in self.known:
            b = self.read(r.path)
            h = SRC.sha(b)
            if h == r.sha:
                return 'ok'
            try:
                if r.content and content_sha(r.recipe, b) == r.content:
                    return 'ok'
            except (ValueError, IndexError, KeyError):
                pass
            if self.known.get(r.path) == h:
                return 'newer'
        return 'differs'

    def write(self, r, b):
        f = self.full(r.path)
        os.makedirs(os.path.dirname(f), exist_ok=True)
        with open(f + '.part', 'wb') as o:
            o.write(b)
        os.replace(f + '.part', f)
        h = SRC.sha(b)
        if h == r.sha or r.content and content_sha(r.recipe, b) == r.content:
            return 'ok'
        with self.lock:
            self.known[r.path] = h
            with open(self.log, 'a') as o:
                o.write(f'{r.path}\t{h}\t{datetime.date.today()}\n')
        return 'newer'


def survey(D, rows):
    with ThreadPoolExecutor(8) as x:
        return dict(zip((r.path for r in rows), x.map(D.state, rows)))


def table(rows, S):
    T = collections.defaultdict(collections.Counter)
    for r in rows:
        T[r.kind][S[r.path]] += 1
    print(f"{'':8}{'there':>9}{'newer':>9}{'differs':>9}{'missing':>9}")
    for k in ('fetch', 'local', 'seed', 'link', 'made'):
        if k in T:
            print(f"{k:8}" + ''.join(f'{T[k][s]:9,}' for s in ('ok', 'newer', 'differs', 'missing')))


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('sets', nargs='*', metavar='set', help='; '.join(f'{k}: {v}' for k, v in SETS.items()))
    a.add_argument('--only', action='append', metavar='PATTERN', help='only paths that match (may be repeated)')
    a.add_argument('--check', action='store_true', help='report only')
    a.add_argument('--made', action='store_true', help='with --check: compare the files written by the analysis scripts too')
    a.add_argument('--replace', action='store_true', help='fetch files again that differ from the manifest')
    a.add_argument('--limit', type=int, metavar='N', help='fetch at most N files')
    a.add_argument('--list', action='store_true', help='list the sets')
    o = a.parse_args()
    if o.list:
        for k, v in SETS.items():
            n = [r.size for r in manifest([k]) if r.kind == 'fetch']
            print(f'{k:6} {len(n):7,} files {sum(n) / 1e9:6.2f} GB   {v}')
        return 0
    if set(o.sets) - set(SETS):
        a.error('no such set: ' + ', '.join(sorted(set(o.sets) - set(SETS))))
    root = os.environ.get('BLINDDATE_DATA')
    if not root:
        a.error('set BLINDDATE_DATA to the folder that holds, or shall hold, the data')
    root = os.path.abspath(os.path.expanduser(root))
    if not shutil.which('curl'):
        a.error('curl is needed')
    if not o.check:
        os.makedirs(root, exist_ok=True)
    D = Folder(root)
    rows = [r for r in manifest(o.sets) if (r.kind != 'made' or o.made) and (not o.only or any(fnmatch.fnmatch(r.path, p) for p in o.only))]
    print(f'{root}: looking at {len(rows):,} files', flush=True)
    S = survey(D, rows)
    if o.check:
        table(rows, S)
        for r in [r for r in rows if S[r.path] == 'differs' and r.kind != 'made'][:20]:
            print('differs:', r.path)
        return int(any(S[r.path] in ('missing', 'differs') for r in rows if r.kind != 'made'))
    want = ('missing', 'differs') if o.replace else ('missing',)

    for r in rows:
        if S[r.path] not in want:
            continue
        if r.kind == 'link':
            os.makedirs(os.path.dirname(D.full(r.path)), exist_ok=True)
            os.symlink(r.args[0], D.full(r.path))
            S[r.path] = 'ok'
        elif r.kind == 'seed':
            with open(f'{HERE}/seed/{r.path}', 'rb') as f:
                S[r.path] = D.write(r, f.read())

    # the scripts expect the folders they write to
    if not o.only and o.limit is None:
        for f in {os.path.dirname(r.path) for r in manifest(o.sets) if r.kind == 'made'}:
            os.makedirs(D.full(f), exist_ok=True)

    # some files are the same table under two names: fetch it once
    twin, first, again = {}, [], []
    for r in rows:
        if r.kind == 'fetch' and S[r.path] in ('ok', 'newer'):
            twin.setdefault((r.sha, r.recipe, str(r.args)), r.path)
    todo = [r for r in rows if r.kind == 'fetch' and S[r.path] in want]
    for r in todo:
        k = (r.sha, r.recipe, str(r.args))
        if k in twin:
            again.append((r, twin[k]))
        else:
            twin[k] = r.path
            first.append(r)
    if o.limit is not None:
        first, again = first[:o.limit], []
    failed = []
    if first:
        print(f'to fetch: {len(first):,} files, {sum(r.size for r in first) / 1e9:.2f} GB', flush=True)
    t0, n, size, said = time.time(), 0, 0, time.time()

    def get(r):
        b = SRC.REMOTE[r.recipe](*r.args)
        return D.write(r, b), len(b)
    # one queue per service, so that a slow one does not hold up the others
    Q = collections.defaultdict(list)
    for r in first:
        Q[r.recipe].append(r)
    X = {k: ThreadPoolExecutor(8) for k in Q}
    F = {X[k].submit(get, r): r for k, v in Q.items() for r in v}
    try:
        for f in as_completed(F):
            r, n = F[f], n + 1
            try:
                S[r.path], z = f.result()
                size += z
            except SRC.Failed as e:
                failed.append((r.path, str(e)))
            if time.time() - said > 15 or n == len(F):
                said = time.time()
                print(f'{n:7,} of {len(F):,}   {size / 1e6:8.0f} MB   {said - t0:6.0f} s   failed {len(failed)}', flush=True)
    except KeyboardInterrupt:
        for f in F:
            f.cancel()
        print('stopped; run it again to go on')
        return 130
    for r, p in again:
        if S.get(p) in ('ok', 'newer') and os.path.isfile(D.full(p)):
            S[r.path] = D.write(r, D.read(p))
        else:
            failed.append((r.path, 'its twin is missing: ' + p))
    for kind in ('split', 'join'):
        for r in rows:
            if r.recipe == kind and S[r.path] in want:
                try:
                    S[r.path] = D.write(r, SRC.LOCAL[kind](D.read, *r.args))
                except OSError as e:
                    failed.append((r.path, f'needs {os.path.relpath(e.filename or "?", root)}'))
    table(rows, S)
    new = sum(s == 'newer' for s in S.values())
    if new:
        print(f'{new} answers have changed at the archive since the project fetched them; they are listed in downloads.tsv')
    for p, e in failed[:20]:
        print('FAILED', p, e)
    if len(failed) > 20:
        print('... and', len(failed) - 20, 'more')
    if any(s == 'differs' for s in S.values()):
        print('files that differ were left alone; --replace fetches them again')
    return int(bool(failed))


if __name__ == '__main__':
    sys.exit(main())
