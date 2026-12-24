"""Tests of the manifest, the downloader and the scripts' paths. No network, no data folder needed.   python3 -m unittest discover data"""
import collections, contextlib, io, json, os, re, subprocess, sys, tempfile, unittest
from unittest import mock
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import content, download, sources

ROWS = list(download.manifest())


class Manifest(unittest.TestCase):
    def test_paths(self):
        self.assertEqual(len({r.path for r in ROWS}), len(ROWS))
        for r in ROWS:
            self.assertFalse(os.path.isabs(r.path) or '..' in r.path.split('/'), r.path)

    def test_hashes_and_recipes(self):
        for r in ROWS:
            if r.kind == 'link':
                self.assertFalse(os.path.isabs(r.args[0]), r.path)
                t = os.path.normpath(os.path.join(os.path.dirname(r.path), r.args[0]))
                self.assertFalse(t.startswith('..'), r.path)
                continue
            self.assertRegex(r.sha, r'^[0-9a-f]{64}$')
            if r.kind in ('fetch', 'local'):
                self.assertIn(r.recipe, sources.REMOTE if r.kind == 'fetch' else sources.LOCAL)
                self.assertEqual(bool(r.content), r.recipe in content.NORMAL, r.path)

    def test_seeds_match(self):
        s = [r for r in ROWS if r.kind == 'seed']
        for r in s:
            with open(f'{HERE}/seed/{r.path}', 'rb') as f:
                self.assertEqual(sources.sha(f.read()), r.sha, r.path)
        self.assertEqual(sum(len(f) for *_, f in os.walk(HERE + '/seed')), len(s))

    def test_local_files_have_their_parts(self):
        have = {r.path for r in ROWS}
        for r in ROWS:
            if r.kind == 'local':
                self.assertLessEqual({a for a in r.args if isinstance(a, str)}, have, r.path)


class Content(unittest.TestCase):
    def same(self, recipe, a, b, c):
        h = [content.content_sha(recipe, x) for x in (a, b, c)]
        self.assertEqual(h[0], h[1])
        self.assertNotEqual(h[0], h[2])

    def test_what_may_change(self):
        self.same('vizier', b'#Date 1\n1\ta\n2\tb\n', b'#Date 2\n2\tb\n1\ta\n', b'#Date 1\n1\ta\n2\tc\n')
        self.same('horizons', b'Wed$$SOE\n1,2\n$$EOE', b'Thu$$SOE\n1,2\n$$EOE', b'Wed$$SOE\n1,3\n$$EOE')
        self.same('plate', b'{"u":"x.jpg?X-Amz-Date=1","t":1}', b'{"u":"x.jpg?X-Amz-Date=2","t":1}', b'{"u":"y.jpg?X-Amz-Date=1","t":1}')
        self.same('lightcurve', b'["h","a","b"]', b'["h","b","a"]', b'["h","a","c"]')
        head = lambda d: b''.join(x.ljust(80) for x in (b'SIMPLE  = T', b"DATE    = '" + d + b"'", b"DATE-OBS= '1955'", b'END'))
        self.same('dssimg', head(b'2026-12-24') + b'px', head(b'2027-01-01') + b'px', head(b'2026-12-24') + b'pX')


class Download(unittest.TestCase):
    """the whole command on a small invented manifest, with invented services"""
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.d = os.path.join(self.tmp.name, 'data')
        self.asked = collections.Counter()
        self.answer = {'a': b'["h","1"]', 'b': b'["h","2"]', 'p0': b'id\n1\n', 'p1': b'id\n2\n'}
        R, sha = download.Row, sources.sha
        self.rows = [R('x/a.json', 'fetch', 9, sha(self.answer['a']), '', 'plate', ['a']), R('y/a.json', 'fetch', 9, sha(self.answer['a']), '', 'plate', ['a']),
                     R('x/b.json', 'fetch', 9, sha(self.answer['b']), '', 'plate', ['b']), R('g/p0', 'fetch', 5, sha(b'id\n1\n'), '', 'plate', ['p0']), R('g/p1', 'fetch', 5, sha(b'id\n2\n'), '', 'plate', ['p1']),
                     R('g/all', 'local', 7, sha(b'id\n1\n2\n'), '', 'join', ['g/p0', 'g/p1']), R('l/x', 'link', 0, '', '', '', ['../x']), R('out/m.json', 'made', 1, sha(b'1'), '', '', [])]

    def fake(self, name):
        self.asked[name] += 1
        if self.answer[name] is None:
            raise sources.Failed('down')
        return self.answer[name]

    def run_it(self, *a):
        with mock.patch.object(download, 'manifest', lambda sets=None: iter(self.rows)), mock.patch.dict(sources.REMOTE, plate=self.fake), mock.patch.dict(os.environ, BLINDDATE_DATA=self.d), \
                mock.patch.object(sys, 'argv', ['download.py', *a]), contextlib.redirect_stdout(io.StringIO()) as o:
            return download.main(), o.getvalue()

    def path(self, p):
        return os.path.join(self.d, p)

    def test_fetch_once_then_nothing(self):
        self.assertEqual(self.run_it()[0], 0)
        self.assertEqual(dict(self.asked), dict(a=1, b=1, p0=1, p1=1))          # one request for the two copies of a
        with open(self.path('g/all'), 'rb') as f:
            self.assertEqual(f.read(), b'id\n1\n2\n')
        self.assertTrue(os.path.exists(self.path('l/x/b.json')))
        self.assertTrue(os.path.isdir(self.path('out')))
        self.assertEqual(self.run_it()[0], 0)
        self.assertEqual(sum(self.asked.values()), 4)
        self.assertEqual(self.run_it('--check')[0], 0)

    def test_only_what_is_missing(self):
        self.run_it()
        os.remove(self.path('x/b.json'))
        self.assertEqual(self.run_it('--check')[0], 1)
        self.assertFalse(os.path.exists(self.path('x/b.json')))
        self.run_it()
        self.assertEqual(dict(self.asked), dict(a=1, b=2, p0=1, p1=1))

    def test_different_file_is_left_alone(self):
        self.run_it()
        with open(self.path('x/b.json'), 'w') as f:
            f.write('mine')
        c, o = self.run_it()
        self.assertIn('left alone', o)
        with open(self.path('x/b.json')) as f:
            self.assertEqual(f.read(), 'mine')
        self.assertEqual(self.asked['b'], 1)
        self.run_it('--replace')
        self.assertEqual(self.asked['b'], 2)
        with open(self.path('x/b.json'), 'rb') as f:
            self.assertEqual(f.read(), self.answer['b'])

    def test_changed_archive_is_kept_and_reported(self):
        self.answer['b'] = b'["h","2","3"]'
        c, o = self.run_it()
        self.assertEqual(c, 0)
        self.assertIn('1 answers have changed', o)
        self.run_it()
        self.assertEqual(self.asked['b'], 1)
        with open(self.path('downloads.tsv')) as f:
            self.assertTrue(f.read().startswith('x/b.json\t'))

    def test_failure_is_reported(self):
        self.answer['p1'] = None
        c, o = self.run_it()
        self.assertEqual(c, 1)
        self.assertIn('FAILED g/p1', o)
        self.assertIn('FAILED g/all', o)
        self.assertFalse(os.path.exists(self.path('g/p1')))


class Scripts(unittest.TestCase):
    FILES = [os.path.join(r, f) for d in ('pilot', 'paper', 'data') for r, _, fs in os.walk(f'{REPO}/{d}') for f in fs if f.endswith(('.py', '.sh'))]

    def test_no_fixed_paths(self):
        for f in self.FILES:
            if f != os.path.abspath(__file__):
                with open(f) as o:
                    self.assertIsNone(re.search(r'/private/tmp|/Users/|/home/|env/bin/python', o.read()), f)

    def test_scripts_named_in_scripts_exist(self):
        p = os.path.join(REPO, 'pilot')
        for f in self.FILES:
            with open(f) as o:
                t = o.read()
            for n in re.findall(r"bdpaths\.code\('([\w.]+)'\)", t):
                self.assertTrue(any(os.path.exists(os.path.join(p, d, n)) for d in ('', 'fresh', 'tiebreak', 'eclipsing', 'limit', 'mf', 'trails', 'dss', 'figures/helpers')), (f, n))
            for n in re.findall(r'"\$HERE"/([\w./]+\.py)', t):
                self.assertTrue(any(os.path.exists(os.path.normpath(os.path.join(b, n))) for b in (p, os.path.dirname(f))), (f, n))

    def test_paths_module(self):
        def run(code, **e):
            env = {k: v for k, v in os.environ.items() if k != 'BLINDDATE_DATA'}
            return subprocess.run([sys.executable, '-c', 'import bdpaths as b; ' + code], cwd=REPO + '/pilot', env=dict(env, **e), capture_output=True, text=True)
        r = run('')
        self.assertNotEqual(r.returncode, 0)
        self.assertIn('Set BLINDDATE_DATA', r.stderr)
        self.assertIn('does not exist', run('', BLINDDATE_DATA='/no/such/folder').stderr)
        with tempfile.TemporaryDirectory() as d:
            r = run("import json; print(json.dumps([b.DATA,b.root('.'),b.root('rnd'),b.root('/x/y'),b.code('rndmatch.py')]))", BLINDDATE_DATA=d)
            self.assertEqual(json.loads(r.stdout), [os.path.abspath(d)] * 2 + [os.path.abspath(d) + '/rnd', '/x/y', REPO + '/pilot/fresh/rndmatch.py'])


if __name__ == '__main__':
    unittest.main()
