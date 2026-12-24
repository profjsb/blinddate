#!/usr/bin/env python3
"""Rebuild data/manifest/ and data/seed/ from a complete data folder. Only the maintainer needs this: run it after the project's data have changed.
usage: BLINDDATE_DATA=/path/to/data  build_manifest.py            (needs astropy, for the star limits of the sky-survey fields)

Every file is one of
  fetch   downloaded from a public archive: recipe and arguments are recorded, so that download.py can ask for it again
  local   put together by download.py from fetched files
  seed    small lists that fix which plates and positions are studied; copies are in data/seed/
  link    a link to another place in the data folder
  made    written by the scripts in pilot/; the hash is kept for comparison only
A file that looks downloaded but has no known request stops the build."""
import collections, glob, gzip, json, math, os, re, shutil, sys, urllib.parse
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sources as SRC
from content import content_sha

D = os.path.abspath(os.path.expanduser(os.environ['BLINDDATE_DATA'])) + '/'
J = lambda p: json.load(open(D + p))
ex = lambda p: os.path.exists(D + p)

# working copies, logs, previews, half-finished downloads and code: not part of the data
SKIP_TOP = {'code', 'tex', 'texcheck', 'pg', 'nwcheck', 'figtest', 'cite', 'README.md', 'requirements.txt', 'q.adql', 'generated', 'downloads.tsv'}
SKIP = re.compile(r'''(^|/)(\.DS_Store|__pycache__/.*)$|\.(log|out|err|part|new|tmp|csv2|pyc|n)$|\.csv\.s\d+_\d+$|/fine_\d_\d\.csv$
    |^dss/(probe|main/bulk)/|^dss/ext/(gsc\.txt|mast\.html|readme\.md|ukst\.txt|words\.txt)$|^bar/jk/|^bar/xp_test\.bin$|^barron/p\.pdf$
    |^web/(sb_\w+\.txt|census\.pkl|pp_\w+\.json|pick\.txt|pts\.txt)$|^dens/(q|t|m_[\w.-]+)\.txt$|^dens/(vsx_\w+\.tsv|gaia_cls\.csv)$|^show/cut/test\.txt$|^mfl/jackets/|(^|/)env$''', re.X)
SEED = re.compile(r'(^|/)(sample\d?\.json|fields\.json|tiles\.json|plates\.(json|txt)|used\.json|filt\.json|scales\.json|positions\.json|sample\.txt|list\.json|e?b?vars\.json|years\.json|flowtext\.json)$|^trail/pos/\w+\.json$')
SEED_NOT = re.compile(r'/pool2?/|^figwork/|^damon/')


def walk():
    F, L = [], {}
    for r, ds, fs in os.walk(D):
        rel = os.path.relpath(r, D) + '/' if os.path.relpath(r, D) != '.' else ''
        for n in list(ds):
            if os.path.islink(D + rel + n):
                ds.remove(n)
                if n not in ('env', 'code'):
                    L[rel + n] = os.readlink(D + rel + n)
            elif n == '__pycache__' or (not rel and n in SKIP_TOP):
                ds.remove(n)
        for n in fs:
            p = rel + n
            if SKIP.search(p) or (not rel and n in SKIP_TOP):
                continue
            if os.path.islink(D + p):
                L[p] = os.readlink(D + p)
            else:
                F.append(p)
    for p, t in L.items():
        assert not os.path.isabs(t) and os.path.exists(D + p), ('bad link', p, t)
    return sorted(F), L


def requests():
    """path -> (recipe, arguments), for everything the project asked an archive for"""
    R = {}
    M44 = J('bar/tiles.json')
    M44_T = {i: t for i, t in enumerate(M44)}
    # star tiles: 36 positions on a two-degree field
    for d in ('grid', 'g_mc00350', 'g_mc07629', 'g_mc35326'):
        for f in glob.glob(f'{D}{d}/t_*.json'):
            p, i = os.path.basename(f)[2:-5].rsplit('_', 1)
            R[f'{d}/t_{p}_{i}.json'] = ('platephot', [p, 0, 'atlas', *M44_T[int(i)]])
    for f in glob.glob(D + 'bar/tiles/*.json'):
        p, i = os.path.basename(f)[:-5].rsplit('_', 1)
        R[f'bar/tiles/{p}_{i}.json'] = ('platephot', [p, 0, 'atlas', *M44_T[int(i)]])
    for r in ('', 'mf/', 'w2/', 'rnd/', 'tb/', 'nw/'):
        for d in glob.glob(f'{D}{r}fresh/*/bar'):
            d = d[len(D):]
            if '/pool' in d or not ex(d + '/tiles.json'):
                continue
            T = J(d + '/tiles.json')
            for f in glob.glob(f'{D}{d}/tiles/*.json'):
                p, i = os.path.basename(f)[:-5].rsplit('_', 1)
                a, b = T[int(i)]
                R[f'{d}/tiles/{p}_{i}.json'] = ('platephot', [p, 0, 'atlas', a % 360 if r in ('rnd/', 'tb/', 'nw/') else a, b])
    # all detections over a plate, on a grid of 0.33 degrees
    PL = J('show/plates.json')
    SPAN = {'mc35264': (6.2, 4.8), 'i30090': (8.2, 10.2), 'rh05820': (12., 12.)}
    W = [('', p, v[0], v[1], *SPAN[p]) for p, v in PL.items()] + [(r + '/', q['plate'], q['ra'], q['dec'], q['w'], q['h']) for r in ('rnd', 'tb', 'nw') for q in J(r + '/fresh/sample.json')]
    for r, p, ra, dec, w, h in W:
        nx, ny = round(w / .33), round(h / .33)
        for j in range(ny):
            d = dec + (j - (ny - 1) / 2) * .33
            for i in range(nx):
                R[f'{r}show/{p}/{i}_{j}.json'] = ('platephot', [p, 0, 'atlas', (ra + (i - (nx - 1) / 2) * .33 / math.cos(math.radians(d))) % 360, d, 1])
    # first look at the Praesepe plates
    for f in glob.glob(D + 'web/t_*.json'):
        p, i = os.path.basename(f)[2:-5].rsplit('_', 1)
        R['web/' + os.path.basename(f)] = ('platephot', [p, 0, 'atlas', *J('web/tiles.json')[int(i)][:2]])
    for p, n, a, b in [('i30090', 'Carlova', 130.66933, 19.19856), ('i30090', 'Cyrene', 128.39571, 20.15239), ('rh05820', 'Melpomene', 122.93408, 17.20517), ('rh05820', 'Fortuna', 122.27217, 18.02847),
                       ('rh05820', 'Penelope', 127.38563, 16.57294), ('rh05820', 'Eos', 123.38475, 18.01164), ('rh05820', 'Budrosa', 123.38354, 15.98589)]:
        R[f'web/ast_{p}_{n}.json'] = ('platephot', [p, 0, 'atlas', a, b])
    for n, a, b, ref, binn in (('SUDra', 174.4858, 67.3297, 411375661671947, 162442951), ('RRGem', 110.3897, 30.8832, 407213351305259, 127843699)):
        R[f'web/cat_{n}.json'] = ('querycat', ['apass', a, b, 20])
        R[f'web/lc_{n}.json'] = ('lightcurve', ['apass', ref, binn])
    hms = lambda r: '%02d-%02d-%04.1f' % (lambda s: (s // 3600, s % 3600 // 60, s % 60))(round(r / 15 * 3600, 1))
    dms = lambda v: '%02d-%02d-%02d' % (lambda s: (s // 3600, s % 3600 // 60, s % 60))(round(v * 3600))
    for x in (l.split() for l in open(D + 'web/plates.txt')):
        if ex(f'web/id_{x[0]}.json'):
            ra, de = float(x[5]), float(x[6])
            w = 4 if x[0][:2] == 'rh' else 2.2
            wr = w / math.cos(math.radians(de))
            R[f'web/id_{x[0]}.json'] = ('url', [f'https://ssd-api.jpl.nasa.gov/sb_ident.api?sb-kind=a&mpc-code=802&obs-time={x[1]}&mag-required=true&vmag-lim=14.5&two-pass=true&suppress-first-pass=true'
                                                f'&fov-ra-lim={hms(ra - wr)},{hms(ra + wr)}&fov-dec-lim={dms(de - w)},{dms(de + w)}'])
    # lists of exposures
    R['web/exps_m44.json'] = ('queryexps', [130.1, 19.67])
    num = lambda s: float(s) if '.' in s else int(s)
    for f in glob.glob(D + 'web/e_*.json') + glob.glob(D + '*/exps/*.json'):
        a, b = os.path.basename(f)[:-5].removeprefix('e_').split('_')
        R[f[len(D):]] = ('queryexps', [num(a), num(b)] if '/web/' in f else [float(a), float(b)])
    for f in glob.glob(D + 'bar/meta/*.json'):
        R[f[len(D):]] = ('plate', [os.path.basename(f)[:-5]])
    # cutouts
    for p, n, a, b, *_ in J('show/cut/list.json'):
        R[f'show/cut/{p}_{n}.fits'] = ('cutout', [p, a, b])
        if p == 'mc35264':
            for q in ('mc36280', 'mc36225'):
                R[f'figwork/cut2/{q}_{n}.fits'] = ('cutout', [q, a, b])
    for f in glob.glob(D + 'trail/pos/*.json'):
        for q in json.load(open(f)):
            R[f"trail/cut/{q['plate']}_{q['name'].split()[0]}.fits"] = ('cutout', [q['plate'], q['ra'], q['dec']])
    # catalogue star and light curve of each variable star
    tag = lambda n: n.replace(' ', '_').replace('/', '_')
    V, E = {}, {}
    for f, S, k in [(f, V, 8) for f in sorted(glob.glob(D + 'dens/v_*.tsv'))] + [(f, E, 9) for f in sorted(glob.glob(D + 'eb/cat/*.tsv'))]:
        for l in open(f, errors='ignore'):
            x = [c.strip() for c in l.rstrip('\n').split('\t')]
            if x[0].isdigit() and len(x) > k + 1:
                S.setdefault(tag(x[1]), (float(x[k]), float(x[k + 1])))
    import csv
    for d, S in (('show/lc', V), ('rnd/show/lc', V), ('tb/show/lc', V), ('nw/show/lc', V), ('eb/lc', E)):
        for f in glob.glob(f'{D}{d}/*.cat'):
            t = os.path.basename(f)[:-4]
            R[f'{d}/{t}.cat'] = ('querycat', ['atlas', *S[t], 8])
            q = json.load(open(f))
            if ex(f'{d}/{t}.json'):
                c = min(csv.DictReader(q), key=lambda r: float(r['dra_asec'] or 9)**2 + float(r['ddec_asec'] or 9)**2 - .5 * float(r['num_matches'] or 0) / 100)
                R[f'{d}/{t}.json'] = ('lightcurve', ['atlas', int(c['ref_number']), int(c['gsc_bin_index'])])
    # asteroids
    for r in ('', 'rnd/', 'tb/', 'nw/'):
        for f in glob.glob(f'{D}{r}show/vec/*.txt'):
            n, _, t = os.path.basename(f)[:-4].partition('_')
            R[f'{r}show/vec/{n}{"_" + t if t else ""}.txt'] = ('horizons', [n, float(t)] if t else [n])
    R['dens/sbdb.json'] = ('url', ['https://ssd-api.jpl.nasa.gov/sbdb_query.api?' + urllib.parse.urlencode({'fields': 'spkid,pdes,name,epoch,e,a,i,om,w,ma,H,G', 'sb-kind': 'a', 'full-prec': 'true', 'sb-cdata': '{"AND":["H|LT|15.5"]}'})])
    # Gaia
    Q = "FROM {t}.gaia_source {j}WHERE 1=CONTAINS(POINT('ICRS',{g}ra,{g}dec),CIRCLE('ICRS',130.1,19.67,{r})) AND {g}phot_g_mean_mag<{m}"
    first = ('adql', ['source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp', Q.format(t='gaiadr4', j='', g='', r=1.5, m=15.5)])
    for d in ('web', 'grid', 'g_mc00350', 'g_mc07629', 'g_mc35326'):
        R[d + '/gaia4.csv'] = first
    R['web/gaia3.csv'] = ('adql', [first[1][0], first[1][1].replace('gaiadr4', 'gaiadr3')])
    c = lambda s, n: ','.join(s + '.' + x for x in n.split(','))
    R['bar/g4.csv'] = ('adql', [c('g', 'source_id,ra,dec,pmra,pmdec,pmra_error,pmdec_error,ra_error,dec_error,parallax,ruwe,phot_g_mean_mag,bp_rp'), Q.format(t='gaiadr4', j='AS g ', g='g.', r=1.7, m=17.5)])
    R['bar/gspc.csv'] = ('adql', [c('g', 'source_id,ra,dec,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,teff_gspphot,ag_gspphot,ruwe,parallax,radial_velocity') + ',' + c('s', 'u_jkc_mag,b_jkc_mag,v_jkc_mag,r_jkc_mag,i_jkc_mag,u_jkc_flag,b_jkc_flag'),
                                  Q.format(t='gaiadr3', j='AS g LEFT JOIN gaiadr3.synthetic_photometry_gspc AS s ON g.source_id=s.source_id ', g='g.', r=1.6, m=15.5)])
    from astropy.coordinates import SkyCoord
    for r in ('', 'rnd/', 'tb/', 'nw/'):
        for f in glob.glob(f'{D}{r}fresh/*/bar/part_4_0.csv'):
            d = os.path.dirname(f)[len(D):]
            n = d.split('/')[-2]
            ra, de = map(float, n.split('_'))
            cones = [f'{d}/cone_{i}.json' for i in range(36)]
            R[d + '/g4.csv'] = ('join', [f'{d}/part_4_{k}.csv' for k in range(4)])
            crowd = abs(SkyCoord(ra, de, unit='deg').galactic.b.deg) < 10
            if all(ex(x) for x in cones):
                T = J(d + '/tiles.json')
                top = max(float(x.split(',')[7]) for x in sum((J(q) for q in cones), []))
                for q, (a, b) in zip(cones, T):
                    R[q] = ('gaiacone', [round(a, 6), round(b, 6), .275, 16 if top < 16 else 17.5])
                for k in range(4):
                    R[f'{d}/part_4_{k}.csv'] = ('split', [k, *cones])
            else:
                cut = [0, 14, 15, 15.5, 16] if crowd else [0, 14.5, 15.5, 16.5, 17.5]
                for k in range(4):
                    R[f'{d}/part_4_{k}.csv'] = ('gaia', [ra, de, 1.55, cut[k], cut[k + 1]])
    # VizieR writes the request into every table
    for f in glob.glob(D + 'dens/v_*.tsv') + glob.glob(D + 'eb/dsct_*.tsv') + glob.glob(D + 'eb/all/*.tsv') + glob.glob(D + 'eb/cat/*.tsv') + glob.glob(D + 'gv/*.tsv') + glob.glob(D + '*/fresh/*/bar/gspc.tsv') + glob.glob(D + 'dss/ext/vi25.tsv') + glob.glob(D + 'dss/*/gaia/*.tsv'):
        t = open(f, errors='replace').read(6000)
        m = re.search(r'#INFO\s+request=\S+?\?(\S+)', t)
        if m:
            R[f[len(D):]] = ('vizier', [urllib.parse.unquote_plus(x) for x in m[1].split('&')])
    # sky survey
    for s in ('design', 'design2', 'main', 'confirm0', 'confirm1'):
        P = {k: (a, b) for k, a, b in J(f'dss/{s}/positions.json')}
        fit = {}
        for f in glob.glob(f'{D}dss/{s}/gaia/*.tsv'):
            k, p = os.path.basename(f)[:-4], f[len(D):]
            if p in R:          # position as sent to VizieR
                fit[k] = tuple(float(x) for x in next(x for x in R[p][1] if x.startswith('-c='))[3:].split())
            else:
                g = abs(SkyCoord(*P[k], unit='deg').galactic.b.deg)
                R[p] = ('dssgaia', [*P[k], 16. if g < 8 else 17. if g < 20 else 18. if g < 35 else 18.5])
        for f in glob.glob(f'{D}dss/{s}/img/*.fits'):
            k = os.path.basename(f)[:-5]
            a, b = P[k] if s[:7] != 'confirm' else fit[k]
            north = b >= 0
            if s[:7] == 'confirm':          # the survey of the flagged plate, whichever side of the equator the image is on
                h = open(f, 'rb').read(2880 * 6)
                north = b'POSSI-E' in h
            R[f[len(D):]] = ('dssimg', ['poss1_red' if north else 'phase2_gsc1', a, b])
    R['dss/ext/ukst_cat.txt'] = ('url', ['http://www.roe.ac.uk/ifa/wfau/ukstu/ukst_catalogue.lis'])
    R['dss/ext/mast_plates.csv'] = ('url', [MAST])
    R['barron/src.tar'] = ('url', ['https://arxiv.org/e-print/0805.0759'])
    return R


MAST = 'https://outerspace.stsci.edu/download/attachments/176435492/SurveyPlateListLatest.csv?version=1&modificationDate=1718908770237&api=v2'
LOOKS_FETCHED = re.compile(r'/(tiles|img|gaia|vec|lc|exps|meta|cat|all)/|\.(tsv|fits)$|^web/|^gv/|/part_4|/cone_|^dss/ext/')


def main():
    F, L = walk()
    R = requests()
    have = set(F)
    print(len(F), 'files,', len(L), 'links,', len(R), 'requests')
    row, bad = {}, []
    gone = [p for p in R if p not in have and p not in L]
    print('requested but absent:', len(gone), gone[:8])

    def one(p):
        b = open(D + p, 'rb').read()
        if p in R:
            rec, args = R[p]
            if rec == 'dssimg' and b[:6] != b'SIMPLE' or rec == 'platephot' and b[:1] != b'[':
                return None         # an error page saved in place of an answer
            return p, 'local' if rec in SRC.LOCAL else 'fetch', len(b), SRC.sha(b), content_sha(rec, b), rec, args
        if SEED.search(p) and not SEED_NOT.search(p):
            return p, 'seed', len(b), SRC.sha(b), '', '', []
        if LOOKS_FETCHED.search(p) and not re.search(r'/pool2?/|^web/(pmfit|tiles|plates)|^barron/src/|^mf/wcs/', p):
            bad.append(p)
        return p, 'made', len(b), SRC.sha(b), '', '', []
    with ThreadPoolExecutor(8) as x:
        rows = list(x.map(one, F))
    print('error pages left out:', rows.count(None))
    rows = [r for r in rows if r]
    if bad:
        print('no known request for', len(bad), 'files:', bad[:20])
        sys.exit(1)
    rows += [(p, 'link', 0, '', '', '', [t]) for p, t in L.items()]
    shutil.rmtree(HERE + '/manifest', ignore_errors=True)
    shutil.rmtree(HERE + '/seed', ignore_errors=True)
    os.makedirs(HERE + '/manifest')
    G = collections.defaultdict(list)
    for r in sorted(rows):
        s = r[0].split('/')
        G[s[0] if s[0] in ('rnd', 'tb', 'nw', 'dss', 'eb', 'fresh', 'mf', 'w2') else 'm44'].append(r)
        if r[1] == 'seed':
            os.makedirs(os.path.dirname(f'{HERE}/seed/{r[0]}'), exist_ok=True)
            shutil.copyfile(D + r[0], f'{HERE}/seed/{r[0]}')
    for g, v in sorted(G.items()):
        t = 'path\tkind\tsize\tsha256\tcontent_sha256\trecipe\targuments\n' + ''.join('\t'.join((p, k, str(n), h, c, rec, json.dumps(a, separators=(',', ':')) if a else '')) + '\n' for p, k, n, h, c, rec, a in v)
        with open(f'{HERE}/manifest/{g}.tsv.gz', 'wb') as o, gzip.GzipFile('', 'wb', 9, o, 0) as z:          # no name or time inside, so that the same data give the same file
            z.write(t.encode())
        c = collections.Counter(r[1] for r in v)
        print(g, dict(c), '%.2f GB to fetch' % (sum(r[2] for r in v if r[1] == 'fetch') / 1e9))


if __name__ == '__main__':
    main()
