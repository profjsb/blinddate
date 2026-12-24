"""How each downloaded file is requested and checked. One function per kind of request ("recipe"); the manifest names the recipe and its arguments for every file.

A recipe returns the bytes to store. It raises Failed if the service gave no usable answer after several tries.
Needs only Python 3.9+ and curl."""
import base64, csv, gzip, hashlib, io, json, math, random, re, subprocess, threading, time, urllib.parse

DASCH = 'https://api.starglass.cfa.harvard.edu/public/'
VIZIER = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'
HORIZONS = 'https://ssd.jpl.nasa.gov/api/horizons.api?'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
DSS = 'https://archive.stsci.edu/cgi-bin/dss_search?'
STSCI = 'https://gsss.stsci.edu/webservices/vo/CatalogSearch.aspx?'

# requests at once, per service: about what the project used without being throttled
LIMIT = {'api.starglass.cfa.harvard.edu': 7, 'vizier.cfa.harvard.edu': 4, 'ssd.jpl.nasa.gov': 2, 'ssd-api.jpl.nasa.gov': 1,
         'gea.esac.esa.int': 2, 'archive.stsci.edu': 6, 'gsss.stsci.edu': 6}
_GATE = {h: threading.Semaphore(n) for h, n in LIMIT.items()}
_OTHER = threading.Semaphore(2)

# the 13 columns kept of the detections that cover a whole plate
KEEP = 'x_image,y_image,ra_deg,dec_deg,ref_number,magcal_magdep,mag_iso,ellipticity,theta_j2000,fwhm_pix,aflags,bflags,limiting_mag_local'.split(',')
# Horizons: heliocentric states every ten years, 1880-1990
EPOCHS = [round(2451545 + (y - 2000) * 365.25) + .5 for y in range(1880, 2000, 10)]
STAR = 'source_id,ra,dec,pmra,pmdec,parallax,ruwe,phot_g_mean_mag,bp_rp'


class Failed(Exception):
    pass


def curl(url, timeout, data=None, js=None):
    """one request; returns the body, or raises Failed with the reason"""
    a = ['curl', '-sS', '-L', '-m', str(timeout), '-w', '\n%{http_code}']
    if js is not None:
        a += ['-X', 'POST', '-H', 'content-type: application/json', '-d', json.dumps(js)]
    for k, v in (data or {}).items():
        a += ['--data-urlencode', f'{k}={v}']
    with _GATE.get(urllib.parse.urlsplit(url).hostname, _OTHER):
        r = subprocess.run(a + [url], capture_output=True)
    body, _, code = r.stdout.rpartition(b'\n')
    if r.returncode:
        raise Failed(r.stderr.decode(errors='replace').strip()[:160] or f'curl exit {r.returncode}')
    if code != b'200':
        raise Failed(f'HTTP {code.decode()}: ' + body[:120].decode(errors='replace'))
    return body


def tries(f, n=6, wait=2.):
    """call f until it returns; pause longer after each failure"""
    err = None
    for k in range(n):
        try:
            return f()
        except (Failed, ValueError, KeyError, IndexError, OSError) as e:
            err = e
            if k < n - 1:
                time.sleep(wait * (1 + 2 * k) * (.7 + .6 * random.random()))
    raise Failed(f'{type(err).__name__}: {err}')


def _list(b):
    """a DASCH answer: a JSON list of CSV lines, the header first"""
    d = json.loads(b)
    if not isinstance(d, list) or not d:
        raise Failed('not a table: ' + str(d)[:120])
    return b


# --- DASCH ---------------------------------------------------------------------------------------------------------
def platephot(plate, sol, refcat, ra, dec, trim=0):
    b = tries(lambda: _list(curl(DASCH + 'dasch/dr7/platephot', 60, js=dict(plate_id=plate, solution_number=sol, refcat=refcat, center_ra_deg=ra, center_dec_deg=dec))), 7)
    return json.dumps([[x[c] for c in KEEP] for x in csv.DictReader(json.loads(b))]).encode() if trim else b


def queryexps(ra, dec):
    return tries(lambda: _list(curl(DASCH + 'dasch/dr7/queryexps', 120, js=dict(ra_deg=ra, dec_deg=dec))))


def querycat(refcat, ra, dec, radius):
    return tries(lambda: _list(curl(DASCH + 'dasch/dr7/querycat', 60, js=dict(refcat=refcat, ra_deg=ra, dec_deg=dec, radius_arcsec=radius))), 7)


def lightcurve(refcat, ref, binn):
    return tries(lambda: _list(curl(DASCH + 'dasch/dr7/lightcurve', 90, js=dict(refcat=refcat, ref_number=ref, gsc_bin_index=binn))), 7)


def plate(p):
    def f():
        b = curl(DASCH + 'plates/p/' + p, 40)
        json.loads(b)['telescope']
        return b
    return tries(f)


def cutout(p, ra, dec):
    def f():
        b = gzip.decompress(base64.b64decode(json.loads(curl(DASCH + 'dasch/dr7/cutout', 60, js=dict(plate_id=p, solution_number=0, center_ra_deg=ra, center_dec_deg=dec)))))
        if b[:6] != b'SIMPLE':
            raise Failed('not a FITS file')
        return b
    return tries(f)


# --- VizieR --------------------------------------------------------------------------------------------------------
def vizier(*query):
    """arguments: 'name=value' strings of an asu-tsv request"""
    q = '&'.join('='.join(urllib.parse.quote(x) for x in s.split('=', 1)) for s in query)

    def f():
        b = curl(VIZIER + q, 240)
        if not b.startswith(b'#') or b'\n#INFO' not in b or not b.endswith(b'\n'):
            raise Failed('no table: ' + b[:100].decode(errors='replace'))
        return b
    return tries(f)


# --- JPL -----------------------------------------------------------------------------------------------------------
def horizons(number, *epochs):
    """heliocentric state vectors of one numbered asteroid; without epochs, every ten years from 1880 to 1990"""
    E = epochs or EPOCHS
    q = dict(format='text', COMMAND=f"'{number};'", OBJ_DATA="'NO'", EPHEM_TYPE="'VECTORS'", CENTER="'500@10'", REF_PLANE="'FRAME'", OUT_UNITS="'AU-D'",
             VEC_TABLE="'2'", CSV_FORMAT="'YES'", TLIST="'" + ' '.join('%.1f' % e for e in E) + "'")

    def f():
        b = curl(HORIZONS + urllib.parse.urlencode(q), 60)
        if b.split(b'$$SOE')[1].split(b'$$EOE')[0].strip().count(b'\n') != len(E) - 1:
            raise Failed('wrong number of epochs')
        return b
    return tries(f, 8)


def url(u):
    """a plain address"""
    def f():
        b = curl(u, 240)
        if not b:
            raise Failed('empty answer')
        return b
    return tries(f, 4)


# --- Gaia, ESA archive ---------------------------------------------------------------------------------------------
def _tap(q):
    b = curl(GAIA, 100, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', MAXREC='500000', QUERY=q))
    return b.decode().strip().split('\n')


def adql(select, where, n=5):
    """rows are compared with a COUNT(*) of the same selection, so a list that was cut short is caught"""
    def f():
        c = _tap('SELECT COUNT(*) AS n ' + where)
        r = _tap('SELECT ' + select + ' ' + where)
        if len(c) != 2 or len(r) - 1 != int(c[1]):
            raise Failed(f'{len(r) - 1} rows, expected {c[-1][:80]}')
        return r
    return ('\n'.join(tries(f, n, 4.)) + '\n').encode()


def gaia(ra, dec, rad, g0, g1, depth=0):
    """Gaia DR4 stars in a cone between two G magnitudes; if the archive cannot deliver the slice, it is cut in two"""
    where = (f"FROM gaiadr4.gaia_source AS g WHERE 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra},{dec},{rad}))"
             f" AND g.phot_g_mean_mag>={g0} AND g.phot_g_mean_mag<{g1}")
    try:
        return adql(','.join('g.' + c for c in STAR.split(',')), where, 3)
    except Failed:
        if depth == 4:
            raise
    m = round((max(g0, g1 - 3) + g1) / 2, 4)
    return gaia(ra, dec, rad, g0, m, depth + 1) + gaia(ra, dec, rad, m, g1, depth + 1).split(b'\n', 1)[1]


def gaiacone(ra, dec, rad, g1):
    """one of the 36 small cones that cover a crowded field, stored as a JSON list of CSV rows"""
    return json.dumps(gaia(ra, dec, rad, 0, g1).decode().strip().split('\n')[1:]).encode()


# --- Digitized Sky Survey and STScI --------------------------------------------------------------------------------
def dssimg(survey, ra, dec, size=30):
    def f():
        b = curl(DSS + urllib.parse.urlencode(dict(v=survey, r=ra, d=dec, e='J2000', h=size, w=size, f='fits', c='none', fov='NONE', v3='')), 120)
        if b[:6] != b'SIMPLE':
            raise Failed('no image: ' + re.sub(rb'<[^>]+>|\s+', b' ', b)[:100].decode(errors='replace'))
        return b
    return tries(f, 5)


def dssgaia(ra, dec, mx, half=16.5):
    """Gaia DR3 stars from STScI's cone service, cut to a box; the service states its count, so a short list is caught"""
    def f():
        q = dict(RA=ra, DEC=dec, SR='%.4f' % (half * 2**.5 / 60 + .002), CAT='GAIADR3', FORMAT='CSV', MAGRANGE=f'0,{mx}')
        L = curl(STSCI + urllib.parse.urlencode(q, safe=','), 120).decode().split('\n', 1)
        R = [{c: (v or '').strip() for c, v in r.items() if c} for r in csv.DictReader(io.StringIO(L[1]))]
        if len(R) != int(L[0].split(':')[1]) or not R:
            raise Failed(f'{len(R)} rows, header says {L[0][:60]}')
        return R
    o = []
    b = math.radians(dec)
    for r in tries(f, 5):
        g = r['phot_g_mean_mag']
        if not g or float(g) >= mx:
            continue
        a, d = math.radians((float(r['ra']) - ra + 180) % 360 - 180), math.radians(float(r['dec']))
        c = math.sin(b) * math.sin(d) + math.cos(b) * math.cos(d) * math.cos(a)
        x = math.degrees(math.cos(d) * math.sin(a) / c) * 60
        y = math.degrees((math.cos(b) * math.sin(d) - math.sin(b) * math.cos(d) * math.cos(a)) / c) * 60
        if abs(x) <= half and abs(y) <= half:
            o.append('\t'.join((r['source_id'], r['ra'], r['dec'], r['pmra'], r['pmdec'], r['ruwe'], g, r['bp_rp'])) + '\n')
    return ('# STScI GAIADR3 cone, cut to the same box\n\nSource\tRA_ICRS\tDE_ICRS\tpmRA\tpmDE\tRUWE\tGmag\tBP-RP\n' + ''.join(o) + '\n').encode()


# --- files put together here from files above ----------------------------------------------------------------------
def join(read, *parts):
    """CSV files one after the other, with one header"""
    L = []
    for k, p in enumerate(parts):
        t = read(p).decode().strip().split('\n')
        L += t if k == 0 else t[1:]
    return ('\n'.join(L) + '\n').encode()


def split(read, k, *cones):
    """every fourth star of the cones of a crowded field, starting at k, each star once"""
    L = list(dict.fromkeys(x for c in cones for x in json.loads(read(c))))
    return ('\n'.join([STAR] + L[k::4]) + '\n').encode()


REMOTE = {f.__name__: f for f in (platephot, queryexps, querycat, lightcurve, plate, cutout, vizier, horizons, url, adql, gaia, gaiacone, dssimg, dssgaia)}
LOCAL = {f.__name__: f for f in (join, split)}


def sha(b):
    return hashlib.sha256(b).hexdigest()
