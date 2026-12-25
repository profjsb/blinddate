"""Hash of what a downloaded file says, for the services whose answers are never twice the same byte for byte.

  vizier, dssgaia      comment lines carry the date of the request, and rows can come in another order
  horizons             the header carries the date of the request
  plate                image links are signed anew each time
  url                  JSON answers of JPL can come with their keys in another order
  dssimg               the FITS header carries the date on which the cutout was made
  queryexps, querycat, lightcurve, adql, gaia, gaiacone, join, split     rows can come in another order
The other services repeat themselves exactly; for those the content hash is empty and the plain SHA-256 is compared."""
import hashlib, json, re

_date = re.compile(rb'DATE    =.{71}', re.S)


def _lines(b):
    return b'\n'.join(sorted(x for x in b.split(b'\n') if x and x[:1] != b'#'))


def _table(b):
    return '\n'.join(sorted(json.loads(b))).encode()


def _json(b):
    return json.dumps(json.loads(b), sort_keys=True).encode() if b[:1] == b'{' else b


def _fits(b):
    i = b.find(b'END' + b' ' * 77)
    return _date.sub(b' ' * 80, b[:i]) + b[i:]


NORMAL = {
    'vizier': _lines, 'dssgaia': _lines, 'adql': _lines, 'gaia': _lines, 'join': _lines, 'split': _lines,
    'horizons': lambda b: b.split(b'$$SOE')[1].split(b'$$EOE')[0].strip(),
    'plate': lambda b: json.dumps(json.loads(re.sub(rb'\?X-Amz[^"]*', b'', b)), sort_keys=True).encode(),
    'dssimg': _fits,
    'queryexps': _table, 'lightcurve': _table, 'querycat': _table,
    'gaiacone': _table, 'url': _json,
}


def content_sha(recipe, b):
    f = NORMAL.get(recipe)
    return hashlib.sha256(f(b)).hexdigest() if f else ''
