"""Fetch the scanned logbook pages of the 10-inch Metcalf telescope that cover plates mf10104-mf11002 (Book 12, pages 30-135), unaltered, with the pages that show the moves:
the cover, page 2 (Chuquicamata, November 1925), and page 2 of Book 13 (September 1927). The scans are Harvard's, so they go to DATA/mfl/logbook, never into the
repository; only their checksums do (pilot/results/mf/logbook/SHA256SUMS). Resumable. usage: logbook.py"""
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); import bdpaths
import hashlib,subprocess,time
from concurrent.futures import ThreadPoolExecutor
O=bdpaths.DATA+'/mfl/logbook'; SUMS=bdpaths.RESULTS+'/mf/logbook/SHA256SUMS'; os.makedirs(O,exist_ok=True); URL='http://tdc-www.harvard.edu/plates/mf/logs/'; F=['mf12b_%04d.jpg'%p for p in [0,2]+list(range(30,136,2))]+['mf13b_0002.jpg']
def go(f):
    o=f'{O}/{f}'
    for k in range(5):
        if os.path.exists(o) and open(o,'rb').read(2)==b'\xff\xd8': return True
        subprocess.run(['curl','-sS','-m','90','-R','-o',o,URL+f[2:5]+'/'+f]); time.sleep(k)
    return False
with ThreadPoolExecutor(3) as ex: ok=list(ex.map(go,F))
want={l.split()[1]:l.split()[0] for l in open(SUMS)}; bad=[f for f in F if not os.path.exists(f'{O}/{f}') or hashlib.sha256(open(f'{O}/{f}','rb').read()).hexdigest()!=want[f]]
print(sum(ok),'of',len(F),'pages in',O,'; not matching the checksums:',bad)
