"""Shuffled-motion control for the 32 plates of the last star-motion sample: refit() of w2score.py, unchanged, with the results kept."""
import sys,json,time
S='/private/tmp/claude-501/s/657388081850/scratchpad'; sys.path[:0]=[S+'/code']; import w2score as M
from concurrent.futures import ProcessPoolExecutor
if __name__=='__main__':
    t=time.time()
    with ProcessPoolExecutor(8) as ex: F=list(ex.map(M.refit,[(q,0) for q in M.Q])); N=list(ex.map(M.refit,[(q,1) for q in M.Q]))
    w=json.load(open(S+'/w2/wall.json')); print('largest change of the real fits from wall.json: %.5f yr'%max(abs(z['err']-w[q['plate']]['err']) for q,z in zip(M.Q,F)))
    json.dump({q['plate']:z for q,z in zip(M.Q,N)},open('/private/tmp/claude-501/s/614807069942/scratchpad/null/w2_null.json','w')); e=[abs(z['err']) for z in N if z]; print('null dated %d of %d, closest %.1f yr, farthest %.1f'%(len(e),len(N),min(e),max(e)),'%.0f s'%(time.time()-t))
