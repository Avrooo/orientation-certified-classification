"""Build reference atlases with the author's own code and dump them as JSON."""
import sys,json,time,signal
import os; R=os.environ.get('ORIENTATION_REPO') or os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','research')
sys.path[:0]=[R+'/deps',R]
import os; os.environ['USE_JET']='1'
from v4 import *
def allcases():
    for g in ('random','duffing'):
        yield from cases(g)
    yield 'FHN',fhn
    for a,b in ((2,2),(2,3),(3,3)): yield f'P{a}{b}',(lambda a=a,b=b:pencil_build(a,b,1,1)[:5])
    for n in (1,2,3,4,5): yield f'R{n}',(lambda n=n:rabi_case(n))
out={}
for tag,fn in allcases():
    try:
        t0=time.perf_counter();F,H,U,W,P=fn();t1=time.perf_counter()
        E,ab,sp,vs,ev,rec=atlas(F,H,U,W,P);t2=time.perf_counter()
        out[tag]=dict(F=[str(S.expand(f)) for f in F],vars=[str(u),str(w),str(d)],B=H.shape[0],events=[[str(a),str(b)] for a,b in ab],samples=[str(x) for x in sp],counts=[list(map(int,v)) for v in vs],event_counts=[list(map(int,v)) for v in ev],route=[r['route'] for r in rec],build_s=t1-t0,atlas_s=t2-t1)
        print(tag,H.shape[0],len(ab),'exact',sum(r['route']=='exact' for r in rec),round(t1-t0,2),round(t2-t1,2),flush=True)
    except Exception as e: print(tag,'FAILED',type(e).__name__,str(e)[:200],flush=True)
json.dump(out,open('reference.json','w'),indent=1)
