from exact import *
from rabi import scaled
import numpy as np
A=dict(sys=0,counts=0,match=0,ev=0,chg=0,chg_enc=0,slabs=0,recount=0)
for k,r in ref.items():
    if k=='R5':continue
    sp=[Fr(q) for q in r['samples']];lo,hi=float(sp[0]),float(sp[-1]);m=model(k) if k!='R4' else scaled(model(k).F,lo,hi,np.random.default_rng(1))
    for tau in (1e-3,1e-4,1e-5,1e-6):
        z=run(m,lo,hi,tau=tau,timeout=100)
        if not z['ok']:continue
        ok=sum(len(h)==1 and list(h[0]['n'])==c for q,c in zip(sp,r['counts']) for h in [[e for e in z['cells'] if e['lo']<=float(q)<=e['hi']]])
        enc=[sum(s['lo']<=eval(b) and eval(a)<=s['hi'] for s in z['slabs'])==1 for a,b in r['events']];ch=[a!=b for a,b in zip(r['counts'],r['counts'][1:])]
        if ok==len(sp) and all(e for e,c in zip(enc,ch) if c):break
    A['sys']+=1;A['counts']+=len(sp);A['match']+=ok;A['ev']+=len(ch);A['chg']+=sum(ch);A['chg_enc']+=sum(e and c for e,c in zip(enc,ch));A['slabs']+=len(z['slabs']);A['recount']+=sum(c['tag']=='agree' for c in z['cells'])
    if k=='R4':json.dump(dict(case='R4',counts=len(sp),match=ok,boxes=int(z['info']['boxes']),t=z['info']['total']),open('out_r4.json','w'))
    if k in('R4','P33','R3','Q13'):print(k,tau,z['info'],flush=True)
print(A)
