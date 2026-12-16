"""Rabi n=5: certify the first part of the range in four windows and compare with the exact counts."""
from rabi import *
r=ref['R5'];F=[S.sympify(f,locals=dict(u=u,w=w,d=d)) for f in r['F']];cuts=[-1,4.08,19.229,23.186,28.235];C=[];SL=[];t=0
for lo,hi in zip(cuts,cuts[1:]):
    for tau in (1e-4,1e-6):
        z=run(scaled(F,lo,hi,np.random.default_rng(1)),lo,hi,tau=tau,timeout=200)
        if z['ok']:break
    print(lo,hi,z['ok'] and (tau,int(z['info']['boxes']),round(z['info']['total'],1),[c['n'] for c in z['cells']],{c['tag'] for c in z['cells']}) or z['msg'],flush=True)
    if not z['ok']:raise SystemExit
    if C:assert C[-1]['n']==z['cells'][0]['n']
    C+=z['cells'];SL+=z['slabs'];t+=z['info']['total']
sp=[(Fr(q),c) for q,c in zip(r['samples'],r['counts']) if Fr(q)<=Fr(28235,1000)];ok=sum(all(list(c['n'])==k for c in C if c['lo']<=float(q)<=c['hi']) and any(c['lo']<=float(q)<=c['hi'] for c in C) for q,k in sp)
ev=[(a,b) for a,b in r['events'] if eval(a)<28.235];ch=[i for i in range(len(ev)) if r['counts'][i]!=r['counts'][i+1]]
print('samples',ok,'/',len(sp),'changing events enclosed',sum(any(s['lo']<=eval(ev[i][1]) and eval(ev[i][0])<=s['hi'] for s in SL) for i in ch),'/',len(ch),'all events',len(ev),'of',len(r['events']),'total s',round(t,1))
json.dump(dict(samples=[ok,len(sp)],events=[len(ev),len(r['events'])],total=t),open('out_r5.json','w'))
