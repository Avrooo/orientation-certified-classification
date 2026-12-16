import json,sys,statistics as st
from slabpy import *
u,w,d=S.symbols('u w d')
ref=json.load(open(HERE+'/reference.json'))
def model(k):return Model([S.sympify(f,locals=dict(u=u,w=w,d=d)) for f in ref[k]['F']],[u,w],d,g=[u,w])
if __name__=='__main__':
    tot=[0]*6;rows=[]
    for k,r in ref.items():
        if k in('R4','R5'):continue
        m=model(k);sp=[Fr(q) for q in r['samples']]
        for tau in (1e-3,1e-4,1e-5):
            z=run(m,float(sp[0]),float(sp[-1]),tau=tau,timeout=100)
            if z['ok'] and len(z['cells'])==len(sp):break
        if not z['ok']:print(k,z['msg']);continue
        ok=0
        for q,c in zip(sp,r['counts']):
            h=[e for e in z['cells'] if e['lo']<=float(q)<=e['hi']];ok+=len(h)==1 and list(h[0]['n'])==c
        ev=sum(sum(s['lo']<=eval(b) and eval(a)<=s['hi'] for s in z['slabs'])==1 for a,b in r['events']);ag=sum(e['tag']=='agree' for e in z['cells'])
        t=st.median([z['info']['total']]+[run(m,float(sp[0]),float(sp[-1]),tau=tau,check=False)['info']['total'] for _ in range(4)])
        rows.append(dict(case=k,tau=tau,counts=len(sp),match=ok,events=len(r['events']),enclosed=ev,agree=ag,gaps=len(z['cells'])-1,exact=r['route'].count('exact'),clusters=int(z['info']['clusters']),boxes=int(z['info']['boxes']),t=t))
        print(*rows[-1].values(),flush=True)
    print('TOTAL',len(rows),{q:sum(r[q] for r in rows) for q in('counts','match','events','enclosed','agree','gaps','exact','clusters')})
    json.dump(rows,open(HERE+'/out_exact.json','w'))
