"""How finely must the coefficient set be split before a root search at ONE parameter succeeds?"""
from t1 import *
import slabpy,json,copy
A='1/100';out={}
def need(name,m,l,kmax):
    names=list(m.unc);d=len(names);stack=[tuple((m.unc[s][0],m.unc[s][1]) for s in names)];n=f=0;ans=set();t0=time.perf_counter();D=0;full=[b-a for a,b in stack[0]]
    while stack:
        B=stack.pop();q=copy.copy(m);q.unc=dict(zip(names,B));z=run(q,l,l+1e-9,mode=2,extra=.6,timeout=60);n+=1
        c=[x for x in z.get('cells',[]) if x['lo']<=l<=x['hi']] if z['ok'] else []
        if c:ans.add(c[0]['n']);D=max(D,round(max(fu/float(b-a) for fu,(a,b) in zip(full,B))) if False else D);f+=1;continue
        w=[float((b-a)/fu) for (a,b),fu in zip(B,full)];i=w.index(max(w))
        if w[i]<1/kmax:return print(name,l,'not reached at split',kmax,'runs',n)
        a,b=B[i];mid=(a+b)/2;stack+=[B[:i]+((a,mid),)+B[i+1:],B[:i]+((mid,b),)+B[i+1:]]
    out[name]=dict(lam=l,pieces=f,runs=n,time=time.perf_counter()-t0,n=[list(a) for a in ans]);print(name,'lambda',l,'succeeds with',f,'adaptive pieces,',n,'runs, count',ans,flush=True)
for rho in ('1/200',):
    m=cstr(B=22,beta=3,rho=rho,thmax=R(26,5));need(f'reactor {rho} unstable range',m,.12,64);need(f'reactor {rho} ignited range',m,.19,64)
#need('arch3 upright unstable',arch(3,uniform=True,k=A,e2=A),10.7,256)
json.dump(out,open('out_gapfair.json','w'))
