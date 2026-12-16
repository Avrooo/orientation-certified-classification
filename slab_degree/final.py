"""Final certified results, tightness against sampled event spreads, independent random checks -> out_final.json"""
from t1 import *
import json,sys
rng=np.random.default_rng(20261216);out={}
# events changing counts in the exact atlases
from exact import ref
ch=tot=0
for k,r in ref.items():
    if k in('R4','R5'):continue
    tot+=len(r['events']);ch+=sum(a!=b for a,b in zip(r['counts'],r['counts'][1:]))
print('exact atlases: events',tot,'changing a count',ch)
def check(z,refn,draw,n):
    bad=t=0
    for _ in range(n):
        kw=draw()
        for c in z['cells']:
            l=rng.uniform(c['lo'],c['hi']);t+=1;bad+=tuple(refn(l,**kw))!=tuple(c['n'])
    return t,bad
U=lambda v,r:float(v)*(1+float(Fr(r))*(rng.uniform(-1,1) if rng.random()<.5 else rng.choice([-1,1])))
def spread(refn,draw,lo,hi,seq,n):
    """sampled range of each transition: first parameter where the count vector changes, over random coefficients"""
    E=[]
    for _ in range(n):
        kw=draw();g=np.linspace(lo,hi,160);v=[tuple(refn(l,**kw)) for l in g];ev=[]
        for a,b,x,y in zip(g,g[1:],v,v[1:]):
            if x!=y:
                for _ in range(22):
                    m=(a+b)/2
                    if tuple(refn(m,**kw))==x:a=m
                    else:b=m
                ev.append((a+b)/2)
        E.append(ev)
    L=max(set(map(len,E)),key=list(map(len,E)).count);E=np.array([e for e in E if len(e)==L]);return np.c_[E.min(0),E.max(0)].tolist()
def put(name,z,refn,draw,n):
    t,b=check(z,refn,draw,n);f=z.get('frac') or frac(z);c_={k:z.get(k) for k in('runs','failed','mesh','rootboxes')};out[name]=dict(**c_,names=z['names'],cells=[(c['lo'],c['hi'],c['n']) for c in z['cells']],frac=f,time=z.get('total') or z['info']['total'],boxes=z.get('boxes') or z['info']['boxes'],pieces=z.get('pieces',1),checks=t,bad=b)
    print(name,'frac',round(f,4),'t',round(out[name]['time'],2),'boxes',int(out[name]['boxes']),'checks',t,'bad',b);print('    ',[(f"{c['lo']:.5g}",f"{c['hi']:.5g}")+tuple(c['n']) for c in z['cells']],flush=True)
T=(1e-2,3e-3,1e-3,3e-4)
for a,an in ((dict(m=2),'arch2'),(dict(m=3,uniform=True),'arch3')):
    rf=lambda l,**kw:arch_ref(l,m=a['m'],uniform=a.get('uniform',False),**kw)
    put(f'{an} 0 0',solve(arch(**a),-7.5,13.5),rf,lambda:{},50)
    for k,e in (('0','1/100'),('1/100','1/100'),('1/100','1/50')):
        z=split_best(arch(k=k if k!='0' else 0,e2=e,**a),-7.5,13.5,4,taus=T,timeout=20,check=False)
        put(f'{an} {k} {e}',z,rf,lambda:dict(k=U(1,k),e2=float(Fr(e))*(rng.uniform(-1,1) if rng.random()<.5 else rng.choice([-1,1]))),1500)
cr=lambda l,**kw:cstr_ref(l,beta=kw['be'],B=kw['b'],c=kw['c'],thmax=5.2,X=np.linspace(-.1999,.98999,120001))
put('cstr 0',solve(cstr(B=22,beta=3,thmax=R(26,5)),.005,.6),cr,lambda:dict(b=22.,be=3.,c=.05),50)
for rho in ('1/1000','1/200','1/100'):
    z=split_best(cstr(B=22,beta=3,rho=rho,thmax=R(26,5)),.005,.6,4,taus=T,timeout=20,check=False)
    put(f'cstr {rho}',z,cr,lambda:dict(b=U(22,rho),be=U(3,rho),c=U(.05,rho)),250)
out['spread cstr 1/100']=spread(cr,lambda:dict(b=U(22,'1/100'),be=U(3,'1/100'),c=U(.05,'1/100')),.005,.6,None,120)
out['spread cstr 1/200']=spread(cr,lambda:dict(b=U(22,'1/200'),be=U(3,'1/200'),c=U(.05,'1/200')),.005,.6,None,120)
out['spread arch2 1/100 1/100']=spread(lambda l,**kw:arch_ref(l,**kw),lambda:dict(k=U(1,'1/100'),e2=.01*rng.uniform(-1,1)),-7.5,13.5,None,300)
for k in out:
    if k.startswith('spread'):print(k,np.round(out[k],4).tolist())
json.dump(out,open('out_final.json','w'))
