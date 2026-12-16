"""Badly scaled systems: adaptive parameter windows with an affine state scaling fitted to numerical solutions.
The scaling is only a change of variables with exact rational entries, so it cannot affect correctness."""
import sys,time,json,numpy as np
from math import asinh,sinh
from slabpy import *
from exact import ref,u,w,d
a,b=S.symbols('a b')
def rat(q,n=3):return S.Rational(Fr(f'{q:.{n}g}'))
def real_solutions(F,ls,rng):
    f=S.lambdify((u,w,d),F);J=S.lambdify((u,w,d),S.Matrix(F).jacobian([u,w]));out=[]
    for l in ls:
        pts=[]
        for sc in (1,10,100,1000):
            for _ in range(60):
                x=rng.normal(size=2)*sc
                for _ in range(40):
                    try:s=np.linalg.solve(np.array(J(*x,l),float),np.array(f(*x,l),float))
                    except np.linalg.LinAlgError:break
                    x=x-s
                    if np.abs(s).max()<1e-12*(1+np.abs(x).max()):pts.append(x);break
                    if not np.isfinite(x).all():break
        u_=[]
        for p in pts:
            if np.isfinite(p).all() and all(np.abs(p-q).max()>1e-6*(1+np.abs(p).max()) for q in u_):u_.append(p)
        out+=[(l,*p) for p in u_]
    return np.array(out)
def scaled(F,lo,hi,rng):
    P=real_solutions(F,np.linspace(lo,hi,7),rng)
    if len(P)<3:P=np.vstack([P.reshape(-1,3),[[lo,1,1],[hi,-1,2],[lo,0,-1]]])
    A=np.c_[np.ones(len(P)),P[:,0]];c=np.linalg.lstsq(A,P[:,1:],rcond=None)[0];r=P[:,1:]-A@c
    U,s,V=np.linalg.svd(r,full_matrices=False);s=np.maximum(s/np.sqrt(len(P)),1e-3*(s.max()/np.sqrt(len(P))+1e-9))*1.5
    sh=[rat(c[0,i],4)+rat(c[1,i],4)*d for i in (0,1)];B=[[rat(V[j,i]*s[j],4) for j in (0,1)] for i in (0,1)]
    X=[sh[i]+B[i][0]*a+B[i][1]*b for i in (0,1)];G=[S.expand(f.subs({u:X[0],w:X[1]},simultaneous=True)) for f in F]
    # second step: shear and stretch so that the real projective roots of the leading forms fill [-1,1]
    rt=[]
    for g in G:
        q=S.Poly(g,a,b);D=q.total_degree();t=S.Poly(sum(cc*a**i for (i,j),cc in q.terms() if i+j==D).subs(d,(lo+hi)/2),a)
        rt+=[complex(z).real for z in np.roots([float(v) for v in t.all_coeffs()]) if abs(complex(z).imag)<1e-9]
    if rt and max(map(abs,rt))<1:
        mid,hw=(max(rt)+min(rt))/2,max((max(rt)-min(rt))/2,1e-3);sub={a:rat(hw)*a+rat(mid)*b};X=[S.expand(q.subs(sub)) for q in X];G=[S.expand(g.subs(sub)) for g in G]
    det=S.Matrix(X).jacobian([a,b]).det()
    if det<0:X=[q.subs(b,-b) for q in X];G=[S.expand(g.subs(b,-b)) for g in G]
    G=[g/rat(float(max(abs(q) for q in S.Poly(g,a,b,d).coeffs())),3) for g in G]
    return Model(G,[a,b],d,g=X)
def solve_windows(F,lo,hi,rng,tl=40,depth=0,maxd=7,log=True):
    for tau in (1e-4,1e-6):
        z=run(scaled(F,lo,hi,rng),lo,hi,tau=tau,timeout=tl)
        if z['ok'] and all(e['tag'] in('init','agree') for e in z['cells']):break
        z=None
    if log:print('.' if z else 'x',depth,f'[{lo:.5g},{hi:.5g}]',z and int(z['info']['boxes']),flush=True)
    if z or depth==maxd:return [(lo,hi,z)]
    m=sinh(asinh(lo)+(asinh(hi)-asinh(lo))*0.4871)
    return solve_windows(F,lo,m,rng,tl,depth+1,maxd,log)+solve_windows(F,m,hi,rng,tl,depth+1,maxd,log)
if __name__=='__main__':
    k=sys.argv[1];r=ref[k];F=[S.sympify(f,locals=dict(u=u,w=w,d=d)) for f in r['F']];sp=[Fr(q) for q in r['samples']];t=time.time()
    W=solve_windows(F,float(sp[0]),float(sp[-1]),np.random.default_rng(1),tl=float(sys.argv[2]))
    ok=bad=0
    for q,c in zip(sp,r['counts']):
        h=[e for _,_,z in W if z for e in z['cells'] if e['lo']<=float(q)<=e['hi']];v=[list(e['n'])==c for e in h]
        ok+=bool(v) and all(v);bad+=not all(v)
    ev=sum(any(s['lo']<=eval(y) and eval(x)<=s['hi'] for _,_,z in W if z for s in z['slabs']) for x,y in r['events'])
    J=[p[2]['cells'][-1]['S']==q[2]['cells'][0]['S'] for p,q in zip(W,W[1:]) if p[2] and q[2]]
    res=dict(case=k,windows=len(W),unresolved=[(x,y) for x,y,z in W if not z],counts=len(sp),match=ok,wrong=bad,events=len(r['events']),enclosed=ev,slabs=sum(len(z['slabs']) for _,_,z in W if z),joints=[sum(J),len(J)],boxes=sum(int(z['info']['boxes']) for _,_,z in W if z),engine_s=sum(z['info']['total'] for _,_,z in W if z),wall=time.time()-t)
    print(res);json.dump(res,open(f'{HERE}/out_{k}.json','w'))
