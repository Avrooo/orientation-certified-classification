"""Automatic fallback for finite-free bivariate polynomial families, coordinate positivity."""
from replay import *
from jet_seed import JetProposer
from general_audit import strict_forms, strict_value, rank_coeff, sign_at
from j15 import build as pencil_build
from sympy.polys.rings import ring
import random

def atlas(F,H,U,W,P=None,force=(),partition_data=None):
    P=list(map(primitive,P if P is not None else map(poly,[H.det(),U.det(),W.det()])))
    persistent=any(p.is_zero for p in P);fs=None;cps=None
    def forms():
        nonlocal fs
        if fs is None: fs=strict_forms(H,[U,W])
        return fs
    def point_count(t):
        return strict_value([int_inertia(A,t) for A in forms()],2) if persistent else count_from([int_inertia(M,t) for M in [H,H*U,H*W,H*U*W]],1)
    E=norm(S.prod(rank_coeff(A) for A in forms())) if persistent else norm(S.prod(P))
    ab,sp=partition(E) if partition_data is None else partition_data
    def boundary(q):
        nonlocal cps
        if q[0]==q[1]:return strict_value([int_inertia(A,q[0]) for A in forms()],2)
        if cps is None:cps=[[poly(c) for c in A.charpoly()] for A in forms()]
        def V(a):
            a=[x for x in a if x];return sum(x!=y for x,y in zip(a,a[1:]))
        sig=[]
        for cp in cps:
            a=[sign_at(c,E,q) for c in cp];sig.append(V(a)-V([x*(-1)**i for i,x in enumerate(a)]))
        return strict_value(sig,2)
    vals=[point_count(sp[0])];ev=[];records=[];pr=None
    regular=not persistent and all(p.gcd(p.diff()).degree()==0 for p in P) and all(p.gcd(q).degree()==0 for p,q in combinations(P,2))
    for i,q in enumerate(ab):
        st=tick();j=None if persistent else event_type(P,q,regular);reason='';rec={};route='exact';attempts=0
        if j is not None and i not in force:
            try:
                if pr is None:pr=JetProposer(F)
                for reverse in ([False,True] if j==0 else [False]):
                    try:
                        x,att=pr.proposal(q,j,sp[i],sp[i+1],reverse);attempts+=att
                        if x is None:raise ValueError('no proposal')
                        rec=local_cert(pr,j,x,sp[i],sp[i+1]);old=vals[-1];new=(old[0]+rec['dr'],old[1]+rec['dn'])
                        if not (0<=new[1]<=new[0]<=H.shape[0]):raise ValueError('count invariant')
                        bound=regular_boundary(old,new,j);route='w' if reverse else 'u' if j==0 else 'axis';break
                    except (ValueError,AssertionError,ZeroDivisionError,OverflowError,TypeError,np.linalg.LinAlgError) as ex:reason=str(ex);rec={}
            except (ValueError,AssertionError,ZeroDivisionError,OverflowError,TypeError,np.linalg.LinAlgError) as ex:reason=str(ex);rec={}
        else:reason='forced failure' if i in force else 'persistent or nonregular event'
        if route=='exact':
            new=point_count(sp[i+1])
            bound=regular_boundary(vals[-1],new,j) if j is not None else boundary(q)
        vals.append(new);ev.append(bound);records.append(dict(index=i,kind=j,parameter_box=str(q),left_gap=str(sp[i]),right_gap=str(sp[i+1]),route=route,reason=reason if route=='exact' else '',attempts=attempts,right=str(new),boundary=str(bound),elapsed_s=tick()-st,**rec))
    return E,ab,sp,vals,ev,records

def build_balanced(F,n):
    R,*_=ring('u,w,d',QQ);U,W,bas=graded_quotient([R.from_expr(S.expand(f)) for f in F],n)
    assert U*W==W*U
    H,_=trace_fast(F,U,W,bas,n);B=len(bas)
    P=[determinant_interp(M,D) for M,D in zip([H,U,W],[(n-1)*B,B,B])]
    return F,H,U,W,P

def groebner_count(F,t,B):
    """External SymPy lex Groebner basis, with exact univariate Sturm/sign filter."""
    z=S.Symbol('z'); v=S.Symbol('v')
    for s in (0,1,-1,2,3,5):
        f=[S.expand(a.subs(d,t).subs({u:z-s*v,w:v},simultaneous=True)) for a in F]
        G=S.groebner(f,v,z,order='lex',domain=QQ)
        ps=[p.as_expr() for p in G.polys];rs=[S.Poly(p,z,domain=QQ) for p in ps if not p.has(v)]
        if len(rs)!=1 or rs[0].degree()!=B or rs[0].gcd(rs[0].diff()).degree()!=0:continue
        R=rs[0]; ls=[S.Poly(p,v) for p in ps if S.degree(p,v)==1]
        if not ls:continue
        L=ls[0];a=S.Poly(L.nth(1),z,domain=QQ);b=S.Poly(-L.nth(0),z,domain=QQ);c=S.Poly(z,z)*a-s*b
        if any(R.gcd(p).degree()!=0 for p in (a,b,c)):continue
        roots=R.intervals(eps=S.Rational(1,10000));N=0
        for (lo,hi),m in roots:
            assert m==1
            while lo!=hi and any(p.count_roots(lo,hi)>0 for p in (a,b,c)):lo,hi=R.refine_root(lo,hi,steps=4)
            x=(lo+hi)/2;N+=int(bool(b.eval(x)*a.eval(x)>0 and c.eval(x)*a.eval(x)>0))
        return len(roots),N
    raise ValueError('no lex shape')

def fhn():
    F=[u-u**3/3-w+d,u+S.Rational(7,10)-2*w];U=DomainMatrix.from_Matrix(S.Matrix([[0,0,3*d-S.Rational(21,20)],[1,0,S.Rational(3,2)],[0,1,0]])).convert_to(K);W=(U+DomainMatrix.eye(3,K).to_dense().scalarmul(K.convert(S.Rational(7,10)))).scalarmul(K.convert(S.Rational(1,2)));H,tr=trace_fast(F,U,W,[S.Integer(1),u,u**2],3);P=[determinant_interp(M,D) for M,D in zip([H,U,W],[6,3,3])];return F,H,U,W,P

def cases(group):
    if group=='random':
        rng=random.Random(20261213)
        for i in range(16):
            k=2 if i<12 else 3
            a,b,c,e,f,g=[rng.randint(-3,3) for j in range(6)]
            F=[u**k+a*u+b*w+c+d,w**k+e*u+f*w+g+S.Rational(1,2)*d]
            yield f'Q{i:02d}',lambda F=F,k=k:build_balanced(F,2*k-1)
    elif group=='duffing':
        for k in (S.Rational(1,5),S.Rational(1,3)):
            F=[u-u**3+k*(w-u)+d,w-w**3+k*(u-w)]
            yield 'Duffing_'+str(k),lambda F=F:build_balanced(F,5)
    elif group=='forced':
        for n in (1,2,3):yield 'R'+str(n),lambda n=n:rabi_case(n)
        yield 'P22',lambda:pencil_build(2,2,1,1)[:5]
        yield 'FHN',fhn
    elif group.startswith('R'):
        n=int(group[1:]);yield group,lambda:rabi_case(n)

def rabi_case(n):
    (F,A,P,E,U,W),_=physical_build(n,S.Rational(1,10));return F,A[0],U,W,P

def experiment(group,out):
    summary=[]; allrows=[];cells=[]
    for tag,fn in cases(group):
        clear_cache();mq.cache_clear(); st=tick();F,H,U,W,P=fn();bt=tick()-st
        st=tick();E,ab,sp,vs,ev,rec=atlas(F,H,U,W,P,force=range(1000) if group=='forced' else ());at=tick()-st
        st=tick();n=0;errors=[]
        for t,ans in zip(sp,vs):
            try:
                actual=groebner_count(F,t,H.shape[0]);assert actual==ans,(tag,t,actual,ans);n+=1
            except ValueError as ex:errors.append(str(ex))
            cells.append(dict(case=tag,kind='interval',parameter=str(t),real=ans[0],admissible=ans[1]))
        gt=tick()-st
        for q,ans in zip(ab,ev):cells.append(dict(case=tag,kind='event',parameter=str(q),real=ans[0],admissible=ans[1]))
        for row in rec:allrows.append(dict(case=tag,**row))
        summary.append(dict(case=tag,F1=str(F[0]),F2=str(F[1]),B=H.shape[0],events=len(ab),intervals=len(sp),local=sum(r['route']!='exact' for r in rec),exact=sum(r['route']=='exact' for r in rec),groebner_verified=n,groebner_unresolved=len(errors),build_s=bt,atlas_s=at,groebner_samples_s=gt))
        for name,rows in [('summary',summary),('events',allrows),('cells',cells)]:pd.DataFrame(rows).to_csv(out+'_'+name+'.csv',index=False)
        print(tag,{k:v for k,v in summary[-1].items() if k not in ('F1','F2')},flush=True)
if __name__=='__main__':experiment(sys.argv[1],sys.argv[2])
