"""Independent exact global verification by monotone intervals of scalar load curve."""
from v4 import *

def horner_interval(p,l,r):
    a=b=S.Integer(0)
    for c in p.all_coeffs():
        v=(a*l,a*r,b*l,b*r);a,b=min(v)+c,max(v)+c
    return a,b

def truth_duffing(k):
    F=[u-u**3+k*(w-u)+d,w-w**3+k*(u-w)];F,H,U,W,P=build_balanced(F,5)
    E,ab,sp,vs,ev,_=atlas(F,H,U,W,P)
    Q=S.Poly((w**3-(1-k)*w)/k,w,domain=QQ);L=S.Poly(-((1-k)*Q.as_expr()-Q.as_expr()**3+k*w),w,domain=QQ)
    T=(L.diff()*S.Poly(w,w)*Q).sqf_part();R=S.Poly(S.resultant(L.as_expr()-d,T.as_expr(),w),d,domain=QQ).sqf_part().monic();assert R==E.monic()
    ws=[x for x,m in T.intervals(eps=S.Rational(1,10**8))];assert all(a[1]<b[0] for a,b in zip(ws,ws[1:]))
    idx=[];good=[]
    for l,r in ws:
        # Does root map to rational event or an irrational isolating interval?
        hit=None
        for i,(a,b) in enumerate(ab):
            if a==b:
                g=T.gcd(L-S.Poly(a,w))
                if g.degree()>0 and (g.eval(l)==0 if l==r else g.count_roots(l,r)==1):hit=i;break
        if hit is None:
            for _ in range(1000):
                x,y=horner_interval(L,l,r);hit=next((i for i,(a,b) in enumerate(ab) if a<b and a<x<=y<b),None)
                if hit is not None:break
                assert l!=r
                l,r=T.refine_root(l,r,steps=4)
            assert hit is not None
        idx.append(hit)
        # boundary x=0 or y=0 is not admissible
        g=T.gcd(S.Poly(w,w)*Q)
        is_boundary=g.degree()>0 and (g.eval(l)==0 if l==r else g.count_roots(l,r)==1)
        if is_boundary:good.append(False)
        else:
            while l!=r and (l<=0<=r or Q.count_roots(l,r)>0):l,r=T.refine_root(l,r,steps=4)
            z=(l+r)/2;good.append(bool(z>0 and Q.eval(z)>0))
    cut=[ws[0][0]-1]+[compact(a[1],b[0]) for a,b in zip(ws,ws[1:])]+[ws[-1][1]+1];inside=[bool(t>0 and Q.eval(t)>0) for t in cut]
    # L leading coefficient positive for odd-degree load curve; endpoint ranks -1, len(ab)
    assert L.degree()%2==1 and L.LC()>0
    ranks=[-1]+idx+[len(ab)];rows=[]
    for j,target in enumerate(vs):
        result=[0,0]
        for a,b,ok in zip(ranks,ranks[1:],inside):
            if min(a,b)<j<=max(a,b):result[0]+=1;result[1]+=ok
        assert tuple(result)==target,(k,j,result,target)
        rows.append(dict(k=str(k),kind='interval',index=j,real=result[0],admissible=result[1]))
    for j,target in enumerate(ev):
        result=[0,0]
        for a,b,ok in zip(ranks,ranks[1:],inside):
            if min(a,b)<j<max(a,b):result[0]+=1;result[1]+=ok
        for i,ok in zip(idx,good):
            if i==j:result[0]+=1;result[1]+=ok
        assert tuple(result)==target,(k,j,result,target)
        rows.append(dict(k=str(k),kind='event',index=j,real=result[0],admissible=result[1]))
    return rows
rows=[]
for k in (S.Rational(1,5),S.Rational(1,3)):rows+=truth_duffing(k)
pd.DataFrame(rows).to_csv('duffing_independent_audit.csv',index=False);print('verified',len(rows),'interval and event values',flush=True)
