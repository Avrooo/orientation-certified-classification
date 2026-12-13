"""J13 exact reference atlas for finite-free polynomial multiplication matrices.
Uses rank coefficients for persistent degeneracy. No generic solver speed claim.
"""
import itertools as it, csv, sympy as S
from sympy import QQ
from sympy.polys.matrices import DomainMatrix
from events import d,K,poly,norm
from fallback import algebraic_inertia
from verified_kernel import int_inertia

# Exact sign via Sturm-Tarski query on a strictly isolating interval.
def sign_at(q,p,ab):
    l,r=ab
    if l==r: return int(S.sign(q.eval(l)))
    q=q.rem(p)
    if q.is_zero: return 0
    assert p.eval(l)!=0 and p.eval(r)!=0 and p.count_roots(l,r)==1
    a,b=p,(p.diff()*q).rem(p)
    seq=[a]
    while not b.is_zero:
        seq.append(b); a,b=b,-a.rem(b)
    def V(t):
        signs=[int(S.sign(f.eval(t))) for f in seq];signs=[s for s in signs if s]
        return sum(a!=b for a,b in zip(signs,signs[1:]))
    z=V(l)-V(r);assert z in (-1,0,1);return z

# Replace bounded sign-refinement routine in the existing congruence fallback.
import fallback
fallback.at_sign=sign_at

def dm(A):return DomainMatrix.from_Matrix(A).convert_to(K)
def mat(M):return M.to_Matrix()
def strict_forms(H,gs):
    I=DomainMatrix.eye(H.shape[0],K).to_dense()
    out=[]
    for powers in it.product((1,2),repeat=len(gs)):
        M=I
        for g,k in zip(gs,powers):M=M*g if k==1 else M*g*g
        out.append(H*M)
    return [H]+out

def rank_coeff(A):
    # charpoly coefficients descending; last nonzero = coefficient of z^(B-rank)
    return next(poly(c) for c in reversed(A.charpoly()) if c)

def char_signature(A,p,ab):
    # All characteristic roots of a real symmetric specialization are real.
    cs=[sign_at(poly(c),p,ab) for c in A.charpoly()]
    def V(ss):
        ss=[s for s in ss if s];return sum(a!=b for a,b in zip(ss,ss[1:]))
    return V(cs)-V([s*(-1)**i for i,s in enumerate(cs)])

def strict_value(sig,p):
    a,*b=sig; q,r=divmod(sum(b),2**p); assert r==0 and 0<=q<=a;return a,q

def isolates(E):
    if E.degree()==0:return []
    ab=[i for i,m in E.intervals(eps=S.Rational(1,10**6))]
    # Ensure endpoints are nonroots unless singleton, and strictly separated.
    for i,(l,r) in enumerate(ab):
        if l!=r:
            f=next(f for f,m in E.factor_list()[1] if f.count_roots(l,r)==1 and f.eval(l)!=0 and f.eval(r)!=0)
            ab[i]=f.refine_root(l,r,eps=S.Rational(1,10**10))
    assert all(a[1]<b[0] for a,b in zip(ab,ab[1:]));return ab

def atlas(H,gs):
    forms=strict_forms(H,gs); E=norm(S.prod(rank_coeff(A) for A in forms)); ab=isolates(E)
    z=[ab[0][0]-1]+[(a[1]+b[0])/2 for a,b in zip(ab,ab[1:])]+[ab[-1][1]+1] if ab else [S.Integer(0)]
    sample=[strict_value([int_inertia(A,t) for A in forms],len(gs)) for t in z]
    vals=[]
    for box in ab:
        f=next(f for f,m in E.factor_list()[1] if (f.eval(box[0])==0 if box[0]==box[1] else f.count_roots(*box)==1))
        v=strict_value([char_signature(A,f,box) for A in forms],len(gs));assert v==strict_value([algebraic_inertia(A,f,box) for A in forms],len(gs));vals.append(v)
    return E,ab,z,sample,vals

def family(kind,a,b,weights):
    # x^2-a=0 or x(x-1)=0; y^2-b=0. Tensor basis 1,y,x,xy.
    X=S.Matrix([[0,a],[1,0]]) if kind=='square' else S.Matrix([[0,0],[1,1]])
    Y=S.Matrix([[0,b],[1,0]])
    U=S.kronecker_product(X,S.eye(2));W=S.kronecker_product(S.eye(2),Y);I=S.eye(4)
    basis=[I,W,U,U*W];H=dm(S.Matrix([[(P*Q).trace() for Q in basis] for P in basis]))
    gs=[dm(c*U+e*W+f*I) for c,e,f in weights]
    return H,gs

def truth(kind,a,b,weights,t):
    def roots(q):
        s=S.sign(q)
        if s==-1:return []
        if s==0:return [S.Integer(0)]
        assert s==1
        return [-S.sqrt(q),S.sqrt(q)]
    A=[S.Integer(0),S.Integer(1)] if kind=='axis' else roots(a.subs(d,t));B=roots(b.subs(d,t));N=0
    for x,y in it.product(A,B):
        signs=[S.sign(S.simplify(c*x+e*y+f)) for c,e,f in weights];assert all(s in (-1,0,1) for s in signs),signs;N+=all(s==1 for s in signs)
    return len(A)*len(B),N

if __name__=='__main__':
    cases=[('regular','square',d,S.Integer(1),[(1,0,2),(0,1,0)]),
      ('persistent_nilpotent','square',S.Integer(0),d,[(1,0,1),(0,1,1)]),
      ('persistent_axis','axis',S.Integer(0),d,[(1,0,0),(0,1,1)]),
      ('simultaneous_folds','square',d,d,[(1,0,1),(0,1,1)]),
      ('tangent_collision','square',d*d,S.Integer(1),[(1,0,1),(0,1,0)]),
      ('irrational_events','square',d*d-2,S.Integer(1),[(1,0,1),(0,1,0)]),
      ('mixed_weight','square',d,S.Integer(4),[(1,1,-1),(1,-1,3)]),
      ('always_inadmissible','square',d,S.Integer(1),[(0,0,0)]),
      ('no_events','square',S.Integer(1),S.Integer(4),[(1,0,2),(0,1,3)])]
    with open('general_audit.csv','w') as f,open('general_cells.csv','w') as g:
      wr=csv.writer(f);wr.writerow(['case','event_degree','intervals','events','identically_zero_naive_determinants','match']);cw=csv.writer(g);cw.writerow(['case','kind','parameter','real','admissible'])
      for name,kind,a,b,weights in cases:
        H,gs=family(kind,a,b,weights);E,ab,z,sv,ev=atlas(H,gs)
        for t,v in zip(z,sv):assert v==truth(kind,a,b,weights,t),(name,t,v);cw.writerow([name,'interval',t,*v])
        for t,v in zip(E.real_roots(),ev):assert v==truth(kind,a,b,weights,t),(name,t,v);cw.writerow([name,'event',t,*v])
        nz=sum(A.det()==K.zero for A in [H]+[H*M for M in gs]);wr.writerow([name,E.degree(),len(z),len(ab),nz,'exact']);print(name,len(z),len(ab),nz,flush=True)
