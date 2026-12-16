"""Soundness tests: solutions outside the state box, and Theorem 3.1 itself on random slabs."""
from slabpy import *
import numpy as np,random,subprocess,sys
u,w,d=S.symbols('u w d')
# Theorem 3.1 as stated: degree over the whole slab versus numerically computed end counts
rng=np.random.default_rng(31);random.seed(31);Q=lambda s=2:S.Rational(random.randint(-8*s,8*s),8)
X=S.symbols('x1:4');tot=0
for m_,n in ((1,300),(2,300),(3,60)):
    done=bad=skip=nz=0
    while done<n:
        x=list(X[:m_]);F=[]
        for i in range(m_):
            F.append(x[i]**3*random.choice([1,1,-1])+sum(Q(1)*a*b for a in x+[d] for b in x+[d])/2+sum(Q(1)*a for a in x+[d])+Q(1)/2-Q(2)*x[i])
        q=[sum(Q(1)*a for a in x+[d])+Q(1)/2+Q(1)*x[0]*d for _ in range(random.randint(1,3))]
        M_=Model(F,x,d,g=q,groups={'g':list(range(1,len(q)+1))},box=[(-4,4)]*m_)
        a,b=Fr(-1),Fr(1);r=run(M_,a,b,mode=3,timeout=20)
        if isinstance(r,dict):skip+=1;continue
        f=S.lambdify([*x,d],F+[M_.J]+q)
        def S_(l):
            R=[];J=S.lambdify([*x,d],S.Matrix(F).jacobian(x));ff=S.lambdify([*x,d],F)
            for _ in range(100 if m_==1 else 2500 if m_==2 else 6000):
                y=rng.uniform(-4.5,4.5,m_)
                for _ in range(60):
                    try:s=np.linalg.solve(np.array(J(*y,l),float).reshape(m_,m_),np.array(ff(*y,l),float))
                    except np.linalg.LinAlgError:break
                    y=y-s
                    if abs(s).max()<1e-13:break
                    if abs(y).max()>1e6:break
                if np.isfinite(y).all() and abs(np.array(ff(*y,l),float)).max()<1e-9 and abs(y).max()<4 and all(abs(y-p).max()>1e-7 for p in R):R.append(y)
            v=[f(*y,l) for y in R];return len(R),sum(int(np.sign(min(t[m_+1:]))) for t in v)
        A,B=S_(float(a)),S_(float(b));ok=(B[0]-A[0]==2*r[0]) and (B[1]-A[1]==2*r[1]);bad+=not ok;done+=1;nz+=any(r)
        if not ok:print('  differs',m_,A,B,r,F,q)
    print(f'm={m_}: {done} random slabs, {nz} with nonzero degree, {bad} disagreements, {skip} skipped (assumption not verified)',flush=True)
