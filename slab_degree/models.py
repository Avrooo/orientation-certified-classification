"""Application models. Each uncertain constant appears as an independent interval."""
from slabpy import *
import itertools,numpy as np
R=S.Rational;lam=S.Symbol('lam')
def esym(d,r):return sum((S.prod(c) for c in itertools.combinations(d,r)),S.Integer(0)) if r else S.Integer(1)
def arch(m=2,h=3,k=0,e2=0,uniform=False,stab=True,upright=True,B=6):
    """shallow arch, sine modes 1..m, b_n=n a_n. k: relative half width of stiffness, e2: bound on antisymmetric imperfection (in a_2)."""
    b=list(S.symbols(f'b1:{m+1}'));unc={};K=S.Integer(1);E=S.Integer(0)
    if k:K=S.Symbol('kap');unc[K]=(1-Fr(k),1+Fr(k))
    if e2:E=S.Symbol('eps');unc[E]=(-2*Fr(e2),2*Fr(e2))
    e=[S.Integer(h),E]+[S.Integer(0)]*m;q=S.Symbol('q')
    Q=sum(x**2 for x in b)-S.Integer(h)**2-(E**2 if m>1 else 0)
    p=[(R(1,n*n) if n%2 else 0) if uniform else int(n==1) for n in range(1,m+1)]
    F=[n*n*(b[n-1]-e[n-1])+K*b[n-1]*Q+lam*p[n-1] for n in range(1,m+1)]
    d=[n*n+K*Q for n in range(1,m+1)];H=lambda r:esym(d,r)+2*K*sum(b[i]**2*esym(d[:i]+d[i+1:],r-1) for i in range(m))
    g=([H(r) for r in range(1,m)] if stab else [])+([b[0]] if upright else []);G={};st=list(range(1,m))+['+J']
    if stab:G['stable']=st
    if upright:G['upright']=[len(g)]
    if stab and upright:G['stable upright']=st+[len(g)]
    return Model(F,b,lam,g=g,unc=unc,box=[(-B,B)]*m,J=H(m),groups=G)
def arch_ref(l,k=1.,e2=0.,m=2,h=3.,uniform=False):
    """independent reference: scalar equation in q; returns total, stable, upright, stable and upright"""
    l,k,e2=float(l),float(k),float(e2);e=[h,2*e2]+[0.]*m;p=[(1/n**2 if n%2 else 0.) if uniform else float(n==1) for n in range(1,m+1)]
    c=[n*n*e[n-1]-l*p[n-1] for n in range(1,m+1)];act=[i for i in range(m) if c[i]!=0];D=[np.poly1d([k,(i+1)**2]) for i in range(m)]
    P=np.poly1d([1,h*h+(4*e2*e2 if m>1 else 0)])
    for i in act:P=P*D[i]*D[i]
    for i in act:
        t=np.poly1d([c[i]**2])
        for j in act:
            if j!=i:t=t*D[j]*D[j]
        P=P-t
    z=P.roots;qs=list(z[abs(z.imag)<1e-7].real);st=[[c[i]/((i+1)**2+k*q) if i in act else 0. for i in range(m)] for q in qs]
    for i in range(m):                         # symmetric modes: branches with n^2+kq=0
        if i not in act:
            q=-(i+1)**2/k;x=[c[j]/((j+1)**2+k*q) if j in act else 0. for j in range(m)];r=q+h*h+(4*e2*e2 if m>1 else 0)-sum(t*t for t in x)
            if r>0:
                for s in (1,-1):y=x[:];y[i]=s*r**.5;st.append(y)
    o=[0]*4
    for x in st:
        x=np.array(x);q=x@x-h*h-(4*e2*e2 if m>1 else 0);H=np.diag([(i+1)**2+k*q for i in range(m)])+2*k*np.outer(x,x);s=np.linalg.eigvalsh(H).min()>0;up=x[0]>0
        o[0]+=1;o[1]+=s;o[2]+=up;o[3]+=s and up
    return tuple(int(t) for t in o)
def cstr(B=8,beta=R(3,10),gam=20,rho=0,thmax=None,box=((R(-1,5),R(99,100)),(-2,15))):
    """x' = -x+r, th' = -(1+beta)th+B r, r=lam(1-x)exp(th/(1+th/gam)). Constraints: -trace>0 and, optionally, th<thmax.
    Trace and determinant are simplified with r=x, which holds at every steady state."""
    x,t=S.symbols('x th');unc={}
    def U(n,v):
        if not rho:return S.sympify(v)
        s=S.Symbol(n);v=Fr(int(S.Rational(v).p),int(S.Rational(v).q));unc[s]=(v*(1-Fr(rho)),v*(1+Fr(rho)));return s
    b,be,c=U('B_',B),U('be_',beta),U('c_',R(1)/gam)
    # r=lam(1-x)E with E=exp(th/(1+c th)); dividing x-r by (1-x)E>0 gives the first equation in a form with few repeated variables
    ph=(1-1/(1+c*t))/c;F=[(1/(1-x)-1)*S.exp(-ph)-lam,(1+be)*t-b*x]
    J=1/(1-x)-t/(1+c*t)**2;T=1/(1-x)+(1+be)*(1-t/(1+c*t)**2)          # det and -trace, reduced with r=x and b x=(1+be) th
    g=[T]+([S.sympify(thmax)-t] if thmax is not None else [])
    G={'stable':[1,'+J']}
    if thmax is not None:G['stable below limit']=[1,'+J',2]
    return Model(F,[x,t],lam,groups=G,g=g,unc=unc,box=list(box),J=J,modF=[(t,b*x/(1+be))],rho=S.exp(-ph)*(1+be)/(1-x))
def cstr_ref(l,B=8.,beta=.3,c=.05,thmax=1e9,X=np.linspace(-.1999,.98999,600001)):
    th=B*X/(1+beta);h=X-l*(1-X)*np.exp(th/(1+c*th));i=np.where(h[:-1]*h[1:]<0)[0];x=X[i];t=th[i];E=np.exp(t/(1+c*t));dE=E/(1+c*t)**2
    a11,a12,a21,a22=-1-l*E,l*(1-x)*dE,-B*l*E,-(1+beta)+B*l*(1-x)*dE;s=(a11*a22-a12*a21>0)&(a11+a22<0);return len(i),int(s.sum()),int((s&(t<thmax)).sum())
def units(m,kap=R(1,10),rho=0,stab=True):
    """m identical bistable units, all-to-all coupling: full permutation symmetry"""
    u=list(S.symbols(f'u1:{m+1}'));unc={};K=S.sympify(kap)
    if rho:K=S.Symbol('kap');v=Fr(int(R(kap).p),int(R(kap).q));unc[K]=(v*(1-Fr(rho)),v*(1+Fr(rho)))
    F=[x**3-(1-m*K)*x-K*sum(u)-lam for x in u];d=[3*x**2-(1-m*K) for x in u]      # F = grad V, Hessian = diag(d) - K 11^T
    H=lambda r:esym(d,r)-K*sum((esym(d[:i]+d[i+1:],r-1) for i in range(m)),S.Integer(0))
    return Model(F,u,lam,g=[H(r) for r in range(1,m)] if stab else [],unc=unc,box=[(-3,3)]*m,J=H(m),groups={'stable':list(range(1,m))+['+J']} if stab else {})
def units_ref(l,m,k=.1):
    """independent: every u_i is a root of x^3-(1-mk)x=t with t=k*sum(u)+lam"""
    c=1-m*k;n=0;ns=0;seen=set();T=2*(abs(c)/3)**1.5 if c>0 else 0
    ts=np.unique(np.r_[np.linspace(-12,12,24001),np.linspace(-T,T,20001)])
    P=np.array([np.sort_complex(np.roots([1,0,-c,-t])) for t in ts]);real=abs(P.imag)<1e-9
    from math import factorial
    three=real.all(1)
    for comp in itertools.combinations_with_replacement(range(3),m):
        cnt=[comp.count(i) for i in range(3)];mult=factorial(m)//np.prod([factorial(x) for x in cnt])
        if len([x for x in cnt if x])==1:continue
        x=np.where(three,(P.real*np.array(cnt)).sum(1),np.nan);f=k*x+l-ts;i=np.where(f[:-1]*f[1:]<0)[0]
        for j in i:
            r=P.real[j];d=np.array([3*r[q]**2-c for q in comp]);s=np.linalg.eigvalsh(np.diag(d)-k*np.ones((m,m))).min()>0;n+=int(mult);ns+=int(mult)*s
    z=np.roots([1,0,-(c+m*k),-l])
    for r in z[abs(z.imag)<1e-9].real:n+=1;ns+=int(np.linalg.eigvalsh(np.diag([3*r*r-c]*m)-k*np.ones((m,m))).min()>0)
    return n,int(ns)
