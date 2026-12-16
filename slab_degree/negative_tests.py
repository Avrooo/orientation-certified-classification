"""Inputs that violate an assumption: every one must be refused."""
from t1 import *
u,w,d=S.symbols('u w d')
print('== negative tests: every one must fail or be refused')
T={'solution curve leaves the box':(Model([u-d,w-u],[u,w],d,box=[(-1,1),(-1,1)]),-.5,2),
 'uncertain set straddles two classes (c in [-1,1])':(Model([u**2-S.Symbol('c')-d*0,w-u],[u,w],d,box=[(-2,2),(-2,2)],unc={S.Symbol('c'):(-1,1)}),0,1),
 'leading coefficient interval contains 0':(Model([S.Symbol('c')*u**3-d*u+S.Rational(1,10),w-u],[u,w],d,box=[(-2,2),(-2,2)],unc={S.Symbol('c'):(-1,1)}),.1,1),
 'constraint identically zero on a branch':(Model([u*(u-d),w-u],[u,w],d,g=[u],box=[(-3,3),(-3,3)]),.1,1),
 'persistent double root':(Model([(u-d)**2,w-u],[u,w],d,box=[(-3,3),(-3,3)]),.1,1),
 'event at the end of the range':(Model([u**2-d,w-u],[u,w],d,box=[(-3,3),(-3,3)]),0,1)}
for n,(m,lo,hi) in T.items():
    r=[run(m,lo,hi,tau=t,timeout=60) for t in (1e-2,1e-3)];print(f'{n:52s}',['ACCEPTED '+str([c['n'] for c in q['cells']]) if q['ok'] else q['msg'][:40] for q in r],flush=True)
