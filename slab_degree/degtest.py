"""Boundary degree on maps with known degree, dimensions 2..5 (mode 3: X x L is the box)."""
from slabpy import *
import random
import numpy as np
x,y,z,w,l=S.symbols('x y z w l');random.seed(5)
def deg(comps,vs,box):
    """degree of the map comps on a box; last component is supplied as constraint h_1 (I={1},e=0)"""
    m=Model.__new__(Model);m.F=comps[:-1];m.x=vs[:-1];m.lam=vs[-1];m.g=[comps[-1]];m.J=S.Integer(1);m.unc={};m.groups={'g':[1]};m.box=box[:-1]
    r=run(m,box[-1][0],box[-1][1],mode=3);return r if isinstance(r,dict) else r[1]
def cp(a,b,n,conj=False):
    q=S.expand((a+S.I*(-b if conj else b))**n);return [S.re(q.subs({a:S.Symbol(a.name,real=True),b:S.Symbol(b.name,real=True)})),S.im(q.subs({a:S.Symbol(a.name,real=True),b:S.Symbol(b.name,real=True)}))]
def cpoly(a,b,n,conj=False):
    A,B=S.symbols('A B',real=True);q=S.expand((A+S.I*(-B if conj else B))**n);return [S.re(q).subs({A:a,B:b}),S.im(q).subs({A:a,B:b})]
bx=lambda n:[(Fr(-1,1)*Fr(random.randint(60,110),100),Fr(random.randint(60,110),100)) for _ in range(n)]
T=[]
for n in (1,2,3,4):T.append((f'z^{n}',cpoly(x,y,n),[x,y],n))
T.append(('conj z^3',cpoly(x,y,3,True),[x,y],-3))
T+= [('id3',[x,y,z],[x,y,z],1),('swap3',[y,x,z],[x,y,z],-1),('z^2 x t',cpoly(x,y,2)+[z],[x,y,z],2),('z^3 x t^3',cpoly(x,y,3)+[z**3],[x,y,z],3),('z^2 x t^2 (0, nonempty)',cpoly(x,y,2)+[z**2],[x,y,z],0),
 ('id4',[x,y,z,w],[x,y,z,w],1),('z^2 x w^2',cpoly(x,y,2)+cpoly(z,w,2),[x,y,z,w],4),('z^2 x conj w^3',cpoly(x,y,2)+cpoly(z,w,3,True),[x,y,z,w],-6),('mixed sq (0)',[x**2-y**2,x*y,z**2+w**2,z],[x,y,z,w],0),
 ('id5',[x,y,z,w,l],[x,y,z,w,l],1),('z^2 x w^2 x l',cpoly(x,y,2)+cpoly(z,w,2)+[l],[x,y,z,w,l],4),('sheared',[x+y/3,y-z/4,z+w/5,w+x/3,l+x/2],[x,y,z,w,l],None)]
A=S.Matrix([[1,S.Rational(1,3),0,0,0],[0,1,-S.Rational(1,4),0,0],[0,0,1,S.Rational(1,5),0],[S.Rational(1,3),0,0,1,0],[S.Rational(1,2),0,0,0,1]])
bad=0
for n,c,vs,e in T:
    e=int(S.sign(A.det())) if e is None else e
    for _ in range(3):
        d=deg([S.sympify(q) for q in c],vs,bx(len(vs)));bad+=d!=e
        if d!=e:print('!!',n,d,'expected',e)
    print(n,'expected',e,'got',d,flush=True)
# random linear maps in 3,4,5 dims
import itertools
for n in (3,4,5):
    ok=0
    for _ in range(12):
        vs=[x,y,z,w,l][:n]
        while True:
            B=S.Matrix(n,n,lambda i,j:S.Rational(random.randint(-4,4),2))
            if abs(np.linalg.cond(np.array(B,dtype=float)))<12:break
        ok+=deg(list(B*S.Matrix(vs)),vs,bx(n))==S.sign(B.det())
    print('random linear',n,ok,'/ 12',flush=True);bad+=12-ok
print('failures',bad)
