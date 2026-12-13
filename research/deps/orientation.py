from j15 import *
import numpy as np
from interval_local import Dyadic
import mpmath as mp, csv, sys
from itertools import combinations
from time import perf_counter as clock
mp.mp.dps=90

from functools import lru_cache
@lru_cache(maxsize=100000)
def mq(q):
 q=S.Rational(q);return mp.mpf(int(q.p))/int(q.q)
class P:
 def __init__(self,f):self.t=S.Poly(f,u,w,d,domain=QQ).terms()
 def pt(self,x):return sum(mq(c)*mp.fprod(x[j]**e for j,e in enumerate(p)) for p,c in self.t)
 def iv(self,D,x):
  z=(0,0)
  for p,c in self.t:
   t=D.rat(c)
   for j,e in enumerate(p):
    for _ in range(e):t=D.mul(t,x[j])
   z=D.add(z,t)
  return z

def dot(D,a,b):
 z=(0,0)
 for x,y in zip(a,b):z=D.add(z,D.mul(x,y))
 return z

def matrix(C,a):return mp.matrix([[mp.polyval([mq(c) for c in p],a) for p in r] for r in C])
def seed(C,CU,CW,p,q,prec=100):
 a,b=q
 if a!=b:a,b=p.refine_root(a,b,eps=S.Rational(1,2**prec))
 alpha=mq((a+b)/2);A=matrix(C,alpha);n=A.rows
 v=mp.matrix(list(mp.lu_solve(A[:n-1,:n-1],-A[:n-1,n-1]))+[1]) if n>1 else mp.matrix([1])
 return mp.matrix([(matrix([CU[-1]],alpha)*v)[0],(matrix([CW[-1]],alpha)*v)[0],alpha])

def axis_seed(F,j,p,q):
 a,b=q
 if a!=b:a,b=p.refine_root(a,b,eps=S.Rational(1,2**60))
 z=(a+b)/2; axis=u if j==1 else w; free=w if j==1 else u
 pp=[S.Poly(f.subs({axis:0,d:z}),free,domain=QQ) for f in F]
 candidates=[]
 for P0 in pp:
  if P0.degree()<=0:continue
  cs=[mq(c) for c in P0.all_coeffs()]; scale=max(map(abs,cs))
  for x in np.roots([float(c/scale) for c in cs]):
   if abs(x.imag)>1e-5*(1+abs(x.real)):continue
   x=float(x.real);score=0
   for Q in pp:
    c=[mq(a) for a in Q.all_coeffs()];v=abs(mp.polyval(c,x));den=sum(abs(a)*max(1,abs(x))**(len(c)-1-i) for i,a in enumerate(c));score+=float(v/max(den,mp.mpf('1e-80')))
   candidates.append((score,x))
 if not candidates:raise ValueError('no real axis proposal')
 x=min(candidates)[1];return mp.matrix([0,x,mq(z)] if j==1 else [x,0,mq(z)])

def verify(G,J,x,Y,lo,hi,bits):
 D=Dyadic(bits);zero=(0,0);one=(D.S,D.S);q=[S.Rational(mp.nstr(z,65)) for z in x];C=list(map(D.rat,q));r=[max(1,abs(z))*S.Rational(1,2**(bits//3)) for z in q];B=[(D.rat(z-h)[0],D.rat(z+h)[1]) for z,h in zip(q,r)]
 if not lo<S.Rational(B[2][0],D.S)<=S.Rational(B[2][1],D.S)<hi:raise ValueError('gap')
 Yq=S.Matrix([[S.Rational(mp.nstr(Y[i,j],65)) for j in range(3)] for i in range(3)])
 orientation=S.sign(Yq.det())
 if not orientation:raise ValueError('inverse')
 R=[[D.rat(Yq[i,j]) for j in range(3)] for i in range(3)];A=[[p.iv(D,B) for p in row] for row in J];f=[p.iv(D,C) for p in G]
 T=[[D.sub(one if i==j else zero,dot(D,R[i],[A[k][j] for k in range(3)])) for j in range(3)] for i in range(3)]
 norm=max(sum(max(abs(a),abs(b)) for a,b in row) for row in T)
 if norm>=D.S:raise ValueError('contraction')
 for i in range(3):
  K=D.add(D.sub(C[i],dot(D,R[i],f)),dot(D,T[i],[D.sub(b,c) for b,c in zip(B,C)]))
  if not B[i][0]<K[0]<=K[1]<B[i][1]:raise ValueError('inclusion')
 return D,B,float(S.Rational(norm,D.S)),int(orientation)

def run(tag,F,H,U,W,polys,E,build,wr,er):
 t=clock();ab,sp=partition(E);iso=clock()-t;polys=list(map(primitive,polys));assert all(p.gcd(p.diff()).degree()==0 for p in polys) and all(p.gcd(q).degree()==0 for p,q in combinations(polys,2))
 t=clock();base,ev,_=sweep(H,U,W,polys,E,ab,sp,'sample');bt=clock()-t
 t=clock();ref,ev2,_=sweep(H,U,W,polys,E,ab,sp,'direct');at=clock()-t;assert (base,ev)==(ref,ev2)
 t=clock();J=S.Matrix(F).jacobian((u,w));Gs=[F+[S.expand(J.det())],F+[u],F+[w]]
 Gs=[([P(f) for f in g],[[P(S.diff(f,z)) for z in (u,w,d)] for f in g]) for g in Gs];Js=[[P(J[i,j]) for j in range(2)] for i in range(2)];C=[coeff(H)];CU,CW=coeff(U),coeff(W);val=lambda z:count_from([int_inertia(M,z) for M in [H,H*U,H*W,H*U*W]],1);old=val(sp[0]);setup=clock()-t
 seedtime=verifytime=falltime=0;ok=fb=mx=0
 for k,q in enumerate(ab):
  j=event_type(polys,q,True);G,DG=Gs[j];t=clock();mode='local';reason='';bits=0;norm=None;B=None
  try:
   x=axis_seed(F,j,polys[j],q) if j else seed(C[j],CU,CW,polys[j],q,prec=180 if U.shape[0]>=12 else 100)
   for _ in range(10):
    JJ=mp.matrix([[p.pt(x) for p in row] for row in DG]);dx=mp.lu_solve(JJ,-mp.matrix([p.pt(x) for p in G]));x+=dx
    if max(map(abs,dx))<mp.mpf('1e-45'):break
   Y=mp.inverse(mp.matrix([[p.pt(x) for p in row] for row in DG]));seedtime+=clock()-t;t=clock()
   for bits in (96,160,256):
    try:
     D,B,norm,orient=verify(G,DG,x,Y,sp[k],sp[k+1],bits)
     if j==0:
      sx,sy=map(D.sign,B[:2])
      if not all([sx,sy]):raise ValueError('inactive sign')
      dr=2*orient;dn=dr if sx==sy==1 else 0
     else:
      K=[[p.iv(D,B) for p in row] for row in Js];det=D.sign(D.sub(D.mul(K[0][0],K[1][1]),D.mul(K[0][1],K[1][0])));other=D.sign(B[1 if j==1 else 0])
      if not all([det,other]):raise ValueError('axis sign')
      dr=0;dn=orient*det if other==1 else 0
     break
    except (ValueError,StopIteration) as ex:reason=str(ex)
   else:raise ValueError(reason)
   verifytime+=clock()-t;new=(old[0]+dr,old[1]+dn);ok+=1;mx=max(mx,bits)
  except (ValueError,ZeroDivisionError,TypeError) as ex:
   mode='fallback';reason=str(ex);new=val(sp[k+1]);fs=strict_forms(H,[U,W]);fallback_bound=strict_value([char_signature(M,E,q) for M in fs],2);fb+=1;falltime+=clock()-t
  assert new==base[k+1],(tag,k,new,base[k+1]);bound=regular_boundary(old,new,j) if mode=='local' else fallback_bound;assert bound==ev[k];old=new;er.writerow([tag,k,j,str(q),mode,bits,norm,str(new),str(bound),reason if mode=='fallback' else '',str(B) if mode=='local' else '',orient if mode=='local' else ''])
 row=[tag,len(ab),ok,fb,len(sp),mx,build,iso,setup,seedtime,verifytime,falltime,setup+seedtime+verifytime+falltime,bt,at];wr.writerow(row);print(row,flush=True)

if __name__=='__main__':
 with open(sys.argv[2]+'.csv','w',buffering=1) as f,open(sys.argv[2]+'_events.csv','w',buffering=1) as e:
  wr=csv.writer(f);er=csv.writer(e);wr.writerow('case events certified fallback intervals max_bits build_s isolate_s setup_s seed_s verify_s fallback_s local_s sample_s anchored_s'.split());er.writerow('case index type parameter_box mode bits contraction_bound right_count event_count reason dyadic_box orientation'.split())
  for tag in sys.argv[1].split(','):
   t=clock()
   if tag.startswith('R'):
    n=int(tag[1:]);(F,A,polys,E,U,W),_=physical_build(n,S.Rational(1,10));H=A[0]
   elif tag=='FHN':
    F=[u-u**3/3-w+d,u+S.Rational(7,10)-2*w];U=DomainMatrix.from_Matrix(S.Matrix([[0,0,3*d-S.Rational(21,20)],[1,0,S.Rational(3,2)],[0,1,0]])).convert_to(K);W=(U+DomainMatrix.eye(3,K).to_dense().scalarmul(K.convert(S.Rational(7,10)))).scalarmul(K.convert(S.Rational(1,2)));H,tr=trace_fast(F,U,W,[S.Integer(1),u,u**2],3);polys=[determinant_interp(M,D) for M,D in zip([H,U,W],[6,3,3])];E=norm(S.prod(polys))
   else:r,s=map(int,tag[1:]);F,H,U,W,polys,E,*_=build(r,s,1,1)
   run(tag,F,H,U,W,polys,E,clock()-t,wr,er)
