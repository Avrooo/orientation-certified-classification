"""Exact algebraic-point signature for arbitrary multiplicity (finite free quotient).
All congruences are over Q[d]/irreducible p; signs certified at a real root.
"""
from physical import *
from local_updates_v1 import at_sign
from functools import lru_cache

def algebraic_inertia(M,p,ab):
 p=p.monic()
 @lru_cache(None)
 def sign(a):return at_sign(a,p,ab)
 def rem(a):return a.rem(p)
 def mul(a,b):return rem(a*b)
 def div(a,b):return mul(a,b.invert(p))
 a=[[rem(poly(e)) for e in row] for row in M.to_list()];sig=0
 while a:
  m=len(a);k=next((i for i in range(m) if not a[i][i].is_zero),None)
  if k is not None:
   v=a[k][k];sig+=sign(v);keep=[i for i in range(m) if i!=k];a=[[rem(a[i][j]-div(mul(a[i][k],a[k][j]),v)) for j in keep] for i in keep]
  else:
   ij=next(((i,j) for i in range(m) for j in range(i+1,m) if not a[i][j].is_zero),None)
   if ij is None:break
   i,j=ij;v=a[i][j];keep=[k for k in range(m) if k not in ij];a=[[rem(a[r][s]-div(mul(a[r][i],a[j][s])+mul(a[r][j],a[i][s]),v)) for s in keep] for r in keep]
 return sig

def strict_mats(H,U,W):
 U2=U*U;W2=W*W;return [H,H*U2*W2,H*U2*W,H*U*W2,H*U*W]

def strict_count(M,p,ab,physical_sign=1):
 a,b,c,e,f=[algebraic_inertia(x,p,ab) for x in M];v=b+physical_sign*(c+e)+f;assert v%4==0;return a,v//4

def factor_at(E,ab):
 l,r=ab;f=[q for q,m in E.factor_list()[1] if (q.eval(l)==0 if l==r else q.count_roots(l,r)==1)];assert len(f)==1;return f[0]

def synthetic(k):
 # u^2-a^2=0, w=a. At a=0 both roots merge on both axes.
 a=K.from_sympy(d if k==1 else d*d-2);U=DomainMatrix.from_list([[K.zero,a*a],[K.one,K.zero]],K);W=DomainMatrix.eye(2,K).to_dense().scalarmul(a);H=DomainMatrix.from_list([[K.convert(2),K.zero],[K.zero,2*a*a]],K);M=strict_mats(H,U,W)
 E=norm(poly(a));out=[]
 for ab,_ in boxes(E):
  val=strict_count(M,factor_at(E,ab),ab);assert val==(1,0);out.append((str(ab),val))
 return out
if __name__=='__main__':
 import ast
 with open('fallback_audit.csv','w') as f:
  wr=csv.writer(f);wr.writerow(['system','n','event_box','real','admissible','comparison'])
  for k in [1,2]:
   for ab,val in synthetic(k):wr.writerow(['simultaneous_synthetic',k,ab,*val,'analytic match'])
  records=list(csv.DictReader(open('physical_events.csv')))
  for n in (1,2,3):
   (F,A,(h,ax,ay),E,U,W),ts=physical_build(n,S.Rational(1,10));M=strict_mats(A[0],U,W)
   for r in records:
    if int(r['n'])!=n:continue
    ab=tuple(map(S.Rational,r['event_box'].strip('()').split(', ')));val=strict_count(M,factor_at(E,ab),ab);assert val==ast.literal_eval(r['boundary_real_admissible']);wr.writerow(['Rabi',n,r['event_box'],*val,'local formula match'])
   f.flush();print('pass',n,flush=True)
