"""Independent algebraic boundary audit using operator-determinant trace forms."""
from j15 import *
from general_audit import sign_at

def boundary_audit(r,s,c,v,tag,wr):
 F,H,U,W,P,E,bas,matrices=build(r,s,c,v);ab,sp=partition(E);vs,es,_=sweep(H,U,W,P,E,ab,sp)
 X,Y=operator(matrices);b=r*s;I=DomainMatrix.eye(b,K).to_dense();powers={(0,0):I};trs={}
 def power(i,j):
  if (i,j) not in powers:powers[i,j]=power(i-1,j)*X if i else power(i,j-1)*Y
  return powers[i,j]
 def tr(i,j):
  if (i,j) not in trs:
   M=power(i,j).to_list();trs[i,j]=sum((M[k][k] for k in range(b)),K.zero)
  return trs[i,j]
 ds=[(int(S.degree(m,u)),int(S.degree(m,w))) for m in bas]
 forms=[DomainMatrix.from_list([[tr(i+k+a,j+l+e) for k,l in ds] for i,j in ds],K) for a,e in [(0,0),(1,1),(1,2),(2,1),(2,2)]]
 cps=[[poly(z) for z in M.charpoly()] for M in forms]
 fac=E.factor_list()[1]
 def V(ss):
  ss=[s for s in ss if s];return sum(a!=b for a,b in zip(ss,ss[1:]))
 for q,expected in zip(ab,es):
  p=next(f for f,m in fac if (f.eval(q[0])==0 if q[0]==q[1] else f.count_roots(*q)==1))
  sig=[]
  for cp in cps:
   signs=[sign_at(a,p,q) for a in cp];sig.append(V(signs)-V([s*(-1)**i for i,s in enumerate(signs)]))
  val=strict_value(sig,2);assert val==expected,(tag,q,val,expected)
  wr.writerow([tag,str(q),*val,'exact operator trace + Sturm-Tarski']);print(tag,q,val,flush=True)

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--case',default='P22');a=p.parse_args()
 cases=[(2,2,1,1,'P22'),(2,3,1,1,'P23'),(3,3,1,1,'P33'),(2,3,S.Rational(3,2),2,'P23strong'),(3,3,S.Rational(1,3),1,'P33weak'),(3,4,1,1,'P34')]
 with open(a.case.lower()+'_boundary.csv','w',buffering=1) as f:
  wr=csv.writer(f);wr.writerow(['case','event_box','real','admissible','method'])
  for r,s,c,v,tag in cases:
   if a.case==tag:boundary_audit(r,s,c,v,tag,wr)
