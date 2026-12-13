"""Projection artifact comparison; same coordinate axes and same underlying eigenpairs."""
from j15 import *
with open('projection15.csv','w',buffering=1) as f:
 wr=csv.writer(f);wr.writerow(['case','intrinsic_degree','projected_degree','intrinsic_cells','projected_cells','extra_cells'])
 for r,s,c,v,tag in [(2,2,1,1,'P22'),(2,3,1,1,'P23'),(3,3,1,1,'P33'),(2,3,S.Rational(3,2),2,'P23strong'),(3,3,S.Rational(1,3),1,'P33weak'),(3,4,1,1,'P34')]:
  F,H,U,W,P,E,bas,_=build(r,s,c,v);h,ax,ay=P
  for a in [1,2,S.Rational(1,2),3]:
   cp=S.Poly.from_list([K.to_sympy(z) for z in (U+W.scalarmul(K.convert(a))).charpoly()],x);dp=S.Poly(cp.discriminant(),d,domain=QQ)
   if not dp.is_zero:break
  assert not dp.is_zero and dp.rem(h).is_zero
  assert all(e%2==0 for _,e in dp.exquo(h).sqf_list()[1])
  ep=norm(dp*ax*ay);assert ep.rem(E).is_zero
  m=E.count_roots(-S.oo,S.oo)+1;n=ep.count_roots(-S.oo,S.oo)+1
  wr.writerow([tag,E.degree(),ep.degree(),m,n,n-m]);print(tag,E.degree(),ep.degree(),m,n,flush=True)
