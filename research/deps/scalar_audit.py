"""Independent symbolic checks of degree-guided scalar determinant reconstruction."""
from scalar import *
with open('scalar_audit.csv','w') as f:
 wri=csv.writer(f);wri.writerow(['n','t','event_type','polynomials','exact_match']);total=0
 for n in range(1,5):
  for t in [S.Rational(1,10),S.Rational(1,4)]:
   (F,A,P,E,U,W),_=physical_build(n,t);B=U.shape[0]
   for j in range(3):
    C=coeff(A[j]);coords=[coeff(U),coeff(W)] if j==0 else [coeff(W)] if j==1 else [coeff(U)]
    pols=scalars(freeze(C),tuple(freeze(M) for M in coords));M=A[j].to_Matrix();assert pols[0]==S.Poly(M[:-1,:-1].det(),d,domain=QQ)
    for q,Q in zip(pols[1:],coords):
     N=M.copy();N[-1,:]=S.Matrix(1,B,[K.to_sympy(c) for c in toK(Q)[-1]]);assert q==S.Poly(N.det(method='domain-ge'),d,domain=QQ)
    total+=len(pols);wri.writerow([n,t,j,len(pols),True]);f.flush()
 print('exact scalar polynomial comparisons',total)
