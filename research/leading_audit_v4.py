from v4 import *
rows=[]
for n in range(1,11):
 F=[S.expand(f.as_expr()) for f in physical_constraints(n,S.Rational(1,10))];D=[(n+1)//2,n//2+1];L=[]
 for f,j in zip(F,D):
  p=S.Poly(f,u,w);L.append(S.expand(sum(c*u**i*w**k for (i,k),c in p.terms() if i+k==j)));assert p.total_degree()==j and not L[-1].has(d)
 assert not (L[0].subs({u:1,w:0})==0 and L[1].subs({u:1,w:0})==0)
 assert S.Poly(L[0].subs(w,1),u).gcd(S.Poly(L[1].subs(w,1),u)).degree()==0
 rows.append(dict(n=n,B=D[0]*D[1],degree1=D[0],degree2=D[1],leading_coprime=True))
pd.DataFrame(rows).to_csv('leading_audit.csv',index=False)
