import sympy as S,time,csv,json
from sympy.polys.matrices import DomainMatrix
from sympy import QQ
u,w,d,x=S.symbols('u w d x'); K=QQ.poly_ring(d)
def constraints(n,t):
 q=1+4*t*t;r=1-2*t;m=1+2*t;O=r*m/q;g=2*t/q;k=q/r;h=m/r
 A=[0]*4+[1];B=[0]*2+[1]
 for i in range(1,n+3):
  j=n+2-i;M=n+3-i;N=(n+4-i)*M;W=w if i%2==0 else 1;C=j*(1+4*t*g)-(n+2)*O+4*t*g
  b=S.expand((-u*A[-2]/4-t*h*M*W*B[-1]-g*t*d*N*B[-2])/(i*O))
  a=S.expand(b-k*W*A[-1]/2-(d*C+2*t*q*w/r**2-2)*A[-2]/4-t*d*h*M*W*A[-3]/4-g*t*d*d*N*A[-4]/4);A.append(a);B.append(b)
 return A[-2:]
def mons(k):return [u**i*w**(k-i) for i in range(k+1)]
def quotient(F,n):
 ds=[(n+1)//2,n//2+1]; nf={};bas=[]
 for k in range(n+1):
  mm=mons(k); L=[S.Poly(p*m,u,w) for p,j in zip(F,ds) if k>=j for m in mons(k-j)]
  H=S.Matrix([[p.coeff_monomial(m) for m in mm] for p in L]) if L else S.zeros(0,k+1)
  assert not H.has(d);_,piv=H.rref();assert len(piv)==len(L)
  for i,m in enumerate(mm):
   if i not in piv:bas.append(m);nf[m]=m
  if L:
   T=H[:,list(piv)].inv();res=[]
   for p in L:res.append(sum(c*nf.get(u**i*w**j,0) for (i,j),c in p.terms()))
   nf.update({mm[i]:S.expand(-sum(c*z for c,z in zip(T[row,:],res))) for row,i in enumerate(piv)})
 assert len(bas)==ds[0]*ds[1]
 def matrix(v):
  P=[S.Poly(nf[v*m],u,w) for m in bas];return DomainMatrix.from_Matrix(S.Matrix([[p.coeff_monomial(b) for p in P] for b in bas])).convert_to(K)
 return matrix(u),matrix(w),bas
def poly(a):return S.Poly(K.to_sympy(a),d,domain=QQ)
def norm(p):return p.clear_denoms()[1].primitive()[1].sqf_part()
def events(n,t):
 start=time.perf_counter();F=constraints(n,t);U,W,bas=quotient(F,n);B=len(bas);assert U*W==W*U
 powers=[DomainMatrix.eye(B,K).to_dense()];pu=powers.copy();pw=powers.copy()
 for i in range(2*max(S.degree(b,u) for b in bas)):pu.append(pu[-1]*U)
 for j in range(2*max(S.degree(b,w) for b in bas)):pw.append(pw[-1]*W)
 tr={};H=[]
 for a in bas:
  row=[]
  for b in bas:
   i,j=int(S.degree(a*b,u)),int(S.degree(a*b,w))
   if (i,j) not in tr:
    M=(pu[i]*pw[j]).to_list();tr[i,j]=sum((M[k][k] for k in range(B)),K.zero)
   row.append(tr[i,j])
  H.append(row)
 h=poly(DomainMatrix.from_list(H,K).det());ax=poly(U.det());ay=poly(W.det());assert not any(p.is_zero for p in (h,ax,ay));assert h.degree()<=(n-1)*B and ax.degree()<=B and ay.degree()<=B
 I=norm(h*ax*ay*S.Poly(d,d));ti=time.perf_counter()-start
 start=time.perf_counter();M=U+W.scalarmul(K.convert(S.Rational(1,2*n)));cp=M.charpoly();P=S.Poly.from_list([K.to_sympy(c) for c in cp],x);dp=S.Poly(P.discriminant(),d,domain=QQ);assert not dp.is_zero and dp.rem(h).is_zero
 assert all(e%2==0 for _,e in dp.exquo(h).sqf_list()[1]);E=norm(dp*ax*ay*S.Poly(d,d));extra=E.exquo(I);tp=time.perf_counter()-start
 return F,I,E,extra,h,ax,ay,dp,ti,tp

def boxes(p):return p.intervals(eps=S.Rational(1,10**7))
def samples(b):return [b[0][0][0]-1]+[(a[0][1]+c[0][0])/2 for a,c in zip(b,b[1:])]+[b[-1][0][1]+1]
def count(F,n,z):
 f,g=[p.subs(d,z) for p in F];B=(n+1)**2//4
 for s in [0,S.Rational(1,2*n),1,2,-1]:
  q=S.subresultants(f.subs(u,x-s*w),g.subs(u,x-s*w),w);R=S.Poly(q[-1],x,domain=QQ)
  if R.degree()!=B or R.gcd(R.diff()).degree()!=0:continue
  L=S.Poly(q[-2],w)
  if L.degree()!=1:continue
  a=S.Poly(L.nth(1),x,domain=QQ);b=S.Poly(-L.nth(0),x,domain=QQ);c=S.Poly(x,x)*a-s*b
  if any(R.gcd(p).degree()!=0 for p in [a,b,c]):continue
  roots=R.intervals(eps=S.Rational(1,10**4));N=0
  for (lo,hi),m in roots:
   assert m==1
   while lo!=hi and any(p.count_roots(lo,hi)>0 for p in [a,b,c]):lo,hi=R.refine_root(lo,hi,steps=4)
   p=(lo+hi)/2;N+=int(bool(z*b.eval(p)*a.eval(p)>0 and z*c.eval(p)*a.eval(p)>0))
  return len(roots),N
 raise ValueError('No regular projection found')
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--max',type=int,default=4);p.add_argument('--min',type=int,default=1);p.add_argument('--t',default='1/10');p.add_argument('--out',default='atlas');args=p.parse_args();t=S.Rational(args.t)
 with open(args.out+'_summary.csv','w') as f,open(args.out+'_cells.csv','w') as g,open(args.out+'_polynomials.jsonl','w') as h:
  wr=csv.writer(f);wr.writerow(['n','t','B','trace_degree','axisU_degree','axisW_degree','projected_disc_degree','intrinsic_sf_degree','projected_sf_degree','extra_sf_degree','intrinsic_real_events','projected_real_events','intrinsic_seconds','projected_additional_seconds','classification_seconds','cells']);cw=csv.writer(g);cw.writerow(['n','t','left_event_box','right_event_box','sample','real','admissible'])
  for n in range(args.min,args.max+1):
   print('start',n,t,flush=True);F,I,E,J,H,A,C,P,ti,tp=events(n,t);ib=boxes(I);eb=boxes(E);st=time.perf_counter()
   h.write(json.dumps({'n':n,'t':str(t),'intrinsic':str(I.as_expr()),'projected':str(E.as_expr()),'extra':str(J.as_expr()),'trace':str(H.clear_denoms()[1].primitive()[1].as_expr()),'axisU':str(A.clear_denoms()[1].primitive()[1].as_expr()),'axisW':str(C.clear_denoms()[1].primitive()[1].as_expr())})+'\n');h.flush()
   for i,z in enumerate(samples(ib)):
    v=count(F,n,z);cw.writerow([n,t,str(ib[i-1][0]) if i else '-inf',str(ib[i][0]) if i<len(ib) else 'inf',z,*v]);g.flush()
   row=[n,t,(n+1)**2//4,H.degree(),A.degree(),C.degree(),P.degree(),I.degree(),E.degree(),J.degree(),len(ib),len(eb),ti,tp,time.perf_counter()-st,len(ib)+1];wr.writerow(row);f.flush();print(row,flush=True)
