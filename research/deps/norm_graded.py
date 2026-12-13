from graded import *
def norm_quotient(fs,n):
 ds=[(n+1)//2,n//2+1]; B=ds[0]*ds[1]; nf={};basis=[]; coeffs=[]
 for f in fs:
  terms={}
  for (i,j,k),a in f.items():
   if (i,j) not in terms:terms[i,j]=K.zero
   terms[i,j][(k,)]=a
  coeffs.append(terms)
 for k in range(max(n,2*n-2)+1):
  mm=[(i,k-i) for i in range(k+1)];L=[]
  for f,deg in zip(coeffs,ds):
   if k>=deg:
    for i in range(k-deg+1):
     j=k-deg-i; L.append({(a+i,b+j):c for (a,b),c in f.items()})
  H=S.Matrix([[S.Rational(p.get(m,K.zero).get((0,),QQ.zero)) for m in mm] for p in L]) if L else S.zeros(0,k+1)
  if L:
   _,ri=H.T.rref();L=[L[i] for i in ri];H=H[list(ri),:]
  _,piv=H.rref();assert len(piv)==len(L)
  for i,m in enumerate(mm):
   if i not in piv:
    nf[m]={len(basis):K.one};basis.append(m)
  if L:
   T=H[:,list(piv)].inv();res=[]
   for p in L:
    row={}
    for m,c in p.items():
     if m not in nf:continue
     for j,b in nf[m].items():row[j]=row.get(j,K.zero)+c*b
    res.append(row)
   for l,i in enumerate(piv):
    row={}
    for c,z in zip(T[l,:],res):
     if c:
      cc=QQ.convert(-c)
      for j,b in z.items():row[j]=row.get(j,K.zero)+cc*b
    nf[mm[i]]={j:b for j,b in row.items() if b}
 assert len(basis)==B
 def matrix(a,b):
  P=[nf[i+a,j+b] for i,j in basis];return DomainMatrix.from_list([[p.get(j,K.zero) for p in P] for j in range(B)],K)
 J=fs[0].diff(0)*fs[1].diff(1)-fs[0].diff(1)*fs[1].diff(0)
 jc={}
 for (i,j,k),a in J.items():
  if (i,j) not in jc:jc[i,j]=K.zero
  jc[i,j][(k,)]=a
 cols=[]
 for i,j in basis:
  row={}
  for (a,b),c in jc.items():
   for l,z in nf[i+a,j+b].items():row[l]=row.get(l,K.zero)+c*z
  cols.append(row)
 MJ=DomainMatrix.from_list([[c.get(j,K.zero) for c in cols] for j in range(B)],K)
 return matrix(1,0),matrix(0,1),MJ,[u**i*w**j for i,j in basis]

def direct(n,t):
 st=time.perf_counter();fs=fast_constraints(n,t);U,W,J,bas=norm_quotient(fs,n);B=len(bas);prep=time.perf_counter()-st
 st=time.perf_counter();h,ax,ay=[determinant_interp(M,D) for M,D in zip([J,U,W],[(n-1)*B,B,B])];E=norm(h*ax*ay*S.Poly(d,d));dt=time.perf_counter()-st
 return E,h,ax,ay,prep,dt
if __name__=='__main__':
 with open('norm_graded.csv','w') as f:
  wr=csv.writer(f);wr.writerow(['n','t','prep_s','det_s','total_s','trace_based_s','norm_match'])
  for n in range(1,7):
   t=S.Rational(1,10);E,h,a,b,pt,dt=direct(n,t);new,ts=fast_build2(n,t);assert E==new[3] and h.exquo(new[2][0]).degree()==0 and a==new[2][1] and b==new[2][2];row=[n,t,pt,dt,pt+dt,sum(ts),'exact'];wr.writerow(row);f.flush();print(row,flush=True)
