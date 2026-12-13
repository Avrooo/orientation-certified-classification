import shared_kernel as J
from shared_kernel import *
import io,random
# independent rational inertia check including singular symmetric matrices
random.seed(31);N=0
for m in range(1,9):
 for rep in range(30):
  A=S.Matrix(m,m,lambda i,j:0); 
  for i in range(m):
   for j in range(i,m):A[i,j]=A[j,i]=S.Rational(random.randrange(-4,5),random.randrange(1,6))
  if rep%3==0:A[-1,:]=S.zeros(1,m);A[:,-1]=S.zeros(m,1)
  M=DomainMatrix.from_Matrix(A).convert_to(K);assert int_inertia(M,0)==horner_inertia(M,0)==inertia(M,0);N+=1
print('inertia audits',N,flush=True)
# simultaneous singularity and axis crossings, with irrational event parameters too.
old=J.physical_build
with open('synthetic.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['n','t','chart','event_box','type','boundary','left','right','coordinate_signs','mode','bits','attempts'])
 for case in (1,2):
  q=d if case==1 else d*d-2;a=K.from_sympy(q);U=DomainMatrix.from_list([[K.zero,a*a],[K.one,K.zero]],K);W=DomainMatrix.eye(2,K).to_dense().scalarmul(a);H=DomainMatrix.from_list([[K.convert(2),K.zero],[K.zero,2*a*a]],K);A=[H,H*U,H*W,H*U*W];P=list(map(poly,[H.det(),U.det(),W.det()]));E=norm(P[0]*P[1]*P[2]);F=[u*u-q*q,w-q];J.physical_build=lambda n,t:((F,A,P,E,U,W),(0,0,0));res=J.run(2,S.Rational(1,10),'physical',wr,audit=False);assert res[8]==case
 J.physical_build=old
print('integrated nonregular audits passed',flush=True)
