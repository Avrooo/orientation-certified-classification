"""Matched classification using shared freshly constructed quotient and event partition."""
from replay import *
import orientation as v2
from types import SimpleNamespace

def baseline_setup(F,H,U,W):
 J=S.Matrix(F).jacobian((u,w));Gs=[F+[S.expand(J.det())],F+[u],F+[w]]
 P0=SimpleNamespace(Gp=[([P(f) for f in g],[[P(S.diff(f,z)) for z in (u,w,d)] for f in g]) for g in Gs],Js=[[P(J[i,j]) for j in range(2)] for i in range(2)])
 return P0,coeff(H),coeff(U),coeff(W)

def cert_mpf(P0,j,x,lo,hi):
 # original V2 high-precision proposal must not be truncated to float
 G,DG=P0.Gp[j];x=mp.matrix(x)
 for _ in range(10):
  JJ=mp.matrix([[p.pt(x) for p in row] for row in DG]);dx=mp.lu_solve(JJ,-mp.matrix([p.pt(x) for p in G]));x+=dx
  if max(map(abs,dx))<mp.mpf('1e-45'):break
 Y=mp.inverse(mp.matrix([[p.pt(x) for p in row] for row in DG]));
 for bits in (96,160,256):
  try:
   D,B,norm,orient=verify(G,DG,x,Y,lo,hi,bits)
   if j==0:
    sx,sy=map(D.sign,B[:2]);assert sx and sy;dr=2*orient;dn=dr if sx==sy==1 else 0
   else:
    K=[[p.iv(D,B) for p in row] for row in P0.Js];det=D.sign(D.sub(D.mul(K[0][0],K[1][1]),D.mul(K[0][1],K[1][0])));other=D.sign(B[1 if j==1 else 0]);assert det and other;dr=0;dn=orient*det if other==1 else 0
   return dr,dn,bits
  except (ValueError,AssertionError):pass
 raise ValueError('verification failed')

def orient_route(F,H,U,W,P,E,ab,sp,mode):
 st=tick();val=lambda z:count_from([int_inertia(M,z) for M in [H,H*U,H*W,H*U*W]],1);vs=[val(sp[0])];ev=[]
 if mode=='V2': pr,CH,CU,CW=baseline_setup(F,H,U,W)
 else:pr=Proposer(F)
 setup=tick()-st;ss=cs=0;swap=0;maxbits=0
 for k,q in enumerate(ab):
  j=event_type(P,q,True);t=tick()
  if mode=='V2':
   x=axis_seed(F,j,P[j],q) if j else seed(CH,CU,CW,P[j],q,prec=180 if U.shape[0]>=12 else 100)
  else:
   x,_=pr.proposal(q,j,sp[k],sp[k+1]);
   if x is None and j==0:x,_=pr.proposal(q,j,sp[k],sp[k+1],True);swap+=1
   if x is None:raise ValueError('no direct proposal')
   x=[mp.mpf(float(z)) for z in x]
  ss+=tick()-t;t=tick();dr,dn,bits=cert_mpf(pr,j,x,sp[k],sp[k+1]);cs+=tick()-t;maxbits=max(bits,maxbits)
  old=vs[-1];new=(old[0]+dr,old[1]+dn);ev.append(regular_boundary(old,new,j));vs.append(new)
 return (vs,ev),dict(setup_s=setup,seed_s=ss,refine_verify_s=cs,class_s=setup+ss+cs,projection_switches=swap,max_bits=maxbits)

def buildcase(tag):
 if tag[0]=='R':
  (F,A,P,E,U,W),_=physical_build(int(tag[1:]),S.Rational(1,10));H=A[0]
 else:
  F,H,U,W,P,E,*_=build(*map(int,tag[1:]),1,1)
 return F,H,U,W,list(map(primitive,P)),E

def main(tags,reps,out):
 rows=[]
 for tag in tags:
  clear_cache();st=tick();F,H,U,W,P,E=buildcase(tag);build_s=tick()-st;st=tick();ab,sp=partition(E);iso_s=tick()-st
  assert all(p.gcd(p.diff()).degree()==0 for p in P) and all(p.gcd(q).degree()==0 for p,q in combinations(P,2))
  ref=None
  for rep in range(reps):
   for mode in (['sample','V1','V2','V3'] if rep%2==0 else ['V3','V2','V1','sample']):
    clear_cache();mq.cache_clear();t=tick()
    if mode in ('sample','V1'):
     v,e,stats=sweep(H,U,W,P,E,ab,sp,'sample' if mode=='sample' else 'direct');ans=(v,e);a=dict(class_s=tick()-t)
    else:ans,a=orient_route(F,H,U,W,P,E,ab,sp,mode)
    if ref is None:ref=ans
    assert ans==ref,(tag,rep,mode);r=dict(case=tag,rep=rep,mode=mode,events=len(ab),intervals=len(sp),shared_build_s=build_s,shared_isolate_s=iso_s,**a);r['total_with_shared_s']=build_s+iso_s+r['class_s'];rows.append(r);pd.DataFrame(rows).to_csv(out,index=False);print(r,flush=True)
if __name__=='__main__':main(sys.argv[1].split(','),int(sys.argv[2]),sys.argv[3])
