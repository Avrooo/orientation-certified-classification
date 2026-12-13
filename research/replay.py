from direct_seed import *
from pathlib import Path
import os
if os.environ.get("USE_JET")=="1":
 from jet_seed import JetProposer as Proposer
import ast, pandas as pd
from time import perf_counter as tick
from sympy.core.cache import clear_cache
ROOT=Path(os.environ.get('AMC_REFERENCE_ATLAS', str(Path(__file__).resolve().parent/'reference_atlas')))

def make_F(tag):
 if tag[0]=='R':return [f.as_expr() for f in physical_constraints(int(tag[1:]),S.Rational(1,10))]
 if tag=='FHN':return [u-u**3/3-w+d,u+S.Rational(7,10)-2*w]
 r,s=map(int,tag[1:]);B=S.diag(*[0,1,-1][:r]);C=S.diag(*[0,2,-2,3][:s]);A=S.diag(*[-2,1,3][:r])+d*S.diag(*[1,-1,2][:r]);Z=S.diag(*[2,-3,1,4][:s])+d*S.diag(*[-1,2,-2,1][:s])
 for i in range(r-1):A[i,i+1]=A[i+1,i]=1
 for i in range(s-1):Z[i,i+1]=Z[i+1,i]=1
 return [S.expand((u*S.eye(r)+w*B+A).det()),S.expand((w*S.eye(s)+u*C+Z).det())]

def local_cert(P0,j,x,lo,hi):
 G,DG=P0.Gp[j];x=mp.matrix([mp.mpf(float(z)) for z in x]);
 for _ in range(8):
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
   return dict(bits=bits,norm=norm,orientation=orient,dr=dr,dn=dn,box=str(B),center=str([mp.nstr(z,65) for z in x]),C=str([[mp.nstr(Y[i,k],65) for k in range(3)] for i in range(3)]))
  except (ValueError,AssertionError):pass
 raise ValueError('verification failed')

def get_archive(tag):
 df=pd.concat([pd.read_csv(ROOT/'orientation_events.csv'),pd.read_csv(ROOT/'degree7_combined_events.csv')]);r=df[df.case==tag].sort_values('index').to_dict('records')
 q=[tuple(S.sympify(x['parameter_box'])) for x in r];sp=[S.floor(q[0][0])-1]+[compact(a[1],b[0]) for a,b in zip(q,q[1:])]+[S.ceiling(q[-1][1])+1]
 return r,q,sp

def main(tags,out):
 rows=[];sums=[]
 for tag in tags:
  clear_cache();st=tick();F=make_F(tag);pr=Proposer(F);setup=tick()-st;r,qs,sp=get_archive(tag);ok=0;seed_s=cert_s=0
  for k,(a,q) in enumerate(zip(r,qs)):
   j=int(a['type']);t=tick();x,attempt=pr.proposal(q,j,sp[k],sp[k+1]);route='u' if j==0 else 'axis'
   if x is None and j==0:
    x,att=pr.proposal(q,j,sp[k],sp[k+1],True);attempt+=att;route='w'
   st0=tick()-t;seed_s+=st0;t=tick();rec={};reason=''
   try:
    if x is None:raise ValueError('no proposal')
    rec=local_cert(pr,j,x,sp[k],sp[k+1]);cs=tick()-t
    target=ast.literal_eval(a['right_count']);bound=ast.literal_eval(a['event_count']);left=(target[0]-rec['dr'],target[1]-rec['dn']);assert regular_boundary(left,target,j)==bound
    if k:assert left==ast.literal_eval(r[k-1]['right_count'])
    else:
     n=int(tag[1:]) if tag[0]=='R' else sum(map(int,tag[1:]))-1 if tag[0]=='P' else None
     assert left==(physical_count(F,n,sp[0]) if n is not None else (1,0))
    assert int(a['orientation'])==rec['orientation'];ok+=1
   except Exception as e:reason=repr(e);cs=tick()-t
   cert_s+=cs
   rows.append(dict(case=tag,index=k,type=j,parameter_box=str(q),left_gap=str(sp[k]),right_gap=str(sp[k+1]),seed_s=st0,cert_s=cs,attempts=attempt,projection=route,success=not reason,reason=reason,**rec));pd.DataFrame(rows).to_csv(out+'_events.csv',index=False)
   if reason:print('FAIL',tag,k,j,reason,flush=True)
  sums.append(dict(case=tag,events=len(r),passed=ok,setup_s=setup,seed_s=seed_s,cert_s=cert_s,total_s=setup+seed_s+cert_s));print(sums[-1],flush=True);pd.DataFrame(sums).to_csv(out+'.csv',index=False)
if __name__=='__main__':main(sys.argv[1].split(','),sys.argv[2])
