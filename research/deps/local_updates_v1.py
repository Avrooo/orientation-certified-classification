from events import *
def sg(x):return 1 if x>0 else -1 if x<0 else 0
def build(n,t):
 F=constraints(n,t);U,W,bas=quotient(F,n);B=len(bas);I=DomainMatrix.eye(B,K).to_dense();pu=[I];pw=[I]
 for i in range(2*max(int(S.degree(b,u)) for b in bas)):pu.append(pu[-1]*U)
 for j in range(2*max(int(S.degree(b,w)) for b in bas)):pw.append(pw[-1]*W)
 tr={};rows=[]
 for a in bas:
  row=[]
  for b in bas:
   ij=(int(S.degree(a*b,u)),int(S.degree(a*b,w)))
   if ij not in tr:
    M=(pu[ij[0]]*pw[ij[1]]).to_list();tr[ij]=sum((M[k][k] for k in range(B)),K.zero)
   row.append(tr[ij])
  rows.append(row)
 H=DomainMatrix.from_list(rows,K);A=[H,H*U,H*W,H*U*W];assert all(M==M.transpose() for M in A)
 h,ax,ay=map(poly,[H.det(),U.det(),W.det()]);return F,A,[h,ax,ay],norm(h*ax*ay*S.Poly(d,d)),U,W

def inertia(M,z):
 a=[[QQ.convert(K.to_sympy(p).subs(d,z)) for p in row] for row in M.to_list()];sig=0
 while a:
  m=len(a);k=next((i for i in range(m) if a[i][i]),None)
  if k is None:
   ij=next(((i,j) for i in range(m) for j in range(i+1,m) if a[i][j]),None)
   if ij is None:break
   i,j=ij;v=a[i][j];keep=[k for k in range(m) if k not in ij];a=[[a[p][q]-(a[p][i]*a[j][q]+a[p][j]*a[i][q])/v for q in keep] for p in keep];continue
  v=a[k][k];sig+=sg(v);keep=[i for i in range(m) if i!=k];a=[[a[p][q]-a[p][k]*a[k][q]/v for q in keep] for p in keep]
 return sig

def primitive(p):return p.clear_denoms()[1].primitive()[1]
def at_sign(p,E,ab):
 if p.is_zero:return 0
 p=primitive(p);a,b=ab
 if a==b:return sg(p.eval(a))
 g=p.gcd(E)
 if g.degree()>0 and g.count_roots(a,b):return 0
 for _ in range(300):
  l=h=S.Integer(0)
  for c in p.all_coeffs():
   z=(l*a,l*b,h*a,h*b);l=min(z)+c;h=max(z)+c
  if l>0:return 1
  if h<0:return -1
  a,b=E.refine_root(a,b,steps=8)
 raise RuntimeError('sign refinement failed')
def count_from(s,z):
 a,b,c,e=s;v=a+sg(z)*(b+c)+e;assert v%4==0;return a,v//4

def run(n,t,write):
 st=time.perf_counter();F,A,(h,ax,ay),E,U,W=build(n,t);bt=time.perf_counter()-st
 ib=boxes(E);sp=samples(ib);D=list(map(primitive,[h,h*ax,h*ay,h*ax*ay]));assert all(p.gcd(p.diff()).degree()==0 for p in [h,ax,ay]);assert all(p.gcd(q).degree()==0 for p,q in [(h,ax),(h,ay),(ax,ay)]);assert all(p.eval(0)!=0 for p in [h,ax,ay])
 st=time.perf_counter();s=[inertia(M,sp[0]) for M in A];pred=[count_from(s,sp[0])];boundary=[];cache={};nj=0
 for i,(ab,m) in enumerate(ib):
  l,r=ab;old=s.copy();which=[j for j,p in enumerate(D) if (p.eval(l)==0 if l==r else sg(p.eval(l))*sg(p.eval(r))<0)]
  if l==r==0:assert not which;typ='scaling';bound=None
  else:
   typ='fold' if 0 in which else 'U-axis' if 1 in which else 'w-axis';assert which in ([0,1,2,3],[1,3],[2,3])
   for j in which:
    for k in range(A[j].shape[0]):
     if (j,k) not in cache:
      ids=[i for i in range(A[j].shape[0]) if i!=k];cache[j,k]=poly(A[j].extract(ids,ids).det()) if ids else S.Poly(1,d,domain=QQ)
     co=at_sign(cache[j,k],E,ab)
     if co:break
    else:raise RuntimeError('no cofactor')
    right=sg(D[j].eval(sp[i+1]));assert right;s[j]+=2*right*co;nj+=1
   before=count_from(old,sp[i]);after=count_from(s,sp[i+1]);assert sg(sp[i])==sg(sp[i+1])
   if typ=='fold':
    assert abs(after[0]-before[0])==2 and abs(after[1]-before[1]) in (0,2);bound=((before[0]+after[0])//2,(before[1]+after[1])//2)
   else:
    assert before[0]==after[0] and abs(before[1]-after[1])<=1;bound=(before[0],min(before[1],after[1]))
  pred.append(count_from(s,sp[i+1]));boundary.append((ab,typ,bound));write.writerow([n,str(t),str(ab),typ,str(bound),str(pred[-2]),str(pred[-1]),str(tuple(old)),str(tuple(s))])
 lt=time.perf_counter()-st
 st=time.perf_counter();base=[count_from([inertia(M,z) for M in A],z) for z in sp];ht=time.perf_counter()-st;assert base==pred
 st=time.perf_counter();base=[count(F,n,z) for z in sp];et=time.perf_counter()-st;assert base==pred
 H=A[0];U2=U*U;W2=W*W;mats=[H*U2*W2,H*U2*W,H*U*W2,H*U*W];rc=0
 for ab,typ,bound in boundary:
  if ab[0]!=ab[1] or typ=='scaling':continue
  z=ab[0];q=[inertia(T,z) for T in mats];v=q[0]+sg(z)*(q[1]+q[2])+q[3];assert v%4==0 and (inertia(H,z),v//4)==bound;rc+=1
 return [n,str(t),len(sp),len(ib)-1,sum(z[1]=='fold' for z in boundary),sum(z[1] in ('U-axis','w-axis') for z in boundary),len(cache),nj,rc,bt,lt,ht,et]
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--max',type=int,default=5);p.add_argument('--min',type=int,default=1);p.add_argument('--t',default='1/10');p.add_argument('--out',default='local');args=p.parse_args()
 with open(args.out+'_summary.csv','w') as f,open(args.out+'_events.csv','w') as g:
  a=csv.writer(f);a.writerow(['n','t','cells','physical_events','folds','axis_events','cofactor_polynomials','signature_jumps','rational_boundary_audits','build_s','local_s','hermite_samples_s','elimination_samples_s']);b=csv.writer(g);b.writerow(['n','t','event_box','type','boundary_real_admissible','left_real_admissible','right_real_admissible','left_signatures','right_signatures'])
  for n in range(args.min,args.max+1):
   print('start',n,args.t,flush=True);row=run(n,S.Rational(args.t),b);a.writerow(row);f.flush();g.flush();print(row,flush=True)
