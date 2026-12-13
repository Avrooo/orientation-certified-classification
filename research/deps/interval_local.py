from local_updates_v1 import *
class Dyadic:
 def __init__(self,bits):self.S=1<<bits
 def rat(self,q):
  q=S.Rational(q);a=int(q.p)*self.S;b=int(q.q);return a//b,-((-a)//b)
 def add(self,a,b):return a[0]+b[0],a[1]+b[1]
 def sub(self,a,b):return a[0]-b[1],a[1]-b[0]
 def mul(self,a,b):
  z=[x*y for x in a for y in b];return min(z)//self.S,-((-max(z))//self.S)
 def div(self,a,b):
  if self.sign(b)==0:raise ZeroDivisionError
  z=[(x*self.S,y) for x in a for y in b];return min(x//y for x,y in z),max(-((-x)//y) for x,y in z)
 def sign(self,a):return 1 if a[0]>0 else -1 if a[1]<0 else 0
 def eval(self,coeffs,z):
  a=(0,0)
  for c in coeffs:a=self.add(self.mul(a,z),self.rat(c))
  return a
 def detsign(self,a):
  a=[r[:] for r in a];m=len(a);sign=1
  for j in range(m):
   k=max(range(j,m),key=lambda i:min(abs(a[i][j][0]),abs(a[i][j][1])) if self.sign(a[i][j]) else -1)
   p=self.sign(a[k][j])
   if not p:return 0
   if k!=j:a[k],a[j]=a[j],a[k];sign=-sign
   sign*=p
   for i in range(j+1,m):
    v=self.div(a[i][j],a[j][j])
    for l in range(j+1,m):a[i][l]=self.sub(a[i][l],self.mul(v,a[j][l]))
  return sign

def interval_cofactors(C,which,event,ab):
 a,b=ab
 for bits in (96,160,256,384,512,768,1024,1536):
  if a!=b:a,b=event.refine_root(a,b,eps=S.Rational(1,2**(bits//2)))
  D=Dyadic(bits);z=(D.rat(a)[0],D.rat(b)[1]);res={}
  for j in which:
   A=[[D.eval(c,z) for c in row] for row in C[j]];m=len(A)
   for k in range(m):
    ids=[i for i in range(m) if i!=k];s=D.detsign([[A[p][q] for q in ids] for p in ids])
    if s:res[j]=s;break
  if len(res)==len(which):return res,bits
 raise ValueError('interval cofactor unresolved')

def run_fast(n,t,write):
 st=time.perf_counter();F,A,(h,ax,ay),E,U,W=build(n,t);bt=time.perf_counter()-st
 ib=boxes(E);sp=samples(ib);D=list(map(primitive,[h,h*ax,h*ay,h*ax*ay]));assert all(p.gcd(p.diff()).degree()==0 for p in [h,ax,ay]);assert all(p.gcd(q).degree()==0 for p,q in [(h,ax),(h,ay),(ax,ay)]);assert all(p.eval(0)!=0 for p in [h,ax,ay])
 st=time.perf_counter();C=[[[S.Poly(K.to_sympy(p),d).all_coeffs() for p in row] for row in M.to_list()] for M in A];s=[inertia(M,sp[0]) for M in A];pred=[count_from(s,sp[0])];maxbits=0;nj=0
 for i,(ab,m) in enumerate(ib):
  l,r=ab;old=s.copy();which=[j for j,p in enumerate(D) if (p.eval(l)==0 if l==r else sg(p.eval(l))*sg(p.eval(r))<0)]
  if l==r==0:assert not which;typ='scaling';bound=None;bits=0
  else:
   typ='fold' if 0 in which else 'U-axis' if 1 in which else 'w-axis';assert which in ([0,1,2,3],[1,3],[2,3]);factor=h if typ=='fold' else ax if typ=='U-axis' else ay
   cof,bits=interval_cofactors(C,which,factor,ab);maxbits=max(maxbits,bits)
   for j in which:s[j]+=2*sg(D[j].eval(sp[i+1]))*cof[j];nj+=1
   before=count_from(old,sp[i]);after=count_from(s,sp[i+1]);assert sg(sp[i])==sg(sp[i+1])
   if typ=='fold':assert abs(after[0]-before[0])==2 and abs(after[1]-before[1]) in (0,2);bound=((before[0]+after[0])//2,(before[1]+after[1])//2)
   else:assert before[0]==after[0] and abs(before[1]-after[1])<=1;bound=(before[0],min(before[1],after[1]))
  pred.append(count_from(s,sp[i+1]));write.writerow([n,str(t),str(ab),typ,str(bound),str(pred[-2]),str(pred[-1]),bits])
 lt=time.perf_counter()-st
 st=time.perf_counter();base=[count_from([inertia(M,z) for M in A],z) for z in sp];ht=time.perf_counter()-st;assert base==pred
 st=time.perf_counter();base=[count(F,n,z) for z in sp];et=time.perf_counter()-st;assert base==pred
 return [n,str(t),len(sp),len(ib)-1,nj,maxbits,bt,lt,ht,et]
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--max',type=int,default=5);p.add_argument('--min',type=int,default=1);p.add_argument('--t',default='1/10');p.add_argument('--out',default='interval');args=p.parse_args()
 with open(args.out+'_summary.csv','w') as f,open(args.out+'_events.csv','w') as g:
  a=csv.writer(f);a.writerow(['n','t','cells','physical_events','signature_jumps','max_bits','build_s','local_s','hermite_samples_s','elimination_samples_s']);b=csv.writer(g);b.writerow(['n','t','event_box','type','boundary_real_admissible','left_real_admissible','right_real_admissible','bits'])
  for n in range(args.min,args.max+1):
   print('start',n,args.t,flush=True);row=run_fast(n,S.Rational(args.t),b);a.writerow(row);f.flush();g.flush();print(row,flush=True)
