"""Unscaled physical bias chart; d is epsilon (not -1/epsilon)."""
from graded import *
from interval_local import interval_cofactors
from local_updates_v1 import inertia,sg,primitive
import inspect
# Keep the same recurrence with L=1 and epsilon variable.
def physical_constraints(n,t):
 R,u0,w0,d0=ring('u,w,d',QQ);t=QQ.convert(t);q=1+4*t*t;r=1-2*t;m=1+2*t;O=r*m/q;g=2*t/q;k=q/r;h=m/r
 A=[R.zero]*4+[R.one];B=[R.zero]*2+[R.one]
 for i in range(1,n+3):
  j=n+2-i;M=n+3-i;N=(n+4-i)*M;W=w0 if i%2==0 else R.one;C=j*(1+4*t*g)-(n+2)*O+4*t*g
  b=(-u0*A[-2]/4-t*h*M*W*B[-1]-g*t*N*B[-2])/(i*O)
  a=b-k*W*A[-1]/2-(C+2*t*q*w0/r**2+2*d0)*A[-2]/4-t*h*M*W*A[-3]/4-g*t*N*A[-4]/4;A.append(a);B.append(b)
 return A[-2:]

def physical_build(n,t):
 st=time.perf_counter();fs=physical_constraints(n,t);F=[p.as_expr() for p in fs];U,W,bas=graded_quotient(fs,n);tq=time.perf_counter()-st
 st=time.perf_counter();H,tr=trace_fast(F,U,W,bas,n);A=[H,H*U,H*W,H*U*W];th=time.perf_counter()-st
 st=time.perf_counter();B=len(bas);h,ax,ay=[determinant_interp(M,D) for M,D in zip([H,U,W],[(n-1)*B,B,B])];E=norm(h*ax*ay);td=time.perf_counter()-st
 return (F,A,[h,ax,ay],E,U,W),(tq,th,td)

def physical_count_from(s):
 a,b,c,e=s;v=a+b+c+e;assert v%4==0;return a,v//4
# independent baseline is same exact elimination with positive physical coordinates
src=inspect.getsource(count).replace('def count(F,n,z):','def physical_count(F,n,z):').replace('z*b.eval(p)*a.eval(p)>0 and z*c.eval(p)*a.eval(p)>0','b.eval(p)*a.eval(p)>0 and c.eval(p)*a.eval(p)>0')
exec(src)

def physical_atlas(n,t,write):
 (F,A,(h,ax,ay),E,U,W),ts=physical_build(n,t); bt=sum(ts);st=time.perf_counter();ib=boxes(E);sp=samples(ib) if ib else [S.Integer(0)];it=time.perf_counter()-st;D=list(map(primitive,[h,h*ax,h*ay,h*ax*ay]));assert all(p.gcd(p.diff()).degree()==0 for p in [h,ax,ay]);assert all(p.gcd(q).degree()==0 for p,q in [(h,ax),(h,ay),(ax,ay)])
 st=time.perf_counter();C=[[[S.Poly(K.to_sympy(p),d).all_coeffs() for p in row] for row in M.to_list()] for M in A];s=[inertia(M,sp[0]) for M in A];pred=[physical_count_from(s)];maxbits=0;nj=0
 for i,(ab,m) in enumerate(ib):
  l,r=ab;old=s.copy();which=[j for j,p in enumerate(D) if (p.eval(l)==0 if l==r else sg(p.eval(l))*sg(p.eval(r))<0)]
  typ='fold' if 0 in which else 'U-axis' if 1 in which else 'w-axis';assert which in ([0,1,2,3],[1,3],[2,3]);factor=h if typ=='fold' else ax if typ=='U-axis' else ay
  cof,bits=interval_cofactors(C,which,factor,ab);maxbits=max(maxbits,bits)
  for j in which:s[j]+=2*sg(D[j].eval(sp[i+1]))*cof[j];nj+=1
  before=physical_count_from(old);after=physical_count_from(s)
  if typ=='fold':assert abs(after[0]-before[0])==2 and abs(after[1]-before[1]) in (0,2);bound=((before[0]+after[0])//2,(before[1]+after[1])//2)
  else:assert before[0]==after[0] and abs(before[1]-after[1])<=1;bound=(before[0],min(before[1],after[1]))
  pred.append(after);write.writerow([n,str(t),str(ab),typ,str(bound),str(before),str(after),bits]);
 lt=time.perf_counter()-st
 st=time.perf_counter();base=[physical_count_from([inertia(M,z) for M in A]) for z in sp];ht=time.perf_counter()-st;assert base==pred
 st=time.perf_counter();base=[physical_count(F,n,z) for z in sp];et=time.perf_counter()-st;assert base==pred
 # epsilon=0 check using independent elimination
 zero=physical_count_from([inertia(M,0) for M in A]);assert zero==physical_count(F,n,S.Integer(0))
 return [n,str(t),len(sp),len(ib),nj,maxbits,bt,it,lt,ht,et,*zero]

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--min',type=int,default=1);p.add_argument('--max',type=int,default=6);p.add_argument('--t',default='1/10');p.add_argument('--out',default='physical');a=p.parse_args();t=S.Rational(a.t)
 with open(a.out+'_summary.csv','w') as f,open(a.out+'_events.csv','w') as g:
  wr=csv.writer(f);wr.writerow(['n','t','cells','events','signature_jumps','maxbits','build_s','isolation_s','local_s','hermite_s','elimination_s','zero_real','zero_admissible']);ew=csv.writer(g);ew.writerow(['n','t','event_box','type','boundary_real_admissible','left_real_admissible','right_real_admissible','bits'])
  for n in range(a.min,a.max+1):
   print('start',n,flush=True);row=physical_atlas(n,t,ew);wr.writerow(row);f.flush();g.flush();print(row,flush=True)
