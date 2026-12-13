"""Independent exact test: x^2=d, inequalities x+a_i>0.
Distinct nonzero shifts of distinct absolute value; simple events at 0,a_i^2.
"""
from anchored import certify
from verified_kernel import *

def truth(z,shifts):
 z=S.Rational(z)
 if z<0:return 0,0
 if z==0:return 1,int(all(a>0 for a in shifts))
 # positive root: if a<0 require z>a^2; negative root: a>0 and z<a^2.
 plus=all(a>=0 or z>a*a for a in shifts)
 minus=all(a>0 and z<a*a for a in shifts)
 return 2,int(plus)+int(minus)

def test(shifts,writer):
 H=S.Matrix([[2,0],[0,2*d]]);Ms=[S.Matrix([[a,d],[1,a]]) for a in shifts];Hs=[H]+[H*M for M in Ms];events=[(S.Integer(0),0)]+sorted([(S.Integer(a*a),i+1) for i,a in enumerate(shifts)]);r,N=truth(-1,shifts);p=len(shifts);out=0
 for i,(alpha,j) in enumerate(events):
  z=(alpha+events[i+1][0])/2 if i+1<len(events) else alpha+1
  old=(r,N);D=S.Poly(Hs[j].det(),d,domain=QQ);others=list(range(p)) if j==0 else [k for k in range(p) if k!=j-1]
  def cf(M):return [[S.Poly(e,d,domain=QQ).all_coeffs() for e in row] for row in M.tolist()]
  co,signs,bits,attempt=certify(cf(Hs[j]),[cf(Ms[k]) for k in others],D,(alpha,alpha))
  cross=sg(D.eval(z))*co
  if j==0:r+=2*cross;N+=2*cross*int(all(s>0 for s in signs));bd=((old[0]+r)//2,(old[1]+N)//2)
  else:N+=cross*int(all(s>0 for s in signs));bd=(r,min(old[1],N))
  assert (r,N)==truth(z,shifts) and bd==truth(alpha,shifts)
  writer.writerow([p,str(shifts),str(alpha),j,str(old),str((r,N)),str(bd),str(signs),attempt]);out+=1
 return out
if __name__=='__main__':
 with open('multi_audit.csv','w') as f:
  w=csv.writer(f);w.writerow(['p','shifts','event','event_index','left','right','boundary','inactive_signs','attempts']);n=0
  for p in [1,2,3,5,8,12]:
   for shifts in [list(range(1,p+1)),[(-1)**i*(i+1) for i in range(p)]]:n+=test(shifts,w)
  print('exact multi-inequality event tests',n)
