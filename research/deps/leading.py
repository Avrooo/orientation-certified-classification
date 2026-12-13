"""One-parameter, two-inequality specialization of leading-minor sampling.
Not authors' FGb/RAGlib code. On open cells no zero signs: four Tarski
queries suffice; no claim to reproduce full multi-parameter sign-adaptation.
"""
from j14 import *
from residue_trace import determinant_interp

def lead_minors(A):
 B=A.shape[0]; out=[]
 for k in range(1,B+1):
  Q=A.extract(list(range(k)),list(range(k)));D=sum(max([int(p.degree()) for p in row if p] or [0]) for row in Q.to_list());p=determinant_interp(Q,D)
  if p.is_zero:raise ValueError('zero principal minor: generic congruence needed')
  out.append(primitive(p))
 return out

def sig(ps,z):
 signs=[1]+[sg(p.eval(z)) for p in ps];assert 0 not in signs
 return len(ps)-2*sum(a!=b for a,b in zip(signs,signs[1:]))

if __name__=='__main__':
 with open('leading.csv','w') as f:
  wr=csv.writer(f);wr.writerow(['n','build_s','minors_s','isolation_s','classification_s','total_s','degree','cells','intrinsic_cells','match'])
  for n in range(1,5):
   print('start',n,flush=True);st=time.perf_counter();(F,A,P,E,U,W),_=physical_build(n,S.Rational(1,10));bt=time.perf_counter()-st
   st=time.perf_counter();M=[lead_minors(a) for a in A];Q=S.Poly(1,d,domain=QQ)
   for p in sum(M,[]):Q=Q.lcm(norm(p))
   mt=time.perf_counter()-st;st=time.perf_counter();ab,sp=partition(Q);iso=time.perf_counter()-st
   st=time.perf_counter();vs=[physical_count_from([sig(ps,z) for ps in M]) for z in sp];cl=time.perf_counter()-st
   assert all(v==physical_count_from([int_inertia(a,z) for a in A]) for v,z in zip(vs,sp)); assert Q.rem(E).is_zero
   row=[n,bt,mt,iso,cl,bt+mt+iso+cl,Q.degree(),len(sp),len(partition(E)[1]),'exact'];wr.writerow(row);f.flush();print(row,flush=True)
