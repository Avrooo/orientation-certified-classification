"""Rerun J12 direct sweep and independently reclassify algebraic boundaries."""
from general_audit import *
from direct_count import run_direct
from physical import physical_build
from fallback import strict_count,strict_mats,factor_at
import ast,io,time
with open('rabi_audit.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['degree','intervals','events','exact_boundary_matches','seconds'])
 for n in range(1,6):
  start=time.perf_counter();buf=io.StringIO();r=run_direct(n,S.Rational(1,10),'physical',csv.writer(buf));rows=list(csv.reader(io.StringIO(buf.getvalue())))
  (F,A,P,E,U,W),ts=physical_build(n,S.Rational(1,10));forms=strict_mats(A[0],U,W);matches=0
  from functools import lru_cache
  cp=[list(map(poly,M.charpoly())) for M in forms]
  def csig(c,p,box):
   signs=[sign_at(q,p,box) for q in c]
   def V(s):
    s=[x for x in s if x];return sum(x!=y for x,y in zip(s,s[1:]))
   return V(signs)-V([s*(-1)**i for i,s in enumerate(signs)])
  for row in rows:
   box=tuple(S.Rational(v) for v in row[3].strip('()').split(', '));v=strict_value([csig(M,factor_at(E,box),box) for M in cp],2);assert v==ast.literal_eval(row[5]),(n,box,v,row[5]);matches+=1
  wr.writerow([n,r[3],r[4],matches,time.perf_counter()-start]);f.flush();print(n,r[3],r[4],matches,flush=True)
