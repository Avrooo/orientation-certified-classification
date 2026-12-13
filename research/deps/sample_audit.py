from j14 import *
from collections import defaultdict
rows=list(csv.DictReader(open('matched_cells.csv')))+list(csv.DictReader(open('physical6_cells.csv')))
with open('elimination_audit.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['n','t','matches','seconds'])
 for n in range(2,7):
  F=[q.as_expr() for q in physical_constraints(n,S.Rational(1,10))];st=time.perf_counter();count=0
  for r in rows:
   if int(r['n'])!=n or r['kind']!='sample':continue
   z=S.Rational(r['parameter']);v=physical_count(F,n,z);assert v==(int(r['real']),int(r['admissible'])),(n,z,v,r);count+=1
  wr.writerow([n,'1/10',count,time.perf_counter()-st]);f.flush();print(n,count,flush=True)
