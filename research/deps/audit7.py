from j14 import *
rows=list(csv.DictReader(open('physical7_cells.csv')));F=[q.as_expr() for q in physical_constraints(7,S.Rational(1,10))]
with open('audit7.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['sample','real','admissible']);start=time.perf_counter()
 for row in rows:
  if row['kind']!='sample':continue
  z=S.Rational(row['parameter']);v=physical_count(F,7,z);assert v==(int(row['real']),int(row['admissible'])),(z,v,row);wr.writerow([z,*v]);f.flush()
 print('matches',sum(r['kind']=='sample' for r in rows),'time',time.perf_counter()-start,flush=True)
