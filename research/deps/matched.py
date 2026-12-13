from graded import *
from statistics import median
from sympy.core.cache import clear_cache
with open('matched.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['n','rep','order','old_s','new_s','exact'])
 for n in [3,4,5]:
  for rep in range(2):
   t=S.Rational(1,10);times={};data={};order=['old','new'] if rep==0 else ['new','old']
   for name in order:
    clear_cache();st=time.perf_counter();data[name]=build(n,t) if name=='old' else fast_build2(n,t)[0];times[name]=time.perf_counter()-st
   a=data['old'];b=data['new'];assert all(S.expand(p-q)==0 for p,q in zip(a[0],b[0])) and a[1:4]==b[1:4] and a[4].to_list()==b[4].to_list() and a[5].to_list()==b[5].to_list()
   row=[n,rep+1,'-'.join(order),times['old'],times['new'],1];wr.writerow(row);f.flush();print(row,flush=True)
