from v4 import *
from benchmark_v3 import buildcase
rows=[]
for tag in sys.argv[1].split(','):
  for rep in range(3):
    clear_cache();mq.cache_clear();st=tick();F,H,U,W,P,E=buildcase(tag);bt=tick()-st;st=tick();ab,sp=partition(E);iso=tick()-st;ref=None
    for mode in (['sample','anchor','v4','lex'] if rep%2==0 else ['lex','v4','anchor','sample']):
      clear_cache();mq.cache_clear();st=tick()
      if mode in ('sample','anchor'): vs,ev,stats=sweep(H,U,W,P,E,ab,sp,'sample' if mode=='sample' else 'direct')
      elif mode=='v4': _,_,_,vs,ev,rec=atlas(F,H,U,W,P,partition_data=(ab,sp));assert all(r['route']!='exact' for r in rec)
      else:
        vs=[groebner_count(F,t,H.shape[0]) for t in sp];ev=[regular_boundary(vs[i],vs[i+1],event_type(P,q,True)) for i,q in enumerate(ab)]
      dt=tick()-st
      if ref is None:ref=(vs,ev)
      assert (vs,ev)==ref
      rows.append(dict(case=tag,rep=rep,method=mode,events=len(ab),build_s=bt,isolation_s=iso,classification_s=dt,with_common_s=bt+iso+dt));pd.DataFrame(rows).to_csv('benchmark_'+sys.argv[1]+'.csv',index=False);print(rows[-1],flush=True)
