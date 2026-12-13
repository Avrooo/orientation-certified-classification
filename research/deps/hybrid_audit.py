from j14 import *
from general_audit import family,truth
cases=[('regular','square',d,S.Integer(1),[(1,0,2),(0,1,0)]),('persistent_nilpotent','square',S.Integer(0),d,[(1,0,1),(0,1,1)]),('persistent_axis','axis',S.Integer(0),d,[(1,0,0),(0,1,1)]),('simultaneous_folds','square',d,d,[(1,0,1),(0,1,1)]),('tangent_collision','square',d*d,S.Integer(1),[(1,0,1),(0,1,0)]),('irrational_events','square',d*d-2,S.Integer(1),[(1,0,1),(0,1,0)]),('mixed_weight','square',d,S.Integer(4),[(1,1,-1),(1,-1,3)]),('always_inadmissible','square',d,S.Integer(1),[(0,0,0),(0,0,1)]),('no_events','square',S.Integer(1),S.Integer(4),[(1,0,2),(0,1,3)])]
with open('hybrid.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['case','route','cells','events','match'])
 for name,kind,a,b,weights in cases:
  H,gs=family(kind,a,b,weights);mode,(E,ab,sp,vs,ev)=hybrid(H,*gs)
  assert vs==[truth(kind,a,b,weights,z) for z in sp];assert ev==[truth(kind,a,b,weights,z) for z in E.real_roots()]
  wr.writerow([name,mode,len(vs),len(ev),'exact']);f.flush();print(name,mode,len(vs),len(ev),flush=True)
