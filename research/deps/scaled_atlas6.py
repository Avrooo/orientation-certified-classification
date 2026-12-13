from graded import *
import interval_local
interval_local.build=lambda n,t:fast_build2(n,t)[0]
with open('atlas6_events.csv','w') as f,open('atlas6_summary.csv','w') as g:
 a=csv.writer(f);a.writerow(['n','t','event_box','type','boundary_real_admissible','left_real_admissible','right_real_admissible','bits'])
 b=csv.writer(g);b.writerow(['n','t','cells','physical_events','signature_jumps','max_bits','build_s','local_s','hermite_samples_s','elimination_samples_s']);b.writerow(interval_local.run_fast(6,S.Rational(1,10),a))
