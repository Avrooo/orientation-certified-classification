from graded import *
n=7
data,ts=fast_build2(n,S.Rational(1,10));F,A,(h,ax,ay),E,U,W=data
assert (U*W).to_list()==(W*U).to_list()
with open('certificate7.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['n','B','trace_degree','U_degree','w_degree','certificate_degree','quotient_s','trace_s','det_s']);wr.writerow([n,U.shape[0],h.degree(),ax.degree(),ay.degree(),E.degree(),*ts])
with open('certificate7.txt','w') as f:f.write(str(E.as_expr()))
