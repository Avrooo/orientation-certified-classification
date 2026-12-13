"""A deliberately simultaneous axis event in a nonseparable square pencil."""
from j15 import *
from general_audit import strict_forms,char_signature,strict_value
A=S.Matrix([[1+d,1],[1,1-d]]); Z=S.Matrix([[1-2*d,1],[1,1+d]])
B=S.diag(0,1); C=S.diag(0,2); I=S.eye(2)
F=[S.expand((u*I+w*B+A).det()),S.expand((w*I+u*C+Z).det())]
R,*_=ring('u,w,d',QQ); U,W,bas=graded_quotient([R.from_expr(f) for f in F],3);H,tr=trace_fast(F,U,W,bas,3)
P=[determinant_interp(M,D) for M,D in zip([H,U,W],[8,4,4])];E=norm(P[0]*P[1]*P[2]);ab,sp=partition(E);vs,es,stats=sweep(H,U,W,P,E,ab,sp)
X,Y=operator((A,B,Z,C));assert independent_forms(X,Y,bas)==[H,H*U,H*W,H*U*W]
assert all(physical_count(F,3,z)==val for z,val in zip(sp,vs))
forms=strict_forms(H,[U,W]);fac=E.factor_list()[1]
with open('exceptional15.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['kind','parameter','real','admissible','verified'])
 for z,val in zip(sp,vs):wr.writerow(['interval',z,*val,'resultant'])
 for q,val in zip(ab,es):
  p=next(f for f,m in fac if (f.eval(q[0])==0 if q[0]==q[1] else f.count_roots(*q)==1));assert strict_value([char_signature(M,p,q) for M in forms],2)==val
  wr.writerow(['event',q,*val,'strict Hermite signatures'])
assert P[1].eval(0)==P[2].eval(0)==0
print('P exceptional',len(sp),len(ab),stats,'at zero',es[ab.index((0,0))],flush=True)
