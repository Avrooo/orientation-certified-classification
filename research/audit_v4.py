from v4 import *
import itertools, ast
# Independent symbolic checks of orientation in dimensions 1,2,3,4.
rng=random.Random(112); rows=[]
for m in (1,2,3,4):
    X=S.symbols('x:'+str(m));a=S.Matrix(X);p=S.Symbol('p');origin={x:0 for x in X};origin[p]=0
    def mat():
        while True:
            A=S.Matrix(m,m,[rng.randint(-2,2) for _ in range(m*m)])
            if A.det()!=0:return A
    for i in range(12):
        T=mat();M=mat();s=T*a;A=rng.choice([-2,-1,1,2]);B=rng.choice([-2,-1,1,2]);F=M*S.Matrix([A*p+B*s[0]**2+sum(s[j]**2 for j in range(1,m))]+[s[j]+p*rng.randint(-2,2) for j in range(1,m)])
        J=F.jacobian(X);G=F.col_join(S.Matrix([S.expand(J.det())]));det=G.jacobian((*X,p)).subs(origin).det();assert S.sign(det)==-S.sign(A*B)
        # Boundary: F=M(T x - h p), g=z^T x + k p; known derivative exactly.
        h=S.Matrix([rng.randint(-3,3) for _ in range(m)]);F=M*(T*a-h*p);z=S.Matrix([rng.randint(-3,3) for _ in range(m)]);k=rng.randint(-3,3);g=(z.T*a)[0]+k*p;c=(z.T*T.inv()*h)[0]+k
        if c==0:k+=1;g+=p;c+=1
        detJ=F.jacobian(X).det();detG=F.col_join(S.Matrix([g])).jacobian((*X,p)).det();assert S.sign(detG*detJ)==S.sign(c)
        rows.append(dict(dim=m,trial=i,fold_sign=int(S.sign(det)),expected_fold=int(-S.sign(A*B)),boundary_sign=int(S.sign(detG*detJ)),expected_boundary=int(S.sign(c))))
pd.DataFrame(rows).to_csv('orientation_algebra_audit.csv',index=False);print('48 transformed fold and 48 boundary identities',flush=True)
# Independent exact analytical enumeration for persistent and simultaneous events.
cases=[('persistent_nilpotent',u**2,w**2-d),('persistent_axis',u*(u-1),w**2-d),('simultaneous_fold',u**2-d,w**2-d),('tangent_irrational',u**2-(d*d-2)**2,w**2-1),('simultaneous_boundary',u**2-1,w**2-d*d),('isolated_tangent',u**2-d*d,w**2-1)]
# tangent_irrational degree in d 4 exceeds interpolation degree bound; build manually using direct determinants.
from general_audit import family,truth
allrows=[]
for name,kind,a,b in [('persistent_nilpotent','square',S.Integer(0),d),('persistent_axis','axis',S.Integer(0),d),('simultaneous_fold','square',d,d),('tangent_irrational','square',(d*d-2)**2,S.Integer(1)),('simultaneous_boundary','square',S.Integer(1),d*d),('isolated_tangent','square',d*d,S.Integer(1))]:
    H,gs=family(kind,a,b,[(1,0,0),(0,1,0)]);U,W=gs;F=[u*(u-1) if kind=='axis' else u*u-a,w*w-b];E,ab,sp,vs,ev,rec=atlas(F,H,U,W)
    for t,v in zip(sp,vs):assert truth(kind,a,b,[(1,0,0),(0,1,0)],t)==v,(name,t,v)
    for t,v in zip(E.real_roots(),ev):assert truth(kind,a,b,[(1,0,0),(0,1,0)],t)==v,(name,t,v)
    allrows.append(dict(case=name,intervals=len(vs),events=len(ev),fallback=sum(r['route']=='exact' for r in rec),match=True))
pd.DataFrame(allrows).to_csv('nonregular_audit.csv',index=False);print(allrows,flush=True)
# Verify every forced event value against the archived certified orientations.
F=pd.read_csv('forced_events.csv')
for tag,df in F.groupby('case'):
    r,_,_=get_archive(tag)
    assert len(r)==len(df)
    for a,b in zip(r,df.to_dict('records')):
        assert ast.literal_eval(a['event_count'])==ast.literal_eval(b['boundary']) and ast.literal_eval(a['right_count'])==ast.literal_eval(b['right'])
print('22 forced fallback event values matched archived certificates',flush=True)
