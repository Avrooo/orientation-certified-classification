from t1 import *
import json,statistics as st
u,w,d=S.symbols('u w d');out={}
D=[('Inflection',[u**3-d,w-u],[1,1]),('Quartic fold',[u**4-d,w-u],[0,2]),('Pitchfork',[u**3-d*u,w-u],[1,3]),('Quintic pitchfork',[u**5-d*u,w-u],[1,3]),('Transcritical',[u**2-d*u,w-u],[2,2]),('Isolated point',[u**2+d**2,w-u],[0,0]),('Corank-two fold',[u**2-d,w**2-d],[0,4]),('Umbilic',[u**2-w**2-d,u*w],[2,2]),('Circle of zeros',[u*(u**2+w**2-1)-d*w,w*(u**2+w**2-1)+d*u],[1,1]),('Fold on a corner',[u**2-d,w-u],[0,2])]
out['deg']=[]
for n,F,e in D:
    g=[u,w] if 'corner' in n else [];z=solve(Model(F,[u,w],d,g=g),-1.3,1.7,taus=(1e-3,1e-2),timeout=60);assert z['ok'] and [c['n'][0] for c in z['cells']]==e and all(c['tag']!='MISMATCH' for c in z['cells']),(n,z)
    s=z['slabs'][0];out['deg'].append((n,z['tau'],[c['n'] for c in z['cells']],s['S'][0]//2,s['hi']-s['lo'],z['info']['boxes']));print(out['deg'][-1],flush=True)
out['scale']=[]
def sc(n,m,lo,hi,M,ref):
    z=solve(M,lo,hi,taus=(1e-3,),timeout=200);i=z['info'];t=st.median([i['total']]+[run(M,lo,hi,tau=1e-3,check=False)['info']['total'] for _ in range(4)]);bad=sum(tuple(ref((c['lo']+c['hi'])/2))!=c['n'] for c in z['cells']);ag=[c['tag'] for c in z['cells']]
    out['scale'].append(dict(n=n,m=m,max=max(c['n'][0] for c in z['cells']),maxst=max(c['n'][1] for c in z['cells']),slabs=len(z['slabs']),clusters=i['clusters'],boxes=i['boxes'],cells=i['cells'],t=t,frac=frac(z),bad=bad,agree=ag.count('agree'),gaps=len(ag),C=[(c['lo'],c['hi'],c['n']) for c in z['cells']]));print({k:v for k,v in out['scale'][-1].items() if k!='C'},flush=True)
for m in (1,2,3,4):sc('arch',m,-7.5,13.5,arch(m,uniform=True),lambda l:arch_ref(l,m=m,uniform=True))
for m in (2,3,4):sc('units',m,-.7,.8,units(m),lambda l:units_ref(l,m))
json.dump(out,open('out_degen.json','w'))
