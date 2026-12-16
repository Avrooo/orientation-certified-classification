from t1 import *
import slabpy,json
exec(open('fullcost.py').read().split("for n,(m,lo,hi,k) in C.items():")[0].split('import slabpy,json')[1])
out={}
for n,(m,lo,hi,k) in C.items():
    if k==1:continue
    out[n]={}
    for a,kw in (('slab degree',dict(check=False)),('root search per gap',dict(check=True,only=('init','agree')))):
        L0=len(slabpy.LOG);z=split_best(m,lo,hi,1,taus=T,timeout=60,**kw)
        if not z['ok']:z=dict(frac=0.,cells=[],**cost(slabpy.LOG[L0:]))
        out[n][a]=dict(frac=z['frac'],cells=[(c['lo'],c['hi'],c['n']) for c in z['cells']],**{q:z[q] for q in('runs','failed','total','boxes','mesh','rootboxes')});v=out[n][a]
        print(n,'|',a,round(100*v['frac'],2),'runs',v['runs'],'failed',v['failed'],'cells',v['boxes']+v['mesh']+v['rootboxes'],'t',round(v['total'],2),flush=True)
    L0=len(slabpy.LOG);z=run(m,lo,hi,mode=2,extra=1e-3,timeout=120);g=union([z]);c=cost(slabpy.LOG[L0:]);out[n]['root search on subintervals']=dict(frac=sum(b-a for a,b,_ in g)/(hi-lo),**c);print(n,'| sub',round(100*out[n]['root search on subintervals']['frac'],2),'cells',c['rootboxes'],'t',round(c['total'],2),flush=True)
json.dump(out,open('out_fullcost1.json','w'))
print('regimes found with splitting')
for n,(m,lo,hi,k) in C.items():
    if k==1:continue
    for a,only in (('slab',None),('gap',('init','agree'))):
        z=split_best(m,lo,hi,k,taus=T,timeout=20,only=only,check=only is not None);print(n,a,[(round(c['lo'],4),round(c['hi'],4),tuple(c['n'])) for c in z['cells']],flush=True)
