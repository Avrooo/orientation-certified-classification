"""Full-cost comparison. All methods use the same interval routines, resolutions, splitting and hardware; every run is charged."""
from t1 import *
import slabpy,json
A='1/100';T=(1e-2,3e-3,1e-3,3e-4);out={}
C={'arch, exact':(arch(2),-7.5,13.5,1),'arch, 1%':(arch(2,k=A,e2=A),-7.5,13.5,4),'three-mode arch, 1%':(arch(3,uniform=True,k=A,e2=A),-7.5,13.5,4),
 'reactor, exact':(cstr(B=22,beta=3,thmax=R(26,5)),.005,.6,1),'reactor, 0.5%':(cstr(B=22,beta=3,rho='1/200',thmax=R(26,5)),.005,.6,4),'reactor, 1%':(cstr(B=22,beta=3,rho=A,thmax=R(26,5)),.005,.6,4),'four units, exact':(units(4),-.7,.8,1)}
def gaps(z,lo,hi):
    c=z['cells'];return sum(b['lo']-a['hi']>1e-9*(hi-lo) for a,b in zip(c,c[1:]))+(bool(c) and c[0]['lo']>lo+1e-9)+(bool(c) and c[-1]['hi']<hi-1e-9)
for n,(m,lo,hi,k) in C.items():
    t=(1e-3,) if k==1 else T;res={}
    res['slab degree']=split_best(m,lo,hi,k,taus=t,timeout=20,check=False)
    res['root search per gap']=split_best(m,lo,hi,k,taus=t,only=('init','agree'),timeout=60,check=True)
    # root search on subintervals: same splitting, minimum relative widths 1e-2 and 1e-3
    def sw(mm,w):return run(mm,lo,hi,mode=2,extra=w,timeout=120)
    import copy;L0=len(slabpy.LOG);names=list(m.unc);cur=union([sw(m,1e-3)])
    if k>1:
        whole=cur;cur=None
        for idx in itertools.product(range(k),repeat=len(names)):
            q=copy.copy(m);q.unc={s:(m.unc[s][0]+(m.unc[s][1]-m.unc[s][0])*Fr(i,k),m.unc[s][0]+(m.unc[s][1]-m.unc[s][0])*Fr(i+1,k)) for s,i in zip(names,idx)}
            g=union([sw(q,1e-2)]+[dict(cells=[dict(lo=a,hi=b,n=v) for a,b,v in whole])]);new=[]
            if cur is None:cur=g;continue
            for a,b,v in cur:
                for c,e,u_ in g:
                    l,h=max(a,c),min(b,e)
                    if l<h:assert v==u_;new.append([l,h,v])
            cur=new
    o=[]
    for a,b,v in cur:
        if o and o[-1][2]==v and a<=o[-1][1]:o[-1][1]=max(b,o[-1][1])
        else:o.append([a,b,v])
    res['root search on subintervals']=dict(ok=True,cells=[dict(lo=a,hi=b,n=v) for a,b,v in o],frac=sum(b-a for a,b,_ in o)/(hi-lo),**cost(slabpy.LOG[L0:]))
    L0=len(slabpy.LOG);kr=[run(m,lo,hi,tau=x,mode=1,timeout=60) for x in t];res['Krawczyk only']=dict(und=[int(v['undecided']) if 'undecided' in v else None for v in kr])
    out[n]={}
    for a,z in res.items():
        if a=='Krawczyk only':out[n][a]=z['und'];print(n,'|',a,z['und'],flush=True);continue
        out[n][a]=dict(frac=z.get('frac',0),unres=gaps(z,lo,hi) if z['ok'] else None,**{q:z[q] for q in('runs','failed','total','boxes','mesh','rootboxes')} if z['ok'] else {});v=out[n][a]
        print(f"{n} | {a:28s} cover {100*v['frac']:.2f}% unresolved {v['unres']} runs {v['runs']} failed {v['failed']} cells {v['boxes']+v['mesh']+v['rootboxes']} time {v['total']:.2f}",flush=True)
    json.dump(out,open('out_fullcost.json','w'))
