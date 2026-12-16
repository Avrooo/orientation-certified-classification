from models import *
def show(n,z,ref=None,full=True):
    if not z['ok']:print(n,z['msg'][:120],flush=True);return z
    i=z['info'];tg=[c['tag'] for c in z['cells']];bad=0
    if ref:bad=sum(tuple(ref((c['lo']+c['hi'])/2))!=c['n'] for c in z['cells'])
    print(n,z['names'],'tau',z['tau'],'boxes',int(i['boxes']),'reg',int(i['regular']),'clusters',int(i['clusters']),'t',round(i['total'],3),'frac',round(frac(z),4),{t:tg.count(t) for t in set(tg)},'REF '+('all ok' if not bad else f'{bad} BAD') if ref else '',flush=True)
    if full:print('   ',[(f"{c['lo']:.5g}",f"{c['hi']:.5g}")+c['n'] for c in z['cells']],flush=True)
    return z
if __name__=='__main__':
    for a in (dict(m=2),dict(m=3,uniform=True),dict(m=4,uniform=True)):show(f'arch {a}',solve(arch(**a),-7.5,13.5,timeout=200),lambda l:arch_ref(l,m=a['m'],uniform=a.get('uniform',False)))
    for a,hi in ((dict(),.25),(dict(B=22,beta=3),.6)):show(f'cstr {a}',solve(cstr(**a,thmax=5),.005,hi),lambda l:cstr_ref(l,thmax=5,**{k:float(v) for k,v in a.items()}))
    for m in (2,3,4):show(f'units {m}',solve(units(m),-.7,.8,timeout=200),lambda l:units_ref(l,m))
    show('units 4 count only',solve(units(4,stab=False),-.7,.8),lambda l:units_ref(l,4)[:1],False)
