"""Front end: SymPy system -> certified signed sums and counts on every gap."""
import tempfile
import sympy as S, subprocess, os, itertools, time
LOG=[]   # one entry per engine run: wall time, boxes, boundary cells, root-search boxes, success
from fractions import Fraction as Fr
HERE=os.path.dirname(os.path.abspath(__file__))
def fl(q,up):
    """directed rounding of a Fraction to 53 bits, as exact hexadecimal text"""
    q=Fr(q)
    if q==0:return '0x0p0'
    n,dn=abs(q.numerator),q.denominator;e=n.bit_length()-dn.bit_length()-53
    a,b=(n<<-e,dn) if e<0 else (n,dn<<e);m,r=divmod(a,b);neg=q<0
    while m.bit_length()>53:r=r or (m&1);m>>=1;e+=1
    if r and up!=neg:m+=1
    return ('-' if neg else '')+hex(m)+'p'+str(e)
class Model:
    """F: equations; x: states; lam: parameter; g: constraint functions (g>0); unc: {symbol:(lo,hi)}; box: state box or None (polynomial)"""
    def __init__(s,F,x,lam,g=(),unc=None,box=None,J=None,modF=None,groups=None,rho=1):
        s.F=[S.sympify(f) for f in F];s.x=list(x);s.lam=lam;s.g=[S.sympify(q) for q in g];s.unc=unc or {};s.box=box
        # groups: {name: [members]}, member = j>=1 for g_j, '+J' or '-J'; a solution counts if every member is positive
        s.groups=groups if groups is not None else ({'adm':list(range(1,len(s.g)+1))} if s.g else {})
        Jd=S.Matrix(s.F).jacobian(s.x).det(method='berkowitz')
        # J may be any function with det F_x = rho*J wherever F=0, rho>0 (the caller states rho); modF: substitutions valid on F=0, used for the check
        if J is not None:
            D=Jd-rho*J
            for p,q in (modF or []):D=D.subs(p,q)
            assert S.simplify(S.together(D))==0,('supplied J is wrong',S.simplify(D))
        s.J=S.sympify(J) if J is not None else (S.expand(Jd) if box is None else S.factor_terms(Jd))
def tape(ex,xs,unc):
    ops=[];memo={}
    def add(*o):
        if o not in memo:memo[o]=len(ops);ops.append(o)
        return memo[o]
    sub,red=S.cse(ex,optimizations='basic');env={}
    def go(e):
        if e in env:return env[e]
        if e in xs:return add('x',xs.index(e))
        if e in unc:return add('c',fl(unc[e][0],False),fl(unc[e][1],True))
        if e.is_Rational:q=Fr(int(e.p),int(e.q));return add('c',fl(q,False),fl(q,True))
        if e.is_Add or e.is_Mul:
            a=[go(t) for t in e.args];r=a[0]
            for t in a[1:]:r=add('+' if e.is_Add else '*',r,t)
            return r
        if e.is_Pow and e.exp.is_Integer:
            q=go(e.base);q=q if e.exp>0 else add('R',q);n=abs(int(e.exp));return q if n==1 else add('^',q,n)
        for f,c in ((S.exp,'E'),(S.sin,'S'),(S.tanh,'T')):
            if isinstance(e,f):return add(c,go(e.args[0]))
        raise ValueError(e)
    for a,e in sub:env[a]=go(e)
    o=[go(S.sympify(e)) for e in red]
    return f"{len(ops)}\n"+"\n".join(' '.join(map(str,q)) for q in ops)+f"\n{len(o)} "+' '.join(map(str,o))+"\n"
def write(m,lo,hi,name):
    xs=m.x+[m.lam];fs=m.F+[m.J]+m.g;poly=m.box is None
    hz=(lambda e:S.horner(e) if e.free_symbols else e) if poly and not m.unc else (lambda e:e)
    ex=[hz(f) for f in fs]+[hz(f.diff(v)) for f in fs for v in xs]
    M=len(m.x);bx=m.box or [(0,0)]*M
    s=f"{fl(Fr(lo),False)} {fl(Fr(hi),True)} {M} {int(poly)} {len(m.g)} {len(m.groups)} "+' '.join(f"{len(G)} "+' '.join(('0 1' if q=='+J' else '0 -1' if q=='-J' else f'{q} 1') for q in G)+' ' for G in m.groups.values())+' '.join(fl(Fr(a),False)+' '+fl(Fr(b),True) for a,b in bx)+"\n"+tape(ex,xs,m.unc)
    if poly:
        z=S.Symbol('z__');A=S.symbols(f'a__0:{max(M-1,1)}')[:M-1];C=[]
        for i in range(M):
            for sg in (1,-1):
                val=list(A[:i])+[sg]+list(A[i:]);g=[]
                for f in m.F:
                    p=S.Poly(f,*m.x);D=p.total_degree();g.append(sum(c*S.prod(v**k for v,k in zip(val,mo))*z**(D-sum(mo)) for mo,c in p.terms()))
                w=list(A)+[z,m.lam];C.append(tape(g+[q.diff(v) for q in g for v in w],w,m.unc))
        s+=f"{len(C)}\n"+''.join(C)
    open(name,'w').write(s)
def build(M):
    exe=f'{HERE}/slab{M}';src=f'{HERE}/slab.cpp'
    if not os.path.exists(exe) or os.path.getmtime(exe)<os.path.getmtime(src):
        subprocess.run(['g++','-O2','-march=native','-ffp-contract=off','-frounding-math','-std=c++17',f'-DM={M}',src,'-o',exe,'-lmpfr','-lgmp'],check=True)
    return exe
def run(m,lo,hi,tau=1e-3,check=True,mode=0,extra=None,timeout=600,name=None):
    name=name or f'{tempfile.gettempdir()}/slab_{os.getpid()}.tape';write(m,lo,hi,name)
    cmd=[build(len(m.x)),name,repr(tau),str(int(check)),str(mode)]+([repr(extra)] if extra is not None else [])
    t0=time.perf_counter()
    try:q=subprocess.run(cmd,capture_output=True,text=True,timeout=timeout)
    except subprocess.TimeoutExpired:LOG.append((time.perf_counter()-t0,0,0,0,False));return dict(ok=False,msg='timeout')
    o=q.stdout.strip().split('\n');w=[int(v) for v in q.stderr.split('WORK')[-1].split()[:3]] if 'WORK' in q.stderr else [0,0,0];LOG.append((time.perf_counter()-t0,*w,o[0][:2]=='OK' or 'SWEEP' in o[-1]))
    if mode==2:
        c=[l.split() for l in o if l.startswith('PIECE')];S_=lambda v:tuple([v[0]]+[(v[0]+k)//2 for k in v[1:]])
        return dict(ok=True,cells=[dict(lo=float(l[1]),hi=float(l[2]),n=S_(list(map(int,l[3:]))),tag='agree') for l in c],names=['all']+list(m.groups))
    h=o[0].split()
    if h[0] in('KR','SWEEP'):return {k:float(v) for k,v in (q.split('=') for q in h[1:])}
    if h[0]=="DEG":return [int(q) for q in h[2:]]
    if h[0]!='OK':return dict(ok=False,msg=o[0])
    r=dict(ok=True,info={k:float(v) for k,v in (q.split('=') for q in h[1:])},cells=[],slabs=[],tau=tau,names=['all']+list(m.groups))
    for l in o[1:]:
        q=l.split();d=dict(lo=float(q[1]),hi=float(q[2]),tag=q[3],S=list(map(int,q[4:])));d['n']=tuple([d['S'][0]]+[(d['S'][0]+v)//2 for v in d['S'][1:]]);assert all((d['S'][0]+v)%2==0 for v in d['S']);(r['cells'] if q[0]=='CELL' else r['slabs']).append(d)
    return r
def solve(m,lo,hi,taus=(1e-3,1e-4,1e-5),**k):
    """first resolution that succeeds"""
    for t in taus:
        z=run(m,lo,hi,tau=t,**k)
        if z['ok']:return z
    return z
def frac(z):
    L=z['cells'][-1]['hi']-z['cells'][0]['lo'];return sum(c['hi']-c['lo'] for c in z['cells'])/L
def best(m,lo,hi,taus=(3e-2,1e-2,3e-3,1e-3,3e-4),**k):
    """try all resolutions, keep the largest certified fraction of the parameter range"""
    Z=[z for z in (run(m,lo,hi,tau=t,**k) for t in taus) if z['ok']]
    return max(Z,key=frac) if Z else dict(ok=False,msg='all resolutions failed')
def union(Z,only=None):
    """parameters certified by at least one run; overlapping certificates must agree"""
    G=sorted((c['lo'],c['hi'],tuple(c['n'])) for z in Z for c in z['cells'] if only is None or c['tag'] in only);o=[]
    for a,b,n in G:
        if o and a<o[-1][1]:
            assert n==o[-1][2],('certificates disagree',a,b,n,o[-1]);o[-1][1]=max(o[-1][1],b)
        else:o.append([a,b,n])
    return o
def split_best(m,lo,hi,k=1,taus=(1e-2,3e-3,1e-3,3e-4),only=None,**kw):
    """split the uncertainty box into k^d pieces; for each take the union over resolutions; intersect over pieces"""
    import copy
    names=list(m.unc);cur=None;n_=0;names_=None;L0=len(LOG)
    whole=[z for z in (run(m,lo,hi,tau=t,**kw) for t in taus) if z['ok']]
    for idx in itertools.product(range(k),repeat=len(names)):
        q=copy.copy(m);q.unc={n:(m.unc[n][0]+(m.unc[n][1]-m.unc[n][0])*Fr(i,k),m.unc[n][0]+(m.unc[n][1]-m.unc[n][0])*Fr(i+1,k)) for n,i in zip(names,idx)}
        Z=whole+([z for z in (run(q,lo,hi,tau=t,**kw) for t in taus) if z['ok']] if k>1 else [])
        if not Z:return dict(ok=False,msg='a piece failed at every resolution')
        n_+=1;names_=Z[0]['names']
        g=union(Z,only)
        if cur is None:cur=g;continue
        new=[]
        for a,b,n in cur:
            for c,e,v in g:
                l,h=max(a,c),min(b,e)
                if l<h:
                    assert n==v,('pieces disagree',n,v,l,h);new.append([l,h,n])
        cur=new
    o=[]
    for a,b,n in cur:
        if o and o[-1][2]==n and a<=o[-1][1]:o[-1][1]=max(b,o[-1][1])
        else:o.append([a,b,n])
    return dict(ok=True,names=names_,cells=[dict(lo=a,hi=b,n=n,tag='-') for a,b,n in o],frac=sum(b-a for a,b,_ in o)/(hi-lo),pieces=n_,**cost(LOG[L0:]))
def cost(L):
    return dict(runs=len(L),failed=sum(not l[4] for l in L),total=sum(l[0] for l in L),boxes=sum(l[1] for l in L),mesh=sum(l[2] for l in L),rootboxes=sum(l[3] for l in L))
