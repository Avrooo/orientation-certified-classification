"""Rows of Tables 2 to 7 as in the paper, written to tables/ as LaTeX."""
import json,math,os
F=json.load(open('out_final.json'));G=json.load(open('out_degen.json'));E=json.load(open('out_exact.json'));ref=json.load(open('reference.json'))
fl=lambda x,k:f'{math.floor(x*10**k+1e-12)/10**k:.{k}f}';ce=lambda x,k:f'{math.ceil(x*10**k-1e-12)/10**k:.{k}f}'
def tt(n):return f'{int(n):,}'.replace(',','\\,')
def rng(c,k):
    lo=c[0];return (f'(3,' if abs(lo-3)<1e-9 else f'[{ce(lo,k)},')+f'{fl(c[1],k)}]'
pc=lambda f:'$>99.99$\\%' if f>.9999 else (f'{math.floor(1e4*f)/100:.2f}' if f>.9995 else f'{math.floor(1e3*f)/10:.1f}')+'\\%'
rows=[];B={r['case']:r for r in E};B['R4']=json.load(open('out_r4.json'))
T=[0]*6
for n,f in (('Random',lambda k:k[0]=='Q'),('Coupled Duffing',lambda k:k[:2]=='Du'),('FitzHugh--Nagumo',lambda k:k=='FHN'),('Matrix pencils',lambda k:k in('P22','P23','P33')),('Rabi, $n=1,\\dots,4$',lambda k:k in('R1','R2','R3','R4'))):
    K=[k for k in B if f(k)];ch=sum(a!=b for k in K for a,b in zip(ref[k]['counts'],ref[k]['counts'][1:]));c=sum(B[k]['counts'] for k in K);m=sum(B[k]['match'] for k in K);t=max(B[k]['t'] for k in K)
    T[0]+=len(K);T[1]+=m;T[2]+=c;T[3]+=ch;rows.append(f"{n} & {len(K)} & {m}/{c} & {ch}/{ch} & {tt(max(B[k]['boxes'] for k in K))} & {'$<0.01$' if t<.01 else f'{t:.2f}'}\\\\")
assert T[:4]==[26,192,192,127],T
rows.append('\\midrule\nTotal & 26 & 192/192 & 127/127 & &\\\\');EX='\n'.join(rows)
SC='\n'.join(f"{'Arch, uniform load' if r['n']=='arch' else 'Coupled units'} & {r['m']} & {r['max']} & {r['maxst']} & {int(r['clusters'])} & {tt(r['boxes'])} & {tt(r['cells'])} & {'$<0.01$' if r['t']<.01 else '%.2f'%r['t']}\\\\"+('\n\\midrule' if r['n']=='arch' and r['m']==4 else '') for r in G['scale'])
A=[]
for a,nm in (('arch2','2'),('arch3','3')):
    for k,e,x,y in (('0','0','0','0'),('0','1/100','0','0.01'),('1/100','1/100','1\\%','0.01'),('1/100','1/50','1\\%','0.02')):
        q=F[f'{a} {k} {e}'];g=lambda n,last=False:[c for c in q['cells'] if list(c[2])==n and c[0]>0 or list(c[2])==n and n==[5,2,4,1]][-1]
        A.append(f"{nm} & {x} & {y} & ${rng(g([5,2,4,1]),3)}$ & ${rng(g([3,1,2,0]),3)}$ & ${rng([c for c in q['cells'] if list(c[2])==[1,1,0,0]][-1],3)}$ & {pc(q['frac'])}\\\\")
    if a=='arch2':A.append('\\midrule')
C=[]
for k,x in (('0','0'),('1/1000','0.1\\%'),('1/200','0.5\\%'),('1/100','1\\%')):
    q=F[f'cstr {k}']['cells'];o=[c for c in q if list(c[2])==[1,1,1]];u=[c for c in q if list(c[2])==[1,0,0]][0];w=[c for c in q if list(c[2])==[1,1,0]][0];h=[c for c in q if list(c[2])==[3,1,1]]
    s=lambda c:f"$[{'0.005' if c[0]==.005 else ce(c[0],4)},{fl(c[1],4) if c[1]<.6 else '0.6'}]$"
    C.append(f"{x} & {s(o[0])} & {s(h[0]) if h else '--'} & {s(u)} & {s(o[-1])} & {s(w)} & {pc(F[f'cstr {k}']['frac'])}\\\\")
FC=json.load(open('out_fullcost.json'));F1=json.load(open('out_fullcost1.json'));Q=[]
NM={'arch, exact':'Arch, exact','arch, 1%':'Arch, 1\\%','three-mode arch, 1%':'Three-mode arch, 1\\%','reactor, exact':'Reactor, exact','reactor, 0.5%':'Reactor, 0.5\\%','reactor, 1%':'Reactor, 1\\%','four units, exact':'Four units, exact'}
SH={'slab degree':'Slab degree','root search per gap':'Root search per gap','root search on subintervals':'Subinterval search'}
def pf(f):return r'$>99.99$\%' if f>.99995 else (f'{math.floor(1e4*f+1e-9)/100:.2f}' if f>.995 else f'{math.floor(1e3*f+1e-9)/10:.1f}')+r'\%'
for i,(n,d) in enumerate(FC.items()):
    for j,a in enumerate(('slab degree','root search per gap','root search on subintervals')):
        v=d[a];x=F1.get(n,{}).get(a);Q.append(f"{NM[n] if j==0 else ''} & {SH[a]} & {pf(v['frac'])} & {v['unres']} & {v['runs']} ({v['failed']}) & {tt(v['boxes']+v['mesh']+v['rootboxes'])} & {'$<0.01$' if v['total']<.01 else '%.2f'%v['total']} & {'--' if x is None else 'none' if x['frac']==0 else pf(x['frac'])}\\\\")
    if i<len(FC)-1:Q.append('\\addlinespace')

SY={'Inflection':r'$u^3=\lambda,\ w=u$','Quartic fold':r'$u^4=\lambda,\ w=u$','Pitchfork':r'$u^3=\lambda u,\ w=u$','Quintic pitchfork':r'$u^5=\lambda u,\ w=u$','Transcritical':r'$u^2=\lambda u,\ w=u$','Isolated point':r'$u^2=-\lambda^2,\ w=u$','Corank-two fold':r'$u^2=\lambda,\ w^2=\lambda$','Umbilic':r'$u^2-w^2=\lambda,\ uw=0$','Circle of zeros':r'$z(|z|^2-1+i\lambda)=0,\ z=u+iw$','Fold on a corner':r'$u^2=\lambda,\ w=u$'}
def sci(x):
    e=math.floor(math.log10(x));return rf'${x/10**e:.1f}\times10^{{{e}}}$'
cnt=lambda v:str(v[0]) if len(v)==1 else '('+','.join(map(str,v))+')'
DG='\n'.join(f"{n} & {SY[n]} & {d} & ${cnt(c[0])}\\to{cnt(c[1])}$ & {sci(w)}\\\\" for n,_,c,d,w,_ in G['deg'])
os.makedirs('tables',exist_ok=True)
for n,h,x in (('table2_degenerate_events','Event & System & deg(F,J) & Count & Slab width',DG),('table3_exact_comparison','Family & Systems & Counts matched & Events enclosed & Max. boxes & Max. time (s)',EX),('table4_number_of_states','Model & m & Max. R & Max. N_st & Clusters & Boxes & Boundary cells & Time (s)',SC),('table5_full_cost','Case & Method & Certified & Unresolved & Runs (failed) & Cells & Time (s) & No split','\n'.join(Q)),('table6_arch','Modes & rho & epsilon & (5,2,4,1) & (3,1,2,0) & (1,1,0,0) & Certified','\n'.join(A)),('table7_reactor','rho & (1,1,1) extinguished & (3,1,1) & (1,0,0) & (1,1,1) ignited & (1,1,0) & Certified','\n'.join(C))):
    open(f'tables/{n}.tex','w').write('% '+h+'\n'+x+'\n');print(n)
