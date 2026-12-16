"""Headline numbers of the paper, recomputed from the result files.
Set TEX to the manuscript source to check its text, citations and tables as well."""
import json,re,math,os
H=os.path.dirname(os.path.abspath(__file__));L=lambda n:json.load(open(f'{H}/{n}'))
T=open(os.environ['TEX']).read() if 'TEX' in os.environ else '';F=L('out_final.json');D=L('out_degen.json');C=L('out_fullcost.json');C1=L('out_fullcost1.json');E=L('out_exact.json')
bad=0
def ck(txt,val,n=None):
    global bad
    ok=bool(val) and (not T or T.count(txt)>=1 if n is None else T.count(txt)==n);bad+=not ok;print('ok ' if ok else 'BAD',txt[:95])
f3=lambda k:{tuple(n):(a,b) for a,b,n in F[k]['cells'] if a>=2.99 or tuple(n)!=(1,1,1,1)}
pit=3+3*5**.5;lim=3+16/3*(8/3)**.5
ck('by 20.6\\%',round(100*(lim/pit-1),1)==20.6)
a=f3('arch2 1/100 1/100');ck('by at least 16\\%',math.floor(100*(a[(3,1,2,0)][1]/a[(3,1,2,0)][0]-1))==16 and a[(3,1,2,0)][1]>=11.602 and a[(3,1,2,0)][0]<=9.988)
b=f3('arch3 1/100 1/100');ck('the corresponding bound is 12\\%',math.floor(100*(b[(3,1,2,0)][1]/b[(3,1,2,0)][0]-1))==12)
c={tuple(n):(x,y) for x,y,n in F['cstr 1/100']['cells']};z={tuple(n):(x,y) for x,y,n in F['cstr 0']['cells']}
ck('[0.0968,0.1414]',c[(1,0,0)][0]<=.0968 and c[(1,0,0)][1]>=.1414);ck('[0.0934,0.1520]',z[(1,0,0)][0]<=.0934 and z[(1,0,0)][1]>=.1520)
ign=[(x,y) for x,y,n in F['cstr 1/100']['cells'] if tuple(n)==(1,1,1)][-1];ck('[0.1631,0.2026]',ign[0]<=.1631 and ign[1]>=.2026)
ck('retains 76\\%',round(100*(.1414-.0968)/(.1520-.0934))==76)
ck('[0.0932,0.0933]',z[(3,0,0)][0]<=.0932 and z[(3,0,0)][1]>=.0933)
s=F['spread arch2 1/100 1/100'][3];ck('between $9.27$ and $9.73$',round(s[0],2)==9.27 and round(s[1],2)==9.73);ck('by about $0.15$ and $0.26$',round(s[0]-a[(5,2,4,1)][1],2)==.15 and round(a[(3,1,2,0)][0]-s[1],2)==.26)
s=F['spread cstr 1/100'];ck('between $0.144$ and $0.160$',round(s[2][0],3)==.144 and round(s[2][1],3)==.160);ck('between $0.21$ and $0.41$',round(s[3][0],2)==.21 and round(s[3][1],2)==.41)
u=[v for k,v in F.items() if not k.startswith('spread') and k not in('arch2 0 0','arch3 0 0','cstr 0')]
ck('57\\,500',sum(v['checks'] for v in u)==57500 and sum(v['bad'] for v in F.values() if isinstance(v,dict))==0)
ck('54\\,000',sum(v['checks'] for k,v in F.items() if k.startswith('arch') and k not in('arch2 0 0','arch3 0 0'))==54000);ck('3\\,500',sum(v['checks'] for k,v in F.items() if k.startswith('cstr') and k!='cstr 0')==3500)
ck('All 192 exact counts',sum(r['match'] for r in E)+L('out_r4.json')['match']==192==sum(r['counts'] for r in E)+13)
q=[r for r in D['scale'] if r['n']=='units' and r['m']==4][0];ck('up to 73 equilibria, at most 12 of them stable, and 46 clusters',(q['max'],q['maxst'],q['clusters'])==(73,12,46));ck('agree with an independent enumeration',all(r['bad']==0 for r in D['scale']))
g=lambda n,m,d=C:round(100*d[n][m]['frac'])
ck('from 89\\% to 68\\%',(g('three-mode arch, 1%','slab degree'),g('three-mode arch, 1%','root search per gap'))==(89,68));ck('from 55\\% to 41\\%',(g('reactor, 1%','slab degree'),g('reactor, 1%','root search per gap'))==(55,41));ck('89\\% against 18\\%',(g('three-mode arch, 1%','slab degree',C1),g('three-mode arch, 1%','root search per gap',C1))==(89,18))
ck('certifies the same ranges',all(abs(C[n]['slab degree']['frac']-C[n]['root search per gap']['frac'])<1e-12 for n in C if 'exact' in n))
A=open(f'{H}/audit.log').read();v=[list(map(int,re.findall(r'\d+',l.split(':')[1]))) for l in A.splitlines() if l.startswith('m=')];ck('660 slabs',sum(x[0] for x in v)==660 and sum(x[2] for x in v)==0);ck('412 of',sum(x[1] for x in v)==412)
ck('540\\ parts' if '540\\ parts' in T else '540 parts',L('out_gapfair.json')['reactor 1/200 unstable range']['pieces']==540)
r5=L('out_r5.json');ck('All 17 exact counts and all 13',r5['samples']==[17,17])
for k in re.findall(r'\\cite\{(.*?)\}',T):
    for x in k.split(','):
        if f'\\bibitem{{{x.strip()}}}' not in T:bad+=1;print('BAD cite',x)
for k in re.findall(r'\\ref\{(.*?)\}',T)+re.findall(r'\\eqref\{(.*?)\}',T):
    if f'\\label{{{k}}}' not in T:bad+=1;print('BAD ref',k)
for k in ('tab:','fig:'):
    for l in re.findall(r'\\label\{('+k+r'.*?)\}',T):
        if T.count('\\ref{'+l+'}')==0:bad+=1;print('BAD unused',l)
print('problems:',bad)
# every table row must have the full number of columns, and no unescaped % may hide text
for env in re.findall(r'\\begin\{tabular\}.*?\\end\{tabular\}',T,re.S):
    rows=[r for r in env.split('\\\\') if '&' in r];n={r.count('&')-r.count('\\&') for r in rows}
    if len(n)!=1:print('BAD table columns',n,rows[0][:60]);bad+=1
h=[l for l in T.splitlines() if re.search(r'(?<!\\)%',l)]
if h:print('BAD unescaped %',h[:3]);bad+=1
print('problems after table check:',bad)
