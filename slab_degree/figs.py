import os;os.makedirs('figures',exist_ok=True)
import json,numpy as np,matplotlib as mpl,matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from models import *
mpl.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral'],'mathtext.fontset':'stix','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8a8a8a','axes.linewidth':.7,'xtick.color':'#444','ytick.color':'#444','axes.labelcolor':'#191919','xtick.major.width':.6,'ytick.major.width':.6,'legend.frameon':False,'legend.fontsize':8.5,'pdf.fonttype':42,'axes.titlesize':9.5,'axes.titlelocation':'left'})
B,O,Gn,G,I,Sx='#257de0','#f47230','#00b894','#dcdcdc','#191919','#666666';W=6.3
F=json.load(open('out_final.json'));D=json.load(open('out_degen.json'))
def save(f,n):f.savefig(f'figures/{n}.pdf',bbox_inches='tight');f.savefig(f'figures/{n}.png',dpi=130,bbox_inches='tight');plt.close(f)
# 1 concept
f,ax=plt.subplots(1,2,figsize=(W,2.65))
def arrow(a,x0,y0,x1,y1):a.annotate('',xy=(x1,y1),xytext=(x0,y0),arrowprops=dict(arrowstyle='-|>,head_width=.32,head_length=.6',color=B,lw=1.5))
for a in ax:
    a.set_xticks([]);a.set_yticks([]);a.set_xlabel(r'parameter $\lambda$');a.set_ylabel(r'state $x$');a.set_xlim(-1.55,1.6);a.set_ylim(-1.75,1.75)
    a.add_patch(Rectangle((-1,-1.3),2,2.6,fc='#eef4fc',ec='#8a8a8a',lw=1));a.text(-.93,1.08,r'$K$',fontsize=11);a.text(0,1.4,r'$F\neq 0$ on $\partial X\times[a,b]$',ha='center',fontsize=8.5,color=Sx);a.text(-1,-1.53,r'$a$',ha='center');a.text(1,-1.53,r'$b$',ha='center')
a=ax[0];x=np.linspace(-1.2,1.2,300);l=x**2;k=l<=1.35;a.plot(l[k],x[k],color=B,lw=2)
for y,s in ((1,r'$J>0$'),(-1,r'$J<0$')):a.plot(1,y,'o',color=B,ms=6,mec='w');a.text(1.08,y-.02-(.22 if y>0 else -.2),s,fontsize=8.5)
a.plot(0,0,'s',color=O,ms=6.5,mec='w');a.text(-.12,0,'fold',ha='right',va='center',fontsize=8.5);arrow(a,.40,.632,.56,.748);arrow(a,.56,-.748,.40,-.632);a.set_title(r'(a) Regular fold, $g=1$')
a=ax[1];t=np.linspace(-1.35,0,50);a.plot(t,0*t,color=B,lw=2);t=np.linspace(0,1.35,50);a.plot(t,0*t,color=B,lw=2,ls=(0,(3,1.3)));x=np.linspace(-1.1,1.1,400);l=1.05*x**2;k=l<1.35;a.plot(l[k],x[k],color=B,lw=2)
for y,s in((0,r'$-1$'),(.976,r'$+1$'),(-.976,r'$+1$')):a.plot(1,y,'o',color=B,ms=6,mec='w');a.text(1.09,y+(.1 if y>=0 and y<.5 else -.22 if y>0 else .08),s,fontsize=8.5)
a.plot(-1,0,'o',color=B,ms=6,mec='w');a.text(-1.08,.1,r'$+1$',ha='right',fontsize=8.5);a.plot(0,0,'s',color=O,ms=6.5,mec='w');a.text(-.1,.13,'pitchfork',ha='right',fontsize=8.5);a.set_title(r'(b) Pitchfork, $g=g_{\rm st}$ (stability)')
f.tight_layout(w_pad=1.5);save(f,'fig1_concept')
# 2 gallery
f,ax=plt.subplots(2,4,figsize=(W,3.35),sharex=True,sharey=True);l=np.linspace(-1,1,801);X=np.linspace(-1.2,1.2,801)
P={'Inflection':[(X**3,X)],'Quartic fold':[(X**4,X)],'Pitchfork':[(l,0*l),(X**2,X)],'Transcritical':[(l,0*l),(l,l)],'Isolated point':[([0],[0])],'Corank-two fold':[(X**2,X)],'Umbilic':[(X**2,X),(-X**2,0*X)],'Circle of zeros':[(l,0*l),(0*X,X)]};dg={q[0]:q for q in D['deg']}
for a,(n,cs) in zip(ax.flat,P.items()):
    a.axvline(0,color='#c9c9c9',lw=5,zorder=0)
    for x,y in cs:
        x=np.array(x,float);y=np.array(y,float)
        if len(x)==1:a.plot(x,y,'o',color=B,ms=6)
        else:
            k=(abs(x)<=1)&(abs(y)<=1.02)
            if n=='Circle of zeros' and x.max()==0:k=abs(y)<=1
            a.plot(x[k],y[k],color=B,lw=2)
    a.set_title(n+rf' ($\deg={dg[n][3]}$)',fontsize=8.3);a.text(.05,.88,dg[n][2][0][0],transform=a.transAxes,fontsize=10);a.text(.95,.88,dg[n][2][1][0],transform=a.transAxes,ha='right',fontsize=10);a.set_xticks([-1,0,1]);a.set_yticks([-1,0,1]);a.set_ylim(-1.3,1.5)
for a in ax[1]:a.set_xlabel(r'$\lambda$')
for a in ax[:,0]:a.set_ylabel(r'$u$')
f.tight_layout(w_pad=.6,h_pad=.8);save(f,'fig2_gallery')
# helper
def slabs(a,C):
    for p,q in zip(C,C[1:]):
        if q[0]-p[1]>2e-3*(C[-1][1]-C[0][0]):a.axvspan(p[1],q[0],color=G,lw=0,zorder=0)
        else:a.axvline((q[0]+p[1])/2,color='#cfcfcf',lw=.9,zorder=0)
def stairs(a,C,idx,ymax,step=.1):
    slabs(a,C)
    for j,(i,c,lb,ls) in enumerate(idx):
        for n,q in enumerate(C):a.plot(q[:2],[q[2][i]-step*j]*2,color=c,lw=2.3,solid_capstyle='butt',label=lb if n==0 else None)
    a.set_xlim(C[0][0],C[-1][1]);a.set_ylim(-.15-step*len(idx),ymax)
# 4 arch
f,ax=plt.subplots(2,1,figsize=(W,4.8),sharex=True,height_ratios=[1.4,1]);a=ax[0];C=F['arch2 1/100 1/100']['cells'];slabs(a,C)
def branch(u,q,lam,s):
    H=1+q+2*u*u;t=q if s==0 else None
def seg(a,x,y,st,lab=None):
    st=np.array(st);i=0
    while i<len(x):
        j=i
        while j+1<len(x) and st[j+1]==st[i]:j+=1
        a.plot(x[i:j+2],y[i:j+2],color=B,lw=2.2 if st[i] else 1.3,ls='-' if st[i] else (0,(3.5,1.6)));i=j+1
u=np.linspace(-3.9,3.9,3000);seg(a,3+8*u-u**3,u,(4+u*u-9>0)&(1+3*u*u-9>0));u=np.linspace(-5**.5,5**.5,400);q=-4;seg(a,3+3*u,u,np.zeros(400,bool))
rng=np.random.default_rng(4)
for j in range(5):
    k,e=1+.01*rng.uniform(-1,1),.01*rng.choice([-1,1])*rng.uniform(.5,1);xs=[];ys=[]
    for p in np.linspace(-7.5,13.5,2600):
        z=np.poly1d([1,9+4*e*e])*np.poly1d([k,1])**2*np.poly1d([k,4])**2-np.poly1d([(3-p)**2])*np.poly1d([k,4])**2-np.poly1d([(8*e)**2])*np.poly1d([k,1])**2
        r_=z.roots;r_=r_[abs(r_.imag)<1e-7].real;xs+=[p]*len(r_);ys+=list((3-p)/(1+k*r_))
    a.plot(xs,ys,'.',ms=.6,color=O,alpha=.5,rasterized=True,zorder=1)
a.axhline(0,color='#999',lw=.6);a.set_ylim(-3.6,3.7);a.set_ylabel(r'rise $b_1$');a.plot([],[],color=B,lw=2.2,label='stable');a.plot([],[],color=B,lw=1.3,ls=(0,(3.5,1.6)),label='unstable');a.plot([],[],'.',color=O,label='imperfect');a.plot([],[],color=G,lw=6,label='no claim');a.legend(loc='lower right',bbox_to_anchor=(1.01,.97),ncol=4,columnspacing=1.1,handlelength=1.8);a.set_title('(a) Equilibria');a.plot(3+3*5**.5,5**.5,'o',color=I,ms=4.5);a.annotate('stability lost\n$\\lambda=9.71$',(3+3*5**.5,5**.5),(6.6,-1.35),fontsize=8.5,ha='center',va='center',arrowprops=dict(arrowstyle='-',lw=.6,color=Sx));a.plot(11.709,1.633,'o',color=I,ms=4.5);a.annotate('limit point\n$\\lambda=11.71$',(11.709,1.633),(12.3,-1.35),fontsize=8.5,ha='center',va='center',arrowprops=dict(arrowstyle='-',lw=.6,color=Sx))
a=ax[1];stairs(a,C,[(0,B,'all',''),(2,O,'upright',''),(3,Gn,'stable upright','')],5.6,.12);a.set_yticks(range(6));a.set_ylabel('certified count');a.set_xlabel(r'load $\lambda$');a.legend(loc='lower right',bbox_to_anchor=(1.01,.95),ncol=3);a.set_title('(b) Counts valid for every arch in the set');f.tight_layout();save(f,'fig4_arch')
# 5 reactor
f,ax=plt.subplots(2,1,figsize=(W,4.6),sharex=True,height_ratios=[1.4,1]);a=ax[0];C=F['cstr 1/200']['cells'];slabs(a,C);x=np.linspace(.001,.988,20000)
def cur(b=22.,be=3.,c=.05):
    t=b*x/(1+be);E=np.exp(t/(1+c*t));return x/((1-x)*E),t,(1/(1-x)-t/(1+c*t)**2>0)&(1/(1-x)+(1+be)*(1-t/(1+c*t)**2)>0)
for s in ((1,1,1),(1,-1,-1),(-1,1,1),(-1,-1,-1),(1,1,-1),(-1,1,-1)):l,t,_=cur(22*(1+.005*s[0]),3*(1+.005*s[1]),.05*(1+.005*s[2]));a.plot(l,t,color=O,lw=.6,alpha=.8)
l,t,st=cur();seg(a,l,t,st);a.axhline(5.2,color=I,lw=.8,ls=(0,(5,2)));a.text(.012,4.88,r'limit $\theta_{\max}=5.2$',fontsize=8.5);a.set_ylim(0,6);a.set_ylabel(r'temperature $\theta$');a.set_title('(a) Steady states');a.plot([],[],color=B,lw=2.2,label='stable');a.plot([],[],color=B,lw=1.3,ls=(0,(3.5,1.6)),label='unstable');a.plot([],[],color=O,lw=.8,label='0.5% corner cases');a.plot([],[],color=G,lw=6,label='no claim');a.legend(loc='lower right',bbox_to_anchor=(1.01,.97),ncol=4,columnspacing=1.1,handlelength=1.8)
a=ax[1];stairs(a,C,[(0,B,'all',''),(1,Gn,'stable',''),(2,O,r'stable, $\theta<\theta_{\max}$','')],3.4,.1);a.set_yticks([0,1,3]);a.set_ylabel('certified count');a.set_xlabel('Damköhler number $\\lambda$');a.legend(loc='lower right',bbox_to_anchor=(1.01,.95),ncol=3);a.set_title('(b) Counts valid for every reactor in the set');a.set_xlim(.005,.5);f.tight_layout();save(f,'fig5_reactor')
# 6 units
C=[q for q in D['scale'] if q['n']=='units' and q['m']==4][0]['C'];f,a=plt.subplots(figsize=(W,2.5));slabs(a,C)
for i,c,lb in((0,B,'all equilibria'),(1,Gn,'stable equilibria')):
    for n,q in enumerate(C):a.plot(q[:2],[q[2][i]]*2,color=c,lw=2.3,solid_capstyle='butt',label=lb if n==0 else None)
a.set_xlim(-.5,.5);a.set_ylim(-2,80);a.set_yticks([1,17,25,49,61,73]);a.set_xlabel(r'common load $\lambda$');a.set_ylabel('certified count');a.legend(loc='upper right');f.tight_layout();save(f,'fig3_units')
