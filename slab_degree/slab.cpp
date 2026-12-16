// Slab-degree certification, any number M of state variables (compile with -DM=1..4).
// Directed rounding: intervals (nl=-lo, hi), FPU rounds upward. exp/sin/tanh by MPFR with directed rounding.
// Constraint groups: g_G = min over members (q_j, j>=1, or sigma*J). Outputs, for every gap,
// S[0] = number of solutions and S[k] = sum over solutions of sgn g_{G_k}; the count for group k is (S[0]+S[k])/2.
#include <bits/stdc++.h>
#include <cfenv>
#include <mpfr.h>
using namespace std;
#ifndef M
#define M 2
#endif
constexpr int N=M+1;
typedef double num;
struct I{num nl,hi;num lo()const{return -nl;}};
static inline I mk(num a,num b){return {-a,b};}
static inline I operator+(I a,I b){return {a.nl+b.nl,a.hi+b.hi};}
static inline I operator-(I a){return {a.hi,a.nl};}
static inline I operator-(I a,I b){return {a.nl+b.hi,a.hi+b.nl};}
static inline I operator*(I a,I b){num al=-a.nl,bl=-b.nl;
  return {max(max(a.nl*bl,a.nl*b.hi),max((-a.hi)*bl,(-a.hi)*b.hi)),max(max(al*bl,al*b.hi),max(a.hi*bl,a.hi*b.hi))};}
static inline bool has0(I a){return !(a.nl<0||a.hi<0);}
static inline int sg(I a){return a.nl<0?1:a.hi<0?-1:0;}
static inline num mid(I a){return 0.5*(a.lo()+a.hi);}
static inline num wid(I a){return a.hi+a.nl;}
static inline bool bad(I a){return a.nl!=a.nl||a.hi!=a.hi;}
static inline I cap(I a,I b){if(bad(a))return b;if(bad(b))return a;return {min(a.nl,b.nl),min(a.hi,b.hi)};}
static inline bool empt(I a){return !(a.lo()<=a.hi);}
static inline num mag(I a){return max(fabs(a.nl),fabs(a.hi));}
static I ipow(I x,int n){I r={-1,1};num l=x.lo(),h=x.hi;
  if(n%2==0){num m=mag(x);l=has0(x)?0:min(fabs(l),fabs(h));h=m;}
  I a=mk(l,l),b=mk(h,h),ra=r,rb=r;for(int i=0;i<n;i++){ra=ra*a;rb=rb*b;}return {ra.nl,rb.hi};}
static I irec(I x){if(has0(x))return {NAN,NAN};return {(num)-1/x.hi,(num)1/x.lo()};}
// ---- MPFR elementary functions
typedef int(*MF)(mpfr_t,const mpfr_t,mpfr_rnd_t);
static mpfr_t X_,Y_,PLO,PHI_,T1,T2;
struct NearestScope{NearestScope(){fesetround(FE_TONEAREST);}~NearestScope(){fesetround(FE_UPWARD);}};
static num mf(MF f,num x,mpfr_rnd_t r){mpfr_set_d(X_,x,MPFR_RNDN);f(Y_,X_,r);return mpfr_get_d(Y_,r);} // X_ holds 53-bit x exactly
static I mono(MF f,I x){NearestScope s;num a=mf(f,-x.nl,MPFR_RNDD),b=mf(f,x.hi,MPFR_RNDU);return mk(a,b);}
static I isin(I x){if(!(wid(x)<6))return {1,1};NearestScope s;num l=-x.nl,h=x.hi;
  num lo=min(mf(mpfr_sin,l,MPFR_RNDD),mf(mpfr_sin,h,MPFR_RNDD)),hi=max(mf(mpfr_sin,l,MPFR_RNDU),mf(mpfr_sin,h,MPFR_RNDU));
  // all integers k such that pi/2+k*pi may lie in [l,h]: k in [ (l/pi)-1/2 , (h/pi)-1/2 ] with outward rounding
  mpfr_set_d(T1,l,MPFR_RNDN);mpfr_div(T1,T1,l>0?PHI_:PLO,MPFR_RNDD);mpfr_sub_d(T1,T1,.5,MPFR_RNDD);mpfr_ceil(T1,T1);
  mpfr_set_d(T2,h,MPFR_RNDN);mpfr_div(T2,T2,h>0?PLO:PHI_,MPFR_RNDU);mpfr_sub_d(T2,T2,.5,MPFR_RNDU);mpfr_floor(T2,T2);
  for(long k=mpfr_get_si(T1,MPFR_RNDN),e=mpfr_get_si(T2,MPFR_RNDN);k<=e;k++){if(k%2==0)hi=1;else lo=-1;}
  return mk(lo,hi);}
// ---- expression tape
struct Op{char t;int a,b;I c;};
struct Tape{vector<Op> o;vector<int> out;mutable vector<I> v;
 void read(istream&s){int n,m;s>>n;o.resize(n);for(auto&p:o){string l,h;s>>p.t;if(p.t=='c'){s>>l>>h;p.c=mk(strtod(l.c_str(),0),strtod(h.c_str(),0));}else if(strchr("xESTnR",p.t))s>>p.a;else s>>p.a>>p.b;}s>>m;out.resize(m);for(auto&x:out)s>>x;v.resize(n);}
 void iv(const I*x,I*r)const{for(size_t i=0;i<o.size();i++){const Op&p=o[i];switch(p.t){case'c':v[i]=p.c;break;case'x':v[i]=x[p.a];break;case'+':v[i]=v[p.a]+v[p.b];break;case'*':v[i]=v[p.a]*v[p.b];break;case'^':v[i]=ipow(v[p.a],p.b);break;case'n':v[i]=-v[p.a];break;case'E':v[i]=mono(mpfr_exp,v[p.a]);break;case'S':v[i]=isin(v[p.a]);break;case'T':v[i]=mono(mpfr_tanh,v[p.a]);break;case'R':v[i]=irec(v[p.a]);break;}}
  for(size_t i=0;i<out.size();i++)r[i]=v[out[i]];}};
typedef array<I,N> Box;
constexpr int PM=7,HM=PM+1,FM=M+HM;       // functions: F_0..F_{M-1}, h_0=J, h_1..h_P
int P,NF;Tape T;long nev=0;
int NG;vector<vector<pair<int,int>>> GR; // member (function index, sign); index 0 is J
static int sgmin(const int*q,int k){int r=1;for(auto&m:GR[k]){int t=q[m.first]*m.second;if(t<0)return -1;if(t==0)r=0;}return r;}
struct Ev{I f[FM],g[FM][N];};
static Box pt(const Box&b){Box m;for(int j=0;j<N;j++){num c=mid(b[j]);m[j]=mk(c,c);}return m;}
static void raw(const Box&b,Ev&e){I r[FM*(N+1)];T.iv(b.data(),r);nev++;for(int i=0;i<NF;i++){e.f[i]=r[i];for(int j=0;j<N;j++)e.g[i][j]=r[NF+N*i+j];}}
static void eval(const Box&b,Ev&e,Ev*zz=nullptr){raw(b,e);Ev z;Box m=pt(b);raw(m,z);for(int i=0;i<NF;i++){I s=z.f[i];for(int j=0;j<N;j++)s=s+e.g[i][j]*(b[j]-m[j]);e.f[i]=cap(e.f[i],s);}if(zz)*zz=z;}
static bool inv(const num*A,num*C,int n){num Q[N][2*N];for(int i=0;i<n;i++)for(int j=0;j<n;j++){Q[i][j]=A[i*n+j];Q[i][j+n]=i==j;}
 for(int k=0;k<n;k++){int p=k;for(int i=k;i<n;i++)if(fabs(Q[i][k])>fabs(Q[p][k]))p=i;if(!(fabs(Q[p][k])>1e-300))return false;if(p!=k)for(int j=0;j<2*n;j++)swap(Q[p][j],Q[k][j]);num q=Q[k][k];for(int j=0;j<2*n;j++)Q[k][j]/=q;for(int i=0;i<n;i++)if(i!=k){num f=Q[i][k];for(int j=0;j<2*n;j++)Q[i][j]-=f*Q[k][j];}}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){C[i*n+j]=Q[i][j+n];if(!isfinite(C[i*n+j]))return false;}return true;}
static I idet(const I*A,int n){if(n==1)return A[0];I s={0,0},B[(N-1)*(N-1)];for(int k=0;k<n;k++){int t=0;for(int i=1;i<n;i++)for(int j=0;j<n;j++)if(j!=k)B[t++]=A[i*n+j];I d=A[k]*idet(B,n-1);s=k%2?s-d:s+d;}return s;}
static int sgdetp(const num*C,int n){I A[N*N];for(int i=0;i<n*n;i++)A[i]=mk(C[i],C[i]);return sg(idet(A,n));}
static num fdet(const num*A,int n){num Q[N][N];for(int i=0;i<n;i++)for(int j=0;j<n;j++)Q[i][j]=A[i*n+j];num d=1;for(int k=0;k<n;k++){int p=k;for(int i=k;i<n;i++)if(fabs(Q[i][k])>fabs(Q[p][k]))p=i;if(Q[p][k]==0)return 0;if(p!=k){for(int j=0;j<n;j++)swap(Q[p][j],Q[k][j]);d=-d;}d*=Q[k][k];for(int i=k+1;i<n;i++){num f=Q[i][k]/Q[k][k];for(int j=k;j<n;j++)Q[i][j]-=f*Q[k][j];}}return d;}
// sign of det over an interval matrix, through a preconditioner: ||I-CD||<1 => sgn det D = sgn det C
static int sgdet(const I*D,int n){num A[N*N],C[N*N];for(int i=0;i<n*n;i++)A[i]=mid(D[i]);if(!inv(A,C,n))return 0;for(int i=0;i<n;i++){I r={0,0};for(int j=0;j<n;j++){I t=mk(i==j,i==j);for(int k=0;k<n;k++)t=t-mk(C[i*n+k],C[i*n+k])*D[k*n+j];num m=mag(t);r=r+mk(0,m);}if(!(r.hi<1))return 0;}return sgdetp(C,n);}
// underdetermined Newton contraction for F (M equations, N unknowns): -1 no zero, 1 shrunk, 0 little change
static int contractF(Box&b,const I*f,const I (*D)[N],num*Qo=nullptr){num best=-1;int om=-1;num A[M*M];for(int k=0;k<N;k++){for(int r=0;r<M;r++)for(int c=0,t=0;c<N;c++)if(c!=k)A[r*M+t++]=mid(D[r][c]);num w=fabs(fdet(A,M));for(int c=0;c<N;c++)if(c!=k)w*=wid(b[c]);if(w>best){best=w;om=k;}}
 if(!(best>0))return 0;int v[M];num C[M*M];for(int c=0,t=0;c<N;c++)if(c!=om)v[t++]=c;for(int r=0;r<M;r++)for(int t=0;t<M;t++)A[r*M+t]=mid(D[r][v[t]]);if(!inv(A,C,M))return 0;if(Qo)copy(C,C+M*M,Qo);
 Box m=pt(b),o=b;for(int r=0;r<M;r++){I s=m[v[r]];for(int q=0;q<M;q++)s=s-mk(C[r*M+q],C[r*M+q])*f[q];for(int j=0;j<N;j++){I t=mk(j==v[r],j==v[r]);for(int q=0;q<M;q++)t=t-mk(C[r*M+q],C[r*M+q])*D[q][j];s=s+t*(o[j]-m[j]);}b[v[r]]=cap(b[v[r]],s);if(empt(b[v[r]]))return -1;}
 num g=1;for(int i=0;i<N;i++)if(wid(o[i])>0)g=min(g,wid(b[i])/wid(o[i]));return g<0.7;}
// Krawczyk for (F,h_j): 1 unique zero in b, -1 none, 0 undecided
static int kraw(const Box&b,int j,Box&K){Ev e,z;raw(b,e);Box m=pt(b);raw(m,z);num A[N*N],C[N*N];auto row=[&](int i){return i<M?i:M+j;};for(int i=0;i<N;i++)for(int k=0;k<N;k++)A[i*N+k]=mid(e.g[row(i)][k]);K=b;if(!inv(A,C,N))return 0;bool in=true;
 for(int i=0;i<N;i++){I s=m[i];for(int k=0;k<N;k++)s=s-mk(C[i*N+k],C[i*N+k])*z.f[row(k)];for(int c=0;c<N;c++){I r=mk(i==c,i==c);for(int k=0;k<N;k++)r=r-mk(C[i*N+k],C[i*N+k])*e.g[row(k)][c];s=s+r*(b[c]-m[c]);}if(!(s.lo()>b[i].lo()&&s.hi<b[i].hi))in=false;K[i]=cap(s,b[i]);if(empt(K[i]))return -1;}return in;}
num W0[N],tau;Box X0; // X0: state box and range
// position of an enclosure relative to the state box: 1 inside, -1 outside, 0 straddling
static int whereX(const Box&a){bool in=true;for(int i=0;i<M;i++){if(a[i].lo()>X0[i].hi||a[i].hi<X0[i].lo())return -1;if(!(a[i].lo()>=X0[i].lo()&&a[i].hi<=X0[i].hi))in=false;}return in;}
static bool touch(const Box&a,const Box&b,int n=N){for(int i=0;i<n;i++)if(a[i].lo()>b[i].hi||b[i].lo()>a[i].hi)return false;return true;}
static bool within(const Box&a,const Box&b,int n=N){for(int i=0;i<n;i++)if(a[i].lo()<b[i].lo()||a[i].hi>b[i].hi)return false;return true;}
static bool inside(const Box&a,const Box&b){for(int i=0;i<N;i++)if(!(a[i].lo()>b[i].lo()&&a[i].hi<b[i].hi))return false;return true;}
static Box hull(const Box&a,const Box&b){Box r;for(int i=0;i<N;i++)r[i]={max(a[i].nl,b[i].nl),max(a[i].hi,b[i].hi)};return r;}
static Box infl(const Box&a,num f,num ab){Box r;for(int i=0;i<N;i++){num d=f*wid(a[i])+ab*W0[i];r[i]={a[i].nl+d,a[i].hi+d};}return r;}
static bool noF(const Ev&e){for(int i=0;i<M;i++)if(!has0(e.f[i]))return true;return false;}
static void sgs(const Ev&e,int*q){for(int j=0;j<=P;j++)q[j]=sg(e.f[M+j]);}
// possible event mechanisms: J=0, or q_j=0 while no other member of some group is certainly negative
static int mechs(const Ev&e,int*m){int n=0,q[HM];sgs(e,q);if(!q[0])m[n++]=0;bool u[HM]={};for(int k=0;k<NG;k++)if(sgmin(q,k)==0)for(auto&t:GR[k])if(t.first&&!q[t.first])u[t.first]=true;for(int j=1;j<=P;j++)if(u[j])m[n++]=j;return n;}
// jump of S at a regular zero of mechanism m: returns false if a needed sign is undecided
static bool jump(const int*q0,int m,int sd,vector<int>&d){int q[HM];copy(q0,q0+P+1,q);d.assign(NG+1,0);if(m&&!q[0])return false;q[m]=0;if(m==0)d[0]=2*sd;
 for(int k=0;k<NG;k++){bool mem=false;int r=1;for(auto&t:GR[k]){if(t.first==m){mem=true;continue;}int x=q[t.first]*t.second;if(x<0){r=-1;break;}if(!x)r=0;}if(r==0)return false;
  if(m==0)d[k+1]=mem&&r>0?0:2*sd*r;else d[k+1]=mem&&r>0?2*sd*q[0]:0;}return true;}
struct Reg{Box b;int m;Box B;};long nbox=0,maxbox=50000000;bool KRONLY=false;
static bool bnb(Box root,vector<Reg>&R,vector<Box>&L){vector<Box> st{root};int me[HM];while(!st.empty()){Box b=st.back();st.pop_back();if(++nbox>maxbox)return false;Ev e,z;int n;bool dead=false;
  for(int it=0;;it++){eval(b,e,&z);if(noF(e)||!(n=mechs(e,me))){dead=true;break;}if(it==8)break;int r=contractF(b,z.f,e.g);if(r<0){dead=true;break;}if(r==0){eval(b,e,&z);if(noF(e)||!(n=mechs(e,me)))dead=true;break;}}
  if(dead)continue;num rw=0;for(int i=0;i<N;i++)rw=max(rw,wid(b[i])/W0[i]);
  if(n==1&&rw<0.2){Box c=b,K;for(int it=0;it<6;it++){int s=kraw(c,me[0],K);if(s<0){dead=true;break;}num s0=0,s1=0;for(int i=0;i<N;i++){s0=max(s0,wid(c[i])/W0[i]);s1=max(s1,wid(K[i])/W0[i]);}c=K;if(s1>0.7*s0)break;}if(dead)continue;b=c;bool acc=false;
   for(num ab:{1e-9,1e-7,1e-5,1e-4,1e-3,1e-2}){Box B=infl(b,0.3,ab);int s=kraw(B,me[0],K);if(s<0){acc=true;break;}if(s!=1)continue;Box k2=K;for(int i=0;i<12;i++){Box q;if(kraw(k2,me[0],q)<0)break;k2=q;}
    Ev eb;eval(k2,eb);I D[N*N];for(int i=0;i<N;i++)for(int c2=0;c2<N;c2++)D[i*N+c2]=eb.g[i<M?i:M+me[0]][c2];int sd=sgdet(D,N),qs[HM];vector<int> dj;sgs(eb,qs);if(!sd||!jump(qs,me[0],sd,dj))continue;R.push_back({k2,me[0],B});acc=true;break;}
   if(acc)continue;}
  num best=-1;int k=-1;for(int i=0;i<N;i++){num w=wid(b[i])/W0[i];if(w<=tau)continue;num g=0;for(int r=0;r<NF;r++){if(r>=M){bool u=false;for(int t=0;t<n;t++)if(me[t]==r-M)u=true;if(!u)continue;}num den=0;for(int j=0;j<N;j++)den=max(den,mag(e.g[r][j])*wid(b[j]));if(den>0&&isfinite(den))g+=mag(e.g[r][i])*wid(b[i])/den;}num sc=g+0.5*w/rw;if(!(sc<=best)){best=sc;k=i;}}
  if(k<0){L.push_back(b);if(L.size()>200000)return false;continue;}num c=mid(b[k]);Box p=b,q=b;p[k].hi=c;q[k].nl=-c;st.push_back(p);st.push_back(q);}return true;}
// ======== boundary degree in any dimension (chains of dyadic cubes) ========
constexpr int LMAX=9;constexpr int UN=1<<LMAX;
typedef array<signed char,N> Sv;                     // signs of the N components, 0 unknown
struct Cell{array<short,N> x;signed char l;unsigned char deg;}; // lower corner, level, mask of degenerate axes
static uint64_t ck(const Cell&c){uint64_t k=0;for(int i=0;i<N;i++)k=k<<11|(uint64_t)c.x[i];return k<<9|(uint64_t)c.l<<5|c.deg;}
struct CC{Cell c;long co;Sv s;};
static long ncell=0,nroot=0;
static bool degrec(const vector<CC>&C,unsigned comps,int k,long&res){ // k = dimension of the cells; popcount(comps)=k+1
 res=0;if(C.empty())return true;
 if(k==0){int l=__builtin_ctz(comps);for(auto&c:C){if(!c.s[l])return false;if(c.s[l]>0)res+=c.co;}return true;}
 long cnt[N][2]={};for(auto&c:C){int nz=0,l0=-1;for(int l=0;l<N;l++)if((comps>>l&1)&&c.s[l]){nz++;l0=l;}if(nz==0)return false;if(nz==1)cnt[l0][c.s[l0]>0]++;}
 int l=-1,s=0;long best=LONG_MAX;for(int q=0;q<N;q++)if(comps>>q&1)for(int t=0;t<2;t++)if(cnt[q][t]<best){best=cnt[q][t];l=q;s=t?1:-1;}
 if(best==0)return true;
 unordered_map<uint64_t,int> non;vector<char> sel(C.size(),0);int lm=0;for(size_t i=0;i<C.size();i++){auto&c=C[i];bool only=c.s[l]==s;for(int q=0;q<N;q++)if(q!=l&&(comps>>q&1)&&c.s[q])only=false;sel[i]=only;lm=max(lm,(int)c.c.l);if(!only){auto it=non.emplace(ck(c.c),i);if(!it.second){/* same cell twice: labels both valid */}}}
 struct Fc{Cell c;long co;Sv s;};vector<unordered_map<uint64_t,Fc>> F(lm+1);auto add=[&](const Cell&c,long co,const Sv&s){auto&m=F[c.l];auto it=m.find(ck(c));if(it==m.end())m.emplace(ck(c),Fc{c,co,s});else{it->second.co+=co;for(int q=0;q<N;q++)if(!it->second.s[q])it->second.s[q]=s[q];}};
 for(size_t i=0;i<C.size();i++)if(sel[i]){auto&c=C[i];int h=UN>>c.c.l,j=0;for(int a=0;a<N;a++)if(!(c.c.deg>>a&1)){Cell f=c.c;f.deg|=1<<a;long o=(j%2?-1:1)*c.co;add(f,-o,c.s);f.x[a]+=h;add(f,o,c.s);j++;}}
 vector<CC> D;for(int lv=0;lv<=lm;lv++)for(auto&kv:F[lv]){Fc&f=kv.second;if(!f.co)continue;bool got=false;Sv s2=f.s;
   for(int L=lv;L>=0&&!got;L--){int h=UN>>L;for(int a=0;a<N&&!got;a++)if(f.c.deg>>a&1){Cell d=f.c;d.l=L;d.deg&=~(1<<a);for(int q=0;q<N;q++)if(!(f.c.deg>>q&1))d.x[q]=f.c.x[q]/h*h;int v=f.c.x[a];for(int t=0;t<2&&!got;t++){int lo=v/h*h;if(t){if(v%h)continue;lo-=h;}if(lo<0||lo+h>UN)continue;d.x[a]=lo;auto it=non.find(ck(d));if(it!=non.end()){got=true;for(int q=0;q<N;q++)if(!s2[q])s2[q]=C[it->second].s[q];}}}}
   if(got){s2[l]=0;D.push_back({f.c,f.co,s2});continue;}
   if(lv==lm)return false;int h=UN>>(lv+1);vector<int> ax;for(int a=0;a<N;a++)if(!(f.c.deg>>a&1))ax.push_back(a);for(int q=0;q<(1<<ax.size());q++){Cell d=f.c;d.l=lv+1;for(size_t t=0;t<ax.size();t++)if(q>>t&1)d.x[ax[t]]+=h;add(d,f.co,f.s);}}
 long r;if(!degrec(D,comps&~(1u<<l),k-1,r))return false;int pos=__builtin_popcount(comps&((1u<<l)-1));res=s*(pos%2?-r:r);return true;}
struct Mesh{vector<Cell> c;vector<array<signed char,FM>> s;vector<int> co;int sq=1;};
static bool mesh(const Box&B,Mesh&Mh,long cap_){num Q[M*M];bool pre=false;Mh=Mesh();
 {Ev e,z;Box b=B;eval(B,e,&z);num A2[M*M];if(contractF(b,z.f,z.g,A2)>=0){num n1=0,n2=0;for(int i=0;i<M*M;i++)n1=max(n1,fabs(A2[i]));num G=0;for(int i=0;i<M;i++)for(int j=0;j<N;j++)G=max(G,mag(z.g[i][j]));n2=n1*G;if(n2<1e7&&n2>0){int q=sgdetp(A2,M);if(q){copy(A2,A2+M*M,Q);pre=true;Mh.sq=q;}}}}
 auto co=[&](int a,int i)->num{if(i==0)return B[a].lo();if(i==UN)return B[a].hi;NearestScope s;return B[a].lo()+(B[a].hi-B[a].lo())*((num)i/UN);};
 vector<pair<Cell,int>> st;for(int a=0;a<N;a++)for(int t=0;t<2;t++){Cell c;c.x.fill(0);c.l=0;c.deg=1<<a;c.x[a]=t?UN:0;st.push_back({c,(a%2?-1:1)*(t?1:-1)});}
 while(!st.empty()){auto [c,o]=st.back();st.pop_back();int h=UN>>c.l;Box b;for(int a=0;a<N;a++){if(c.deg>>a&1){num v=co(a,c.x[a]);b[a]=mk(v,v);}else b[a]=mk(co(a,c.x[a]),co(a,c.x[a]+h));}
  Ev e,z;eval(b,e,&z);array<signed char,FM> s{};bool f=false,g=true;
  if(pre){Box m=pt(b);for(int i=0;i<M;i++){I v={0,0},w={0,0};for(int q=0;q<M;q++){I c2=mk(Q[i*M+q],Q[i*M+q]);v=v+c2*z.f[q];w=w+c2*e.f[q];}for(int j=0;j<N;j++){I d={0,0};for(int q=0;q<M;q++)d=d+mk(Q[i*M+q],Q[i*M+q])*e.g[q][j];v=v+d*(b[j]-m[j]);}s[i]=sg(cap(v,w));}}
  else for(int i=0;i<M;i++)s[i]=sg(e.f[i]);
  bool f0=false;for(int i=0;i<M;i++){if(s[i])f=true;if(!has0(e.f[i]))f0=true;}
  {int q[HM];sgs(e,q);for(int j=0;j<=P;j++)s[M+j]=q[j];if(!q[0])g=false;for(int k=0;k<NG;k++)if(!sgmin(q,k))g=false;}
  if(f||g){Mh.c.push_back(c);Mh.s.push_back(s);Mh.co.push_back(o);if((long)Mh.c.size()>cap_)return false;continue;}
  (void)f0;if(c.l==LMAX)return false;h/=2;vector<int> ax;for(int a=0;a<N;a++)if(!(c.deg>>a&1))ax.push_back(a);for(int q=0;q<(1<<ax.size());q++){Cell d=c;d.l++;for(size_t t=0;t<ax.size();t++)if(q>>t&1)d.x[ax[t]]+=h;st.push_back({d,o});}}
 ncell+=Mh.c.size();return true;}
// degree of (F, J*min_G) for group k>=1, of (F,J) for k=0
static bool degree(const Mesh&Mh,int k,int&deg){vector<CC> C(Mh.c.size());for(size_t i=0;i<C.size();i++){Sv s{};for(int q=0;q<M;q++)s[q]=Mh.s[i][q];int q[HM];for(int j=0;j<=P;j++)q[j]=Mh.s[i][M+j];s[M]=k?q[0]*sgmin(q,k-1):q[0];C[i]={Mh.c[i],Mh.co[i],s};}long r;if(!degrec(C,(1u<<N)-1,N-1,r))return false;deg=r*Mh.sq;return true;}
// ======== certified root search at a fixed parameter (or over a parameter interval T) ========
typedef vector<int> SV;int NS;
static bool countat(I Tl,const Box&X,SV&S,long cap_=20000000,long*used=nullptr){S.assign(NS,0);Box r=X;r[M]=Tl;vector<Box> st{r};vector<tuple<Box,Box,array<int,HM>>> fo;long n=0;
 auto kr=[&](const Box&b,Box&K){Ev e,z;raw(b,e);Box m=pt(b);m[M]=Tl;raw(m,z);num A[M*M],C[M*M];for(int i=0;i<M;i++)for(int j=0;j<M;j++)A[i*M+j]=mid(e.g[i][j]);K=b;if(!inv(A,C,M))return 0;bool in=true;for(int i=0;i<M;i++){I s=m[i];for(int k=0;k<M;k++)s=s-mk(C[i*M+k],C[i*M+k])*z.f[k];for(int j=0;j<M;j++){I t=mk(i==j,i==j);for(int k=0;k<M;k++)t=t-mk(C[i*M+k],C[i*M+k])*e.g[k][j];s=s+t*(b[j]-m[j]);}if(!(s.lo()>b[i].lo()&&s.hi<b[i].hi))in=false;K[i]=cap(s,b[i]);if(empt(K[i]))return -1;}return in?1:0;};
 while(!st.empty()){Box b=st.back();st.pop_back();++nroot;if(++n>cap_){if(used)*used=n;return false;}Ev e;eval(b,e);if(noF(e))continue;Box K;bool dead=false;
  for(int it=0;it<6;it++){int s=kr(b,K);if(s<0){dead=true;break;}num a=0,c=0;for(int i=0;i<M;i++){a=max(a,wid(b[i])/W0[i]);c=max(c,wid(K[i])/W0[i]);}b=K;if(c>0.7*a)break;}if(dead)continue;bool acc=false;num rw=0;for(int i=0;i<M;i++)rw=max(rw,wid(b[i])/W0[i]);
  if(rw<0.3)for(num ab:{1e-11,1e-8,1e-6,1e-4,1e-3,1e-2,3e-2}){Box B=b;for(int i=0;i<M;i++){num d=0.3*wid(b[i])+ab*W0[i];B[i]={b[i].nl+d,b[i].hi+d};}int s=kr(B,K);if(s<0){acc=true;break;}if(s!=1)continue;Box k2=K;for(int i=0;i<8;i++){Box q;if(kr(k2,q)<0)break;k2=q;}Ev ek;eval(k2,ek);array<int,HM> sn{};sgs(ek,sn.data());bool ok=sn[0]!=0;for(int j=0;j<NG;j++)if(!sgmin(sn.data(),j))ok=false;if(!ok)continue;int wx=whereX(k2);if(wx==0)continue;if(wx>0)fo.push_back({k2,B,sn});acc=true;break;}
  if(acc)continue;int k=0;for(int i=1;i<M;i++)if(wid(b[i])/W0[i]>wid(b[k])/W0[k])k=i;if(wid(b[k])<1e-9*W0[k]){if(used)*used=n;return false;}num c=mid(b[k]);Box p=b,q=b;p[k].hi=c;q[k].nl=-c;st.push_back(p);st.push_back(q);}
 if(used)*used=n;vector<int> u;for(size_t i=0;i<fo.size();i++){bool d=false;for(int j:u){auto&[a,A,x]=fo[i];auto&[c,C,y]=fo[j];if(within(a,C,M)||within(c,A,M)){d=true;break;}if(touch(a,c,M))return false;}if(!d)u.push_back(i);}
 for(int i:u){S[0]++;for(int k=0;k<NG;k++)S[k+1]+=sgmin(get<2>(fo[i]).data(),k);}return true;}
static void work(){fprintf(stderr,"WORK %ld %ld %ld\n",nbox,ncell,nroot);}
int main(int c,char**v){atexit(work);mpfr_inits2(100,X_,Y_,PLO,PHI_,T1,T2,(mpfr_ptr)0);mpfr_const_pi(PLO,MPFR_RNDD);mpfr_const_pi(PHI_,MPFR_RNDU);fesetround(FE_UPWARD);
 // args: file tau check mode ; mode 0 normal, 1 Krawczyk only, 2 sweep baseline (extra arg: min relative width), 3 degree self-test on box X x L
 ifstream s(v[1]);string a;auto rd=[&]{s>>a;return strtod(a.c_str(),0);};num l0=rd(),l1=rd();int poly,m_;s>>m_>>poly>>P;if(m_!=M||P>PM){puts("FAIL dimension");return 1;}NF=M+1+P;s>>NG;NS=NG+1;GR.resize(NG);for(auto&g:GR){int n;s>>n;g.resize(n);for(auto&t:g)s>>t.first>>t.second;}Box X;for(int i=0;i<M;i++){num p=rd(),q=rd();X[i]=mk(p,q);}X[M]=mk(l0,l1);T.read(s);tau=atof(v[2]);bool check=atoi(v[3]);int mode=atoi(v[4]);KRONLY=mode==1;
 auto now=[]{return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();};double t0=now();num R=0;
 if(poly){int nc;s>>nc;vector<Tape> ch(nc);for(auto&t:ch)t.read(s);for(R=2;R<1e7;R*=2){bool ok=true;for(auto&t:ch){Box b0;for(int i=0;i<M-1;i++)b0[i]=mk(-1,1);b0[M-1]=mk(0,1/R);b0[M]=mk(l0,l1);vector<Box> st{b0};long n=0;while(!st.empty()&&ok){Box b=st.back();st.pop_back();I r[M*(N+1)],z[M*(N+1)];bool dead=false;
    for(int it=0;it<6;it++){t.iv(b.data(),r);for(int i=0;i<M;i++)if(!has0(r[i]))dead=true;if(dead)break;Box m=pt(b);t.iv(m.data(),z);int q=contractF(b,z,(const I(*)[N])(r+M));if(q<0){dead=true;break;}if(q==0)break;}if(dead)continue;if(++n>(M<3?20000:200000)){ok=false;break;}
    int k=0;num bw=-1;for(int i=0;i<N;i++){num w=wid(b[i])/wid(b0[i]);if(w>bw){bw=w;k=i;}}num m=mid(b[k]);Box p=b,q=b;p[k].hi=m;q[k].nl=-m;st.push_back(p);st.push_back(q);}if(!ok)break;}if(ok)break;}
   if(R>=1e7){puts("FAIL confinement");return 1;}for(int i=0;i<M;i++)X[i]=mk(-R,R);}
 else if(mode!=3){for(int f=0;f<2*M;f++){Box b0=X;b0[f/2]=f%2?mk(X[f/2].hi,X[f/2].hi):mk(X[f/2].lo(),X[f/2].lo());vector<Box> st{b0};long n=0;while(!st.empty()){Box b=st.back();st.pop_back();Ev e;eval(b,e);if(noF(e))continue;if(++n>2000000){puts("FAIL confinement");return 1;}int k=0;num bw=-1;for(int i=0;i<N;i++){num w=wid(b0[i])>0?wid(b[i])/wid(b0[i]):0;if(w>bw){bw=w;k=i;}}num m=mid(b[k]);Box p=b,q=b;p[k].hi=m;q[k].nl=-m;st.push_back(p);st.push_back(q);}}}
 X0=X;for(int i=0;i<N;i++)W0[i]=wid(X[i]);
 if(mode==3){Mesh mh;if(!mesh(X,mh,20000000)){puts("FAIL mesh");return 1;}printf("DEG cells=%zu",mh.c.size());for(int k=0;k<NS;k++){int d;if(!degree(mh,k,d)){puts(" FAIL");return 1;}printf(" %d",d);}puts("");return 0;}
 if(mode==2){num mn=atof(v[5]);vector<I> st{X[M]};long tot=0;num done=0;int pieces=0;while(!st.empty()){I t=st.back();st.pop_back();SV S;long u=0;bool ok=countat(t,X,S,20000,&u);tot+=u;if(ok){done+=wid(t);pieces++;printf("PIECE %.17g %.17g",t.lo(),t.hi);for(int q:S)printf(" %d",q);puts("");continue;}if(wid(t)<=mn*W0[M])continue;num m=mid(t);st.push_back(mk(m,t.hi));st.push_back(mk(t.lo(),m));}printf("SWEEP fraction=%.6f boxes=%ld pieces=%d t=%.4f\n",done/W0[M],tot,pieces,now()-t0);return 0;}
 double t1=now();vector<Reg> Rg;vector<Box> L;if(!bnb(X,Rg,L)){printf("FAIL budget boxes=%ld\n",nbox);return 1;}double t2=now();if(KRONLY){printf("KR boxes=%ld certified=%zu undecided=%zu t=%.4f\n",nbox,Rg.size(),L.size(),now()-t0);return 0;}
 vector<Reg> U;for(auto&r:Rg){int wx=whereX(r.b);if(wx<0)continue;if(!wx){puts("FAIL statebox");return 1;}bool d=false;for(auto&q:U)if(q.m==r.m){if(within(r.b,q.B)||within(q.b,r.B)){d=true;break;}if(touch(q.b,r.b)){puts("FAIL identify");return 1;}}if(!d&&!(r.b[M].lo()>l1||r.b[M].hi<l0))U.push_back(r);}
 vector<Box> Cl=L;for(auto&x:Cl)x=infl(x,0.05,0.02*tau);for(bool ch=true;ch;){ch=false;vector<Box> Z;for(auto&x:Cl){bool m=false;for(auto&y:Z)if(touch(x,y)){y=hull(x,y);m=ch=true;break;}if(!m)Z.push_back(x);}Cl=Z;}
 struct E{num lo,hi;SV d;string ty;};vector<E> ev;vector<char> used(U.size(),0);long maxmesh=0;
 for(size_t ci=0;ci<Cl.size();ci++){Box b=Cl[ci],k;bool ok=false;SV d(NS,0);for(int tr=0;tr<12&&!ok;tr++){k=tr?infl(b,0.15*tr*tr,0.1*tau*tr):b;bool bad=false;for(size_t j=0;j<Cl.size();j++)if(j!=ci&&touch(k,Cl[j]))bad=true;for(auto&r:U)if(touch(k,r.b)&&!inside(r.b,k))bad=true;if(whereX(k)!=1)bad=true;if(bad)continue;Mesh mh;if(!mesh(k,mh,M<3?400000:3000000))continue;maxmesh=max(maxmesh,(long)mh.c.size());ok=true;
    for(int q=0;q<NS&&ok;q++){int x;ok=degree(mh,q,x);d[q]=2*x;}}
  if(!ok){printf("FAIL cluster");for(int i=0;i<N;i++)printf(" [%g,%g]",b[i].lo(),b[i].hi);puts("");return 1;}Cl[ci]=k;if(k[M].lo()<=l0||k[M].hi>=l1){puts("FAIL range");return 1;}for(size_t j=0;j<U.size();j++)if(inside(U[j].b,k))used[j]=1;ev.push_back({k[M].lo(),k[M].hi,d,"deg"});}
 for(size_t j=0;j<U.size();j++){if(used[j])continue;Box b=U[j].b;if(b[M].lo()<=l0||b[M].hi>=l1){puts("FAIL range");return 1;}Ev e;eval(b,e);I D[N*N];for(int i=0;i<N;i++)for(int q=0;q<N;q++)D[i*N+q]=e.g[i<M?i:M+U[j].m][q];int sd=sgdet(D,N);if(!sd){puts("FAIL det");return 1;}int sn[HM];SV d;sgs(e,sn);if(!jump(sn,U[j].m,sd,d)){puts("FAIL sign");return 1;}ev.push_back({b[M].lo(),b[M].hi,d,"h"+to_string(U[j].m)});}
 sort(ev.begin(),ev.end(),[](const E&a,const E&b){return a.lo<b.lo;});vector<E> Z;for(auto&e:ev){if(!Z.empty()&&e.lo<=Z.back().hi){Z.back().hi=max(Z.back().hi,e.hi);for(int q=0;q<NS;q++)Z.back().d[q]+=e.d[q];Z.back().ty+="+"+e.ty;}else Z.push_back(e);}
 double t3=now();SV S0;if(!countat(mk(l0,l0),X,S0)){puts("FAIL initial");return 1;}double t4=now();
 printf("OK R=%g boxes=%ld regular=%zu clusters=%zu cells=%ld maxmesh=%ld slabs=%zu evals=%ld t_conf=%.4f t_sub=%.4f t_deg=%.4f t_init=%.4f total=%.4f\n",R,nbox,U.size(),Cl.size(),ncell,maxmesh,Z.size(),nev,t1-t0,t2-t1,t3-t2,t4-t3,t4-t0);
 auto pr=[&](num x,num y,const SV&S,const char*st){printf("CELL %.17g %.17g %s",x,y,st);for(int q:S)printf(" %d",q);puts("");};pr(l0,Z.empty()?l1:Z[0].lo,S0,"init");
 for(size_t i=0;i<Z.size();i++){for(int q=0;q<NS;q++)S0[q]+=Z[i].d[q];num h=i+1<Z.size()?Z[i+1].lo:l1;printf("SLAB %.17g %.17g %s",Z[i].lo,Z[i].hi,Z[i].ty.c_str());for(int q:Z[i].d)printf(" %d",q);puts("");const char*st="-";if(check){st="undecided";for(num f:{0.5,0.25,0.75}){SV S1;num m=Z[i].hi+f*(h-Z[i].hi);if(countat(mk(m,m),X,S1,200000)){st=S1==S0?"agree":"MISMATCH";break;}}}pr(Z[i].hi,h,S0,st);}
}
