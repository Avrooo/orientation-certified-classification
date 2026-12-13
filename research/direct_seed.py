"""Original-equation event proposals. No Hermite or multiplication matrices in seed."""
from orientation import *
from time import perf_counter
from sympy.polys.rings import ring

class Proposer:
 def __init__(self,F):
  self.F=F;self.J=S.Matrix(F).jacobian((u,w));self.G=[F+[S.expand(self.J.det())],F+[u],F+[w]]
  self.DG=[S.Matrix(g).jacobian((u,w,d)) for g in self.G]
  # normalize equations only by positive constant (orientation unchanged)
  self.f=[S.lambdify((u,w,d),g,'numpy',cse=True) for g in self.G]
  self.df=[S.lambdify((u,w,d),J,'numpy',cse=True) for J in self.DG]
  self.P=[S.Poly(f,u,w,d,domain=QQ) for f in F]
  self.Gp=[([P(f) for f in g],[[P(J[i,j]) for j in range(3)] for i in range(3)]) for g,J in zip(self.G,self.DG)]
  self.Js=[[P(self.J[i,j]) for j in range(2)] for i in range(2)]
  self.ring, self.X,self.Y=ring('x,y',QQ)
 def spec(self,z,reverse=False):
  zz=QQ.convert(z);X,Y=(self.Y,self.X) if reverse else (self.X,self.Y)
  return [self.ring.from_dict({(0,0):QQ.zero})+sum((QQ.convert(c)*zz**k*X**i*Y**j for (i,j,k),c in f.terms()),self.ring.zero) for f in self.P]
 def candidates(self,z,j,reverse=False):
  zz=float(z)
  if j:
   # variable zero: choose other variable; no resultant
   # use original coordinate ordering for axis route
   c=[]
   for f in self.P:
    co={}
    for (i,k,l),v in f.terms():
     a,b=(i,k) if j==1 else (k,i)
     if a==0:co[b]=co.get(b,0)+float(v*z**l)
    if co:
     p=np.array([co.get(k,0.) for k in range(max(co),-1,-1)])
     if max(abs(p))>0:
      for x in np.roots(p/max(abs(p))):
       if abs(x.imag)<1e-6*(1+abs(x.real)):c.append([0.,x.real,zz] if j==1 else [x.real,0.,zz])
   return c
  fs=self.spec(z,reverse)
  # eliminate y (ring.resultant eliminates first variable, hence swap)
  # PolyElement.resultant defaults first variable. Use ring with reversed symbols and dictionary reorder.
  R,yy,xx=ring('y,x',QQ);ff=[R.from_dict({(k,i):c for (i,k),c in f.items()}) for f in fs]
  rr=ff[0].resultant(ff[1]);p=S.Poly(rr.as_expr(),S.Symbol('x'))
  if p.degree()<2:return []
  coeff=p.all_coeffs();scale=max(map(abs,coeff));co=np.array([float(c/scale) for c in coeff]);roots=np.roots(np.polyder(co));out=[]
  for x in roots:
   if abs(x.imag)>1e-5*(1+abs(x.real)):continue
   x=float(x.real)
   for f in fs:
    cs={}
    for (i,k),c in f.items():cs[k]=cs.get(k,0)+float(c)*x**i
    if not cs:continue
    a=np.array([cs.get(k,0.) for k in range(max(cs),-1,-1)]);ma=max(abs(a))
    if ma==0:continue
    for y in np.roots(a/ma):
     if abs(y.imag)<1e-5*(1+abs(y.real)):out.append([float(y.real),x,zz] if reverse else [x,float(y.real),zz])
  return out
 def score(self,x,j):
  f=np.array(self.f[j](*x),float);J=np.array(self.df[j](*x),float);scale=np.sum(abs(J)*np.maximum(1.,abs(np.array(x))),axis=1);return float(np.max(abs(f)/np.maximum(scale,1e-100)))
 def proposal(self,q,j,lo,hi,reverse=False):
  z=(q[0]+q[1])/2;cs=self.candidates(z,j,reverse)
  if not cs:return None,0
  # rank by scaled residual in full augmented system
  cs.sort(key=lambda x:self.score(x,j));attempt=0
  for x in cs[:20]:
   attempt+=1
   # scaled numerical Newton with row scaling
   x=np.array(x,float)
   for it in range(20):
    f=np.array(self.f[j](*x),float);J=np.array(self.df[j](*x),float)
    try:dx=np.linalg.solve(J,-f)
    except np.linalg.LinAlgError:break
    if not np.all(np.isfinite(dx)):break
    x+=dx
    if np.max(abs(dx)/np.maximum(1.,abs(x)))<1e-10:break
   if float(lo)<x[2]<float(hi) and self.score(x,j)<1e-8:
    return x,attempt
  return None,attempt
