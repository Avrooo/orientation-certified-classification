"""Factorized derivative jet: never expands the determinant or its derivatives."""
from direct_seed import *
from math import prod

class Access:
 def __init__(self,jet,kind,i,k=None):self.jet=jet;self.kind=kind;self.i=i;self.k=k
 def get(self,v):
  F,df,G,DG=v
  if self.kind=='f':return F[self.i]
  if self.kind=='df':return df[self.i][self.k]
  if self.kind=='g':return G
  return DG[self.k]
 def pt(self,x):return self.get(self.jet.evaluate('mp',x))
 def iv(self,D,x):return self.get(self.jet.evaluate('iv',x,D))

class Jet:
 def __init__(self,polys):
  # F, all first derivatives, Hessian entries needed for gradient det J
  self.terms=[]
  derivs=[(0,0,0)]+[tuple(int(i==j) for i in range(3)) for j in range(3)]
  derivs+=[tuple(int(i==j)+int(i==k) for i in range(3)) for j in range(2) for k in range(3)]
  for p in polys:
   for a in derivs:
    terms=[]
    for e,c in p.terms():
     if any(i<j for i,j in zip(e,a)):continue
     c*=prod(prod(range(i-j+1,i+1)) for i,j in zip(e,a));terms.append((tuple(i-j for i,j in zip(e,a)),c))
    self.terms.append(terms)
  self.maxes=[max(e[j] for t in self.terms for e,c in t) for j in range(3)]
  self.floatterms=[[(e,float(c)) for e,c in t] for t in self.terms];self.mpterms=[[(e,mq(c)) for e,c in t] for t in self.terms];self.ivterms={};self.last={}
 def evaluate(self,kind,x,D=None):
  key=(tuple(x),D.S if D else 0)
  if kind in self.last and self.last[kind][0]==key:return self.last[kind][1]
  if kind=='iv':
   if D.S not in self.ivterms:self.ivterms[D.S]=[[(e,D.rat(c)) for e,c in t] for t in self.terms]
   terms=self.ivterms[D.S];zero=(0,0);one=(D.S,D.S);add,sub,mul=D.add,D.sub,D.mul
  else:
   terms=self.floatterms if kind=='float' else self.mpterms;zero=0;one=1;add=lambda a,b:a+b;sub=lambda a,b:a-b;mul=lambda a,b:a*b
  pw=[]
  for z,m in zip(x,self.maxes):
   v=[one]
   for _ in range(m):v.append(mul(v[-1],z))
   pw.append(v)
  a=[]
  for t in terms:
   z=zero
   for (i,j,k),c in t:z=add(z,mul(mul(mul(c,pw[0][i]),pw[1][j]),pw[2][k]))
   a.append(z)
  f=[a[0],a[10]];df=[a[1:4],a[11:14]]
  det=sub(mul(df[0][0],df[1][1]),mul(df[0][1],df[1][0]));dd=[]
  for k in range(3):dd.append(sub(add(mul(a[4+k],df[1][1]),mul(df[0][0],a[17+k])),add(mul(a[7+k],df[1][0]),mul(df[0][1],a[14+k]))))
  v=(f,df,det,dd);self.last[kind]=(key,v);return v

class Coordinate:
 def __init__(self,k,constant=None):self.k=k;self.constant=constant
 def pt(self,x):return self.constant if self.constant is not None else x[self.k]
 def iv(self,D,x):return D.rat(self.constant) if self.constant is not None else x[self.k]

class JetProposer(Proposer):
 def __init__(self,F):
  self.F=F;self.P=[S.Poly(f,u,w,d,domain=QQ) for f in F];self.jet=Jet(self.P)
  f=[Access(self.jet,'f',i) for i in range(2)];df=[[Access(self.jet,'df',i,k) for k in range(3)] for i in range(2)]
  # Access g and dg select determinant and its gradient.
  self.Gp=[(f+[Access(self.jet,'g',None)],df+[[Access(self.jet,'dg',None,k) for k in range(3)]])]
  for k in (0,1):self.Gp.append((f+[Coordinate(k)],df+[[Coordinate(i,int(i==k)) for i in range(3)]]))
  self.Js=[r[:2] for r in df];self.ring,self.X,self.Y=ring('x,y',QQ)
  self.f=[lambda *x,j=j:self.values(x,j)[0] for j in range(3)];self.df=[lambda *x,j=j:self.values(x,j)[1] for j in range(3)]
 def values(self,x,j):
  f,df,det,dd=self.jet.evaluate('float',x);return f+[det if j==0 else x[j-1]],df+[dd if j==0 else [int(k==j-1) for k in range(3)]]
