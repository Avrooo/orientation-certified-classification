"""Replay exact saved certificates using the original expanded polynomial evaluator, not factorized jets."""
from replay import *
from orientation import verify,P
from pathlib import Path

def run(src,out):
 df=pd.read_csv(src);rows=[]
 for tag,g in df.groupby('case',sort=False):
  F=make_F(tag);J=S.Matrix(F).jacobian((u,w));Gs=[F+[S.expand(J.det())],F+[u],F+[w]];gp=[([P(f) for f in G],[[P(S.diff(f,z)) for z in (u,w,d)] for f in G]) for G in Gs];Js=[[P(J[i,j]) for j in range(2)] for i in range(2)]
  for r in g.to_dict('records'):
   j=int(r['type']);G,DG=gp[j];x=mp.matrix([mp.mpf(v) for v in ast.literal_eval(r['center'])]);C=mp.matrix([[mp.mpf(v) for v in a] for a in ast.literal_eval(r['C'])]);bits=int(r['bits']);D,B,norm,orient=verify(G,DG,x,C,S.Rational(r['left_gap']),S.Rational(r['right_gap']),bits)
   assert B==ast.literal_eval(r['box']);assert orient==int(r['orientation'])
   if j==0:
    sx,sy=map(D.sign,B[:2]);assert sx and sy;dr=2*orient;dn=dr if sx==sy==1 else 0
   else:
    K=[[p.iv(D,B) for p in row] for row in Js];det=D.sign(D.sub(D.mul(K[0][0],K[1][1]),D.mul(K[0][1],K[1][0])));other=D.sign(B[1 if j==1 else 0]);assert det and other;dr=0;dn=orient*det if other==1 else 0
   assert (dr,dn)==(int(r['dr']),int(r['dn']));rows.append([tag,r['index'],bits,orient,norm,dr,dn,'pass'])
  print(tag,len(g),'pass',flush=True)
 pd.DataFrame(rows,columns=['case','index','bits','orientation','expanded_contraction_bound','delta_real','delta_admissible','audit']).to_csv(out,index=False)
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
