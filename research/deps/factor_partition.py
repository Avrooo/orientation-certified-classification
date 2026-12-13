from j14 import *
def partition_factors(polys):
 # Factor each small polynomial separately; deduplicate exactly.
 factors={}
 for p in polys:
  for f,m in p.factor_list()[1]:
   if f.degree():factors[f.monic()]=None
 intervals=[]
 for f in factors:
  intervals.extend((ab,f) for ab,m in boxes(f))
 # Distinct irreducibles have disjoint roots. Refine overlaps until separated.
 while True:
  intervals.sort(key=lambda q:q[0][0]);bad=set()
  for i in range(len(intervals)-1):
   if intervals[i][0][1]>=intervals[i+1][0][0]:bad.update([i,i+1])
  if not bad:break
  intervals=[(f.refine_root(*ab,steps=8),f) if i in bad and ab[0]!=ab[1] else (ab,f) for i,(ab,f) in enumerate(intervals)]
 ab=[q for q,f in intervals];sp=[S.floor(ab[0][0])-1]+[compact(a[1],b[0]) for a,b in zip(ab,ab[1:])]+[S.ceiling(ab[-1][1])+1] if ab else [S.Integer(0)]
 return ab,sp,sum(f.degree() for f in factors)
