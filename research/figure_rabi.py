"""Plot archived degree-seven counts; styling may differ from the supplied PDF."""
from pathlib import Path
import ast
import pandas as pd
import sympy as S
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path('reference_atlas')
ref=pd.read_csv(p/'degree7_combined_events.csv').sort_values('index')
samples=pd.read_csv(p/'audit7_verified_samples.csv')
events=[float(sum(S.sympify(q))/2) for q in ref.parameter_box]
counts=samples[['real','admissible']].values
assert len(counts)==len(events)+1
assert [tuple(x) for x in counts[1:]]==[ast.literal_eval(q) for q in ref.right_count]
lo=float(S.sympify(samples.iloc[0]['sample'])); hi=float(S.sympify(samples.iloc[-1]['sample']))
assert lo<events[0] and hi>events[-1]
fig,ax=plt.subplots(figsize=(7.1,3.0),layout='constrained')
for i,name in enumerate(('Real','Admissible')):
    ax.stairs(counts[:,i],[lo]+events+[hi],baseline=None,label=name,linestyle=('--' if i==0 else '-'))
ax.set(xlabel=r'Parameter $\lambda$',ylabel='Distinct points',xscale='symlog');ax.legend(frameon=False)
fig.savefig('rabi_atlas.pdf')
