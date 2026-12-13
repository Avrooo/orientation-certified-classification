import ast,pandas as pd
from pathlib import Path
rows=[]
for line in Path('bench.log').read_text().splitlines():
 try: r=ast.literal_eval(line)
 except (ValueError,SyntaxError):continue
 if isinstance(r,dict) and {'case','rep','method','classification_s','with_common_s'}<=r.keys():rows.append(r)
df=pd.DataFrame(rows);df=df.groupby(['case','rep']).filter(lambda g: set(g.method)=={'sample','anchor','v4','lex'} and len(g)==4)
df.to_csv('benchmark_v4_recovered.csv',index=False)
df.groupby(['case','method'])[['classification_s','with_common_s']].median().reset_index().to_csv('benchmark_v4_medians.csv',index=False)
