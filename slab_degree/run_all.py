"""python run_all.py        quick check (a few minutes): degree routine, exact counts,
                         refused inputs, headline numbers, figures, tables
python run_all.py full   recomputes every result file as well (about 30 minutes)

Everything runs in a copy of this folder, runs/<time>/, so the archived results of
the paper are never changed. Run times differ from the paper on other hardware."""
import os,re,shutil,subprocess,sys,time
H=os.path.dirname(os.path.abspath(__file__));D=os.path.join(H,'runs',time.strftime('%Y%m%d-%H%M%S'))
shutil.copytree(H,D,ignore=shutil.ignore_patterns('runs','__pycache__','slab[1-4]'));print('working copy:',D)
def go(f,ok=None):
    p=subprocess.run([sys.executable,f],capture_output=True,text=True,cwd=D);o=p.stdout
    good=p.returncode==0 and (ok is None or ok(o));print('ok  ' if good else 'FAIL',f,flush=True)
    if not good:print((o+p.stderr)[-1500:])
    return good
def counts(o):
    m=re.search(r"TOTAL.*'counts': (\d+), 'match': (\d+)",o);return bool(m) and m[1]==m[2]
R=[]
if 'full' in sys.argv[1:]:
    R+=[go('audit_sound.py')]+[go(f) for f in ('evcheck.py','r5part.py','degen.py','final.py','fullcost.py','fullcost1.py','gapfair.py')]
R+=[go('degtest.py',lambda o:'failures 0' in o),go('exact.py',counts),go('negative_tests.py',lambda o:len(L:=[l for l in o.splitlines() if l.strip() and l[:2]!='=='])==6 and all(l.count("'FAIL")==2 for l in L)),
    go('audit_numbers.py',lambda o:'problems after table check: 0' in o),go('figs.py'),go('tables.py')]
print('all checks passed' if all(R) else 'SOME CHECKS FAILED');sys.exit(not all(R))
