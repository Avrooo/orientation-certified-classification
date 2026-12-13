"""Execute archived research scripts in an isolated copy of the evidence tree."""
import argparse
import datetime
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
MODES = {
    'smoke': [('v4.py','R2','smoke_R2'), ('v4.py','forced','forced'), ('audit_v4.py',)],
    'audit': [('audit_saved.py','jet_replay_events.csv','verified_replays.csv'), ('audit_new.py',), ('audit_v4.py',), ('duffing_audit.py',)],
    'full': [('v4.py','random','random'), ('v4.py','duffing','duffing'), ('v4.py','forced','forced'), ('audit_v4.py',), ('duffing_audit.py',), ('audit_new.py',), ('leading_audit_v4.py',), ('replay.py','R1,R2,R3,R4,R5,R6,R7,P22,P23,P33,FHN','fresh_replay'), ('audit_saved.py','fresh_replay_events.csv','fresh_certificate_audit.csv'), ('stress_seed.py',)],
    'timing': [('benchmark_v3.py','R5','3','fresh_matched_R5.csv'), ('benchmark_v3.py','R6','2','fresh_matched_R6.csv'), ('benchmark_v3.py','P33','3','fresh_matched_P33.csv'), ('bench_v4.py','R5,P33')],
    'figures': [('figures_v4.py',), ('figure_rabi.py',)],
}

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=MODES)
    args = p.parse_args()
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE') not in (None,'','0'):
        raise SystemExit('Do not use Python optimization: assertions are required.')
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    dest = ROOT / 'runs' / f'{args.mode}-{stamp}'
    shutil.copytree(ROOT / 'research', dest)
    env = os.environ.copy()
    env.update(PYTHONPATH=os.pathsep.join([str(dest/'deps'),str(dest)]), USE_JET='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', AMC_REFERENCE_ATLAS=str(dest/'reference_atlas'), PYTHONUNBUFFERED='1', MPLBACKEND='Agg')
    print(f'Output: {dest}', flush=True)
    with (dest/'run.log').open('w',encoding='utf-8') as log:
        for cmd in MODES[args.mode]:
            header = '> ' + ' '.join(cmd)
            print(header,flush=True); log.write(header+'\n'); log.flush()
            with subprocess.Popen([sys.executable,*cmd],cwd=dest,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,encoding='utf-8',errors='replace') as proc:
                for line in proc.stdout:
                    print(line,end='',flush=True); log.write(line); log.flush()
                if proc.wait() != 0:
                    raise SystemExit(f'Failed: {cmd}; see {dest / "run.log"}')
    print(f'Completed {args.mode}: {dest}',flush=True)

if __name__ == '__main__':
    main()
