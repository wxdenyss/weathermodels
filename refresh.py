"""Hourly job: bring every model slot in site/data up to date. A slot that fails keeps its last good run."""
import json,os,shutil,subprocess,sys
D='site/data'; RUNS=f'{D}/runs.json'
if not os.path.exists(RUNS): open(RUNS,'w').write('[]')
ok=0
for slot in ('hrrr','hrrr48','rrfs'):
    shutil.copy(RUNS,'runs.tmp')
    p=subprocess.run([sys.executable,'updater.py',slot,'runs.tmp'],capture_output=True,text=True)
    line=(p.stdout.strip().split('\n') or [''])[-1]
    if p.returncode: print(slot,'FAILED\n',p.stderr[-1500:]); continue
    ok+=1
    if line.startswith('CURRENT'): print(line); continue
    r=json.loads(line)
    for f in r['files']:
        t=os.path.join('site',f['as']); os.makedirs(os.path.dirname(t),exist_ok=True); shutil.copy(f['path'],t)
    print('updated',slot,r['run'])
if not ok or not json.load(open(RUNS)): sys.exit('nothing could be updated')
