"""Run the independent audit using only the Python standard library."""
from pathlib import Path
from subprocess import run,PIPE
import sys
here=Path(__file__).resolve().parent
for script,name in [('verify_lower','lower'),('verify_upper','upper'),('global_cover','global')]:
    print('Running',script,flush=True)
    r=run([sys.executable,'-B',str(here/(script+'.py'))],cwd=here,check=True,stdout=PIPE,text=True)
    if r.stdout!=(here/('expected_'+name+'.txt')).read_text():
        raise SystemExit('Unexpected output for '+script)
    print('\n'.join(line for line in r.stdout.splitlines() if line.startswith(('PASS','Class ','Eliminated by scale','Matched ('))),flush=True)
print('All three audit logs match.')
