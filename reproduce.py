"""Run in separate interpreters because several degrees use the same module names."""
import argparse, hashlib, os, subprocess, sys, time
from pathlib import Path
from importlib.metadata import version

root=Path(__file__).resolve().parent
def run(folder,script):
    name=folder+'/'+script
    start=time.monotonic()
    print('Running',name,flush=True)
    out=root/'logs'/(name.replace('/','-')+'.txt')
    out.parent.mkdir(exist_ok=True)
    with out.open('wb') as log:
        result=subprocess.run([sys.executable,'-B','-u',script],cwd=root/folder,
                              stdout=log,stderr=subprocess.STDOUT)
    if result.returncode:
        print(out.read_text(errors='replace')[-3000:])
        raise SystemExit('FAILED '+name)
    print('Passed',name,round(time.monotonic()-start,1),'s',flush=True)

if __name__=='__main__':
    if not __debug__ or os.getenv('PYTHONOPTIMIZE'):
        raise SystemExit('Disable Python optimization and unset PYTHONOPTIMIZE')
    args=argparse.ArgumentParser()
    args.add_argument('--part',choices=['main','bounds','all'],default='all')
    part=args.parse_args().part
    print(sys.version,flush=True)
    for line in (root/'requirements.txt').read_text().splitlines():
        if not line.strip():continue
        pkg,v=line.strip().split('==')
        if version(pkg)!=v:raise SystemExit('Install '+line)
    manifest=root/'SHA256SUMS'
    if manifest.exists():
        for entry in manifest.read_text().splitlines():
            h,p=entry.split('  ',1)
            if hashlib.sha256((root/p).read_bytes()).hexdigest()!=h:
                raise SystemExit('Content mismatch '+p)
    if part!='bounds':
        for n in (11,13,15,17,19):run('degree'+str(n),'verify.py')
    if part!='main':
        for s in ['bounds.py','exact21.py','universal.py','coverage.py']:run('degree19/earlier',s)
        for s in ['fast.py','four.py','pairs23.py']:run('degree23',s)
    print('Verified',part)
