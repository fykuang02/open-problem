"""Run the standard library integer proofs, from any working directory."""
from pathlib import Path
import sys,subprocess
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parent

tasks=[
    ('check_band.py',),
    ('check_star.py',),
    ('full/verify8.py','--all'),
    ('obstruction.py',),
    ('full/moments.py',),
    ('thermal/audit6.py',),
]
def execute(args):
    return subprocess.check_output([sys.executable,'-B','-S',*args],cwd=root,
        stderr=subprocess.STDOUT).decode('ascii').replace('\r\n','\n')
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:
        results=[pool.submit(execute,t) for t in tasks]
        for task,f in zip(tasks,results):
            print('==',' '.join(task),'==',flush=True)
            try: print(f.result(),end='',flush=True)
            except subprocess.CalledProcessError as error:
                print(error.output.decode(errors='replace'))
                raise
    print('All six exact checks passed.')
