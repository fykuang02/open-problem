"""Reproduce H3 arithmetic. By default this includes the full 84-prime contraction.
Use --base for only the H13 substitution and finW tests.
Use --skip-strip to substitute saved strip integers without recomputing their contraction.
"""
from pathlib import Path
import sys,argparse,subprocess
ROOT=Path(__file__).resolve().parent
def check(name,*args,numpy=False):
    flags=['-I','-B'] if numpy else ['-I','-B','-S']
    print('\n--',name,'--',flush=True)
    subprocess.run([sys.executable,*flags,ROOT/name,*map(str,args)],check=True,cwd=ROOT)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,default=ROOT/'upstream')
    p.add_argument('--strip',type=Path,help='path to Wang input strip16x4_n3-4.npz')
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--base',action='store_true')
    p.add_argument('--skip-strip',action='store_true')
    a=p.parse_args()
    d=a.source.resolve()
    check('verify.py',d)
    check('kernel.py',d)
    if a.base:
        print('PASS short checks based on the published H13 and H3 certificates.')
        return
    check('algebra/verify.py',d,numpy=True)
    if not a.skip_strip:
        check('wang/prepare34.py',*([a.strip.resolve()] if a.strip else []),numpy=True)
        check('wang/verify34.py',a.workers,numpy=True)
    check('wang/verify_fields.py')
    check('combine.py')
    check('ideas/delta.py',d,numpy=True)
    check('sharpen.py')
    if a.skip_strip:print('CAUTION: used saved strip integers without recomputing the contraction.')
    else:print('PASS all finite computations including the integer strip contraction.')

if __name__=='__main__':main()
