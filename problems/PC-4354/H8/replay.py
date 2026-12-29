"""Recompute and compare the entire set of derived data, offline using pinned inputs."""
import argparse
from pathlib import Path
import sys
import json
import csv
from io import StringIO
import subprocess
import math
from tempfile import TemporaryDirectory
sys.path.insert(0,str(Path(__file__).resolve().parent))
import source
import spectra
import robust
import locking
import allgrid
import audit
from harmonic import require


def compare(data,path):
    ref=path.read_text(encoding='utf8')
    if path.suffix=='.json':
        require(json.loads(data)==json.loads(ref),path.name)
    elif path.suffix=='.csv':
        x,y=[list(csv.reader(StringIO(s))) for s in [ref,data]]
        require(len(x)==len(y) and x[0]==y[0],path.name)
        for row,other in zip(x,y):
            require(len(row)==len(other),'columns')
            for a,b in zip(row,other):
                if a!=b:
                    require(not a.lstrip('-').isdigit() and
                            math.isclose(float(a),float(b),rel_tol=1e-7,abs_tol=2e-11),
                            (path.name,a,b))
    else:
        require(ref.strip()==data.strip(),path.name)
    print('checked',path.name)


def script(name,*args):
    return subprocess.run([sys.executable,'-IBO',source.HERE/name,*args],
                          capture_output=True,text=True,check=True).stdout


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('chen',type=Path,help='NeuralHubbard root')
    p.add_argument('chi',type=Path,help='neural_gpeps/data')
    p.add_argument('runs',type=Path,help='pc-4354-h10/runs')
    a=p.parse_args()
    ref=source.OUT
    with TemporaryDirectory() as tmp:
        out=Path(tmp)
        source.OUT=locking.OUT=out
        spectra.main(a.chen)
        locking.main(a.chen,a.runs)
        robust.main(a.chen)
        allgrid.main(a.chen)
        expected={'allgrid.csv','exact.json','grid.csv','mix.csv','pairs.csv','robust.csv','spectra.csv'}
        require({p.name for p in out.iterdir()}==expected,'output list')
        for name in sorted(expected):
            compare((out/name).read_text(),ref/name)
        audit.main(a.chen)
        chi=source.HERE/'chi'
        script('chi/chi_spectra.py','--data',a.chi,'--runs',a.runs,'--out',out)
        for name in sorted(f'proj16x{w}-t0-nv{v}.csv' for w in (4,16) for v in (3,4)):
            compare((out/name).read_text(),chi/'results'/name)
        bounded=source.HERE/'bounded'
        for name in ['spectra16','balance16']:
            args=['--inputs',a.runs]
            if name=='spectra16':
                args+=['--grid',out/'bounded16.csv']
            compare(script('bounded/'+name+'.py',*args),bounded/(name+'.txt'))
        compare((out/'bounded16.csv').read_text(),bounded/'bounded16.csv')
    for name in ['audit_phase.py','audit_distance.py','grid_direct.py','audit_pairs.py']:
        print('Independent check',name,flush=True)
        print(script(name,a.chen,*([a.chi] if name=='audit_pairs.py' else [])),end='')
    print('All tables and cross-checks passed.')


if __name__=='__main__':
    main()
