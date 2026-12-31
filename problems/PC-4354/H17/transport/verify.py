"""Replay the six finite checks and compare the integer tables."""
from pathlib import Path
import subprocess
import sys

def run(name,data=None):
    s=subprocess.run([sys.executable,'-IBS',name],cwd=Path(__file__).resolve().parent,check=True,input=data,stdout=subprocess.PIPE)
    txt=s.stdout.decode('ascii').splitlines()
    print(name)
    print('\n'.join(txt))
    return txt

for name in ['check_route.py','comb.py','check_fock.py']:
    run(name)
primary=run('check_bound.py')
direct=run('paircheck.py')
a=[tuple(map(int,line.split()[2:])) for line in primary if line[0].isdigit()]
b=[tuple(map(int,line.split(',')[2:6])) for line in direct if line[0].isdigit()]
if a!=b or len(a)!=16:
    raise ArithmeticError('coefficient tables differ')
print('All sixteen sets of integer coefficients agree.')
run('offset_check.py', ('\n'.join(primary)+'\n').encode('ascii'))
