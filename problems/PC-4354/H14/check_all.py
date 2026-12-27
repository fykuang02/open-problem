"""Reproduce check_output.txt with standard Python in two isolated modes."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SCRIPTS = ('local', 'twist', 'contact', 'box', 'spectrum', 'profiles', 'quasimode', 'packing')

def run(optimized):
    parts = []
    for name in SCRIPTS:
        command = [sys.executable, '-I', '-B', '-S']
        if optimized:
            command.append('-O')
        result = subprocess.run(command + [str(ROOT / ('verify_'+name+'.py'))],
                                check=True, capture_output=True, text=True)
        if result.stderr or not result.stdout.startswith('PASS') or not result.stdout.endswith('\n'):
            raise RuntimeError((name, result.stdout, result.stderr))
        parts.append(result.stdout)
    return ''.join(parts)

if __name__ == '__main__':
    if sorted(p.stem[7:] for p in ROOT.glob('verify_*.py')) != sorted(SCRIPTS):
        raise RuntimeError('Unexpected checker list')
    actual = run(False)
    if actual != run(True):
        raise RuntimeError('Isolated and optimized runs disagree')
    if actual != (ROOT/'check_output.txt').read_text(encoding='utf8').rstrip('\n')+'\n':
        raise RuntimeError('Reference output differs')
    print(actual,end='')
    print('PASS',len(SCRIPTS),'checkers in both modes, reference output matched')
