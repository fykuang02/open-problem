"""Reject deliberate errors in temporary, in-memory versions of the finite tests."""
from contextlib import redirect_stdout
from pathlib import Path
from io import StringIO

cases = [
    ('persistent', '(u/a-b/a*v)/2', '(u/a-b/a*v)/3', 'thermal derivative'),
    ('contacts', 'q = (1-g)/(1+g)', 'q = (1-g)/(1+2*g)', 'normalization'),
    ('contacts', 'T[w][w]=1-sum(T[w].values())', 'T[w][w]=F(1,2)-sum(T[w].values())', 'completion'),
    ('rectangles', 'eig = (4356, 64, 1936, 144)', 'eig = (4356, 64, 1936, 145)', 'spectrum'),
    ('rectangles', 'for i in range(min(128, r-l))', 'for i in range(min(127, r-l))', 'coverage'),
    ('persistent', 'n*i+shift[i, w]', 'n*i+w', 'thermal derivative'),
    ('spatial', 'by_pairs = 4*sum', 'by_pairs = 3*sum', 'averaged energy normalization'),
    ('field', 'Q = (6*variance', 'Q = (5*variance', '(4) Q'),
    ('shape', 'square/mass - (score/mass)**2', 'square/mass', 'log curvature'),
    ('rectangles', 'app += value*partial', 'app += value', 'Taylor error'),
]
for suite, old, bad, expected in cases:
    path = Path(__file__).with_name('check_'+suite+'.py')
    code = path.read_text(encoding='utf8')
    if old not in code:
        raise ValueError((path.name, old))
    try:
        with redirect_stdout(StringIO()):
            exec(compile(code.replace(old, bad, 1), path.name, 'exec'), {'__name__':'__main__'})
    except ArithmeticError as exc:
        if expected not in str(exc):
            raise
    else:
        raise ArithmeticError((suite, 'undetected', bad))
print(len(cases), 'of', len(cases), 'deliberate errors detected at the intended tests')
