"""Run deliberate single errors in memory. Do not change the checked files."""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO


CASES = {
    'shells': [
        ('2*Z**2)/dv','Z**2)/dv', 'translated derivative'),
        ('+q[j]*p[i]-p[i]*p[j]', '+q[j]*p[i]', 'centering'),
        ('Q(17, 9)', 'Q(16, 9)', 'weighted degree'),
        ('<= 10*m[j]', '<= 9*m[j]', 'path congestion'),
    ],
    'energy': [
        ('local(0), local(4)', 'local(0), local(5)', 'reflection symmetry'),
        ('C, R = cov(F, G), cov(F, P)', 'C, R = cov(F, G), avg(mul(F, P))', 'centered reflection'),
        ('4*r, 5*r-1', '2*r, 5*r-1', 'gap'),
    ],
    'curves': [
        ('shift = 2*delta', 'shift = delta', 'score mean'),
        ('n2 - 2*shift*n', 'n2 - shift*n', '(2)'),
        ('2*s*ehprime[i]', 's*ehprime[i]', 'differentiated reweighting'),
    ],
    'field': [
        ('1 - misses[v]**2', '1 - misses[v]', 'mixed vacua'),
        ('z(a) / z(vertices))**2 / s', 'z(a) / z(vertices)) / s', 'deletion normalization'),
        ('return cumulant(63)', 'return cumulant(31)', 'coincident normalization'),
        ('6 * row * loss[a]', '5 * row * loss[a]', 'response (7)'),
        ('partial == 2*s*via_law', 'partial == s*via_law', 'response (2), second'),
    ],
    'asymmetric': [
        ('for x, y in ((a, b), (b, a))', 'for x, y in ((a, b), (a, b))', 'two roots'),
        ('base + cov(4) - 6*var(full)', 'base + cov(4) - 5*var(full)', 'local sixth'),
    ],
    'windows': [
        ('Q(n2, n) * direct', 'Q(n, n2) * direct', 'two-shape identity'),
        ('target *= ax2 / ax', 'target *= ax / ax2', 'two-shape identity'),
        ('mass / (n * r[y])', 'mass / r[y]', 'single cell law'),
        ('2*h) * value', 'h) * value', 'one-sided step'),
    ],
}


def run():
    for name, cases in CASES.items():
        path = Path(__file__).with_name('check_' + name + '.py')
        source = path.read_text(encoding='utf8')
        for old, new, label in cases:
            if source.count(old) != 1:
                raise ValueError(('source changed', name, old))
            altered = compile(source.replace(old, new), str(path), 'exec')
            try:
                with redirect_stdout(StringIO()):
                    exec(altered, {'__name__': '__main__', '__file__': str(path)})
            except (ArithmeticError, AssertionError) as error:
                if type(error) not in (ArithmeticError, AssertionError) or label not in str(error):
                    raise
            else:
                raise ValueError(('missed error', name, old))
        print(f'{name}: {len(cases)} deliberate errors rejected at the expected checks')


if __name__ == '__main__':
    run()
