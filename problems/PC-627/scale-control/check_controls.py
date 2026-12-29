"""Run deliberate single errors in memory. Do not change the checked files."""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO


CASES = {
    'slabs': [
        ('weight * (d - 1) ** 2', '0', 'partition normalization'),
        ('weight * (d * d - 1)', '0', 'source normalization'),
        ('Fraction(d * d - 1, d * d + 1)', 'Fraction(1)', 'single bridge factor'),
        ('corr(root, x, region)', 'corr(root, x)', 'insertion at fixed U'),
    ],
    'contrast': [
        ('(1+sign)*means[x]*means[y]', '0', 'Walsh covariance'),
        ('same + sign*across', 'same - sign*across', 'Walsh covariance'),
        ('-cov(ex, my)', 'cov(ex, my)', 'odd diagonal Gram matrix'),
        ('n-k.bit_count()', 'n+1-k.bit_count()', 'Walsh partition sum'),
    ],
    'curvature': [
        ('!= 2 * den', '!= den', 'normalization'),
        ('loss = 2 * expect', 'loss = expect', 'identity'),
        ('D(V - B, a, x, y)', 'D(V, a, x, y)', 'identity'),
        ('1 - G(V, x, y) * (t ** 4', '1 - 2 * G(V, x, y) * (t ** 4', 'inequality'),
    ],
    'short': [
        ('shift[shift[y][i]][neg[j]]', 'shift[shift[y][i]][j]', 'convolution'),
        ('mass*P[w][x]', 'mass*P[x][w]', 'return'),
        ('h[w]/A[w]', 'h[w]*A[w]', 'return'),
        ('== A[w]/A[x]', '== A[x]/A[w]', 'reciprocal'),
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
            except ArithmeticError as error:
                if type(error) is not ArithmeticError or label not in str(error):
                    raise
            else:
                raise ValueError(('missed error', name, old))
        print(f'{name}: {len(cases)} deliberate errors rejected at the expected checks')


if __name__ == '__main__':
    run()
