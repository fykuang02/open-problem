"""Independent reanalysis of Chi et al. measurement archives. Python 3.11+, NumPy."""
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path
import urllib.request
import numpy as np

REV = '7e07eed599dacf34b489586a271841ac44b6698e'
BASE = 'https://raw.githubusercontent.com/Chi-RZ/neural_gpeps/' + REV + '/data/'
MANIFEST = '54cdfed870bb65266e940a58debc2e8cc5f04fcf1cb9ab49c4a59717c7498bc9'
ROOT = Path(__file__).resolve().parent
BLOCKS = (1, 2, 4, 8)
STATS = ['mean', 'max_jk'] + [f'jk{b}' for b in BLOCKS] + ['bc8', 'first32', 'last32']
PASSES = {
    'passA.txt':'03c2dc3bf4d3d01bb2f4bcead1ebad1cd27919a85538a9594ca421c92b44d354',
    'passB.txt':'03964eb77984f03ee5accac3ed17fbb45b9efccbcd6c0a714bfc760a549dc113'
}


def checked(args, path, sha256):
    local = args.data / path
    new = not local.is_file() and args.fetch
    if new:
        with urllib.request.urlopen(BASE + path, timeout=120) as response:
            data = response.read()
    else:
        data = local.read_bytes()
    if hashlib.sha256(data).hexdigest() != sha256:
        raise ValueError(f'SHA-256 mismatch for {local}')
    if new:
        local.parent.mkdir(parents=True, exist_ok=True)
        local.write_bytes(data)
    return local


def match(runs, bits):
    pool = set(map(bytes, bits))
    for path, digest in PASSES.items():
        raw = (runs / path).read_bytes().replace(b'\r\n', b'\n')
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError('Unexpected pass file ' + path)
        rows = [s.split() for s in raw.decode().splitlines() if s.startswith('C ')]
        ix = np.array([int(r[1]) for r in rows])
        np.testing.assert_array_equal(sorted(ix), np.arange(6926, 8192))
        samples = [bytes.fromhex(r[2]) for r in rows]
        z = np.asarray([np.frombuffer(s, 'u1') for s in samples])
        def distance(j):
            return np.unpackbits(z ^ bits[j], axis=1).sum(axis=1).mean()
        print(path, 'records', len(ix), 'exact endpoint matches', sum(s in pool for s in samples),
              'mean Hamming from seed', distance(ix), 'shifted control', distance((ix+1) % len(bits)))


def pair_indices(d, shape):
    """Indices for all 4x4 bonds x 2x2 spin orderings per displacement."""
    f, g = [{tuple(row): i for i, row in enumerate(d[k])} for k in ('F_keys', 'G_keys')]
    def step(r, a, s):
        return tuple((r[i] + s * (i == a)) % shape[i] for i in (0, 1))
    def diff(u, v):
        return tuple((v[i]-u[i]) % shape[i] for i in (0, 1))
    def green(i, j, spin):
        key = (*i, *j, spin)
        return g[key] if key in g else g[0, 0, *diff(i, j), spin]
    rows = []
    for r in np.ndindex(shape):
        for a, b, l, m, s, t in itertools.product((0, 1), repeat=6):
            u, v = step((0, 0), a, -l), step(r, b, -m)
            z = diff(u, v)
            fi = f[0, 0, a, s, *z, b, t]
            gu = green(step(u, a, s), step(v, b, t), 0)
            gd = green(step(u, a, 1-s), step(v, b, 1-t), 1)
            rows.append((fi, gu, gd, 1 if a == b else -1))
    return np.array(rows).reshape(-1, 64, 4).transpose(2, 0, 1)


def analyse(d, summary, bits):
    shape = tuple(map(int, (d['Lx'], d['Ly'])))
    nx, ny = shape
    n = nx * ny
    np.testing.assert_equal(bool(nx == 16 and ny in (4, 16) and d['nbar'] == .875 and d['tprime'] == 0), True)
    np.testing.assert_equal(bool(d['nsamples'] == len(bits) == 8192 and d['chains_sweep'] == 63), True)
    np.testing.assert_equal(bool(d['sweeps'] == 4*n and d['thermal'] == 40*n), True)
    np.testing.assert_equal(bool(not summary['excluded_sweeps']), True)
    np.testing.assert_equal(bool(not any(summary[k] for k in ('E_excluded_total', 'dwave_nonfinite_total', 'spin_nonfinite_total'))), True)
    def fft(c):
        return np.fft.ifft2(c.reshape(-1, *shape)).real * n
    full = d['Czz'] + .5*(d['Tpm'].mean(1)+d['Tmp'].mean(1))
    data = dict(ch=fft(d['Cnn']), sz=fft(d['Czz']), dot=fft(full),
                e=d['E_mean'], e2=d['E_sqr'], F=d['F'], G=d['G'],
                nc=d['n_site'] - .875, nz=d['sz_site'])
    data = {k: a.astype(float) for k, a in data.items()}
    np.testing.assert_equal(bool(all(len(a) == 64 and np.isfinite(a).all() for a in data.values())), True)
    u, v = np.unpackbits(bits, axis=1).astype(float).reshape(-1, 2, *shape).transpose(1, 0, 2, 3)
    for a in (u, v):
        np.testing.assert_equal(a.sum((1,2)), 7*n//16)
    for a, label, site in [(u+v-.875, 'ch', 'nc'), ((u-v)/2, 'sz', 'nz')]:
        np.testing.assert_allclose(a.mean(0), data[site][-1], rtol=0, atol=1e-10)
        power = (abs(np.fft.fft2(a))**2).mean(0)/n
        np.testing.assert_allclose(power, data[label][-1], rtol=0, atol=1e-10)
        np.testing.assert_allclose(data[label][:,0,0], 0, atol=1e-10)
    np.testing.assert_allclose(data['ch'].mean((1,2))+4*data['sz'].mean((1,2)), 2*.875-.875**2)
    fi, gu, gd, signs = pair_indices(d, shape)
    x, y = np.indices(shape)
    x, y = np.minimum(x, nx-x), np.minimum(y, ny-y)
    far = 4*(x*x+y*y) >= (nx//2)**2+(ny//2)**2
    np.testing.assert_equal(bool(far.sum() == summary['n_far']), True)
    masks = dict(far=far, x_axis=far & (y==0), y_axis=far & (x==0),
                 x_wedge=far & (x>y), y_wedge=far & (x<y), diagonal=far & (x==y))
    masks = {k:a for k,a in masks.items() if a.any()}
    print('masks', {k:int(m.sum()) for k,m in masks.items()})
    ks = [(7,ny//2),(9,ny//2)] + ([(8,7),(8,9)] if ny == 16 else [])
    np.testing.assert_array_equal(ks, summary['k_alpha'])
    def evaluate(z):
        maps, scalars = {}, {}
        scalars['E_per_site'] = z['e']/n
        scalars['var_per_site'] = (z['e2']-z['e']**2)/n
        scalars['M2_str'] = np.mean([z['dot'][k] for k in ks])/n
        for channel in ('ch','sz','dot'):
            mean = np.abs(np.fft.fft2(z['nc' if channel=='ch' else 'nz']))**2 / n
            p = (2,0) if channel=='ch' else (7,ny//2)
            rot = (0,2) if channel=='ch' else (8,7)
            for kind, a in [('raw',z[channel]),('product',mean),('sub',z[channel]-mean)]:
                label = channel+'_'+kind
                maps[label] = a
                if kind != 'product':
                    peak = (8,ny//2) if channel=='ch' else p
                    maps[label+'_peak_minus_grid'] = a[peak]-a
                scalars[label+'_stripe'] = a[p]
                scalars[label+'_pi_pi'] = a[8,ny//2]
                scalars[label+'_stripe_minus_pi_pi'] = a[p]-a[8,ny//2]
                scalars[label+'_minus_left'] = a[p]-a[p[0]-1,p[1]]
                scalars[label+'_minus_right'] = a[p]-a[p[0]+1,p[1]]
                if ny == 16:
                    scalars[label+'_rot'] = a[rot]
                    scalars[label+'_stripe_minus_rot'] = a[p]-a[rot]
        def projected(a):
            return (a*signs).sum(1).reshape(shape)/32
        raw = projected(z['F'][fi])
        normal = projected(z['G'][gu] * z['G'][gd])
        for kind, a in [('raw',raw),('normal',normal),('sub',raw-normal)]:
            label = 'pair_'+kind
            maps[label] = a
            for key, mask in masks.items():
                scalars[label+'_'+key] = a[mask].mean()
            if ny == 16:
                for cut in ('axis','wedge'):
                    scalars[label+'_y_minus_x_'+cut] = a[masks['y_'+cut]].mean()-a[masks['x_'+cut]].mean()
                for r in range(1,9):
                    scalars[label+f'_y_minus_x_r{r}'] = a[(x==0)&(y==r)].mean()-a[(y==0)&(x==r)].mean()
        return {**maps, **scalars}
    def avg(a,b):
        return {k:v[a:b].mean(0) for k,v in data.items()}
    z = avg(0,64)
    base = evaluate(z)
    def flatten(v):
        return np.concatenate([np.atleast_1d(v[k]).ravel() for k in base])
    center = flatten(base)
    errs = []
    for b in BLOCKS:
        blocks = 64//b
        reps = []
        for j in range(0,64,b):
            leave = avg(j,j+b)
            xbar = {k:(blocks*z[k]-leave[k])/(blocks-1) for k in z}
            reps.append(flatten(evaluate(xbar)))
        errs.append(np.std(reps, axis=0)*np.sqrt(blocks-1))
    bc8 = 8*center-7*np.mean(reps,axis=0)
    table = np.array([center, np.max(errs, axis=0), *errs, bc8,
                      flatten(evaluate(avg(0,32))), flatten(evaluate(avg(32,64)))]).T
    results = {}
    for key, a in base.items():
        size = np.size(a)
        results[key] = table[:size].reshape((*np.shape(a), len(STATS)))
        table = table[size:]
    for label, error in [('E_per_site','E_err'),('var_per_site','var_err'),
                         ('M2_str','M2_str_err'),('pair_sub_far','Delta2_SC_err')]:
        ref = 'Delta2_SC' if label=='pair_sub_far' else label
        np.testing.assert_allclose(results[label][:2], [summary[ref],summary[error]], rtol=1e-8, atol=2e-12)
    for k in ('ch_raw','ch_sub','sz_raw','sz_sub','dot_raw','dot_sub'):
        a = results[k][:,:,0]
        print(k, np.argwhere(abs(a-a.max())<1e-12).tolist(), a.max())
    for k in ('ch_raw_stripe','ch_raw_minus_right','ch_raw_stripe_minus_rot','sz_raw_stripe_minus_rot',
              'pair_sub_far','pair_sub_x_axis','pair_sub_y_axis','pair_sub_y_minus_x_axis','pair_sub_y_minus_x_wedge'):
        if k in results:
            print(k,results[k][:2])
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data', type=Path, default=ROOT / 'src' / 'data')
    p.add_argument('--out', type=Path, default=ROOT / 'results')
    p.add_argument('--fetch', action='store_true')
    p.add_argument('--runs', type=Path, help='Optional #13477 runs directory')
    args = p.parse_args()
    items = json.loads(checked(args, 'states.json', MANIFEST).read_bytes())['states']
    states = {s['name']:s['files'] for s in items}
    args.out.mkdir(parents=True, exist_ok=True)
    for width, nv in itertools.product((16,4),(4,3)):
        name = f'proj16x{width}-t0-nv{nv}'
        print(name)
        def get(k):
            return checked(args, **states[name][k])
        with np.load(get('chains'), allow_pickle=False) as z:
            bits = z['bits']
        if args.runs and (width,nv)==(16,4):
            match(args.runs,bits)
        summary = json.loads(get('measurement_results').read_bytes())
        with np.load(get('measurement_series'), allow_pickle=False) as d:
            result = analyse(dict(d), summary, bits)
        with (args.out / f'{name}.csv').open('w', newline='') as f:
            writer = csv.writer(f, lineterminator='\n')
            writer.writerow(['quantity','x','y',*STATS])
            for k,v in result.items():
                for ij in np.ndindex(v.shape[:-1]):
                    writer.writerow([k, *(ij or ('','')), *[f'{a:.12g}' for a in v[ij]]])


if __name__ == '__main__':
    main()
