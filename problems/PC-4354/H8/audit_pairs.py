"""Independent displacement-shift reconstruction of the directional pair contrasts.

Usage: python -IBO audit_pairs.py PATH_TO_NEURALHUBBARD PATH_TO_NEURAL_GPEPS/data
"""
from hashlib import sha256
from io import BytesIO
from itertools import product
from pathlib import Path
import sys
import numpy as np


SHA = {
    (16, 4): '24896bf85609850e89de1c27ed27d9dedbf65a86b51a15d4a9a933c47eb9d2ee',
    (16, 3): '65a398ae0355dc0ca47bcf85a767243f5bbd7528255cc384907a53ac321edc14',
    (4, 4): 'e7547f90190ccdfa836d732570297a32bc0bfd2129eea5e1106f83f07bf5cb7a',
    (4, 3): '0d390ea6d0e28859166209ad97b2386cc4dd90decb9e2041bed86119228267a0',
    16: 'b18f7c726fd8cf86aaa85e8c086552db194c97ea0b1055acb029c300106cfa66',
    32: 'a7c08dc5b05d205c57b29f185f25deace2e1168a3af691146d779c11a508e755'
}
BLOCKS = (1, 2, 4, 8)
SITES = [(0, 0), (0, 1), (1, 0)]


def read(path, case):
    data = path.read_bytes()
    if sha256(data).hexdigest() != SHA[case]:
        raise ValueError(path)
    with np.load(BytesIO(data), allow_pickle=False) as f:
        return dict(f)


def pool(a):
    # Explicitly delete each block and recalculate the remaining means.
    return np.stack([a.mean(axis=0)] + [
        np.delete(a, np.arange(i,i+b), axis=0).mean(axis=0)
        for b in BLOCKS for i in range(0, 64, b)])


def jack(a):
    err = []
    i = 1
    for b in BLOCKS:
        count = 64//b
        block = a[i:i+count]
        err.append(np.sqrt((count-1)/count*((block-block.mean(0))**2).sum(0)))
        i += count
    return np.max(err, axis=0)


def pairmap(f, width):
    bits = range(2)
    fk = [(0,0,*k) for k in product(bits,bits,range(16),range(width),bits,bits)]
    gk = [(*u,*k) for u in SITES for k in product(range(16),range(width),bits)]
    np.testing.assert_array_equal(f['F_keys'], fk)
    np.testing.assert_array_equal(f['G_keys'], gk)
    # First sum spin orderings on each outgoing and incoming bond.
    F = pool(f['F']).reshape(-1, 2, 2, 16, width, 2, 2).sum((2,6))
    G = pool(f['G']).reshape(-1, 3, 16, width, 2)

    def green(a, b, s):
        # a is the left endpoint, b the offset relative to the right anchor.
        # Translate each unmeasured one-body term to the available origin.
        if tuple(a) not in SITES:
            b = b-a
            a = (0, 0)
        return np.roll(G[:, SITES.index(tuple(a)), :, :, s], -b, axis=(1,2))

    value = np.zeros((len(F), 16, width))
    directions = [np.array(t) for t in [(1,0),(-1,0),(0,1),(0,-1)]]
    origin = np.zeros(2, dtype=int)
    for u, v in product(directions, repeat=2):
        a, b = int(u[1]!=0), int(v[1]!=0)
        # At displacement r, the two lower ends are min(u,0) and r+min(v,0).
        shift = np.minimum(u,0)-np.minimum(v,0)
        raw = np.roll(F[:,a,:,:,b], shift, axis=(1,2))
        normal = sum(green(i,j,0)*green(u-i,v-j,1)
                     for i,j in product((origin,u), (origin,v)))
        value += (raw-normal)*(1 if a == b else -1)/32
    return value


def masks(nx,ny):
    x,y = np.indices((nx,ny))
    x = abs((x+nx//2)%nx-nx//2)
    y = abs((y+ny//2)%ny-ny//2)
    far = 16*(x*x+y*y) >= nx*nx+ny*ny
    return [far,far&(y>x),far&(x>y),far&(x==0),far&(y==0)]


def check(chen,chi):
    maps = {}
    for L, fig in [(16,15),(32,18)]:
        key = f'figS{fig}_real_space_corr_tp0_{L}x{L}_nngpeps'
        maps[L] = read(chen/'data/supplement/real_space_corr'/key/'maps.npz', L)
        m = masks(L,L)
        np.testing.assert_equal([a.sum() for a in m],
                                {16:[159,71,71,5,5],32:[623,295,295,9,9]}[L])
        val = [maps[L]['Cp'][a].mean()*1e6 for a in m]
        envelope = sum(maps[L]['Cp_err'][a].mean() for a in m[1:3])*1e6
        print('map', L, 'pooled/wedges/axes', np.round(val,6), 'envelope', envelope)
        if L == 32:
            np.testing.assert_allclose([*val,envelope],
                [18.89,19.98,15.56,-9.96,39.44,46.30],atol=.005,rtol=0)
    targets = {(16,4):[136.54,19.61,42.22,47.83,155.35,282.04],
               (16,3):[123.26,12.66,-53.55,22.82,-118.60,67.83],
               (4,4):[843.33,41.42], (4,3):[818.30,32.62]}
    for (ny,nv), ref in targets.items():
        f = read(chi/'measurements'/f'proj16x{ny}-t0-nv{nv}'/'series.npz',(ny,nv))
        p = pairmap(f, ny)
        if (ny,nv)==(16,4):
            sym = (p+np.roll(p[:,::-1,::-1],(1,1),axis=(1,2)))/2
            np.testing.assert_allclose(sym[0], maps[16]['Cp'], atol=1e-15, rtol=0)
            np.testing.assert_allclose(jack(sym), maps[16]['Cp_err'], atol=1e-15, rtol=0)
        m = masks(16,ny)
        if ny==4:
            np.testing.assert_equal([a.sum() for a in m], [34,0,34,0,7])
        avg = [p[:,a].mean(1) for a in m if a.any()]
        stats = [avg[0]]
        if ny==16:
            stats.extend([avg[1]-avg[2], avg[3]-avg[4]])
        actual = [x*1e6 for a in stats for x in (a[0],jack(a))]
        print('width',ny,'Nv',nv,'means and jackknife errors',np.round(actual,6))
        np.testing.assert_allclose(actual, ref, atol=.005, rtol=0)
    print('PASS: directional estimates in units of 1e-6.')


if __name__ == '__main__':
    check(Path(sys.argv[1]),Path(sys.argv[2]))
