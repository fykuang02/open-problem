"""Replay only the preliminary sweep and test exact post-sweep minor support."""
from pathlib import Path
import hashlib, csv, io, sys, math

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root))
from decisions import starts, prepare, np, require
from unmixed import make, V, K, P, BIN, detcheck

table_digest = 'e6f8dd89b900bac4c32d4892820b5a49614b046445ec46e482ec4a0529590446'

def main():
    text = (root/'first_sweeps.csv').read_text(encoding='ascii')
    require(hashlib.sha256(text.encode('ascii')).hexdigest() == table_digest, 'CSV digest')
    records = list(csv.DictReader(io.StringIO(text)))
    rows = {(int(r['rep']),r['tag'],int(r['index'])): r for r in records}
    require(len(rows) == len(records) == 480, 'coverage')
    require(V == 256 and K == 112 and P == 1000003 and BIN == 2**224, 'constants')
    require(all(P % j for j in range(2, math.isqrt(P)+1)), 'prime')
    tables = {}
    codes = set()
    total = flagged = main_flagged = discordant = main_discordant = tests = 0
    product = 1
    print('Binary64 pair tables. Scale 2^224. Modulus', P)
    print('Run, endpoint, product of 16 signed residues, SHA256 of replayed slots, residues by index')
    for rep, _, tag, family, m in starts():
        level,b = tag.split('_')
        if b not in tables:
            # make verifies the model Git blob, reconstructs F in binary64,
            # compares to initial(b).F and clears every denominator exactly.
            _, integers = make('L1_'+b)
            require(len(integers) == V*V, 'matrix size')
            residues = np.array([z % P for z in integers], dtype=np.int64).reshape(V,V)
            tables[b] = m.F.copy(),residues
        F,A = tables[b]
        require(np.array_equal(F,m.F), 'changed pairing table')
        h = hashlib.sha256()
        dets = []
        for i in range(16):
            key = rep,tag,i
            row = rows.pop(key)
            c,_,_,code = prepare(m,family,i)
            require(code == int(row['seed']) and code not in codes, ('seed',key))
            codes.add(code)
            c.step(1)
            pos = c.pos.copy()
            require(c.nstep == 1 and pos.shape == (2,K), ('count',key))
            require(pos.min() >= 0 and pos.max() < V and
                    all(len(set(x)) == K for x in pos), ('slots',key))
            resid = np.max(abs(F[np.ix_(*pos)]@c.inv-np.eye(K)))
            require(resid == float(row['pre_reset']), ('replay residual',key,resid))
            c.reset(False)
            require(c.nstep == 1 and np.array_equal(pos,c.pos), ('reset',key))
            h.update(pos.astype('uint8').tobytes(order='C'))
            d = detcheck(A,*pos)
            require(0 < d < P, ('minor',key))
            dets.append(d)
            tests += int(row['tests'])
            wrong = int(row['wrong'])
            discordant += wrong
            flagged += int(wrong > 0)
            if level in ('Uniform','Release'):
                main_discordant += wrong
                main_flagged += int(wrong > 0)
            total += 1
        z = math.prod(dets) % P
        require(z > 0, 'product')
        product = product*z % P
        print(rep,tag,z,h.hexdigest(),*dets,flush=True)
    require(not rows and total == len(codes) == 480 and product, 'all starts')
    print('Nonzero 112-by-112 minors',total,'combined product mod P',product)
    print('From CSV only: comparisons',tests,'different decisions',discordant,
          'flagged chains',flagged,'Uniform/Release differences',main_discordant,
          'Uniform/Release flagged chains',main_flagged)

if __name__ == '__main__':
    main()
