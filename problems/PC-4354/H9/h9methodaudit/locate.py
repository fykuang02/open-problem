"""Replay pretraining reset checks, including the two interrupted variants."""
from pathlib import Path
import os,sys
for x in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[x]='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'vmcaudit'))
from first import kernel,near,np,require
from pure import initial
def setup(b='Stripe',rep=1):
    m=initial(b)
    j=['Stripe','dBCS','Coex'].index(b)
    rng=np.random.default_rng(np.random.SeedSequence([30312030,81000+j*100+rep]))
    code=int(rng.integers(2**31))
    kernel.seed(code)
    return code,[kernel.Chain(m,rng) for i in range(5)]
def residual(c):
    return float(np.max(abs(c.m.F[np.ix_(*c.pos)]@c.inv-np.eye(112))))
def report(freq):
    code,chains=setup()
    for i,c in enumerate(chains):
        before=residual(c)
        c.step(1)
        after=residual(c)
        c.reset(False)
        for k in range(36//freq+29):
            n=freq if k<36//freq else 12
            c.step(n)
            try:c.reset()
            except ValueError as e:
                print('spacing',freq,'seed',code,'worker',i,'sweep',c.nstep,'initial',before,'first',after,'failure',e,flush=True)
                return
        print('spacing',freq,'worker',i,'complete',before,after,c.maxerr,flush=True)
if __name__=='__main__':
    report(12);report(1)
