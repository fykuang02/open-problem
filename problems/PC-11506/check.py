"""Single-thread ARW2 trajectories with the specified deterministic clock."""
import os
for env in ("NUMBA_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[env] = "1"
import numpy as np
from numba import njit


@njit
def sample(length, runs, block, seed):
    np.random.seed(seed)
    a = np.zeros((runs, 111), dtype=np.int32)
    modes = np.zeros((runs, 5), dtype=np.complex128)
    # Probe one-step expected increments in [0.30, 0.80].
    drift = np.zeros(runs)
    wake = np.zeros(runs, dtype=np.int64)
    sleeps = np.zeros(runs, dtype=np.int64)
    circle = np.exp(2j*np.pi*np.arange(length)/length)
    for i in range(runs):
        n = length//2
        loc = np.empty(n, dtype=np.int32)
        occ = np.zeros(length, dtype=np.int32)
        for j in range(n):
            x = 2*j if block == 0 else (2*j//block)*block + np.random.randint(block)
            loc[j] = x
            occ[x] += 1
        # -1 indicates one sleeping particle. The live list is loc[:n].
        t = 0.
        b = 0
        while b <= 110 and n:
            stop = t+1./n
            while b <= 110 and b*length/100 < stop:
                a[i,b] = n
                if 30 <= b <= 70 and b%10 == 0:
                    z = 0j
                    for j in range(n):
                        z += circle[loc[j]]
                    modes[i,(b-30)//10] = z/n
                b += 1
            if b > 110:
                break
            j = np.random.randint(n)
            x = loc[j]
            y = (x+1) % length
            single = occ[x] == 1
            record = b > 30 and b <= 80
            if record:
                drift[i] += ((1.-.5*single)*(occ[y] == -1)-.5*single)
            if single and np.random.randint(2) == 0:
                n -= 1
                loc[j] = loc[n]
                occ[x] = -1
                if record:
                    sleeps[i] += 1
            else:
                occ[x] -= 1
                loc[j] = y
                if occ[y] == -1:
                    occ[y] = 2
                    loc[n] = y
                    n += 1
                    if record:
                        wake[i] += 1
                else:
                    occ[y] += 1
            t = stop
        assert a[i,80]-a[i,30] == wake[i]-sleeps[i]
        assert np.sum(np.abs(occ)) == length//2
    return a, modes, drift, wake, sleeps


def report(length, runs, block):
    counts, z, drift, wakes, sleeps = sample(length, runs, block, 19323+block+length*23)
    a = counts/np.sqrt(length)
    alive = counts > 0
    keep = alive[:,110]
    survival = alive.mean(axis=0)
    uncond = a.mean(axis=0)
    cond = uncond/survival
    panel = a[keep].mean(axis=0)
    assert np.max(np.abs(uncond-cond*survival)) < 1e-10
    print(f"L={length} runs={runs} block={block} panel={sum(keep)}")
    indices = [30, 60, 70, 75, 80, 85, 90, 100, 110]
    for name, val in zip(("survival", "all", "live", "panel"), (survival, uncond, cond, panel)):
        print(f"  {name:8}", " ".join(f"{val[k]:.4f}" for k in indices))
    def contrast(name, x):
        print(f"  {name}: {x.mean():.4f} (SE {x.std(ddof=1)/np.sqrt(len(x)):.4f})")
    peak = np.argmax(cond[60:91])+60
    all_peak = np.argmax(uncond[60:91])+60
    print(f"  grid max in [.60,.90] live={peak/100:.2f} all={all_peak/100:.2f}")
    print(f"  growth decomposition: net={(uncond[80]-uncond[30])/survival[80]:.4f}"
          f" selection={cond[30]*(survival[30]/survival[80]-1):.4f}")
    contrast("all growth", a[:,80]-a[:,30])
    contrast("fixed-panel growth", a[keep,80]-a[keep,30])
    contrast("fixed-panel local contrast", a[keep,80]-(a[keep,75]+a[keep,85])/2)
    contrast("expected drift", drift/np.sqrt(length))
    contrast("martingale residual", (wakes-sleeps-drift)/np.sqrt(length))
    z = z[keep]
    phase = (z[:,1:]*z[:,:-1].conj()).mean(axis=1)
    speed = np.angle(phase.mean())/(.2*np.pi)
    se = np.std((phase/phase.mean()).imag, ddof=1)/np.sqrt(len(z))/(.2*np.pi)
    print(f"  mean |mode|={np.abs(z).mean():.4f}, phase speed={speed:.4f} (SE {se:.4f})"
          f", period/L={1/speed:.4f}", flush=True)


for L, trials in [(256, 16384), (1024, 8192), (4096, 3072)]:
    for b in ([0,L] if L == 256 else [0,L,32]):
        report(L, trials, b)
