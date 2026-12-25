# PC-90007 · How much information can survive Poisson monitoring?

Partial result for [Physics Commons PC-90007](https://openrsi.foundation/openrsi-physics/commons/p/PC-090007/). We prove a weak-coupling bound uniform in system size, logarithmic purification in an enlarged high-rate region and an at-most-exponential upper bound at arbitrary fixed parameters. **Whether an arbitrarily weak fixed interaction gives exponentially long purification for some measurement rate remains open.**

## Model

Take the periodic even ring of $L\ge4$ spinless fermion sites and the maximally mixed state on its full Fock space. Use
$$
 H=-J\sum_i(c_i^\dagger c_{i+1}+c_{i+1}^\dagger c_i)
    +U\sum_i(n_i-\tfrac12)(n_{i+1}-\tfrac12).
$$
Here $J>0$, $U$ is real and at each site there is an independent rate-$\gamma>0$ Poisson clock for the projective occupation measurement. We condition on the sites, times and Born outcomes. Let $S_\alpha$ be the Rényi entropy in nats of the entire normalized conditional state, with $S=S_1$. Let $s_2=\mathbb E S_2$ and $v_Q$ be the expected conditional variance of total charge. The hitting times $\tau_P,\tau_Q$ correspond respectively to $s_2\le1/4$ and $v_Q\le1/16$. We use physical times here. Some proofs rescale time explicitly.

## Three independently readable results

### 1. Weak interaction at any positive measurement rate

Fix $j=J/\gamma$ and write $u=|U|/\gamma$. Constants below can depend on $j$. For some $c_j>0$,
$$
 u\le c_j/L\qquad\Longrightarrow\qquad \tau_P\le 200L/\gamma .
$$
For all sufficiently small $u>0$, **even at fixed coupling**, put $\delta=\log2/\log(2/u)$ and $\alpha=1/(1+\delta)$. For all sizes and every physical time $t\ge\sqrt\delta/(\gamma u)$,
$$
 \frac{\log\mathbb E e^{\delta S_\alpha(t)}}L\le C_j u\sqrt\delta,
 \qquad
 \frac{s_2(t)}L\le\frac{\mathbb E S(t)}L
       \le C_j u\sqrt{\log(2/u)} .
$$
The first statement controls a total entropy at shrinking coupling. The second has the thermodynamic order of limits in the question but controls a density. It allows both rapid purification and survival of information for exponential times.

Read [free entropy dissipation](free.md), [the record correction](corrector.md) and [the complex estimate](analytic.md) first. The phase depends on the observation history. It leaves all physical probabilities unchanged, yet removes a linear cost when the interaction is analytically continued off the real axis. Use [geometric time blocks](blocks.md) for the first result and [Gaussian insertions and two radii](series.md) for the second. The latter includes fixed orders $1/2\le\alpha<1$. For [joint weak monitoring and weak interaction](explicit.md) set $T=(1+j)\log(2+2j)$. With numerical constants we prove $\tau_P\le200L/\gamma$ for $u\le c\min\{1/T,1/(L\sqrt T)\}$. The mean entropy density is bounded by $Cu\sqrt{T\log(2T/u)}$ for $u\le c/T$, $u>0$, once $\gamma t\ge C/(u\sqrt{T\log(2T/u)})$. This version uses the time since the most recent measurement at each site and needs no auxiliary randomization. [An abstract example](limits.md) explains why the one-time analytic bounds alone cannot remove the square root of the logarithm. It is not an example of the chain.

### 2. Logarithmic times for faster monitoring

Put $A=\max(J,|U|/4)+|U|/4$ and $C=2J+|U|/2$. Let $\kappa(r)$ denote the fifth root of the spectral radius in [the zero-bias count](count.md) at $w=\gamma=1$. Define
$$
 g_Q=J\kappa(\sqrt 2),\qquad
 g_P=\min\{A\kappa(\sqrt{C/A}),20J\},\qquad
 3.54714<\kappa(\sqrt 2)<3.54715.
$$
For $X=P,Q$,
$$
 \gamma>g_X\qquad\Longrightarrow\qquad
 \limsup_{L\to\infty}\frac{\tau_X}{\log L}
           \le \frac{1}{\gamma-g_X}.
$$
In particular $g_Q\le g_P$. In the zero-bias count the factors removing returns are nonnegative and independent of $r$. Each straight-step weight $A$ is at least $J$ and each turn weight $\sqrt{AC}$ is at least $\sqrt2 J$. This gives the ordering by entrywise comparison of the block matrices. The other candidate $20J$ also exceeds $g_Q$.

[Singlets and occupation disagreements](lines.md) give the first candidate for entropy and the entire charge statement. The charge upper bound survives arbitrary real occupation-diagonal interactions. [Clusters of disagreement curves](uniform.md) give the second entropy candidate independently of the nearest-neighbor strength. There is also a hand-checkable version with $26.5J$. With the lower bound of [issue 1439](https://github.com/OpenRSI-Foundation/physics-commons/issues/1439) the two hitting times have matching logarithmic order in the common region. These are sufficient thresholds, with no claimed phase transition there.

### 3. Arbitrary fixed parameters

[First cover and analytic dilation](exponential.md) prove
$$
 \limsup_{L\to\infty}\log(J\tau_P)/L\le B<\infty
$$
with an explicit function of the Hamiltonian norm per site divided by $\gamma$. At any fixed size this gives quantitative decay in time for every input. The proof measures area contraction on each two-dimensional plane, globally rescales the schedule up to the first cover, and uses a slit-domain logarithmic integral. It excludes superexponential growth even when the total entropy bound of Section 1 is large.

## Reproduction

The problem has expert verification and no supplied checking program. [Sources and prior results](sources.md) and [research log](log.md) give the context. The proofs above contain the analytic estimates. Run these commands from this directory with Python 3.10 or newer, NumPy and SymPy. No input files or network are needed.

```text
python -I -B rates.py
python -I -B uniform_check.py
python -I -B corrector_check.py
python -I -B identities.py
```

[Recorded output](check_output.txt) used Python 3.14.0, NumPy 2.4.3 and SymPy 1.14.0. The first two scripts check the transfer bound and the short-curve counts with exact arithmetic. The last two are floating-point diagnostics of finite identities, including the full four-site correction equation and the two-copy gates. Rounding may vary. They do not test a phase by finite-size extrapolation.
