# PC-13931 · A collision-rate consistency test for logarithmic spin transport

**Conditional kinetic results.** For the [low-temperature question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013931/) I distinguish a rate fitted to the loss of current from an actual arrival rate of comparable solitons times their probability of destroying the carrier. This distinction matters at the widths that decide whether the diffusion coefficient saturates. I derive an explicit window criterion in the former model and a quantitative obstruction to ordinary diffusion in the latter, even when collisions change width.

The inputs are the size weights, screening and proposed scattering channels in [McRoberts and Moessner, Eqs. 3, 7 and discussion preceding Eq. 12](https://arxiv.org/pdf/2402.18662), motivated by [soliton observations](https://arxiv.org/abs/2207.08866). [McCarthy, Gopalakrishnan and Vasseur](https://arxiv.org/pdf/2402.18661) also discuss successive crossovers. None of the following establishes the validity of a closed soliton generator for the Hamiltonian Heisenberg chain.

## 1. A criterion with direct observables

Take the effective current kernel
$$
 C(t)=\kappa\int_{s_0}^\infty s^{-3}
 e^{-t(a/s^3+b/s^2+c/s)}\,ds,\qquad
 D(t)=\int_0^t C(r)\,dr ,
$$
with $a,b,\kappa>0$, $c\ge0$. A static susceptibility factor is absorbed into $\kappa$. All parameters can depend on temperature. The observable $tC(t)$ is the slope of $D$ against $\log t$, so unknown early-time additive constants in $D$ drop out. An integrated version uses $[D(qt)-D(t)]/\log q$ at any fixed $q>1$ and requires no time derivative.

Set
$$
 T_0=s_0^2/b,\qquad T_1=a^2/b^3,\qquad T_2=b/c^2
$$
with infinity at $c=0$. Substitution $u=\sqrt{bt}/s$ gives
$$
 \frac{2bt C(t)}{\kappa}
 =\int_0^{\sqrt{t/T_0}}2u\exp(-u^2-\sqrt{T_1/t}\,u^3-\sqrt{t/T_2}\,u)\,du .
$$
The deficit from unity is nonnegative and at most
$$
 e^{-t/T_0}+\frac{3\sqrt\pi}{4}\sqrt{T_1/t}
             +\frac{\sqrt\pi}{2}\sqrt{t/T_2}.                  \tag{1}
$$
Use $1-e^{-v}\le v$ and the Gaussian moments. Conversely, if any one of the three ratios $T_0/t,T_1/t,t/T_2$ is bounded below by a positive number, the deficit is bounded below by a positive number. For the cutoff this follows by dropping the other terms, and for each rate by integrating the loss over $1<u<2$ after extending the cutoff to infinity. Thus as temperature decreases there is a diverging multiplicative interval with uniform asymptotically exact logarithmic slope **if and only if**
$$
 T_2/\max(T_0,T_1)\longrightarrow\infty.                      \tag{2}
$$
Here the interval is measured in time ratios, and one also needs $T_2\to\infty$ if all times in it are to diverge. One can shrink the admissible region at each end by a factor going to infinity arbitrarily slowly. Bound (1) integrates directly between the measurement endpoints. With $T_0\ll T_1$ the available log-width before trimming is $2\log[b^2/(ac)]$. If $a,b,c$ scale as powers $T^{p_a},T^{p_b},T^{p_c}$ of physical temperature, separation in this case requires $p_a+p_c>2p_b$. A Goldstone **upper bound** on $b$ does not establish this.

## 2. Why a bounded loss per encounter changes the conclusion

Suppose the conditional density of partners of width $s'$ in $[s/2,2s]$ is at most $K s'^{-3}$ and their relative speed at most $V/s$, with a bounded geometric crossing factor. The arrival rate is at most $A/s^3$ for some $A$. Thus $c/s$ cannot describe a rate of complete losses per arrival at widths $s>\sqrt{A/c}$. In particular, the widths dominating the nominal end of the logarithmic window, $s\asymp b/c$, exceed this scale by a factor of order $b/\sqrt{Ac}$. When $A/a$ stays bounded and (2) holds, the proposed final crossover lies **outside** the range of the single-collision interpretation. This does not bound a fitted decay rate arising from coherent evolution, secular effects, strong spatial bunching, or a different density of partners.

Here is a version allowing nonlocal redistribution of width. For fixed temperature use the Hilbert space with measure $\kappa s^{-3}ds$ on $[s_0,\infty)$ and unit current source $\mathbf1$. Let $L$ be a nonnegative self-adjoint decay operator with
$$
 0\le L\le b s^{-2}+A s^{-3} .
$$
The upper bound is a quadratic-form statement. It includes reversible jumps with total rate $\le A_1 s^{-3}$ plus killing $\le A_2s^{-3}$ and small-excitation relaxation bounded by $b s^{-2}$, taking $A=2A_1+A_2$. Indeed the jump form uses half the integrated squared difference, bounded by the sum of squares of the two values. Reversibility controls the incoming term. Define $C(t)=\langle\mathbf1,e^{-tL}\mathbf1\rangle$. Resolvent order yields
$$
 \int_0^\infty e^{-zt}C(t)\,dt\ \ge\
 \kappa\int_{s_0}^\infty\frac{ds}{zs^3+bs+A}
 =\frac{\kappa}{2b}\log(1/z)+O(1)\quad(z\downarrow0).
$$
The bounded difference after dropping $A$ is at most $\kappa A/(b^2s_0)$. Since $C$ is nonnegative this precludes finite $D(\infty)$. No operator monotonicity of exponentials is asserted.

## 3. Actual logarithmic slope for a noncommuting collision operator

Assume now $L=b s^{-2}+K$ with $0\le K\le A s^{-3}$. Put $\tau=bt/s_0^2$, $g=A/(bs_0)$. Uniformly in the choice of $K$,
$$
 \left|\frac{bt}{\kappa}C(t)-\frac{1-e^{-\tau}}2\right|
 \le C_*\left(g\tau^{-1/4}+g^2\tau^{-1/2}\right).            \tag{3}
$$
In particular at fixed positive $b$ the logarithmic slope is exact asymptotically, with $D(t)=\kappa\log t/(2b)+O(1)$. In a joint limit $\tau\to\infty$, $\tau/g^4\to\infty$ suffices. This condition is sufficient only.

To prove (3) rescale $u=s/s_0\ge1$ and work in $u^{-3}du$. In units of $b/s_0^2$ the generator is $M+E W E$, where $M=u^{-2}$, $E=u^{-3/2}$, $0\le W\le gI$. The latter representation follows by defining the form of $W$ first on the dense range of $E$. For $|\arg z|\le3\pi/4$ write $R=(z+M)^{-1}$, $v=R\mathbf1$, $w=(z+M+EWE)^{-1}\mathbf1$. Direct integration and maximization give
$$
 \|v\|\lesssim |z|^{-1/2},\quad \|Ev\|\lesssim1,\quad
 \|RE\|\lesssim |z|^{-1/4}.
$$
For example the second squared norm is bounded by a constant times $\int_1^\infty u^{-2}\,du$. The identity
$$
 w-v=-RE W^{1/2}(I+W^{1/2} E R E W^{1/2})^{-1}W^{1/2} Ev
$$
gives $\|w-v\|\lesssim g|z|^{-1/4}$. The inverse has bounded norm because rotating its denominator by $e^{i\arg z/2}$ puts its real part above $\cos(3\pi/8)I$.

For $F(z)=\langle\mathbf1,w-v\rangle$, the resolvent derivative identity, pairing the vectors at $z$ and $\bar z$, gives
$$
 |F'(z)|\lesssim g |z|^{-3/4}+g^2|z|^{-1/2}.
$$
Cauchy estimates on circles of radius $|z|/4$ give $|F''(z)|\lesssim g |z|^{-7/4}+g^2|z|^{-3/2}$ in the right half-plane. This is integrable on the line $\operatorname{Re}z=1/\tau$. Fourier inversion of $F''$ there bounds $\tau^2$ times the difference of the two dimensionless correlation functions by $C(g\tau^{3/4}+g^2\tau^{1/2})$. For $M$ alone the correlation equals $(1-e^{-\tau})/(2\tau)$. Restoring units proves (3).

**Experimental distinction.** A width-resolved lifetime estimate must be accompanied by the number of independent encounters per time. Diverging loss per counted encounter would invalidate the capped model. Conversely a persistent terminal diffusion constant would force at least one hypothesis of Section 2 to fail, including the assumed unbounded range of sizes and nonvanishing current weight. No temperature law for the microscopic bath follows without these measurements or an independent derivation.

Run `python -B -I -X utf8 check.py`. The [check](check.py) compares the effective kernel with the deficit bound and a width-mixing operator with the resolvent calculation. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
