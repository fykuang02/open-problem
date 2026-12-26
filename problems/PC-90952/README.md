# PC-90952 · A squared-survival certificate for Brownian resetting

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090952/) · [Formulation and benchmark](https://github.com/OpenRSI-Foundation/physics-commons/issues/8525)

I prove $\rho\ge 1.636$ for all randomized plans in the question. This improves the proposer's stated $1.6299$ lower bound. It leaves a gap to the reported geometric benchmark, so does not decide equality. The argument uses two telescoping sums and a local inequality for the logarithmic derivative of survival. The finite scalar inequality in this proof has a reproducible integer certificate.

## Slots and the second telescoping sum

Condition on any deterministic seed. Write $y=\log(1/x^2)$ and $s_i=t_i e^y$. Put $z=1/(2\sqrt{s})$. The Brownian reflection principle and an integration give
$$
S(s)=\operatorname{erf}(z),\quad F=1-S,\qquad
C(s)=\int_0^s S(v)\,dv=s S(s)+\sqrt{s/\pi}e^{-z^2}-F(s)/2 .
$$
With $p_i=\prod_{j<i}S(s_j)$ the normalized mean time is $\sum_i p_i C(s_i)$, where $C$ includes stopping inside the successful slot. If this is finite after averaging over seeds, then almost surely eventual hitting has probability one, since the scheduled sum diverges. Hence both $\sum_i p_iF(s_i)$ and $\sum_i p_i^2 A(s_i)$ equal one, where $A=1-S^2$. The second identity is survival of **two independent searches under the same plan** until the earlier hit.

Primes denote log-scale derivatives. By the Gaussian integral with variable shifted by $z$, $F\le e^{-z^2}$. Also $S\le 2z/\sqrt\pi$. Thus $-2S'/S\ge F$, and
$$
 -2p_i'\ \ge\ p_i\sum_{j<i}F(s_j)\ \ge\ p_i(1-p_i).
$$

## Certificate and boundary terms

Take $R=1.636$, $\lambda=0.033$. Below I construct $0\le v(s)\le A(s)$ for which
$$
 U(s)=\int_0^s[C-(R+\lambda)F+\lambda v](u)\,\frac{du}{u}
 \ \ge\ 2\lambda v(s).
$$
Consequently, for $p=p_i$, $s=s_i$, almost everywhere,
$$
 p C-(R+\lambda)p F+\lambda p^2 A
 \ \ge\ p U'-\lambda p(1-p)v\ \ge\ (p U)'.
$$
Here $U/C$ is bounded above by some finite $M$. Indeed $A\le 2F$, the integral is $O(s)$ at zero and $O(\sqrt s)$ at infinity, and $C$ is asymptotic to $s$ and $2\sqrt{s/\pi}$ respectively.

Let $H(y)$ be normalized mean time averaged over seeds. We can suppose it is bounded for all sufficiently negative $y$, else the limsup is infinite. Integrate over $a<y<b$ in that range, discard the nonnegative upper boundary, sum and average. The initial charge is bounded by $M H(a)$, and the three nonnegative sums on the left have finite integrals by the bound on $H$ and telescoping. This gives
$$
 \int_a^b H(y)\,dy \ge R(b-a)-M H(a).
$$
Send $a$ to minus infinity at fixed $b$. This proves the bound with no periodicity, exchangeability, bounded-gap or seed restrictions.

## Finite verification

Here are the construction and rounding details of [check.py](check.py). All arithmetic in the program is on integers. A stored physical quantity is in units $1/Q$, $Q=10^{32}$, except where explicitly scaled for printing.

* Below $s_0=\lceil Q/36\rceil/Q$ set $v=0$. Up to $1/36$, $F\le e^{-1/(4s)}\le 36s/8000$ by monotonicity of $w e^{-w}$ for $w\ge9$ and $e^9>8000$. Hence the integrand is positive there, and $C\ge s(1-1/8000)$ while $\int_0^{1/36}F\,ds/s\le 1/72000$ by the substitution $w=1/(4s)$. Even allowing $2/Q$ loss in the endpoint rounding gives $U(s_0)\ge1/36-1/25000$. Positivity persists over the rounding interval by $e^{-1/(4s)}<1/7900$ there.
* At a cell $[s,b]$ let $U_0$ be the lower enclosure at its left, $h_- \le \log(b/s)\le h_+$ from $(b-s)/b,(b-s)/s$. Form $m=U_0-h_+(R+\lambda)F(b)$ rounded downward. Use constant $v$ equal to the smaller of lower enclosures of $A(s)$ and $m/(2\lambda)$. Then $U\ge m$ on the cell. Propagate the lower endpoint by adding $h_-[C(s)+\lambda v]-h_+(R+\lambda)F(b)$ with outward rounding. Monotonicity of $C,F,A$ justifies every enclosure. Set $v=0$ at breakpoints and past the final cell where $C>R+\lambda$. The run checks 107509 cells and all $m$ exceed $0.00048$.
* In `vals`, $u$ encloses $z^2$ from below, $0\le z^2\le9$. The exponential and $\sqrt\pi\,\operatorname{erf}(z)/(2z)$ are evaluated by truncating $\sum_{j\ge0}(-z^2)^j/j!$ and the same series with each term divided by $2j+1$ at degree 70. Each alternating remainder is at most $9^{71}/71!<10^{-33}$. For the rounded argument, the total recurrence rounding error in the sum is at most $71e^9/Q$ since each unit error propagates by factors bounded by $9^k/k!$. The argument displacement contributes at most $e^9/Q$ by absolute differentiation. Divisions by $2j+1$ add at most $71/Q$. Integer square roots incur less than $1/Q$ in physical units. Machin's identity and 30-term alternating arctangent sums bound the scaled value of $\pi$ to within 1000 units. The stored $K/Q$ for $1/\sqrt{\pi}$ is checked to within $10^{-25}$ by squaring the positive endpoints. On $s<7$, $z\le3$ these errors in $S,C$ are below $10^{-16}$ after multiplication, the padding used in the return values.

The motivating comparison with a single telescoping sum is described in the original [problem thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/8525). The physical setting differs from a prescribed inverse-time restart rate in [Robust random search with scale-free stochastic resetting](https://arxiv.org/abs/1812.11577). No published lower bound or finite-list reduction is assumed.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
