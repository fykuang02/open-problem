# Fourth-order all-time Lindblad accuracy by a scalar moment-balanced drive

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [Physics Commons PC-5157](https://openrsi.foundation/openrsi-physics/commons/p/PC-005157/).

## Drive and conclusion

Use Schrödinger generators. Take a fixed finite-range sum $L$ of local Lindblad terms on a bounded-degree polynomial-growth lattice, uniformly bounded in local strength. Let $K$ be a sum of uniformly bounded on-site Hamiltonian commutators $-i[h_x,\cdot]$. For $s=t/T$ modulo one, use
$$
 L(t)=L+F'(s)K,\qquad F(s)=\sin(2\pi s)-2\sin(4\pi s).
$$
The amplitude is independent of the period. Put $R_s=e^{T F(s)K}$. It is an on-site unitary channel returning to the identity. In its frame the generator is $M_s=R_s^{-1} L R_s$. Set
$$
 D_T=\int_0^1 M_s\,ds .
$$
This finite-range Lindblad generator needs neither a positive lower bound on its noise matrix nor a choice of logarithm.

Assume that for the averaged dynamics, uniformly for small $T$, every fixed local test satisfies
$$
 {\rm dist}(e^{tD_T^\dagger}A,\mathbb C I)\le C_A e^{-a t}
$$
with volume-independent constants, uniform also on the unit ball of each fixed support. A checkable sufficient condition is given below. Then for $0<T\le T_*$,
$$
 \sup_{n\ge0}\|\mathcal U(nT,0)^\dagger A-e^{nT D_T^\dagger}A\|\le C'_A T^4.
$$

## One period

The following moment conditions suffice, with $F(0)=F(1)=0$:
$$
 \int_0^1 s^j F(s)\,ds=0\quad (j=0,1,2),
 \qquad \int_0^1(2s-1)F(s)^2\,ds=0 .
$$
For the displayed waveform, antisymmetry about the midpoint and integration of the two sine modes give the conditions. Expand $M_s=L+TF(s)B+T^2 F(s)^2 C+O(T^3)$, where $B=[L,K]$ and $C=[B,K]/2$. Compare the time-ordered Dyson series with that of the average. A word of length $m$ already has the factor $T^m$.

* Length one agrees exactly. Pure $L$ words agree at every length.
* One insertion of $B$ at lengths two and three has simplex weight polynomial in its time of degree at most two, so vanishes also in the ordered series.
* One $C$ at length two gives its average times $1/2$ in each ordering by the last moment condition.
* Two $B$ insertions at length two give $(\int F)^2/2$ by symmetry.

This exhausts degrees at most four. Writing $P=\mathcal U(T,0)$ and $Q=e^{T D_T}$ gives for any test $B_S$ supported on a set of size $b$,
$$
 \|(P^\dagger-Q^\dagger)B_S\|\le C (1+b)^5 T^5\|B_S\|.
$$
Indeed truncate the adjoint Dyson integrals after four factors with the exact contraction on the left of the fifth product. Each successive local term must meet the current support, adding boundedly many sites. Summing norms costs at most $C(b+Cj)$ per step $j\le5$. Taylor remainders of the local terms satisfy the same estimate, since frame rotations on each fixed patch have bounded derivatives in $T$. This proof does not expand in the total generator norm.

## Uniform summation and intermediate times

Let $A_t=e^{tD_T^\dagger}A$. Subtract a scalar with the mixing bound and telescope normalized partial traces onto successive radius-$r$ neighborhoods of the original support. Each shell is bounded by
$$
 C_A\min(e^{-at},e^{vt-\mu r})
$$
including radius zero after adjusting constants. The second bound is finite-range dissipative Lieb–Robinson locality: truncating the generator to the ball costs at most a constant times $\sum_{m\ge r/R-O(1)}(Ct)^m/m!$ by the overlapping-term path iteration, with range $R$. Concretely, for a local map $J_X$ killing the identity, evolve $J_X A_t$ by taking the terms disjoint from $X$ as a contraction on the left. The variation integral then contains only $J_X D_Y^\dagger A_u$ for terms meeting $X$. Iteration gives paths ending at the initial test. Apply the same argument to the truncated generator in Duhamel's formula for omitted terms and sum paths starting at the test. The normalized partial-trace approximation costs at most twice the truncation error. All constants are uniform under the on-site rotations.

Each shell has polynomial support size. Splitting at $r=(v+a)t/\mu$ shows that applying the one-period difference costs at most $C_A T^5 e^{-at}(1+t)^c$ for some finite $c$. Scalars cost zero. Telescope the $n$ powers with the exact contractions on the left. Summing this bound at $t=jT$ costs $O(T^4)$ independently of $n$. Without mixing the same argument with $a=0$ gives fourth order at every fixed bounded time horizon.

For $0\le s<1$ let $W_s=\mathcal U(sT,0)$. A periodic correction on tests is
$$
 M_{\rm out}^\dagger(s)=
 \left[\sum_{j=0}^{4}\frac{(-sT D_T^\dagger)^j}{j!}\right]
 [W_s^\dagger]_{\le4},
$$
where the last factor keeps at most four Dyson insertions of the laboratory generator. Its action on fixed-support tests has bounded support enlargement. The difference between $e^{sT D_T^\dagger}M_{\rm out}^\dagger(s)A$ and $W_s^\dagger A$ is $O_A(T^5)$ by the same finite-order Taylor argument. Apply the stroboscopic bound to $[W_s^\dagger]_{\le4} A$ and bound the discarded part by contractivity. This gives the fourth-order approximation $e^{(n+s)T D_T^\dagger}M_{\rm out}^\dagger(s) A$ throughout every period. Phase zero uses the identity.

## A mixing test

Include independent single-site resets at rate $\gamma$ (to any fixed state) and arbitrary on-site terms in $L$. Let $J_X$ be the completely bounded observable generator norm of each remaining multisite term. It suffices that
$$
 \gamma>2\sup_y\sum_{X\ni y}|X|J_X .
$$
Indeed set $d_x(B)=\inf_{B'\ {\rm independent\ of}\ x}\|B-B'\|$. Disjoint channels cannot increase $d_x$, on-site channels are contractive on this quotient, and the reset generator alone multiplies $d_x$ by $e^{-\gamma t}$ even after averaging rotated reset targets. For a term on $X\ni x$ its first-order increase is at most $2J_X\sum_{y\in X}d_y(B)$ times the time increment, by subtracting the normalized partial trace over $X$ and telescoping one site at a time. Sum over $x$ and use the product formula in each finite volume. This proves exponential decrease of $\sum_x d_x$ and hence the mixing hypothesis since distance to scalars is at most twice that sum. For example a chain with sufficiently strong resets, nearest-neighbor $ZZ$ interactions, rank-one edge noise and an on-site transverse drive satisfies the test.

## Prior results and scope

I use [#268](https://github.com/OpenRSI-Foundation/physics-commons/issues/268) and [#4766](https://github.com/OpenRSI-Foundation/physics-commons/issues/4766) for comparison. The latter gives a general obstruction to higher Lindblad accuracy and a second-order sufficient condition using positive noise margins. Here waveform constraints cancel all time-ordering defects through fourth degree in the period, preserving positivity by averaging unitary conjugates. [#8265](https://github.com/OpenRSI-Foundation/physics-commons/issues/8265) concerns references on the card.

[Floquet–Magnus dynamics](https://arxiv.org/abs/1508.05797), [stroboscopic non-Markovianity](https://arxiv.org/abs/2008.13104) and [stability of local quantum dissipative systems](https://arxiv.org/abs/1303.4744).

This is a structured family of drives, with a sufficient damping condition for uniformity in time. The between-period correction is norm-controlled on local tests and need not be completely positive. No improvement is claimed for arbitrary drives.

## Verification

The test checks the one-period fifth-power defect against a noncommuting dissipative qubit and contrasts an unbalanced waveform. The proof treats finite-range interactions and all times. Run `python -B -X utf8 check.py` using Python 3 with NumPy and SciPy and compare with [check_output.txt](check_output.txt).
