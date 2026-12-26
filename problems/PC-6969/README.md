# PC-6969 · A bounded Bohr multiplicity rules out passive storage on the inverse-volume timescale

[Benchmark](https://openrsi.foundation/openrsi-physics/commons/p/PC-006969/) · [Earlier bath-timescale challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/4749)

**Partial no-go theorem.** Use the specified fully secular Davies dynamics with complete local channels and fixed positive rates. Suppose the Hamiltonian on $n$ spins of dimension $d$ has simple spectrum and every nonzero ordered energy difference occurs at most $r$ times. For bounded $r$, at fixed $T>0$ the time to lose entanglement fidelity $3/4$ is at most $C/n$ for **any** one-qubit encoding and recovery, even if the diagonal population process is extremely slow. There is no minimum-spacing hypothesis. This conclusion is about exact secularization, with no uniform weak-coupling approximation asserted.

The issue is distinct from rescaling a bath as in the challenge. [On quantum to classical comparison for Davies generators](https://arxiv.org/abs/2510.07267) studies spectral gaps and arithmetic progressions. Here we bound a recovered channel directly, without requiring rapid classical mixing. In particular the first nonzero-frequency record will compress even an exponentially spread input into at most $r$ energy levels. This argument does not cover degenerate codes or large multiplicities such as those possible in [local memory proposals](https://arxiv.org/abs/2611.21749).

## Escape from a short list

Write $H=\sum h_X$, $J=\max_i\sum_{X\ni i}\|h_X\|$, and normalize the local basis by $\operatorname{Tr}(S_a S_b)=d\delta_{ab}$ as for Pauli matrices. Any different fixed common normalization just multiplies the rates by a constant. Take $s=r+1$ and $n\ge2s$. For any energy eigenvector $u$ and a list of at most $r$ eigenvectors containing it, with projector $P$, we have
$$
 \sum_{i,a}\|(1-P) S_{ia}u\|^2\ge n c,\qquad c=d^{1-s}/(2s). \tag{1}
$$
Indeed take any disjoint group of $s$ sites. In a product basis on this group choose a most probable word $z$, of probability $p\ge d^{-s}$. Form $s$ local matrix units $M_i=|y_i\rangle\langle z_i|$ where $y_i\ne z_i$. Project each $M_i u$ onto the subspace of group words differing from $z$ at precisely one site, tensored with the full exterior. These projected vectors are orthogonal with squared norm $p$. Thus the original column Gram matrix dominates $p I_s$. Removing rank $r$ leaves a sum of squared norms at least $p$, by restricting column coefficients to the kernel of the projected matrix $[P M_i u]_i$. Since $M_i$ is traceless its squared coefficient norm in the local basis is $1/d$. Cauchy–Schwarz and at least $n/(2s)$ groups give (1).

For a fixed normalized basis without mutual orthogonality replace $c$ by $\lambda c$, with $\lambda>0$ the minimum eigenvalue of its Gram matrix for the normalized trace inner product. Indeed the squared expansion norm of a matrix unit is then at most $1/(d\lambda)$. The bound $\|S_a\|\le\sqrt d$ used next remains valid.

The energy-weighted squared amplitudes obey
$$
 \sum_{i,a,v}(E_u-E_v)^2|\langle v|S_{ia}|u\rangle|^2
 =\sum_{i,a}\|[H,S_{ia}]u\|^2\le n K,\quad K=4d(d^2-1)J^2 .
$$
Choose $W=1+\sqrt{2K/c}$ in fixed energy units. The part beyond $W$ costs at most $nc/2$ in (1). Hence the total rate from $u$ out of the list is at least
$$
 n\eta,\qquad \eta=\tfrac12 c\min_{|\omega|\le W}h_T(\omega)>0 . \tag{2}
$$
The benchmark rate is continuous and positive on this fixed interval. This step prevents hiding the coupling strength at frequencies far beyond the bath cutoff.

## Coherence loss per unit time

Write $W_{vu}$ for the summed rate for $u\to v$, $v\ne u$, and $R_u=\sum_{v\ne u}W_{vu}$. In a block of fixed nonzero energy difference $\delta$, the column labeled by $|u\rangle\langle u'|$ has real diagonal part at most $-(R_u+R_{u'})/2$. Zero-frequency Hermitian diagonal jumps add nonpositive dephasing and commuting shifts only change phases. A different row $|v\rangle\langle v'|$ has coefficient of modulus at most $\sqrt{W_{vu}W_{v'u'}}$, by Cauchy–Schwarz over the shared emitted frequency and local channels. Both indices change since the spectrum is simple.

For fixed $\delta$ all first indices are distinct, as are all second indices. Each of the two lists contains at most $r$ states. By (2) and the arithmetic-geometric mean inequality the absolute off-diagonal column sum is at most $(R_u+R_{u'})/2-n\eta$. Therefore if $X_{uu'}$ are operator blocks on an untouched reference, then
$$
 \sum_{u\ne u'}\|X_{uu'}(t)\|_1
 \le e^{-n\eta t}\sum_{u\ne u'}\|X_{uu'}(0)\|_1 . \tag{3}
$$
Indeed, the Euler step $I+dt\,\mathcal L$ on each block has diagonal modulus $1+dt\operatorname{Re}\mathcal L_{jj}+O(dt^2)$ in column $j$. Summing the triangle bounds gives the upper right derivative inequality. Populations never create coherences.

## Getting rid of the input dimension

Start with half a Bell pair encoded by any channel. Evolve for time $t$, resolving the Davies jumps by frequency, site and channel. The total probability of seeing no nonzero-frequency jump is at most $e^{-n\eta t}$ by (2) for singleton lists. Equivalently the surviving populations satisfy a killed diagonal equation. Each nonzero-frequency jump matrix has at most $r$ entries by hypothesis. Subsequent jumps are weighted partial permutations and no-jump propagators are diagonal. Thus each history with such a jump leaves support on at most $r$ system energies. The records are used only to analyze the channel.

For a positive state on this support, the initial sum in (3) is at most $(r-1)$ times its trace, since $\|X_{ij}\|_1\le\sqrt{\operatorname{Tr}X_{ii}\operatorname{Tr}X_{jj}}$ by positivity and Hilbert–Schmidt Cauchy–Schwarz applied to a square root. Evolve a second interval of time $t$ and dephase the output system in energy for comparison. Summing over histories, (3) bounds the trace-norm difference by $(r-1)e^{-n\eta t}$ on successful histories. The other histories cost at most $2e^{-n\eta t}$. The dephased comparison is separable from the reference after any recovery, with Bell overlap at most $1/2$. Trace-distance contraction yields
$$
 F_e(2t)\le\tfrac12+\tfrac{r+1}{2} e^{-n\eta t}.
$$
In particular $2t=2\log(4(r+1))/(n\eta)$ suffices to get below $3/4$. All constants were given explicitly so the same bound can be used for slowly growing multiplicities. The proof uses neither the dimension of space nor two-site geometry beyond the local norm bound. The main open case is how to protect information using exact degeneracies or increasingly repeated differences.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
