# Gap width and speed limits for a bulk crystal-to-Pfaffian ramp

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14406](https://openrsi.foundation/openrsi-physics/commons/p/PC-014406/). Related contributions include [#9917](https://github.com/OpenRSI-Foundation/physics-commons/issues/9917).

The [thin-cylinder proposal](https://arxiv.org/abs/2011.02477) motivates a bulk obstruction. I retain the setup of [Qian's proof](https://github.com/QingyunQian/OpenProblemHunter/blob/410111882db6a065d813ce1659e026ee98dd5afe/problems/PC-014406/proof.md), in particular its low-energy occupation estimates. My new bound uses the part of the path on which gaps are small. For an extended ramp with isolated linear bottlenecks it improves the power $1/4$ in that work to $1/3$, up to logarithms.

## Hypotheses and result

On bounded-aspect-ratio two-dimensional tori with linear scale $L$ and fixed particle density, including magnetic filling one at flux $1/6$, use
$$
H(s)=\sum_{ij} h_{ij}(s) a_i^\dagger a_j+\frac12\sum_i U_i(s)n_i(n_i-1),\quad 0\le s\le1 .
$$
Assume Hermitian uniformly bounded fixed-range hopping and site potentials, $0<u\le U_i\le C$, and piecewise smooth coefficients. Let $v(s)$ bound the maximum absolute coefficient derivative with $\int v\le C$. Take the bottom $r$ states in the fixed-number sector with $r$ fixed (typically three), projection $P_s$. Set
$$
g(s)=\min(1,E_{r+1}-E_r),\qquad \delta=\min g,\qquad I=\int_0^1 v(s)/g(s)\,ds .
$$
Energies use fixed units. A zero gap already meets the gap conclusions. For positive $\delta$ assume initially some norm-one observable in a fixed ball has compression to $P_0$ at distance at least $c_0>0$ from scalar multiples of $P_0$. Finally, on every ball of radius $\ell\le cL$ this distance is $o(1)$ uniformly over norm-one tests on $P_1$.

Writing $l=\log L$, for all large $L$,
$$
\ell\le C\left(\frac{l^3}{\delta}+\frac{l^{17/2}}{\delta^3}I\right). \tag{1}
$$
Equivalently unless the first collar already spans order $\ell$, a path with that minimum gap needs $I\gtrsim\ell\delta^3/l^{17/2}$.

Define $A(x)=\int_{\{g\le x\}}v(s)\,ds$. Fubini gives $I=\int v+\int_\delta^1 A(x)x^{-2}\,dx$. Thus for $\ell\asymp L$ and $A(x)\le C x^\alpha$ we obtain
$$
\delta=
\begin{cases}
O((l^{17/2}/L)^{1/(4-\alpha)}) &0\le\alpha<1,\\
O((l^{19/2}/L)^{1/3}) &\alpha=1 .
\end{cases}
$$
Indeed $\delta<L^{-1}$ is automatic for these conclusions, and otherwise $\log(1/\delta)\le l$. The case $\alpha=1$ includes bounded $v$ and a lower gap envelope $c'\min(1,\delta+\mathrm{dist}(s,S))$ for a bounded number of points $S$, even if the actual gap oscillates. A quadratic lower envelope analogously gives $\alpha=1/2$. No such profile is presumed for the microscopic target.

## Locality argument

If $\delta<L^{-1}$ then (1) is trivial. Otherwise use the uniform low-band estimate of #9917, $\Pr(n_i\ge m)\le C e^{-m}$ for every site and unit band vector, with the constant absorbing fixed rank. Truncate the local Fock spaces at $M=\lceil A_0 l\rceil$. A sufficiently large fixed $A_0$ makes the discarded norm $O(L^{-50})$ by a union bound. On the fixed-number sector $\|H\|=O(L^4)$. Projected band eigenvectors have residual $O(L^{-46})$, and their Gram matrix differs from identity by $O(L^{-50})$. Min–max on the projected spans bounds the rise of the first $r$ eigenvalues by $O(L^{-45})$, and the next cannot decrease. Projecting each residual above the truncated band then gives projection error $O(L^{-43})$ and truncated gap at least $g(s)/2$. Compressing the initial local test and extending final truncated tests by local zeros preserves the endpoint tests up to $o(1)$.

In the truncated tensor product form the approximate spectral-flow generator as in #9917, summing the real-time evolutions of local terms of $H'(s)$ integrated against the odd filter with Fourier transform
$$
-i(1-e^{-\sigma(s)^2\omega^2/2})/\omega,\qquad
\sigma(s)=A_1\sqrt l/g(s).
$$
The filter is $-\mathrm{sgn}(t)\mathrm{erfc}(|t|/(\sqrt2\sigma))/2$. Its $L^1$ norm is $O(\sigma)$. Against the band projection the error of the commutator evolution is bounded by $C_r\|H'\|e^{-\sigma^2g^2/8}/g$ by the off-band energy denominator formula applied to each of the $r$ columns. No derivative of $\sigma$ enters the first-order transport equation. Particle conservation permits using only this number-sector gap. Since $\|H'\|\le C L^2 l^2 v(s)$ the integrated error is $o(1)$ for large fixed $A_1$.

Truncate filter times at $A_2\sigma\sqrt l$. The tail costs at most $C\sigma e^{-A_2^2 l/4}$ per unit local norm. Localize each surviving evolution inside a ball of common radius
$$
R=\lceil C_1 l^2/\delta\rceil .
$$
Indeed the on-site Hamiltonian can be removed in the interaction picture by a tensor product of on-site unitaries. Remaining hopping terms are of norm $O(M)$ with bounded degree and range. Their commutator path expansion up to real time $t$ is bounded at the omitted boundary by a polynomial prefactor times $\exp(CM|t|-cR)$ times the test norm. This follows by summing the ordered series over touching interaction paths, each with bounded branching, inserting a factor $e$ per step and charging the minimum step count to the distance. Duhamel integration at the boundary only adds polynomial factors. Choosing $A_2,C_1$ successively large makes both integrated errors $o(1)$ even summed over all centers. When $R$ is comparable to or larger than $\ell$, (1) already holds.

Thus the path generator has a bounded number of terms per center of radius $R$ and individual norm bounded at time $s$ by
$$
J(s)=C l^{5/2} v(s)/g(s).
$$
The second commutator expansion, now in path time, has at most $C R^2$ overlapping choices per step. A path reaching beyond $\ell$ takes at least $\ell/(2R)-O(1)$ steps. Crucially the ordered $m$-fold integral of the product of the scalar bounds is $(\int J)^m/m!$. Therefore the transported test has outside commutators bounded by a polynomial prefactor times
$$
\exp(C R^2 l^{5/2} I-c\ell/R).
$$
Averaging over single-site unitaries outside the ball localizes the test with at most another volume factor. If $\ell>C_2(Rl+R^3 l^{5/2}I)$ with sufficiently large $C_2$, the resulting error goes to zero. Unitary transport would preserve initial distinguishability while taking the band within $o(1)$ of the final projection, a contradiction. This proves (1).

## A separate actual-time implication

Suppose the actual propagator $U(t)$ generated by bounded-coefficient Hamiltonians of this form takes the initial **whole band** to within $o(1)$ of the final band in projection norm by time $T$. Assume additionally $\|1_{\{n_i\ge m\}}U(t)P_0\|\le C e^{-c m}$ uniformly over intermediate times and sites. Then $T=\Omega(L/\log L)$ for $\ell\asymp L$. It suffices to consider $T\le L$. Truncation as above gives $O(L^{-50})$ discarded norm throughout, with larger $A_0$ if necessary. The equation for the projected evolution differs from the truncated equation by a source bounded by $O(L^4 L^{-50})$. Duhamel integration gives $o(1)$ error. The first, real-time interaction-picture bound now suffices to keep the initial test inside the final correctable ball for $T<c' L/\log L$, giving the contradiction. The equilibrium tail of #9917 alone does not imply this dynamical assumption.

The conclusions require nonvanishing initial local distinguishability on the extended graph. A disappearing density contrast, changing geometry or preparation of a single state alone needs separate analysis.

## Reproduction

Run `python -B -X utf8 check.py` from this folder using the Python 3 standard library. See [the calculation](check.py), [its output](check_output.txt) and [the research summary](log.md). The script tests selected steps only.
