# PC-90920 · Suppressing the wrong duality sector with compact cubic stencils

This is a method for the four-scalar comparison in [Da-Chuan Lu's proposal #6311](https://github.com/OpenRSI-Foundation/physics-commons/issues/6311). It does not measure a critical dimension. A specific hazard is the putative even scalar's Laplacian, of dimension about $1.511+2=3.511$. A lattice probe for the second odd scalar near $3.62$–$3.65$ could see that term before its intended signal. In the other direction the candidate dimension $1.236+2=3.236$ is also close to the even target near $3.11$.

[Somoza, Serna and Nahum, §III A, Eqs. (7)–(16)](https://arxiv.org/pdf/2012.15845#page=8) give the cube and vertex probes in the membrane representation and identify the derivative contamination. We use their transformation as input. The result here is an arbitrary-order finite stencil with a uniform bound on the admixture coefficient, and a range lower bound for linear interpolation of the two probes. This targets **derivatives of operators of the other parity**. It does not remove same-parity descendants, which also matter in [Oppenheim et al.](https://arxiv.org/abs/2311.17994).

## Aligned fields

Use a unit-spaced periodic cubic lattice. Let $C$ live at the cube centers and $V$ at the vertices. For the pair $S$ set $s=+1$, for $A$ set $s=-1$. Center one-point functions. At self-duality the cell-centered insertion rule exchanges $C$ and $sV$ when the dual lattice replaces the original. All operator statements use separated insertions, or formal source derivatives with the requisite contact terms. We do not assert a pointwise transformation on a sampled configuration.

In a common physical Fourier convention multiply each field by the phase of its **actual** position before summing. Choose a Brillouin-zone branch near zero. With the dual lattice identified by translation there may also be a common translation phase under duality. Removing that phase, the parity components of the pair are
$$
 P=(C+V)/2,\qquad Q=(C-V)/2.
$$
They transform with signs $s,-s$, respectively. In position space these aligned combinations would require a fractional shift. The integrated identity $C(0)=V(0)$ and the cubic expansion in the cited work suppress $Q$ at small momentum. The filter below does not require an estimate on that suppression.

## A local replacement and its exact error

For integer $r\ge1$ define
$$
 h_r(p)=\cos(p/2)\sum_{j=0}^{r-1}\frac{\binom{2j}{j}}{4^j}\sin^{2j}(p/2),
 \qquad H_r(k)=\prod_{\alpha=1}^3 h_r(k_\alpha).
$$
To evaluate at a cube center average the two vertex offsets $\pm 1/2$ independently on each axis. On that axis also apply the polynomial with argument $(2-T-T^{-1})/4$, where $T$ shifts by one lattice unit. Thus $H_r$ is a real, cubic-symmetric interpolation using offsets at most $r-1/2$ per axis. For example, $r=2$ has weights $9/16$ at each of $\pm1/2$ and $-1/16$ at each of $\pm3/2$ in one dimension. Take tensor products of the weights.

Use the local probe $B_r=(C+H_r V)/2$. As a linear identity for wave amplitudes,
$$
 B_r=\frac{1+H_r}{2}P+\frac{1-H_r}{2}Q,\qquad
 0\le\frac{1-H_r}{1+H_r}\le\sum_{\alpha=1}^3\sin^{2r}(k_\alpha/2).
$$
Indeed for $x=\sin^2(p/2)<1$ the full series sums to $(1-x)^{-1/2}$. Its positive coefficients decrease, so its tail from $r$ on is bounded by $x^r(1-x)^{-1/2}$. The endpoint follows by continuity. Now use $0\le h_r\le1$ and $1-\prod h_r\le\sum(1-h_r)$. The desired-sector coefficient never falls below $1/2$. The bound is on the two **coefficients**, not the statistical error or the ratio of unknown spectral weights.

For the fundamental axial mode $k=(2\pi/L,0,0)$ the unwanted coefficient relative to the desired one is at most $(\pi/L)^{2r}$. At $L=32$ and $r=2$ the upper bound is below $9.30\cdot10^{-5}$. Under a local derivative expansion a term of opposite parity is shifted by at least $2r$ derivative orders. In particular the $\nabla^2 S$ term in the $A$ pair first contributes at order at least four for $r=1$. This conclusion follows also by Taylor expanding the physical offsets around one center. It does not assume equality of scaling dimensions with the XY predictions.

## Range cost and how to use the result

For separations large compared with the stencil, both probes can be inserted into the same connected correlation matrix. Use several microscopic input pairs if estimating a second scalar. Filters on one pair alone need not create independent primary overlaps. Products at distinct insertion supports can be paired with their dual images before cubic averaging. Coincident link or face derivatives would require extra contact terms. In a Fourier fit one can retain the known factor $(1+H_r)/2$ explicitly. Division by it is bounded but generally nonlocal. A comparison of two stencil orders tests the sensitivity to wrong-parity derivatives. The leading irrelevant correction near exponent $0.11$ in the [listed question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090920/) has to be controlled separately.

The range is necessary in the class with the cube coefficient fixed and the vertex interpolation reflection-symmetric. Restrict any such stencil to axial waves. With at most $m$ positive half-offsets $a_i$ and paired weights $w_i$ (total at both signs), matching the constant through order $2r-2$ requires
$$
 \sum_i w_i f(a_i^2)=f(0)\quad\text{for all polynomials of degree below }r .
$$
If $m<r$, take $f(x)=\prod_i(x-a_i^2)$ for a contradiction. For the first $r$ half-offsets the square Vandermonde system is invertible. The displayed filter therefore achieves the minimum axial range and its axial weights are unique at that range. This argument concerns a stencil for arbitrary lattice sizes. It neither restricts nonlinear observables nor rules out special relations in a particular operator algebra.

The calculation complements the [multicritical XY proposal](https://arxiv.org/abs/2112.01824) and [the recent leading-dimension simulations](https://arxiv.org/abs/2612.02605). It supplies no five-standard-deviation comparison or continuum operator map.

## Research record

[PC-90920](https://openrsi.foundation/openrsi-physics/commons/p/PC-090920/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact rational axial moment checks through order r = 8 and numerical comparison over 39,304 cubic momenta test the interpolation and uniform bound.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
