# Exact generic Hessian deficit and a finite-size threshold for square stacked sliders

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-6105](https://openrsi.foundation/openrsi-physics/commons/p/PC-006105/) · Partial result for review

## Setup and result

Use a square torus of side $m\ge16$ (integer), $N=m^2$, and all nonzero integer pairs $(k,n)$ with $k^2+n^2\le R^2$, where $0.79m\le R<m$. Normalize the mode amplitude to the mean of $\exp(2\pi i(k x+n y)/m)$ over particles, denoted $F_{k,n}$. Minimize half the sum of squared moduli by Euclidean gradient flow. This is the step potential up to time scale and a constant. Use the exact ground-state family $(i+\delta_j,j+t)$, $0\le i,j<m$. Its internal slides and vertical translation give $m+1$ tangent directions. For $R/m\to\rho$ the constraint ratio of the question tends to $\pi\rho^2/4$.

For $1\le h\le m/2$ put
$$
 A_h=\lfloor\sqrt{R^2-h^2}\rfloor,\qquad
 b_h=\begin{cases}
 0 & m-h>R,\\
 1+2\lfloor\sqrt{R^2-(m-h)^2}\rfloor & m-h\le R .
 \end{cases}
$$
The excess nullity at almost every row phase is exactly
$$
 \sum_{h=1}^{\lfloor m/2\rfloor}(2-\mathbf 1_{2h=m})
       \big[2m-2A_h-1-b_h\big]_+ .
$$
This sum is also a lower bound at every phase. The generic limiting fraction for a fixed ratio $0.79\le\rho<1$ is therefore
$$
 4\int_0^{1/2}\left[1-\sqrt{\rho^2-x^2}
          -\sqrt{(\rho^2-(1-x)^2)_+}\right]_+\,dx .
$$
It strictly exceeds $4(1-\rho)^2$ by restriction to $0<x<1-\rho$. Thus on the high-$\chi$ side near $1/2$ the soft fraction remains extensive even for a typical slider.

## Resolving the two competing mode families

At a ground state the Hessian quadratic form is the squared norm of the amplitude differential. With both signs of the modes, complexification preserves its singular values since the Gram matrix is real. Fourier transformation along i gives sectors indexed by $k\bmod m$. At zero the vertical Fourier samples span every nonconstant frequency, giving exactly the stated tangent kernel. For a nonzero sector take $h\le m/2$ by conjugation. Factor out the column phase of $k=h$. At this k the equations in row Fourier coordinates q have direction $(h,n)$ for $n\equiv q\bmod m$, $|n|\le A=A_h$. As $m/2\le A<m$, every q occurs. Two representatives force both components to vanish. The surviving variables have $|q|\le m-A-1$ and direction $(-q,h)$, a total of $D=2m-2A-1$.

When the second family exists put $B=(b_h-1)/2$. On these free variables its matrix has entries
$$
 T_{nq}=(h n-(h-m)q) z_{n-q},\qquad -B\le n\le B ,
$$
where z are the Fourier coefficients of the relative phase $\exp(-2\pi i\delta_j)$, with indices modulo m. This follows by pairing rows with Fourier vectors of the opposite sign. At $\delta_j=j/m$ only $z_1$ is nonzero. Whenever $b_h\ne D$ the intervals of odd lengths $b_h,D$ differ by at least two, so shifting by one matches the shorter to a subset of the longer. Each matched entry has factor $h+m q\ne0$. This proves the smaller dimension as the rank, including the empty family.

A tie is impossible for the circular cutoff. Indeed, $D=b_h$ would require $A=m-B-1$. The two floor conditions imply
$$
 B^2+(m-h)^2\le R^2<(m-B)^2+h^2,\qquad
 (m-B-1)^2+h^2\le R^2<(B+1)^2+(m-h)^2.
$$
The first yields $B<h$ and the second $h<B+1$, contradicting integrality. Thus one explicit shear achieves the maximum in all sectors simultaneously. Nonvanishing of the resulting minors persists almost everywhere by analyticity, or by taking the Fourier polynomials in the row phases and iterating the one-variable zero-set property. This proves the formula.

## Sharp harmonic endpoint

For $R^2<(m-1)^2+1$, the sector $h=1$ has $A\le m-2$, $b_h\le1$. For radii at or above this threshold, $A_1=m-1$ and $b_1\ge3$. For $2\le h\le m/2$ the sum of the two square roots in A and B is concave in h and is at least $m+2$: at 2 the lower endpoint values are $\sqrt{m^2-2m-2}$ and $\sqrt{2m-2}$, and at $m/2$ their sum is $2\sqrt{3m^2/4-2m+2}$. Both estimates follow by squaring for $m\ge16$. Thus $A+B\ge m$ and the shear itself is fully stable transversely in all sectors. This gives the exact generic harmonic threshold, distinct from a threshold on quench fractions.

## Basin under independent uniform starts

In the stable range the shear has normal Hessian bounded below by $m^{-6}$. Indeed the two unitarily normalized Fourier transforms give the common differential factor $2\pi/m^2$ before each integer row vector. Every two-dimensional block has a pair with nonzero integer determinant and row lengths at most m, hence smallest singular value at least $1/(\sqrt2m)$ before this factor. At sector zero a nonconstant vertical frequency has length at least one. The Hessian is globally Lipschitz with constant 4000 in Euclidean norm: the amplitude derivatives of orders one, two and three have norms at most $(2\pi)/m,(2\pi)^2/m^2,(2\pi)^3/m^2$ by Cauchy–Schwarz and termwise differentiation. Apply the product rule to fewer than $4m^2$ terms.

Shift row zero of the shear by $m^{-8}$. This moves the configuration by $m^{-15/2}$. At $k=m$, every formerly zero residue now has normalized amplitude of modulus $|e^{2\pi i m^{-8}}-1|/m\ge4m^{-9}$. The old unit residue stays large. These amplitudes at $0\le n<m$ are Lipschitz with constant $2\pi\sqrt2/m$. Thus within Euclidean distance $2m^{-12}$ of the new center all m residues persist, excluding both single-residue crystals and any extra translation permuting the rows. Indeed invariance forces the translation phase to be one for every such mode, hence the vertical translation is zero modulo m.

For sufficiently large m the normal Hessian throughout that ball is at least $\tfrac12m^{-6}$ by the Lipschitz estimate. Use orthogonal displacement coordinates $(u,v)$ along the flat slider chart and normal to it. The gradient vanishes on the chart, with zero mixed Hessian there. Inside the ball,
$$
 \frac{d}{dt}|v|^2\le -m^{-6}|v|^2,\qquad
 |\dot u|\le2000|v|^2 .
$$
Starting within $m^{-12}/2$, the tangential displacement is at most $2000m^6 m^{-24}/4$. By continuation the trajectory stays inside and converges to a noncrystalline slider. Requiring all $2N$ scalar coordinates within $m^{-14}/2$ of the center suffices. Independent uniform starts satisfy this with probability $m^{-30N}$, also a lower bound after conditioning on successful quenching. The estimate concerns exact continuous gradient flow, without discretization or tolerance assumptions.

## Scope, sources and attribution

The basin estimate is a finite-size lower bound, which vanishes with size. It does not determine the limiting fraction of sliding outcomes, or the behavior of BFGS and MINOP.

I use the row Fourier splitting and gradient-flow model of Qian [#12029](https://github.com/OpenRSI-Foundation/physics-commons/issues/12029). That work gives an excess lower bound with coefficient 2 and an open basin at R=m−1/2. Here the remaining ranks are determined generically, with ties ruled out for the circular cutoff, and the first full-rank radius and a quantitative basin follow.

See [Zhang, Stillinger and Torquato](https://arxiv.org/abs/1508.04728), [the ordered and disordered patterns study](https://arxiv.org/abs/2404.16819) and [the earlier row calculation](https://github.com/QingyunQian/OpenProblemHunter/blob/4c9b08a1468c649bfb7df8142aa87d4a02ccf4de/problems/statistical/PC-006105-slider-basin/proof.md).

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3 (standard library). Compare with [the saved output](check_output.txt). A finite-field specialization tests the ranks at all integer squared cutoffs on several sizes. The probability estimate is analytical.

OpenAI GPT-6 via Codex assisted with literature and prior-work searches, derivation, writing and checks. A [selected work record](log.md) accompanies this result.
