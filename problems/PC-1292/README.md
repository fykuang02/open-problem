# PC-1292 · Static impurity sectors, a local sector law and the diagonal approximation

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001292/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

I solve a joint large-volume, large-pair-number problem at the **static endpoint**. The impurity is fixed at the center of a Dirichlet ball in three dimensions. I use the zero-range interaction on either side of resonance, including the occupied bound level when present. This gives a benchmark for [the large-sector question](https://arxiv.org/pdf/1404.3220), with the immobile limit taken first. The ball is a regulator in the impurity frame, with no conserved total momentum. The mobile zero-total-momentum tail and the crossover scale in $M/m$ remain open.

## 1. Sector law

Take ball radius $L=K\pi/k_F$ and fill through $k_F$ inclusive, $K\to\infty$ through integers. Let $\delta(k)\in(0,\pi)$ solve $k\cot\delta=-1/a$, with the limiting value $\pi/2$ at resonance, and let $c=\sin^2\delta(k_F)$. If $S$ counts holes in the free sea, define $g_K(t)=\log\mathbb E e^{tS}$. For every real finite $t$,

$$
\frac{g_K(t)}{\log K}\longrightarrow
f(t)=\pi^{-2}\operatorname{arsinh}^2\sqrt{c(e^t-1)}.
\tag{1}
$$

After the radial reduction to the finite Hilbert block, (1) follows from [Otte, Theorem 1.1](https://arxiv.org/pdf/2207.11029). See also [Frank and Pushnitski, Theorem 2.5](https://arxiv.org/pdf/1409.1206) for the related $\operatorname{sech}^2$ trace formula.

For $t<0$ the square on the right means $-\arcsin^2\sqrt{c(1-e^t)}$. Hence the mean and variance have respective leading coefficients $c/\pi^2$ and $(c-2c^2/3)/\pi^2$ times $\log K$. The count normalized by its exact mean and standard deviation is asymptotically Gaussian. Every fixed finite set of sectors loses its weight.

More precisely, for integers $s/\log K\to x>0$ and the unique saddle $g_K'(t_K)=s$,

$$
P_s=\frac{\exp[g_K(t_K)-s t_K]}{\sqrt{2\pi g_K''(t_K)}}(1+o(1)),
\qquad
\frac{\log P_s}{\log K}\longrightarrow
-\sup_t\{xt-f(t)\}.
\tag{2}
$$

The first formula keeps the finite-volume determinant in the exponent. Dropping all subleading terms of $g_K$ need not preserve relative accuracy.

## 2. Proof by radial overlaps

Only angular momentum zero changes. The free radial momenta are $k_i=i\pi/L$. The scattered positive roots obey $q_j L+\delta(q_j)=j\pi$. For sufficiently large $L$ the left side is strictly increasing. For positive finite $a$, $j=1$ is replaced by a negative-energy bound orbital, since $\kappa\coth(\kappa L)=1/a$ has one positive solution. Otherwise the positive roots start at $j=1$. The filling therefore contains exactly $K$ radial states in both systems, leaving all higher partial waves identical.

Write $T$ for the overlaps of occupied scattered orbitals with free rows $i>K$. For positive roots, integration by parts on the reduced radial functions gives

$$
T_{ij}=\frac{\sin\delta(q_j)}{\sqrt{L(L+\delta'(q_j))}}
\left(\frac{1}{k_i-q_j}+\frac{1}{k_i+q_j}\right).
$$

Indeed the scattered radial sine has squared norm $(L+\delta')/2$, and the boundary term is the derivative of the free sine at zero times the scattered value. A possible bound column has norm at most one. By multilinearity of the Slater inner product, weighting every outside particle by $e^t$ gives

$$
g_K(t)=\operatorname{Tr}\log(1+(e^t-1)B),\qquad B=T^\dagger T .
$$

Each outside particle leaves one hole. Thus $S$ has the law of a sum of independent Bernoulli variables with parameters the eigenvalues of $0\le B\le1$.

Put $l=i-K\ge1$, $h=K-j\in[0,K-1]$. In Hilbert-Schmidt norm $T$ differs by $O(1)$ from the zero-extended block

$$
T^0_{lh}=\frac{\sqrt c}{\pi(l+h)},\qquad 1\le l\le K.
$$

To see this, the squared tail beyond $K$ rows is $O(K\sum_{l>K}l^{-2})$. Inside the block the second denominator contributes $O(1/K)$ per entry. Replacing the phase and normalization in the numerator costs $O((h+1)/(K(l+h)))$ by bounded derivatives. Dropping the bounded shift $\delta(q_j)/\pi$ costs $O((l+h)^{-2})$. Each has bounded squared sum. A single exceptional column is harmless. Thus $\|B-(T^0)^\dagger T^0\|_1=O(\sqrt{\log K})$ by the Hilbert-Schmidt product bound.

Specifically, write $H=(1/(i+j+1))_{i,j=0}^{K-1}$, $w=e^t-1$, and $\beta=i\sqrt{wc}$. The determinants satisfy
$$
 \det(1+wcH^2/\pi^2)=\det(1-\beta H/\pi)\det(1+\beta H/\pi).
$$
Both signs of $\beta$ avoid the cut $[1,\infty)$ at finite real $t$. Otte's formula at Hilbert parameter one gives the sum of the two log coefficients. For $wc\ge0$ the two inverse hyperbolic cosines are $\operatorname{arsinh}\sqrt{wc}\pm i\pi/2$, up to signs that disappear on squaring. The resulting coefficient is (1), and continuation covers $-1<wc<0$. Since $\|H\|\le\pi$ by Hilbert's inequality, the interpolated positive contractions between $B$ and $cH^2/\pi^2$ have log trace change at most $|w|\|B-cH^2/\pi^2\|_1/\min(1,1+w)$ by differentiation along the segment. This is $o(\log K)$. I retain the moment argument to control derivatives for the local probability formula.

For clarity I derive the trace limit used here. The Hilbert kernel method also appears in [Otte's determinant theorem](https://arxiv.org/abs/2207.11029) and [Gebert and Küttler's generalized Hilbert matrix analysis](https://arxiv.org/abs/2609.00255). Embed the block as a step kernel on $[1,K+1]^2$, on cells with left endpoints $l,h+1$. Replacing $(l+h)^{-1}$ by $(u+v)^{-1}$ again costs bounded Hilbert-Schmidt norm, by the same squared-denominator estimate. Under $u=e^y$ with unitary Jacobian factor $e^{y/2}$, the new kernel is convolution restricted to an interval of length $\log(K+1)$ with

$$
k(y)=\frac{\sqrt c}{2\pi\cosh(y/2)},
\qquad \widehat k(\xi)=\frac{\sqrt c}{\cosh(\pi\xi)}.
$$

The transform follows from the beta integral. The block norms are bounded by the norm of this convolution plus the bounded error. Consequently telescoping any fixed positive integer power of the squared operators costs $o(\log K)$ in trace. For the continuum trace of power $2p$, fix one variable and integrate the other $2p-1$ relative positions around the cycle. After division by interval length, the allowed fraction for the first variable tends to one and is bounded by one. Integrability follows from boundedness and integrability of $k$. Dominated convergence and Fourier inversion give

$$
\lim_{K\to\infty}\frac{\operatorname{Tr} B^p}{\log K}
=\frac1{2\pi}\int_{\mathbb R}\big(c\,\operatorname{sech}^2(\pi\xi)\big)^p\,d\xi .
$$

Apply polynomial approximation on $[0,1]$ to $\log(1+(e^t-1)b)/b$, continuously extended at zero. The first trace bound controls the uniform error. This works also for the first two $t$ derivatives, uniformly on compact $t$ intervals by uniform continuity. In the resulting integral differentiate in $z=c(e^t-1)$ and substitute $u=\tanh(\pi\xi)$. The derivative is $\frac{1}{2\pi^2}\int_{-1}^1 [1+z(1-u^2)]^{-1}du$. Integrating back from zero gives (1).

Strict positivity of $f''$ follows from the tilted symbol on an interval of frequencies, and $f'$ increases from zero to infinity. This bounds $t_K$ in a compact interval and gives $t_K\to(f')^{-1}(x)$. Exponential tilting preserves independent Bernoulli form and gives variance $V=g_K''(t_K)\to\infty$. For the centered characteristic function its modulus is bounded by $\exp(-2V\sin^2(u/2))$ by multiplying the individual factors. Near zero its logarithm is $-Vu^2/2+O(V|u|^3)$ since each third absolute central moment is at most its variance and the Taylor remainder is uniform. Fourier inversion on $[-\pi,\pi]$ at the integer mean after tilting gives $(2\pi V)^{-1/2}(1+o(1))$. Undoing the tilt proves (2). The same expansion at zero tilt gives the central limit theorem.

### The bare sector is a singular endpoint

For the same radial problem [Gebert, Theorem 2.1 and the radial reduction](https://arxiv.org/pdf/1503.03654) gives $\log P_0/\log K\to-\delta(k_F)^2/\pi^2$. For $\delta(k_F)>\pi/2$ this is strictly more negative than $f(-\infty)=-(\pi-\delta(k_F))^2/\pi^2$. Thus one cannot extrapolate the positive-$x$ rate continuously to the bare sector on the bound-state side. Equal $\sin^2\delta$ controls the extensive count statistics on the logarithmic scale while the bare exponents distinguish the two branches.

## 3. Exact determinantal amplitudes and the cost of a diagonal approximation

The free radial momentum basis suffices for the nontrivial amplitudes. Let $U$ be the first $K$ free rows of the scattered occupied overlap matrix. A configuration replacing holes $h_i\le K$ by particles $p_i>K$ has amplitude relative to the sea equal, up to ordering sign, to the corresponding minor of $X=TU^{-1}$. This is the row replacement determinant formula. In particular each $X_{ph}$ is itself the corresponding single-pair amplitude with consistent ordering sign, so the determinantal factorization is exact.

Write $E_j=k_j^2$. Every row of the full overlap matrix has entries $r_j b_l/(E_j-Q_l)$ with $Q_l=q_l^2$ or $-\kappa^2$ and nonzero row and column factors, by the boundary calculation. The Cauchy determinant shows $U$ is invertible. As a function of $E_p$, $X_{ph}/r_p$ has common denominator $\prod_l(E_p-Q_l)$, numerator of degree at most $K-1$, and zeros at every occupied $E_j$ except $E_h$. Therefore $X_{ph}=R_p C_h/(E_p-E_h)$ for nonzero factors. A second Cauchy determinant gives

$$
\left|\frac{\det X_{p_i h_j}}{\prod_i X_{p_i h_i}}\right|
=\prod_{i<j}
\frac{|E_{p_j}-E_{p_i}|\,|E_{h_j}-E_{h_i}|}
{(E_{p_i}-E_{h_j})(E_{p_j}-E_{h_i})}.
$$

For $p_i=K+i$, $h_i=K+1-i$, $i=1,\ldots,s$, $s\to\infty$, $s=o(K)$, its log divided by $s^2$ tends to

$$
2\int_0^1dy\int_0^y dx\,\log\frac{y-x}{y+x}=-2\log2 .
$$

Indeed each factor equals $[(j-i)/(j+i-1)]^2$ times $1+O(s/K)$ uniformly. The log singularity in the sum is controlled by summing $\log(s/d)$ over gaps $1\le d\le\epsilon s$, contributing $O(\epsilon(1+|\log\epsilon|))$ after normalization. In particular even at $s$ of order $\log K$, the diagonal product can miss an exponential in $s^2$. The single-pair row and column factors cancel, so the ratio is independent of scattering length and persists at arbitrarily weak nonzero coupling. At zero coupling the ratio can be undefined. The error is due to retaining only the diagonal permutation of an exact determinant. The calculation is specific to the chosen edge configuration and static regulator.

## 4. Reproduction

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The script computes leakage eigenvalues from the **occupied** block, avoiding any outside-row cutoff. At $k_Fa=\pm2$ it compares finite doubling slopes to all four predictions. The variance on the bound side still shows an appreciable finite-size correction at $K=768$. It separately checks small minors against the pair product correction and the scaled logarithm up to 1,024 edge pairs.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
