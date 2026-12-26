# PC-9440 · Endpoint time scales and a disorder-averaged exclusion region for a ramp

Let $g=\pi/4-\epsilon$ and $n=2L\ge4$. For the [specified Floquet disorder](https://openrsi.foundation/openrsi-physics/commons/p/PC-009440/) at all integer $t\ge1$, put
$$
 m_t=2+P_t(0)^4-P_{t-1}(0)^4
$$
with $P_j$ the Legendre polynomial. I get the uniform estimate
$$
 K(t,L)=m_t^n\exp[O(n g^2t^2)]\qquad (0\le gt\le c) .              \tag{1}
$$
Here $c>0$ is absolute and the formula is exact with exponent zero at decoupling. For $t\ge2$ and a sufficiently small fixed $c$ the right side is at least $(3/2)^n$. Thus a CUE ramp $K\sim t$ at times $t=o((3/2)^n)$ cannot lie in this region. This can exclude a growing time window as the endpoint is approached. It does not show that the forbidden window extends to arbitrarily late pre-plateau times at a fixed nonzero $g$.

I study the end opposite to the dual-unitary perturbation analysis of [Riddell et al., Secs. II–IV](https://arxiv.org/pdf/2402.19096). The same disorder is used on every period throughout.

## One-site law and simultaneous limits

When $g=0$ each site sees the product $V$ of two independent input rotations, each an $X$ rotation times a $Z$ rotation. For eigenvalues $e^{\pm i\phi}$, $|\operatorname{Tr}(V^t)|^2=2+\chi_t(V)-\chi_{t-1}(V)$ with $\chi_j$ the integer-spin character. This is the geometric series over weights $-j,\ldots,j$. Averaging a rotation about one axis in that representation projects onto the unique zero-weight vector. The overlap of the zero-weight vectors about perpendicular axes is $P_j(0)$, e.g. by representing them as normalized zonal spherical harmonics of degree $j$ and applying the addition formula. The four alternating projections in a trace therefore give $P_j(0)^4$. Taking the product over sites proves $K=m_t^n$. In particular $m_1=1$, and $m_t\ge31/16$ for $t\ge2$.

Since $P_{2k}(0)=(-1)^k{2k\choose k}4^{-k}$ and the odd values vanish,
$$
 \ln(K/2^n)=(-1)^t\frac{2n}{\pi^2 t^2}+O(n/t^3+ng^2t^2)
$$
as $t\to\infty$, $gt\le c$. At $t/\sqrt n\to u\in(0,\infty)$ and $ng\to0$, the two parities thus give the different limiting ratios $\exp[\pm 2/(\pi^2 u^2)]$. At the endpoint $K/2^n\to1$ whenever $t/\sqrt n\to\infty$, even at polynomial times. A time window of large relative width following the linear ramp to the plateau is absent there.

## Proof of uniformity

Double the circuit for the squared trace. At every occurrence of a two-site gate in either copy write its interaction part as identity plus the difference, expanding only the interaction. For complex $g$ analytically continue the second copy with conjugated coefficients and the same parameter. Group terms by which spatial bonds have at least one difference. Each connected component $\gamma$ of active bonds contributes a weight $w_\gamma$, the disorder average on its vertices divided by $m_t$ per vertex. Components sharing no vertices factor by independence and tensor products. Thus $K/m_t^n$ is the sum over vertex-disjoint components of products of their weights, including the empty choice.

Write $x=t|g|$, $b=e^{4x}-1$. The interaction generator $X X+Y Y$ has norm 2. A component of $k$ bonds has at most $k+1$ sites. Taking trace dimensions on both copies and summing nonempty choices among $2t$ occurrences per bond gives
$$
 |w_\gamma|\le 4^{k+1} b^k .
$$
For $k=1$ replace $b$ by $e^{4x}-1-4x$. Indeed the linear term contains one transverse Pauli at a participating site. Conjugating both rotations on that site by $Z$ preserves their law and negates that term. All remaining Taylor terms are bounded by the same exponential majorant from order two onward. No independence between periods entered.

For any induced vertex subset $S$ let $Z(S)$ denote this component sum restricted to $S$. At most $k+1$ components of $k$ consecutive bonds contain a fixed vertex, including the winding case. Hence
$$
 \sup_v\sum_{\gamma\ni v}2^{|V(\gamma)|-1}|w_\gamma|\le C x^2<1/2
$$
for small enough absolute $x$. For $v\in S$ separate the empty choice at $v$ from the component containing it. Inductively
$$
 \left|\frac{Z(S)}{Z(S\setminus\{v\})}-1\right|
 \le\sum_{\gamma\ni v,\ V(\gamma)\subset S}
 |w_\gamma|\left|\frac{Z(S\setminus V(\gamma))}{Z(S\setminus\{v\})}\right|
 \le C x^2 .
$$
The last ratio deletes at most $|V(\gamma)|-1$ vertices, each step costing at most two by the induction hypothesis. This proves nonvanishing and (1) by summing the analytic logarithms of the single-vertex ratios. The estimate bounds the analytic log as well as its real part.

## Leading coefficient at time two

The correction actually occurs at the quadratic order. Distinct bonds at second order have a site with exactly one insertion and vanish by the same conjugation. For an isolated active bond, cyclically shift the trace to write a period as $e^{igG}(V\otimes V')$, $G=X X+Y Y$. Both layer types have this same distribution. Write $w=\operatorname{Tr}V^2$, $h_a=\operatorname{Tr}(\sigma_a V^2)$, $c_a=\mathbb E|h_a|^2$. The matrices $\mathbb E h_a\bar h_b$ and $\mathbb E\bar w\operatorname{Tr}(\sigma_a V\sigma_b V)$ are diagonal by Pauli conjugations. Their diagonals are $c_a$ and $-c_a$. Indeed for $V=v_0 I+i\mathbf v\cdot\sigma$ the three quantities $w,h_a,\operatorname{Tr}(\sigma_a V\sigma_a V)$ are respectively $4v_0^2-2,4iv_0v_a,2-4v_a^2$. Each component has second moment $1/4$ by averaging the two perpendicular rotations. The four-angle trigonometric polynomial has degree at most four per angle, so averaging the fourth moments at fifth roots gives $c_x=11/16,c_y=9/16,c_z=11/16$ (or use the elementary fourth moments of sine and cosine).

With $P=V\otimes V'$ the trace expansion is
$$
 \operatorname{Tr}P^2+2ig\operatorname{Tr}(GP^2)
 -g^2\operatorname{Tr}(G^2P^2+GPGP)+O(g^3).
$$
Squaring and averaging, $G^2=2(I-ZZ)$ gives $-4m_2^2$ in the quadratic coefficient, the single-insertion square gives $4(c_x^2+c_y^2)$ and the cross-period term gives $-2(c_x^2+c_y^2)$. Therefore
$$
 n^{-1}\ln(K(2,L)/m_2^n)=
 \left[-4+2(11^2+9^2)/33^2\right]g^2+O(g^4).
$$
The odd terms vanish by conjugating alternating sites by $Z$, and the remainder is uniform in size by the complex bound above and Cauchy's estimates.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) checks the character formula, the angle moments and the isolated-bond Taylor coefficient separately. [Output](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
