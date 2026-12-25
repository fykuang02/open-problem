# Review of the infrared step and the five Green integrals

**Result on 22 December 2026.** I found no failed inequality in this part of the upper certificate. The input polynomials are the five explicit products in [green.py](../../certificate/upper/green.py) lines 134–157. All are nonnegative on the cosine cube by inspection. The comparison concerns these products, independently of the attribution of their tabulated values. It covers the spectral portion of the upper proof through its unconditional mean. Other local tests and the mixture comparison require their own checks.

Run **python -B walk_check.py** here with Python and NumPy. The [script](walk_check.py) uses exact integers and fractions, and imports the certificate modules to read the products and compare results. See [output](walk_output.txt). I also ran **python -B green.py** inside the original upper directory. All five reported floors matched [green.md](../../certificate/upper/green.md) lines 93–101.

## Infrared inequality and the limit

In [analytic.md](../../certificate/analytic.md) lines 19–28, let $D=-\Delta$ be the positive graph Laplacian and $\tau=\tan(2\alpha)$. On an even torus reflection swaps endpoints across each of two parallel cuts. The two squared norms in the Cauchy–Schwarz argument are real nonnegative sums for the doubled fields, even when individual perturbed bond weights have varying signs. The finite list of allowed rotations always admits a constant field, giving a strictly positive maximum of the absolute partition sum. If any maximizing configuration has a disagreement on a cut, the average number of disagreements after the two doublings is the number on all internal bonds before doubling. A maximizer with the fewest disagreements therefore has none.

At zero rotation the weights are positive. The log derivatives give

$$
0\ge \frac{Z''(0)}{Z(0)}
=\frac{\tau^2}{4}\left\langle(\sigma,Dh)^2\right\rangle
-\left[1+\frac{\tau^2}{2}(1-g)\right](h,Dh).
$$

Here $(h,Dh)$ counts each bond once, and $\tau^2=r^2-1$. Use the sine and cosine parts of $e^{ikx}$ and add the two inequalities. Translation invariance gives $\lambda^2 V\widehat G(k)$ on the left of the resulting bound and $\lambda V(c_0-2g)$ on the right. This works also at Nyquist frequencies. For a nonnegative polynomial $P$ the isolated mode contributes $P(1,1,1)q_L$, with no additional volume factor.

For representatives $-L/2\le j_i<L/2$ the inequality $\sin(\pi |j_i|/L)\ge2|j_i|/L$ gives $\lambda\ge16m^2/L^2$ for $m=\|j\|_\infty$. The normalized sum of $P/\lambda$ for $1\le m\le\delta L$ is bounded by $26\|P\|_\infty\delta/16$ using the shell count in analytic.md line 30. The omitted continuum part is $O(\delta)$ by the same inverse-square majorant. The remaining compact Riemann sum converges. Since $g\le1$, the multiplier $c_0-2g$ is strictly positive. Replacing the integral by its upper endpoint preserves the sign in [upper/proof.md](../../certificate/upper/proof.md) lines 30–34.

## Checks of the supplied quadrature

The derivative in green.md lines 17–37 gives $tH_{p+1}=4tH_{p-1}+4(p-1)H_{p-2}-pH_p$. Multiplying by the other two factors before shifting the Taylor index gives exactly the division by $n+1$ in green.py lines 105–120. Each recursive call lowers the total degree and has enough terms for the shift. The integer accumulation on lines 122–129 divides the $n$th term by $6^{n+1}$, including the leading $1/6$.

All normalized moments are in $[0,1]$ by their Laurent coefficients and absolute bound. Conditioning on $Y\le N$ can only reduce the increasing prefix sum. Its loss is at most $E[Y\,1_{Y>N}]/6=T\Pr(Y\ge N)$, which includes index $N$. The explicit bound on lines 90–93 evaluates to about $2.094\cdot10^{-61}$. For the original tail polynomial extension at $u\ge1/2$, $e^{-4tu}\le e^{-T}e^{-2tu}$ and $(1/2)_n/(2T)^n\le1$ for $n\le30$. The extension bound and the two remaining contributions give the per-axis error about $2.824\cdot10^{-32}$ on line 55. The three-factor telescoping estimate and the prefactor $1/(4\pi^{3/2}\sqrt T)$ agree with lines 57–75.

## Separate calculation in the displacement basis

The second calculation also uses the Laplace integral, with $T=100$, $N=1060$ and $R=42$. It uses axis displacements instead of the original moment recursion. Multiplication by $\cos k_i$ averages shifts by $\pm e_i$ in a Laurent polynomial. Sign flips and coordinate permutations identify eleven displacement classes with $\ell^1$ norm at most four. It suffices to integrate $\cos(k\cdot d)/\lambda(k)$ for each class. In the heat kernel, parity replaces the cosine by the product $\prod_i\cos(d_i k_i)$ inside the integral.

**Short times.** Let $W_n(d)$ count nearest-neighbour walks of length $n$ arriving at $d$. In one dimension this is $\binom n{(n-d)/2}$ on the admissible parity and range, and zero elsewhere. For additional axes interleave the two walks, summing $\binom ni W_i(d')W_{n-i}(d'')$. These are exactly the coefficients of $(2\sum_i\cos k_i)^n$ by the Laurent expansion. Lines 57–97 compute the short integral using

$$
x=6T,\quad t_j=N!x^j/j!,\qquad
F_j=\sum_{n<j}W_n(d)/6^{n+1}.
$$

Integer gamma integration gives the ratio $\sum_{j\ge0}t_jF_j/\sum_{j\ge0}t_j$. Let $A,P$ be the numerator and denominator truncated inclusively at $N$. Write $\rho=x/(N+1)$ and $B=t_N/(1-\rho)$. The denominator remainder is bounded by $\rho B$. Since $F_j\le j/6$ and $jt_j=xt_{j-1}$, the numerator remainder is bounded by $TB$. This yields $[A/(P+\rho B),(A+TB)/P]$.

**Long times.** With $u=\sin^2(k/2)$ the normalized one-axis integral is

$$
\frac{\sqrt{4\pi t}}{\pi}\int_0^1
\frac{C_d(1-2u)e^{-4tu}}{\sqrt{u(1-u)}}\,du,
$$

where $C_d$ is the Chebyshev polynomial of the first kind. Lines 121–139 generate it from $C_{d+1}=2xC_d-C_{d-1}$. Multiply by the first $R$ terms of $(1-u)^{-1/2}$, writing the resulting polynomial as $\sum_n h_n u^n$. Extending to infinity gives coefficients $h_n(1/2)_n/(4T)^n$ in powers of $T/t$.

* Below $u=1/2$, $|C_d|\le1$ and the binomial remainder is bounded by $2u^R$.
* Between $1/2$ and $1$ the binomial remainder is at most the full positive series. Integrating its absolute majorant against the normalized arcsine law gives at most $\sqrt{4\pi t}\,e^{-2t}\le40\cdot2^{-2T}$.
* Beyond $1$, $e^{-4tu}\le e^{-2T}e^{-2tu}$. Each polynomial monomial of degree $n\le R+3$ in the majorant contributes at most $\sqrt{2}\,2^{-2T}(1/2)_n/(2T)^n$ per unit coefficient after extension to zero. The ratio is at most one and $\sum |h_n|\le1024R$ by the checked coefficient norms.

The resulting one-axis error is at most $2(1/2)_R/(4T)^R+(40+2048R)2^{-2T}$. As each approximant has absolute coefficient sum below two, the three-factor error is at most 27 times this. The integral of $(4\pi t)^{-3/2}(T/t)^n$ is $1/[40\pi^{3/2}(2n+1)]$. The rational bounds on $\pi$ use $4(\arctan(1/2)+\arctan(1/3))$ by tangent addition.

## Connection to the verifier

The new five intervals all have width below $10^{-53}$ and lie strictly inside the original intervals. The same strict containment holds separately for all eleven cosine monomials. Lines 206–222 of the audit script call [rows.py](../../certificate/upper/rows.py) lines 69–124 on each of the five unit weight vectors. Decoding each mask to an absolute sorted displacement recovers the full coefficient array $c_0J_i^+\delta_0-2J_i^+\delta_{e_1}-\widehat P_i$ after grouping. Grouping here tests equality of unconditional expectations. In particular, it allows translated choices of spin pairs in the shell. The zero-mode values in order $29,32,33,35,69$ are $1,182408/3922543,0,0,1$. Using [weights.json](../../certificate/upper/weights.json) lines 2 and 995–1016 gives exactly

$$Q_0=\frac{69557405743047146274327818123}{70164788638405222951000000000}.$$

As a normalization check, multiplying the Green integrand by $\lambda$ cancels the denominator. Therefore $6G_d-\sum_{e:\|e\|_1=1}G_{d+e}=1_{d=0}$ for the displacement integrals. At all seven distinct centres with $\|d\|_1\le3$, the recomputed interval for the left side contains the required integer and has width below $10^{-52}$.

One maintenance improvement is to keep an automated consistency check between the two copies of the integral constants. The original replay launches separate scripts. A future edit to one copy could leave both scripts internally consistent but with mismatched inputs. The unit-vector check detects that drift for the present data.
