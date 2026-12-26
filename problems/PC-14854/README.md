# PC-14854 · Closure of the four-component spin kernels through total degree eight

[Physics Commons PC-14854](https://openrsi.foundation/openrsi-physics/commons/p/PC-014854/) asks for closure under integration of a shared spin. For polynomial inputs of degrees $n,m$ with $n+m\le8$, the output belongs to the indicated product class. In the four new degree pairs below all output zeros are simple and strictly below $-1$, even with repetitions in the input. The general conjecture, including two quintics, remains open here.

[Tomar, §4.5–4.6, Lemma 4.9 and Remark 4.12](https://hexagonmath.org/pdf/2611.01234v1) gives closure when one input is a derivative of a member of the class. This covers degrees through two on either side. For example the quadratic $(t+a)(t+b)$ with $b\ge a\ge1$ is the derivative of $(t+a)^2[(t+a)/3+(b-a)/2]$, whose three zeros are at or to the left of $-1$. Linear and constant kernels admit such primitives immediately. That paper also reports tests on individual pairs. Here a finite integer calculation certifies whole unbounded parameter orthants, including the first two-cubic case highlighted in the remark.

## Scaling and the discriminant certificate

Write $x=2t$. For each input of degree $k$ divide away its positive scalar, leaving
$$
 B_k(x)=\prod_{i=1}^k(x+2a_i),\qquad a_i=1+\sum_{j=1}^i g_j,\quad g_j\ge0.
$$
Sorting the root magnitudes gives these coordinates without excluding a single admissible polynomial. Use separate variables for the two inputs. The characters $V_j(x)=U_j(x/2)$ satisfy $V_0=1$, $V_{-1}=0$, $xV_j=V_{j+1}+V_{j-1}$. Expand $B_k=\sum b_{kj}V_j$. Multiplication by the next factor replaces $b_j$ by $b_{j-1}+2a_i b_j+b_{j+1}$ with out-of-range terms zero. In particular $b_{kj}>0$ for $0\le j\le k$.

For $n\le m$ put $D=\operatorname{lcm}(1,\ldots,n+1)$. The output times $D$ is
$$
 P(x)=\sum_{j=0}^n \frac{D}{j+1} b_{nj}(g)b_{mj}(h)V_j(x).
$$
Indeed the sphere of unit quaternions has normalized Haar measure, $a\cdot b$ is the real part of $a^{-1}b$, and these are the irreducible characters of dimensions $j+1$. Character orthogonality gives exactly the series rule (5) in the cited paper. In particular the leading coefficient never vanishes.

For reproducibility, the following is the complete finite test. Compute the discriminant of the displayed sum with $b_{nj}b_{mj}$ replaced by independent $c_j$, as $\sum_\nu d_\nu c^\nu$ over the integers. For each side form the finite matrix
$$
 M_k(\rho,\nu)=[g^\rho]\prod_{j=0}^n b_{kj}(g)^{\nu_j},
$$
keeping the union of its monomial supports. The coefficient array of the actual discriminant is $M_n\operatorname{diag}(d_\nu)M_m^T$. The recurrence above and exact polynomial multiplication suffice. The code uses the discriminant of a degree three or four univariate polynomial and Python integer dot products. Omitted rows or columns vanish identically.

| Degrees | Array size | Smallest entry |
|---|---|---:|
| 3, 3 | 80 × 80 | 2359296 |
| 3, 4 | 80 × 855 | 37748736 |
| 3, 5 | 80 × 8856 | 603979776 |
| 4, 4 | 1666 × 1666 | 1358954496000000 |

The two constant rows occur in each pairing, so strict positivity holds also on the boundary. In degree four the sign of the discriminant alone does not count the real roots. Join the given point to the origin of the orthant by a segment. The polynomial keeps its degree and has no double root anywhere on the segment. The number of real roots is constant, and the defining integral at $t=-1$ is strictly positive since the integrand is positive almost everywhere. Thus no real root crosses $x=-2$.

## Independent anchor

At zero gaps use inputs $(1+t)^n,(1+t)^m$ and evaluate the integral directly. In the term with powers $i,j$, odd total degree gives zero. For $i+j=2l$ the expectation over the shared spin is
$$
 \frac{1}{2^l(l+1)!}\sum_{k}
 \frac{i!j!}{k!\,2^{r+s}r!s!}(x/2)^k,
 \qquad 2r=i-k,\quad 2s=j-k ,
$$
summing over nonnegative integral $k,r,s$. Pairings with $k$ cross contractions give the numerator. The denominator is the Gaussian radial moment in four dimensions. Sum with the two binomial coefficients. Exact real-root counting on $(-\infty,-2)$ gives respectively $3,3,3,4$ and the endpoint values are positive. As a normalization check the anchor discriminant multiplied by $(D2^{n+m})^{2n-2}$ agrees with the constant entry of every array. This completes the continuation proof.

Run `python -B -I -X utf8 check.py` with SymPy and NumPy. See [integer certificates and anchor polynomials](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
