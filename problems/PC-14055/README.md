# PC-14055 · Uniform algebraic upper bound without assuming a gap

**Partial result.** For the spin-$3/2$ isotropic antiferromagnetic chain of [PC-14055](https://openrsi.foundation/openrsi-physics/commons/p/PC-014055/), put
$$
 K=1+\frac{\sqrt{13}}{2},\qquad \alpha=\frac{1}{\pi\sqrt K}.
$$
There is an absolute constant $A$ such that on every even ring with $L\ge4$, $1\le r\le L/2$,
$$
 |\langle S^z_0 S^z_r\rangle|\le A\,r^{-\alpha}.
$$
Thus the lower limit of the exponent in the question is at least $\alpha>0.19$ for any subsequential thermodynamic state, using $+\infty$ at zeros. No lower bound on the correlation or existence of an exponent is proved. The key to obtaining a power without a gap is to rotate in **imaginary time as well as space**, using a reflection bound for the induced temporal field.

## 1. A finite-volume inequality for a bond field

Set the exchange to one, write $Z=S^z$, and let $E_0$ be the ground energy. For real $h_j$ on bonds $(j,j+1)$,
$$
 H(h)=H-\sum_j h_j(Z_j+Z_{j+1})+\tfrac12\sum_j h_j^2
 \ \ge\ E_0 I.                                                     \tag{1}
$$
Here the shift is on a bond sum. A direct zero-temperature reflection argument follows.

Minimize the lowest energy over $h$. The minimum is attained by coercivity. Choose a minimizing field with the largest number of zero bonds. If a nonzero bond remains, bisect the ring across that bond and the opposite one. Use the first half basis on the left, and its spatial reflection followed by spin time reversal on the right. A normalized state is a coefficient matrix $C$, with $\operatorname{Tr} C^*C=1$. The left internal terms act by left multiplication. On the right they act by right multiplication by the reflected left operator with reversed field signs, since an individual spin becomes minus its complex conjugate and the coefficient action transposes it.

Up to a constant each cut term is $\frac12\sum_a(S_i^a+S_{i+1}^a-h_j\delta_{az})^2$. Its contribution is therefore a sum of half the squared Hilbert–Schmidt norms of
$$
 X C-C X-u C,\qquad X=X^*,\quad u=h_j\delta_{az}.
$$
Put $C=U D V^*$ with $D$ nonnegative diagonal and complete the two bases on kernels. Then
$$
 \|X C-C X-u C\|_2^2\ge
 \tfrac12\|[X,U D U^*]\|_2^2+\tfrac12\|[X,V D V^*]\|_2^2.
$$
Indeed the diagonal terms on the left are nonnegative, while for each pair of unequal indices the difference is $2d_i d_j |(U^*XU)_{ij}-(V^*XV)_{ij}|^2$. Reflect each internal field to the other half, reversing signs, and set both cut fields to zero. In the corresponding two trial states $U D U^*$ and $V D V^*$ the *average* internal energy equals the original internal energy, by the two reduced density matrices. Thus both reflected field choices also achieve the minimum. At least one has more zero bonds than the original by counting zeros in the two halves. This contradiction gives (1).

## 2. Bounding the cost of a time-dependent rotation

Take real bond variables $g_j(s)$ on $s\in\mathbb R$, tending to zero at both ends. Use $f_j=(g_j+g_{j-1})/2$ and $F(s)=\sum_j f_j(s)Z_j$. On a finite time interval the propagator
$$
 e^{F(s)}e^{-(s-t)(H-E_0)}e^{-F(t)},\qquad s\ge t,
$$
has logarithmic norm growth bounded above by the integral of
$$
 c(s)=\tfrac18\sum_j |\dot g_j|^2+
 K\sum_j\big(\cosh(f_j-f_{j+1})-1\big).                            \tag{2}
$$
In fact its left generator is $\dot F-e^F(H-E_0)e^{-F}$. By (1) with $h_j=\dot g_j/2$, $\dot F-H+E_0\le \sum_j |\dot g_j|^2/8$. In the Hermitian part of the remaining hopping term the two exponentials average to a cosh. On a bond the norm of $S^x_i S^x_{i+1}+S^y_i S^y_{i+1}$ is $K$. The total-$Z=0$ block has off-diagonals $3/2,2,3/2$, yielding that norm, and the other blocks have norms $\sqrt6,3/2,0$. The norm bound follows by differentiating the squared norm of any evolved vector.

Insert $O=S_0^+ S_r^-$ at time zero in the ground-state matrix element between imaginary times $-T,T$. The unrotated propagators leave the ground state fixed. Conjugating the two propagators as above replaces the insertion by $e^{F(0)} O e^{-F(0)}$. Choose the sign of $g$ to suppress this insertion. The norms at time $\pm T$ tend to one for fixed $L$ as $T\to\infty$. The finite even-ring ground state is a singlet, so
$$
 2|\langle Z_0 Z_r\rangle|\le \|O\|
 \exp\!\left(-|f_0(0)-f_r(0)|+\int_\mathbb R c(s)\,ds\right).           \tag{3}
$$
The continuous profile below is smooth separately on the two half-lines, sufficient for this argument.

## 3. A harmonic profile and the exponent

For $k=2\pi m/L$, $m=1,\ldots,L-1$, let $\omega_k=2\sin(k/2)$ and $v=2\sqrt K$. Up to the global sign use
$$
 g_j(s)=\frac{a}{L}\sum_{k\ne0}
 e^{ikj}\frac{1-e^{-ikr}}{\omega_k} e^{-v\omega_k|s|},
 \qquad
 I_L(r)=\frac1L\sum_{k\ne0}\frac{|1-e^{-ikr}|^2}{\omega_k}.
$$
The field is real by pairing opposite momenta. At time zero $g_0-g_r=a I_L(r)$, and replacing each $g$ by $f$ costs at most $2a$ in the difference because every single bond increment of $g$ is bounded by $2a$. The spatial quadratic energy of $f$ is no larger than that of $g$. Parseval and integration over both half-lines give
$$
 \int\left(\tfrac18\sum|\dot g|^2+\tfrac K2\sum|g_{j+1}-g_j|^2\right)ds
 =a^2\left(\frac v8+\frac K{2v}\right)I_L(r)
 =\frac{\sqrt K}{2}a^2 I_L(r).
$$
The nonlinear remainder is bounded uniformly in $L,r$ at fixed $a$. Indeed $\cosh x-1-x^2/2\le C_a x^4$ for $|x|\le2a$. The sum of the fourth powers of the increments of $f$ is bounded by the squared maximum times the sum of squares of the increments of $g$. Fourier inversion and Parseval bound those two factors by $C_a/(1+|s|)^2$ and $C_a/(1+|s|)$ respectively. Here one uses
$L^{-1}\sum_{k\ne0}e^{-v\omega_k |s|}\le C/(1+|s|)$, by $\omega_k\ge4\min(m,L-m)/L$ and the geometric series. This proves uniform integrability.

Finally $I_L(r)=(2/\pi)\ln r+O(1)$ uniformly. Pair the two ends of the Fourier sum and replace $1/(2\sin(\pi m/L))$ by $L/(2\pi m)$ for $m\le L/2$, at total normalized error $O(1)$ by the bounded remainder. The resulting sum is $(2/\pi)\sum_{m\le L/2}(1-\cos(2\pi mr/L))/m$. The tail of the infinite cosine sum beyond $L/2$ is $O((L\sin(\pi r/L))^{-1})$ by summation by parts, and its full sum is $-\ln(2\sin(\pi r/L))$. Since $r\le L/2$, the estimate follows. Taking $a=1/\sqrt K$ in (3) proves the claim.

## Context and checks

The reflection idea is in the tradition of [Dyson–Lieb–Simon, discussed in the Heisenberg-model notes](https://www.stats.ox.ac.uk/~goldschm/AZ10-Goldschmidt-Ueltschi-Windridge.pdf). Compare [Koma's gap-based decay estimates](https://arxiv.org/abs/math-ph/0505022) and [the excess-spin obstruction, Theorems 4.1 and 4.3](https://arxiv.org/abs/cond-mat/9312012). Neither a positive gap nor purity of an infinite-volume limit enters (1)–(3). [Hallberg et al.](https://arxiv.org/abs/cond-mat/9603082) study the much stronger expected scaling. No claim of literature priority is made.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [checks](check.py) test (1) on four sites, the bond constant and the integrated nonlinear action for the actual profile. [Output](check_output.txt) is diagnostic, independent of the uniform analytic estimates.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
