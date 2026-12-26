# PC-10880 · Weak-disorder comparison through a two-copy partition function

**Partial theorem.** In the normalizations of the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010880/), let $M$ be the number of edges and $Z_\omega$ the partition function. On any finite graph, including the requested free boxes, for $u\ge4\beta\ge4$,
$$
 \frac{\mathbb E Z_\omega^2}{(\mathbb E Z_\omega)^2}
 \le \exp(C\beta^3 M/u^2).                                               \tag{1}
$$
For any spin observable of modulus at most one, the quenched average differs from its annealed value by at most the square root of the right side minus one **inside the root**. The annealed law is an ordinary ferromagnetic $O(4)$ model with one auxiliary spin on each edge. In particular the comparison is small already for $u\gg\beta^{3/2}\sqrt M$.

On **even cubic tori** of dimension $d\ge3$ this yields
$$
 \mathbb E\langle s_x\cdot s_y\rangle_\omega
 \ge 1-C_d/\beta-C_d\beta^2 M/u^2-\sqrt{\exp(C\beta^3 M/u^2)-1}             \tag{2}
$$
for any two sites, where $s$ denotes the real four-vector. Thus a size-dependent approach to the clean limit suffices on tori. The reflection step below uses periodic boundaries and the error grows with volume. Free-box order at fixed $u$ remains open here.

[Garban and Spencer, §5](https://arxiv.org/pdf/2109.01617) prove order on the Nishimori line. The present comparison goes towards large $u$ at fixed $\beta$ and does not use a matched-temperature identity. For background on infrared bounds beyond the usual spin kernel see [the torus Villain-type analysis](https://arxiv.org/abs/2611.41598).

## 1. One edge and its two-copy correction

Use unit quaternions and Haar probability measure. Set $q=U_i U_j^\dagger=(t,w)$ with $w\in\mathbb R^3$. Half the trace in the edge weight equals the real four-dimensional dot product $\Omega\cdot q$ and $t=s_i\cdot s_j$. Write
$$
 B(r)=\int e^{2r a_0}\,da=\sum_{j\ge0}\frac{r^{2j}}{j!(j+1)!},
 \quad b=\log B,\qquad
 P(v)=b(|u e_0+\beta v|)-b(u).
$$
The series follows by integrating the first coordinate density $2\sqrt{1-a_0^2}/\pi$. The annealed edge factor is
$$
 F(t)=e^{P(q)}=B(\sqrt{u^2+\beta^2+2u\beta t})/B(u)
 =\int e^{2u a\cdot s_i+2\beta a\cdot s_j}\,da/B(u).
$$
The last formula follows by rotational invariance. For $r\ge1$, $b'(r)=2+O(1/r)$, $0\le b''(r)\le C/r^2$. Indeed under the tilt the first two moments of $1-a_0$ are $O(r^{-1})$ and $O(r^{-2})$ by bounding its density factor $\sqrt{y(2-y)}$ above by $\sqrt{2y}$ and below on $[0,1/r]$ by $\sqrt y$. Differentiate the log integral to get the mean and variance bounds.

For $|v|\le2$, expanding the norm and using those derivative estimates uniformly gives
$$
 P(v)=\beta b'(u)v_0+(\beta^2/u)|v_\perp|^2+O(\beta^3/u^2).
$$
Indeed the quadratic transverse term of the norm is $\beta^2|v_\perp|^2/(2u)$ and its remainder is $O(\beta^3/u^2)$ since the norm stays above $u/2$. The cost of replacing $b'(u)$ by 2 in that quadratic term and the Taylor remainder of $b$ are $O(\beta^2/u^2)$. Consequently for two unit quaternions
$$
 P(q+q')-P(q)-P(q')=(2\beta^2/u) w\cdot w'+O(\beta^3/u^2).                \tag{3}
$$
For $f=\log F$ one also has $f'(t)=2\beta+O(\beta^2/u)$ and $|f''(t)|\le C\beta^2/u$ on $[-1,1]$, by differentiation.

## 2. Absorbing the mixed term by a rotation

Fix the second spin configuration and choose on each edge a unit quaternion with imaginary part $\delta=(\beta/u)w'$ and positive real part. Rotate the first configuration's edge argument to
$$
 t'=\sqrt{1-|\delta|^2}\,t+\delta\cdot w.
$$
This is $s_i\cdot R_e s_j$ for the corresponding left multiplication. The derivative bounds give
$$
 f(t')-f(t)=(2\beta^2/u) w\cdot w'+O(\beta^3/u^2).
$$
The product integral over the first spins of the rotated $F$ factors is bounded above by its unrotated value. To prove this insert the auxiliary spin representation, rotating the $s_j$ leg of each auxiliary spin by $R_e$. Expand the exponentials of bilinear forms in powers. Every even moment tensor of a uniform sphere vector is a positive constant times a sum over pairings of Kronecker deltas, by Gaussian polar decomposition. Odd moments vanish. Contractions produce closed strands, each contributing the trace of a product of orthogonal matrices or their transposes. Its absolute value is at most four, attained without rotations. The series are absolutely integrable on the finite graph, proving the comparison.

Average the two-copy Boltzmann weight bond by bond. By (3) it is bounded by $e^{C\beta^3 M/u^2}$ times the product of the first rotated and the second ordinary annealed integrands. Integrate in that order to get (1). The annealed observable equals the quenched expectation reweighted by $Z_\omega/\mathbb E Z_\omega$, so Cauchy–Schwarz proves the error bound.

## 3. A translation kernel on the torus

The annealed edge factor extends from unit-spin differences to a positive definite kernel on all of $\mathbb R^4$. Put $A=(u+\beta)^2$, $D=u\beta$. Up to a positive constant the extension is
$$
 K(x)=\sum_{j\ge0}\frac{(A-D|x|^2)^j}{j!(j+1)!}
 =\sum_{k\ge0}\frac{A^k}{k!(k+1)!}
   \sum_{m\ge0}\frac{(-D|x|^2)^m}{m!(k+2)_m}.
$$
Here $(k+2)_m$ is a rising factorial. The inner sum is the characteristic function at $2\sqrt D x$ of the first four coordinates of a uniform unit vector in dimension $2k+4$, by its even moments. This gives positive definiteness even outside the range of physical differences.

For real vector shifts $h_i$, integrate $\prod K(s_i+h_i-s_j-h_j)$ over all spins. This integral is maximal at constant $h$. Indeed reflection through opposite bond planes on an even torus splits it into two halves. On the crossing edges the characteristic-function representation gives a Hilbert inner product over independent frequencies, since reflected differences pair complex conjugates. Cauchy–Schwarz bounds the absolute integral by the geometric mean of the two integrals obtained by reflecting each half into the other. One can restrict each $h_i$ to the finite set of its initial values. Among absolute maximizers choose one with the most neighboring equal shifts. A cut crossing any unequal pair would strictly increase that count on average across the two reflected maximizers, since every crossing becomes equal. Thus a constant assignment maximizes, with positive integral.

Differentiate twice at zero in the direction $h$. Near zero the kernel is positive and its logarithm up to a constant is $f(1-|x|^2/2)$. With $\nabla$ denoting edge differences and expectation in the annealed model,
$$
 \left\langle\left(\sum_e f'(t_e)\nabla s_e\cdot\nabla h_e\right)^2\right\rangle
 \le C\beta\sum_e|\nabla h_e|^2.
$$
This follows since the second log derivative on an edge is $-f'|\nabla h|^2+f''(\nabla s\cdot\nabla h)^2$. Use $h$ in a single component given by the solution of the graph Poisson equation with right side $\delta_x-\delta_y$. Its Dirichlet energy is bounded by $C_d$ uniformly, by summing the reciprocal nonzero Laplacian eigenvalues divided by volume (near frequency zero the singularity is $|k|^{-2}$). Replacing $f'$ by $2\beta$ costs at most $C_d\beta^2\sqrt M/u$ inside the square by Cauchy–Schwarz. Summing the four component bounds and using $1-s_x\cdot s_y=|s_x-s_y|^2/2$ gives (2) by (1).

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) · [Results](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
