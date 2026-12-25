# PC-8343 · A moment threshold for a Born-weighted boundary probe

## What is classified

For the finite-dimensional monitored Haar circuit in [PC-8343](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8343), we give an exact restriction on how a family of multifractal strip exponents can be measured. A Haar-encoded Bell ancilla has a moment spectrum which **stops changing above order three** in the long-strip decay rate. This effect comes from the boundary preparation and Born weighting. The underlying transfer-matrix spectrum need not stop changing there.

This is a partial result about one operational probe of the requested spectrum. It does not identify the bulk logarithmic CFT, the critical rate or the numerical central charge. We use the ratio of the two leading squared singular values as in the transfer approach of [Zabalo et al.](https://arxiv.org/abs/2107.03393), with the initial condition and averaging specified below. For background see [Jian et al.](https://arxiv.org/abs/1908.08051), [Kumar et al.](https://arxiv.org/abs/2310.03078) and [weak-measurement comparisons](https://arxiv.org/abs/2404.02968).

## 1. A finite-volume comparison independent of Hilbert space dimension

Use any strip width with input space of dimension $D\ge4$. Fix the brickwork unitaries and projective measurement masks. Let $K_m$ be the time-ordered Kraus map for an outcome record $m$ across the strip. The baseline law is the physical outcome distribution for the maximally mixed input,
$$
 p_m=\operatorname{Tr}K_m^\dagger K_m/D,\qquad
 Q_m=\frac{K_m^\dagger K_m}{\operatorname{Tr}K_m^\dagger K_m}.
$$
Omit records with $p_m=0$. Put $z=1-\lambda_1(Q_m)$, eigenvalues in decreasing order. Sample instead a Haar isometry $V:\mathbb C^2\to\mathbb C^D$ independently of the circuit. Entangle a reference qubit with the two codewords $V|0\rangle,V|1\rangle$ in a Bell state. On the normalized conditional reference state $\rho$ measure $R=4\det\rho=2(1-\operatorname{Tr}\rho^2)$.

Let $\mathbb E_{\rm code}$ include the encoding, **its own** Born probabilities and the gate and mask draws. Write $\mathbb E_0$ for the baseline with the same gates and masks. For every real $s>0$,
$$
 \mathbb E_{\rm code} R^s\asymp_s\mathbb E_0 f_s(z),\qquad
 f_s(z)=
 \begin{cases}
 z^s & 0<s<3,\\
 z^3(1+\log(1/z))&s=3,\\
 z^3&s>3,
 \end{cases}                                                    \tag{1}
$$
with $f_s(0)=0$. Constants are independent of the strip, measurement rate, criticality and $D$. In fact the comparison holds record by record after weighting. This global Haar code is a prescribed boundary state, distinct from attaching a reference locally to an unrandomized product state.

To prove (1) fix $Q=Q_m$. Set $M=D V^\dagger Q V$. Conditional on $V$ the outcome probability is $p_m\operatorname{Tr}M/2$ and $\rho=M^T/\operatorname{Tr}M$. Hence it suffices to bound
$$
 \mathbb E_V \left[\frac{\operatorname{Tr}M}{2}
       \left(\frac{4\det M}{(\operatorname{Tr} M)^2}\right)^s\right].       \tag{2}
$$
This likelihood factor cannot be dropped. The same calculation works for any instrument with one Kraus operator per retained record, including the projective dynamics of the question.

## 2. Haar compression estimates

Use an eigenbasis of $Q$, and write $u_i=V^\dagger e_i$, $X=D\|u_1\|^2$. The squared length of two coordinates of a complex Haar unit vector has distribution $\mathrm{Beta}(2,D-2)$, by normalizing independent complex Gaussians and using exponential squared moduli. Thus $X$ has density
$$
 \frac{(D-1)(D-2)}{D^2}\,x(1-x/D)^{D-3},\quad 0<x<D.
$$
This is bounded above by $x e^{-x/4}$ and below by $c x$ on $(0,1)$ for an absolute $c>0$. All fixed positive moments are bounded uniformly in $D$.

For $0<z\le1/2$ write
$$
 M=(1-z)X ee^\dagger+zB,\quad e=u_1/\|u_1\|,\quad
 B=\sum_{i>1}(\lambda_i/z)D u_i u_i^\dagger,\quad Y=\operatorname{Tr} B .
$$
Conditional on $u_1$, the remaining rows are a Haar isometry in $D-1$ dimensions multiplied on the right by $(I-u_1u_1^\dagger)^{1/2}$, by invariance under the remaining unitaries. In particular
$$
 \mathbb E[B\mid u_1]=\frac{D}{D-1}(I-u_1u_1^\dagger),\qquad
 \mathbb E[Y^k\mid u_1]\le C_k\quad(k\ge1).
$$
The latter follows by convexity from the same row-length law in dimension $D-1$, since the right multiplier is contractive and $D/(D-1)$ bounded. If $e_\perp$ is any perpendicular unit vector, $e_\perp^\dagger B e_\perp$ has conditional mean at least one and bounded second moment. By Cauchy–Schwarz its probability of being at least $1/2$ is bounded below. Taking a sufficiently large fixed $C$ and using Markov, the event
$$
 e_\perp^\dagger B e_\perp\ge1/2,\qquad Y\le C
$$
still has probability uniformly bounded below conditionally on $u_1$.

Since the smaller eigenvalue of $M$ is at most $zY$, its normalized determinant ratio in (2) is at most $\min(1,8zY/X)$. For $X\le z$ use just the ratio bound one and the conditional mean of $Y$, giving $O(z^3)$ after integration against the density. For $X>z$ the conditional expectation in (2) is at most $C_s z^s X^{1-s}$ by the moment estimates. Integrating gives an upper bound by
$$
 C_s\left[z^3+z^s\int_z^\infty x^{2-s}e^{-x/4}\,dx\right]\le C'_s f_s(z).
$$
For the reverse bound restrict to the event above and $z\le X\le1$. On this set $\operatorname{Tr}M\asymp X$ and $\det M\ge(1-z)Xz e_\perp^\dagger B e_\perp$. This yields at least $c_s z^s\int_z^1 x^{2-s}\,dx$, comparable to $f_s(z)$ throughout $0<z\le1/2$. At $z=0$ the matrix has rank at most one.

If $z>1/2$, $\operatorname{Tr}M$ has uniformly bounded moments by convexity of the row sum, and mean two. The mean determinant is
$$
 \mathbb E\det M=\frac{D}{D-1}(1-\operatorname{Tr} Q^2).
$$
Indeed the squared two-row minors of $V$ sum to one by Cauchy–Binet and have identical expectations. This mean is at least $1/2$ since $\operatorname{Tr}Q^2\le\lambda_1$. The second moment of the determinant is bounded by a fourth trace moment. As above, with uniformly positive probability the determinant is bounded below and trace bounded above, so (2) is bounded below by a positive constant. It is at most one by the mean trace. This completes (1).

## 3. Consequences for strip spectra

Let $G=\lambda_2(Q)/\lambda_1(Q)$, the ratio of the two largest squared singular values of the record map. At fixed width,
$$
 G/D\le z\le (D-1)G.
$$
For $s=3$ put $M_3=\mathbb E_0 z^3$. Concavity of $-x\log x$ gives
$$
 M_3\le \mathbb E_0 f_3(z)\le M_3(1+\tfrac13\log(1/M_3)).
$$
Thus for strip time $T$ tending to infinity first at fixed width, the upper and lower exponential decay rates of $\mathbb E_{\rm code} R^s$ agree with those of $\mathbb E_0 G^{\min(s,3)}$. The logarithmic correction contributes zero to any finite rate and preserves infinite rates, since $\log(1+x)=o(x)$. This covers nonexistence of a limiting rate by comparison along subsequences. If the rates are multiplied by the same width and anisotropy conversion and the critical width limit exists, the same identification holds for scaling dimensions. For simultaneous limits one should use (1) with $z$, since replacing $z$ by $G$ may cost a factor exponential in width.

The proof involves positive moments only. For projective monitoring at a positive rate, a fully measured layer has positive probability at fixed width and collapses the record map to rank at most one. Thus unregularized logarithmic averages can already equal $-\infty$. The result neither assumes a nonzero typical gap correlator on every sample nor justifies analytic continuation of integer replicas. It separates a boundary effect from the unknown intrinsic multifractal spectrum.

## Checks

Run `python -I -B -X utf8 check.py` with SciPy. The test integrates (2) for spectra $(1-z,z/(D-1),\ldots,z/(D-1))$ using the exact beta density. It verifies normalization and probes the power and logarithmic factors at several moment orders. The general comparison is analytic.
