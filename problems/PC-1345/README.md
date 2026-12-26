# PC-1345 · Two replica tests and the endpoint of the matched overlap law

For the [ternary mixture](https://openrsi.foundation/openrsi-physics/commons/p/PC-001345/) we obtain a finite-size constraint at **any** overlap threshold and a joint size and temperature asymptotic in a narrow window next to $Q=1$. Both apply along deterministic cooling sequences, including fixed multiples of $T_K(N)$ whenever that prescription exists. The second result concerns a smaller window than the observed high-overlap peak. Neither result determines its mass or establishes an amorphous thermodynamic limit.

We use the equilibrium measure and continuous translation optimization of the question, with the kernel of [Jung, Ozawa, Biroli and Berthier, supplement VI, (S27)–(S29)](https://arxiv.org/pdf/2507.03590#page=16). We allow all particle assignments. We also give the specialization to assignments restricted by species. We use symmetric pair scores, e.g. taking the best score among tied optimal assignments.

## 1. What a nontrivial replica limit cannot satisfy

At each size choose a deterministic threshold $q$. For iid equilibrium replicas write $A_{ij}={\bf1}_{\{Q_{ij}>q\}}$, $H(X_1)=\Pr(A_{12}=1\mid X_1)$, $p=\mathbb E H$, and $v=\operatorname{Var} H$. The reference is an ordinary equilibrium configuration. No disorder or random choice of a common state is shared by all replicas. Then
$$
 \mathbb E A_{12}A_{13}=p^2+v,\qquad \mathbb E A_{23}A_{14}=p^2.
$$
Use the [Ghirlanda–Guerra identities as formulated by Panchenko](https://arxiv.org/pdf/1112.1003#page=1) only as a test. For a function $f$ of the first $n$ replicas their proposed value for $\mathbb E f A_{1,n+1}$ is $(p\mathbb E f+\sum_{i=2}^n\mathbb E f A_{1i})/n$. With $(n,f)=(2,A_{12}),(3,A_{23})$, the actual values minus the proposed values are
$$
 d_2=v-p(1-p)/2,\qquad d_3=-2v/3,\qquad
 \max(|d_2|,|d_3|)\ge p(1-p)/5.                              \tag{1}
$$
The inequality follows from $d_2+3d_3/2=-p(1-p)/2$. At a continuity point of a limiting pair law the indicator products also pass to any joint replica limit. Every non-point-mass limit has such a threshold with $0<p<1$ in the limit. Hence a nontrivial **full** Ghirlanda–Guerra array is excluded under this deterministic sampling protocol. This argument needs no positive definiteness of the matched overlap.

The bound is sharp for general deterministic replica laws. Take an equivalence relation on two classes of weights $u,1-u$. Then $p=1-2u(1-u)$ and $v=u(1-u)(1-2u)^2$. Equality holds for $u(1-u)=1/7$. A two-peak marginal or an ultrametric hierarchy in a single system is compatible with failure of these identities. A common random environment averaged *after* sampling the replicas would also change the second equality above. Thus (1) distinguishes a specific ensemble prediction from classifications based only on support.

## 2. A shrinking window with explicit reference dependence

Let $N$ tend through multiples of 11, $\ell^2=N/1.19$, $\beta=1/T\ge1$ arbitrary and $0<a_0(T)<\infty$. Take
$$
 0<\delta\le N^{-20}\beta^{-2},\quad
 c=(a_0^{-2}+100)/2,\quad \rho=\sqrt{N\delta/c},\quad
 B=\frac{N\pi^{N-1}\rho^{2N-2}}{(N-1)!\,\ell^{2N-2}} .
$$
Let $\mu$ be normalized product area on the labeled torus and $f=e^{-\beta U}/\int e^{-\beta U}d\mu$ its Gibbs density for the specified smoothed pair potential. Write $G$ for the product of the eight square isometries fixing the origin and the assignment group. Define
$$
 w(x)=|G|^{-1}\sum_{g\in G} f(gx),\qquad
 H_\delta(x)=\Pr(Q(x,X_2)\ge1-\delta),\qquad
 Z_p=\int w^p\,d\mu .
$$
The orbit average $w$ matters for unrestricted relabeling since the energy depends on species. Both $w$ and $H_\delta$ are invariant under $G$, so their statistics under $f$ equal those under $w$. We show
$$
 \mathbb E\left|\log H_\delta(X_1)-\log(|G|B)-\log w(X_1)\right|=o(1),
 \qquad
 \mathbb E H_\delta(X_1)^k=(|G|B)^k Z_{k+1}(1+o(1))               \tag{2}
$$
for every fixed positive integer $k$. In particular the pair tail uses $Z_2$, and the reference relative variance plus one is asymptotic to $Z_3/Z_2^2$. The difference between the annealed log mass and the mean log mass is
$$
 \log Z_2-\int w\log w\,d\mu+o(1).
$$
For species-preserving assignment $w=f$, and $Z_p=\mathcal Z(p\beta)/\mathcal Z(\beta)^p$ with the labeled, normalized partition function. The log-mass formula concerns a window, whereas equal depths use the quenched potential at its two minima.

### Geometry

For the quotient distance between two labeled configurations minimize the Euclidean norm of their minimum-image displacement vector over common translations. For each $gx$ the ball of quotient radius $r\ll\ell$ consists of a common translation plus a displacement $h$ orthogonal to the diagonal translation plane, $\|h\|\le r$. This parameterization is unique modulo periods since two such displacements can differ only by a constant vector modulo $\ell$, hence by a constant vector when $4r<\ell$, and both have zero sum. The area of the translation torus is $N\ell^2$. The normalized volume at $r=\rho$ is exactly $B$.

The event defining $H_\delta$ contains the union of these balls of radius $\rho$ over $G$. Indeed the assignment minimizing squared distance at the chosen translation only reduces its sum, and $1-F(s)\le cs^2$. Conversely each kernel loss is at most $N\delta$, so both Gaussian exponents in its definition are $O(N\delta)$. Taylor expansion gives $1-F(s)\ge cs^2(1-CN\delta)$ there. Thus the event is contained in the union at radius $\rho_+=\rho(1+CN\delta)$ with a suitable absolute $C$. The volume ratio is $1+O(N^2\delta)$.

Call a reference exceptional if two distinct centers have quotient distance at most $2\rho_+$. Then, after applying the inverse of one symmetry, some nonidentity $(D,\pi)$ nearly preserves $x$ up to translation. In particular
$$
 x_{\pi i}-x_{\pi j}-D(x_i-x_j)
$$
is within $4\rho_+$ of zero modulo periods for every pair. At least one of these linear forms is nonzero as a formal expression. Otherwise $\pi$ would preserve every unordered pair, hence be the identity for $N\ge3$, and $D$ would be the identity too. It therefore suffices to test $O(N^4)$ scalar forms, each with some coefficient of magnitude 1 or 2. This avoids a factorial loss.

### Estimates uniform in the temperature sequence

Write $d$ for the closest separation in $x$. Constants below are uniform in the assignment. The finite list of smoothed potentials gives
$$
 U(gx)\ge c_1 d^{-12}-C_1 N^2,\qquad
 |\nabla U(gx)|\le C N^2(1+d^{-13}),\qquad |U(gx)|\le C N^2(1+d^{-12}).
$$
The first inequality uses the closest pair and the finite lower bound for every remaining pair. A square grid of $\lceil\sqrt N\rceil^2$ points has spacing bounded below. Restricting each labeled particle to a small fixed disk around a distinct grid point gives $\mathcal Z(\beta)\ge e^{-C\beta N^2}$ since the volume cost is at most $O(N\log N)$ in the logarithm. Thus $w\le\exp(C\beta N^2-c_1\beta d^{-12})$.

Under $w^p/Z_p$ for fixed $p\ge1$,
$$
 \mathbb E_p d^{-a}\le C_{p,a} N^{a/6},\qquad
 \|\nabla w\|_p\le C_p K\|w\|_p,\qquad K=\beta N^{25/6}.
$$
For the first estimate split at $d^{-12}=C' N^2$ for large $C'$, use $Z_p\ge1$ and exponential decay on the upper part. For the second, $\nabla\log w$ is a convex combination of the log gradients of the summands. Collision sets have zero measure and the Gibbs density extends with vanishing derivatives there. It follows by Hölder that $\|\nabla(w^p/Z_p)\|_1\le C_p K$.

Along any coordinate circle a density is bounded by its line average plus the integral of its absolute derivative. Conditional on all the other coordinates in the volume integral, the selected scalar form restricts that coordinate to intervals of total length $O(\rho)$. Integrating the line bound and summing the forms gives exceptional probability at most $C_p N^4 K\rho$ under $w^p/Z_p$.

### Moments and logarithms

Let $A_r w$ denote averaging the translated argument $w(x+h)$ over the centered displacement ball. Common translations already preserve $w$. The sum of the Gibbs masses of the labeled balls is exactly $|G|B(r/\rho)^{2N-2}A_r w(x)$ by invariance of the displacement ball. Moreover
$$
 \|A_r w-w\|_p\le r\|\nabla w\|_p
$$
by integrating the derivative along a segment and using translation invariance of $\mu$. With $Y=H_\delta/(|G|B)$ the upper bound $Y\le(1+O(N^2\delta))A_{\rho_+}w$ always holds. The lower bound $Y\ge A_\rho w$ holds off the exceptional set. Hence
$$
 \|Y-w\|_p/\|w\|_p\le C_p(N^2\delta+K\rho+(N^4K\rho)^{1/p})=o(1).
$$
Use $p=k+1$, expand $Y^k-w^k$ and apply Hölder under $\mu$ with the additional factor $w$. This proves the moment assertion.

For the log comparison, variations of $\log w$ at displacement at most $\rho_+$ are bounded above by $C\beta N^2\rho(1+d^{-13})$. When $d>4\rho_+$ integrate the gradient bound, and otherwise use the absolute energy bound at the center and the global energy lower bound elsewhere, since $1+d^{-12}\le C\rho d^{-13}$ in the latter case. For a lower estimate restrict the inner balls to radius $\min(\rho,d/4)$, where the gradient bound applies. On the exceptional set the union has at least the sum of the masses divided by $|G|$. Thus the absolute log error in (2) has expectation bounded by
$$
 C(N^2\delta + K\rho + N\rho\,\mathbb E_1 d^{-1}
       +\log |G|\ N^4 K\rho).
$$
Here the third term uses $\log^+(4\rho/d)\le4\rho/d$. Since $\rho\le C\beta^{-1} N^{-19/2}$ and $\log|G|=O(N\log N)$, the bound tends to zero.

The small window is a sufficient regime for controlling orbit multiplicities and energy variations. Extending it to a fixed threshold between the peaks, determining the scaling of $T_K(N)$ and distinguishing one-step, multistep and continuous support there require further information.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [check](check.py) tests the replica constraint, assignment geometry, and the tube coefficient with a solvable density. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
