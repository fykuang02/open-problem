# PC-1295 · Strict lowering at every finite pair cutoff for finite-range interactions

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001295/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

Take a nonzero real radial $V\in C_c^\infty(\mathbb R^3)$ in the impurity-relative coordinate. Use either the local potential or **only its s wave**, $W=\Pi_0 V\Pi_0$, where $\Pi_0$ averages over angles. In momentum variables their respective kernels, with measure $d^3k/(2\pi)^3$ and $\hbar=1$, are

$$
w(k,l)=\widehat V(k-l),\qquad
w(k,l)=\int_{SO(3)}\widehat V(k-Rl)\,dR
$$

with probability Haar measure. Multiplying by any nonzero coupling is allowed. This includes weak attractive finite-range interactions on the polaron side. For every fixed finite $s$, in the sea excitation representation,

$$
E_s(p)-E_{s+1}(p)\ge d_s>0
$$

uniformly for $p$ in compact sets. The bound also holds uniformly in all sufficiently large periodic boxes with the corresponding discretized kernels, so it survives thermodynamic limits of box infima whenever these exist. No minimizer assumption is needed. I also obtain the weak-coupling curvature for $s=1$.

[Lan and Lobo, open problems](https://arxiv.org/pdf/1404.3220#page=6) discuss the strict ordering assumption and soft-pair obstruction. The step here is a quantitative exterior multiplication bound that prevents the last occupied sector from decoupling. It needs nontrivial radial structure even for the s wave. It does **not** cover a rank-one separable kernel or a renormalized zero-range interaction. See [Griesemer and Linden](https://arxiv.org/abs/1805.07229) for the distinct contact setting and [Hennebichler et al.](https://arxiv.org/abs/2606.21567) for the moving-polaron context.

## 1. Sector operator and a uniform lower bound

Write $H$ for the occupied ball of radius $k_F>0$, $P$ for its complement. In the frame of the impurity, the $j$-pair space is

$$
\wedge^j L^2(P)\otimes\wedge^j\overline{L^2(H)},\quad
T_j(p)=\sum_{i=1}^j\frac{|k_i|^2-|h_i|^2}{2m}
 +\frac{|p-\sum_i(k_i-h_i)|^2}{2M}.
$$

Here $m,M>0$ are bath and impurity masses. The second term follows by subtracting the bath momentum from the total, taking a centered filled sea. Normal order the bath one-body operator $W$ relative to this sea. After removing its common sea expectation, the diagonal interaction $B_j$ is the sum of $j$ copies of $PWP$ minus $j$ copies of the transpose on holes of $HWH$, bounded by $2j\|W\|$. The only off-diagonal blocks are pair creation $R$ with kernel $r=w|_{P\times H}$ and its adjoint. In separate particle and hole exterior algebras this is simultaneous wedge insertion, up to a removable sector sign. Antisymmetrization is a contraction, so on sector $j$,

$$
\|R\|\le(j+1)\|r\|_2,\qquad
\int_{P\times H}(1+|k|^2)|r(k,h)|^2<\infty .
$$

Use momentum spacing $2\pi/L$, ball occupation and matrix entries $L^{-3}w(k,l)$ in boxes. All the bounds above are uniform for $L\ge1$ with a common operator norm bound, since the row and column sums of the absolute kernel are bounded by lattice sums of translated rapidly decreasing functions, uniformly also in the rotation. Step embeddings on momentum cells give Hilbert–Schmidt convergence of the off-diagonal kernels by dominated convergence, including the weight above. Thus each fixed singular value converges.

The kernel $r$ has infinite rank. For the local case any linear dependence among columns for distinct $h$ would extend from $P$ to all $k$ by real analyticity. Fourier inversion would make a sum of distinct exponentials vanish on the nonempty open set where $V\ne0$. For the projected case choose distinct radii $|h|$. The exponentials become $\sin(|h||x|)/(|h||x|)$, independent by analytic continuation and the Vandermonde system from their first Taylor coefficients in $|x|^2$. A finite-rank kernel would have almost every column in one finite-dimensional space, impossible in either case.

Fix $s$. Take the first $n=2s+1$ nonzero singular pairs of $r$ as active modes and split $R=A+B$ into active and remaining terms. Their active coefficients are bounded above and away from zero also in large boxes. On active modes with unit coefficients write $L_+=\sum_{i=1}^n a_i^\dagger b_i^\dagger$, creating a particle and a hole. The elementary occupation algebra gives

$$
[L_+^\dagger,L_+]=n-N_{\mathrm{active}},
$$

since different paired indices commute and each contributes $1-a_i^\dagger a_i-b_i^\dagger b_i$. Hence $\|L_+x\|\ge\|x\|$ on active degree at most $2s$. Conjugating by the exterior lift of the diagonal rescaling of active particle modes by their singular values gives $A$. The rescaling and its inverse have bounded norms on this finite algebra, uniformly in large boxes. Tensoring with inactive modes preserves the resulting bound $\|Ax\|\ge c\|x\|$.

Decompose $x$ in sector $s$ by total inactive degree $\ell$, using projections $P_\ell$. As $A$ preserves and $B$ raises this degree by two,

$$
c\|x_\ell\|\le\|P_\ell Rx\|+(s+1)\|r\|_2\|x_{\ell-2}\|.
$$

Starting with zero for negative indices and iterating through $2s$ gives $\|Rx\|\ge c_s\|x\|$ with $c_s>0$. Moreover

$$
\|(1+T_{s+1})^{1/2}Rx\|\le C_s\|(1+T_s)^{1/2}x\|.
$$

Indeed before antisymmetrization the new recoil numerator is bounded by twice the old one plus $2|k-h|^2$ for the added pair. Use the weighted kernel estimate and the commutation of the new kinetic energy with antisymmetrization.

## 2. Strictness without compactness

At each fixed cutoff the interaction is bounded, and vacuum upper bounds and kinetic positivity give uniform two-sided energy bounds on compact momentum sets. Thus normalized near-minimizers have uniformly bounded kinetic expectation. For $s=0$ the top component is the vacuum itself. Inductively, assume $E_{s-1}-E_s\ge d_{s-1}>0$. Write $u=\|\psi_s\|$ for the top norm of a normalized near-minimizer at cutoff $s$. Separation of the two blocks gives

$$
\langle\psi,\mathcal H\psi\rangle
 \ge E_{s-1}(1-u^2)-C_s(u^2+u).
$$

For error below $d_{s-1}/2$ this bounds $u$ away from zero. Put $y=R\psi_s$. Its norm is bounded below, and both its norm and kinetic expectation are bounded above. In the enlarged space the trial vector $\psi\oplus(-\epsilon y)$ has Rayleigh quotient minus $E_s$ equal to

$$
\frac{\langle\psi,\mathcal H\psi\rangle-E_s
 -2\epsilon\|y\|^2+\epsilon^2\langle y,(T_{s+1}+B_{s+1}-E_s)y\rangle}
 {1+\epsilon^2\|y\|^2}.
$$

A sufficiently small fixed positive $\epsilon$ followed by vanishing variational error proves the claimed uniform strict step. The constants can deteriorate with $s$ or as the range shrinks.

## 3. One-pair curvature at weak coupling

Now put a coupling $\lambda$ in front of $W$ and set $T=T_1(0)$, $B=B_1$, $D=e\cdot(k-h)$ for a unit vector $e$. At $p=xe$ subtract the common sea shift and $x^2/(2M)$. The resulting blocks are

$$
\begin{pmatrix}0&\lambda r^\dagger\\ \lambda r& Q-xD/M\end{pmatrix},
\qquad Q=T+\lambda B .
$$

Uniformly for $\delta>0$, the absolute kernel of $B(T+\delta)^{-1}$ has bounded row sums. For the particle term use $T(l,h)\ge |l-h|^2/(2M)$ and the bound $\sup_a\int |\widehat V(u)|/|a-u|^2\,du<\infty$, splitting at distance one. Rotation of the integration variable gives the same bound for the s wave. The hole term works with $k$ held fixed. Schur's test with weight $(T+\delta)^{-1/2}$ gives the same uniform norm bound on $(T+\delta)^{-1/2}B(T+\delta)^{-1/2}$. Hence $Q\ge(1-C|\lambda|)T$ in form sense.

For sufficiently small nonzero $|\lambda|$ the ground energy at zero is $-\delta<0$ after subtraction, by strictness. This is an isolated simple eigenvalue because the compression off the vacuum is nonnegative and the coupling finite rank. It remains analytic near zero by isolated-eigenvalue perturbation since $D^2\le2MT$. Parity kills the first derivative. With $G=(Q+\delta)^{-1}$, the binding shift at $x$ obeys $\delta(x)=\lambda^2\langle r,(Q-xD/M+\delta(x))^{-1}r\rangle$. Differentiating twice gives

$$
E_1''(0)=\frac1M-\frac{2\lambda^2}{M^2}
 \frac{\langle DGr,G DGr\rangle}{1+\lambda^2\|Gr\|^2}.
$$

Here $T^{-1}\in L^2(P\times H)$. Large momenta give an integrable $|k|^{-4}$ tail after squaring. For $q=|k-h|$ small put $d=h\cdot\widehat{k-h}+q/2>0$. The allowed transverse area of the hole slice is at most $2\pi qd$ by subtracting the two ball cross sections. The integral near zero is bounded by

$$
C\int_0^1 q^2\,dq\int_0^{k_F+1}\frac{qd}{(qd+q^2)^2}\,dd<\infty .
$$

Since $\delta\to0$ by bounded perturbation, the row-sum bound and Neumann series give $Gr=(T+\delta)^{-1}(1+\lambda B(T+\delta)^{-1})^{-1}r\to T^{-1}r$ in $L^2$ by domination. Writing $A=(T+\delta)^{-1/2}$, the identity $(BA^2)^j=BA(ABA)^{j-1}A$ for $j\ge1$ gives convergence of the same series on $L^2$ for fixed $\delta$, hence it represents the indicated resolvent. The sandwiched inverse $(T+\delta)^{1/2}G(T+\delta)^{1/2}$ tends to identity in norm and $D/\sqrt{T+\delta}$ is uniformly bounded. Consequently

$$
E_1''(0)=\frac1M-\frac{2\lambda^2}{M^2}\int_{P\times H}\frac{D^2|r|^2}{T^3}+o(\lambda^2).
$$

The positive loss coefficient agrees with formal second-order differentiation of the on-shell Born self-energy, whose only intermediate states have one pair. This argument controls the actual truncated eigenvalue. It leaves open the higher-cutoff curvatures, their limit and the analytic status of the physical pole. Strict lowering alone gives no uniform control over soft continua.

## Checks

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The tests build signed wedge matrices, include the rank-one failure mode, then compare the Schur formula with finite differences of a finite one-pair matrix and check approach to the Born coefficient. The momentum sample checks algebra only.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
