# PC-14866 · Exponential OTO growth, clustered eigenphases and a form-factor revival in a coupled Floquet chain

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014866/). **Partial result in discrete time.** A nearest-neighbor Floquet chain has a fully hyperbolic classical limit and pre-Ehrenfest commutator growth from the classical tangent map. As the number of sites and the one-site dimension both grow, a finely tuned local splitting can give simple spectrum while confining the eigenphases to at most $R=p(p^2-1)$ narrow arcs. The phase density is uniform on macroscopic scales, yet the normalized spectral form factor revives near one at time $R$. For sectors of dimension $d\gg R$ the gap distribution normalized by the single sector mean collapses because the arcs cover very little length. The argument leaves local level repulsion and all statistics measured on the scale of the individual clusters open.

This does not give a time-independent few-body Hamiltonian with a chaotic energy shell. Its logarithm need not be local. The example uses fine tuning below the mean spacing, and does not address stability to fixed perturbations. I use [classical cat map lattices](https://arxiv.org/abs/2208.03267), [mixing of coupled cats](https://arxiv.org/abs/2401.08521), and the [short quantum period mechanism](https://arxiv.org/abs/nlin/0207060) as starting points. Compare [Magán and Wu](https://arxiv.org/abs/2411.08186) and [Kieler et al.](https://arxiv.org/abs/2605.27052). [Challenge #7261](https://github.com/OpenRSI-Foundation/physics-commons/issues/7261) concerns the full-chaos requirement. The construction uses no mixed phase space.

## 1. A hyperbolic chain

Let $p\ge7$ run over primes, $N=p-1$, $D=p^N$. On the periodic chain let $T$ be the cyclic shift and $K=6I+2(T+T^{-1})$. Compose symplectic shears on the $2N$-torus to obtain
$$
 M=\begin{pmatrix}I&2I\\0&I\end{pmatrix}
   \begin{pmatrix}I&0\\ K&I\end{pmatrix}.
$$
The transpose is equally suitable when working on Fourier labels. The $N$ real-frequency blocks have determinant one and trace $2+2\kappa$, $\kappa=6+4\cos\theta\in[2,10]$. Hence all directions belong to contracting or expanding bundles, uniformly in $N$. The classical map at each size is a mixing hyperbolic toral automorphism, in particular Bernoulli and K by the standard Bernoulli theorem for ergodic toral automorphisms. The off-diagonal shear couples adjacent sites at fixed strength. The only classical measure used is Haar volume.

Use qupits with $X|x\rangle=|x+1\rangle$, $Z|x\rangle=\omega^x|x\rangle$, $\omega=e^{2\pi i/p}$. On the chain write $W(a,b)=\omega^{a\cdot b/2}X^a Z^b$ with the inverse of two taken modulo $p$. For a symmetric integer matrix $S$ the diagonal phase $\omega^{x^T S x/2}$ acts by conjugation on labels as $(a,b)\mapsto(a,b+Sa)$. Conjugating a shear by on-site Fourier transforms gives the other orientation with the appropriate sign. Compose to obtain the Heisenberg step
$$
 U_0^\dagger W(y)U_0=W(My).
$$
The gates needed are on-site and nearest-neighbor diagonal phases and on-site Fourier gates. They take bounded depth. The classical correspondence for fixed Fourier polynomials uses the usual real-half Weyl phase instead of the modular half. These differ by $(-1)^{a\cdot b}$ on integer lifts, preserved by both even shears. The exact lift relation thus holds at fixed times as $p$ grows.

## 2. Growth from the expanding classical modes

Choose the real parts of two on-site Weyls, with labels $(e_0,0)$ for the evolved observable and $(0,e_0)$ for the static one. For $t\to\infty$, $t=o(\log p)$ set $m_t=(M^t)_{00}$, the entry on the first coordinate at site zero. Then
$$
 m_t\asymp \Lambda^t/\sqrt t,\qquad
 \Lambda=11+\sqrt{120}.
$$
Indeed the upper-left entry of the $t$-th power of each block is a sum of $\lambda^t$ and $\lambda^{-t}$ terms for $\lambda=1+\kappa+\sqrt{\kappa(\kappa+2)}$. The growing coefficient $(1+2\kappa-\lambda^{-1})/(\lambda-\lambda^{-1})$ is uniformly positive and bounded. The discrete average equals the circle integral since each entry has trigonometric degree at most $t<N$. The smooth $\log\lambda$ has a unique nondegenerate maximum modulo the period at zero. Bounding by Gaussians near that maximum and an exponentially smaller value away gives the estimate.

In normalized Hilbert-Schmidt norm the commutator squared is exactly $\sin^2(\pi m_t/p)$. Expand both real parts. The four Weyl labels in the commutator are distinct because $0<m_t<p$, and each of the four terms has modulus $|\sin(\pi m_t/p)|/2$. Thus the signal is of order $\Lambda^{2t}/(p^2 t)$ before the Ehrenfest scale. Its growth is controlled by the classical tangent map on the full torus.

## 3. A polynomial clock for an exponential Hilbert space

Over $\mathbb F_p$ the shift splits into all $p-1$ distinct nonzero elements. Each two-dimensional block of $M$ has eigenvalues in $\mathbb F_{p^2}^\times$. A possible nilpotent Jordan part is annihilated by taking an additional $p$-th power. Consequently
$$
 M^R=I\pmod p,\quad R=p(p^2-1),\qquad U_0^R=e^{i\theta_0}I.
$$
The last implication follows by commuting with every Weyl. This arithmetic resonance is compatible with a uniform limiting phase density. For any fixed $s\ge1$, $|\operatorname{Tr}U_0^s|^2$ equals the number of labels fixed by $M^s$, by taking the trace of conjugation. Only blocks with an eigenvalue satisfying $\lambda^s=1$ can contribute to the kernel of $M^s-I$. There are at most $s$ choices for $\lambda$, at most two corresponding shift eigenvalues from the quadratic equation for $\kappa$, and at most two kernel dimensions per block. Hence $|\operatorname{Tr}U_0^s|^2\le p^{4s}$. All fixed nonconstant normalized Fourier coefficients vanish in the limit.

## 4. Simple spectrum, clustering and the spectral form factor

Append a circuit of adjustable local gates in the inverse architecture of $U_0$ and a layer of on-site gates. Choose them within total operator-norm distance $D^{-2}$ of the identity (sum of gate distances) with the resulting Floquet operator $U$ simple. Such choices exist arbitrarily close. The discriminant of the characteristic polynomial is real-analytic in these gates (take absolute square). It is not identically zero on the connected product of unitary groups since one can cancel $U_0$ exactly and choose a tensor product of diagonal gates with all sums of local phases distinct. Its zero set has empty interior. No nontrivial symmetry is shared by all choices, since the last on-site gates vary independently. No claim of eliminating every size-dependent commutant is needed.

For $s$ steps the operator error is bounded by $sD^{-2}$. This preserves the pre-Ehrenfest signal, all the fixed Fourier limits, and gives
$$
 \frac{|\operatorname{Tr}U^R|^2}{D^2}\ge (1-RD^{-2})^2
$$
for sufficiently large $p$. In fact $\|U^R-e^{i\theta_0}I\|\le RD^{-2}$, so the same lower bound holds for the normalized form factor in any invariant sector, using its dimension $d$ and its restricted trace. This is a revival on a time scale polynomial in $p$ even though the total dimension is exponential in the system size.

**Clustering.** Each eigenvalue of $U$ is within $D^{-2}$ of the spectrum of the normal matrix $U_0$ by the resolvent bound. Thus all phases belong to at most $R$ disjoint arcs of angular length $O(D^{-2})$ centered on the roots of $z^R=e^{i\theta_0}$. In a sector of dimension $d\gg R$, order the phases cyclically and denote their gaps by $g_j$. At most $R$ gaps run between arcs or across the complement of their union. All others satisfy
$$
 \frac{g_j}{2\pi/d}=O(dD^{-2}).
$$
Hence for every fixed $\epsilon>0$ the fraction above $\epsilon$ tends to zero, being at most $R/d$ for large $p$. The normalized empirical mean remains one because the exceptional gaps carry almost the entire circumference.

**What this leaves open.** The sector mean $2\pi/d$ is a global scale. The estimate gives no distribution for spacings divided by a local mean inside a cluster. In particular at most $2R$ of the cyclic adjacent-gap ratios
$$
 r_j=\frac{\min(g_j,g_{j+1})}{\max(g_j,g_{j+1})}
$$
use an exceptional gap. All other ratios are unchanged by an independent common rescaling of the gaps within their respective cluster. Making the arcs narrow therefore imposes no such ratio law. Local Wigner–Dyson repulsion is compatible with this calculation. The construction establishes clustering and a spectral form-factor revival. It does not determine the splitting statistics under a generic local perturbation, or answer the continuous-time, energy-resolved question.

## Verification

The [test](check.py) checks the modular period, fixed-label kernel dimensions and initial classical entries in small examples. It does not compute large quantum spectra. See [output](check_output.txt) and [log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
