# PC-91046 · A zero-temperature construction of the representing potential at critical integrability

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091046/) · [Proposal #9369](https://github.com/OpenRSI-Foundation/physics-commons/issues/9369) · [Record](log.md) · [Test](check.py) · [Output](check_output.txt)

**Proposed complete proof, alternative A.** On a flat torus of dimension $d\ge3$, let $\rho$ be continuous, bounded away from zero and in $W^{2,d/2}$, of integer mass $N\ge2$. There is a real scalar $v\in L^{d/2}$ giving $\rho$ as an ensemble ground density of the spinless noninteracting system with kinetic operator $-\Delta$. For smooth $\rho$ the potential can be chosen smooth.

**Overlap.** The [FormalChem preprint, Theorem 8B(2)](https://aixiv.online/pdf/2612.09705v1#page=27) already claims the conclusion of the question in three dimensions as part of a broader theory for $W^{2,p}$ densities, $2<p<3$, including spin multiplicity one and zero interaction. At zero interaction, doubling the Hamiltonian with kinetic term $-\Delta/2$ preserves all ground states and converts the potential to $v=2v_{\rm paper}$ in the convention here. I do not certify that argument or claim priority for A. Here is a direct zero-temperature proof with the critical exponent $d/2$ under continuity, also in higher dimensions. The key step is a feasible variation into one new orbital. It enforces the order of the occupied levels before any regularity of the potential is known.

## 1. Weighted constrained search

Write $d\mu=\rho\,dx$ and take real functions throughout the construction. Minimize

$$
 K(V)=\int|\nabla V|^2\,d\mu,\qquad
 |V(x)|^2=1,\qquad B=\int V\otimes V\,d\mu\le I
$$

over $H^1$ maps to a separable real Hilbert space, allowing countably many components. The actual orbitals with the square roots of their occupations included are $\sqrt\rho V_i$. Their kinetic trace is $K(V)+\int|\nabla\sqrt\rho|^2dx$ by the unit constraint. Sobolev embedding gives $\nabla\rho\in L^d$, so the products are legitimate.

For feasibility choose an odd $M>N$ and the first $M$ real trigonometric modes (constant and complete sine-cosine pairs), orthonormal for uniform probability on a circle. Evaluate at the angle given by $2\pi$ times the cumulative distribution of the first coordinate under $\mu/N$. This angle is Lipschitz modulo $2\pi$ and uniform under $\mu/N$. Dividing the modes by $\sqrt M$ gives unit length and Gram matrix $(N/M)I$.

For compactness use $\gamma=\sum_i |V_i\rangle\langle V_i|$ on $L^2(\mu)$. Its nonzero spectrum agrees with that of $B$, hence $0\le\gamma\le I$, $\operatorname{Tr}\gamma=N$, and $\operatorname{Tr}(g\gamma)=\int g\,d\mu$ for bounded multiplication operators $g$. The trace against the nonnegative weighted Laplacian defined by the form $\int|\nabla f|^2d\mu$ equals $K(V)$ by spectral expansion. This Laplacian has compact resolvent by equivalence of norms and Rellich. Off the first $j$ eigenvectors the trace mass is bounded by the kinetic bound divided by eigenvalue $j+1$. The trace norm of each cross block is at most the square root of $N$ times the square root of this tail mass, by factoring through $\sqrt\gamma$. Thus a minimizing sequence has a trace-norm convergent subsequence. The constraints pass to the limit, and finite spectral truncations give lower semicontinuity of kinetic energy. Factoring the limit in its eigenbasis gives a minimizer with mutually orthogonal nonzero components. The bounded-multiplier tests give the pointwise constraint a.e. We discard zero components.

## 2. The active Gram block

Let $S$ index the components of squared norm one in $L^2(\mu)$, with $m=|S|\le N$, and put $Y=V_S$. On the other coordinates $I-B$ has a positive gap by compactness. For bounded $H^1$ tangent fields $W$ with $V\cdot W=0$, put

$$
 M(W)=\int(W_S\otimes Y+Y\otimes W_S)\,d\mu.
$$

If $m<N$, the range is all symmetric $m\times m$ matrices. If $m=N$, all components are active and the range is the traceless symmetric matrices. Indeed, if symmetric $D$ annihilates the range, extend it by zero elsewhere and test with $W=DV-(V\cdot DV)V$. This gives $\int|W|^2d\mu=0$. Then $V\cdot DV$ is an $H^1$ scalar taking values in a finite spectrum, hence constant by connectedness (its weak gradient vanishes). Since $B$ has zero kernel on the retained coordinates, $DV=cV$ forces $D=cI$, with $c=0$ if any coordinate is inactive.

Consequently there is a symmetric $A\ge0$ supported on $S$ such that

$$
 K'(V)W+\operatorname{tr}(A M(W))=0
 \tag{1}
$$

on all tangents. Here and below a trace over the active block uses the restriction of $A$.

* If $0<m<N$, every direction with $M(W)<0$ is feasible to first order by the path $(V+tW)/|V+tW|$, $t>0$ small. The inactive gap controls the $O(t^2)$ Schur correction from off-diagonal blocks. Thus $K'(V)W\ge0$ on these directions. Adding arbitrary multiples of a kernel direction shows that the derivative factors through $M$. Its sign on negative definite matrices gives (1). For $m=0$ both signs are feasible and $A=0$.
* If $m=N$, use the same normalization adding finitely many tangent corrections whose images form a basis of the traceless symmetric matrices. The normalized Gram matrix has trace $N$ identically. The implicit function theorem applied to its traceless part supplies a path of Gram matrix $I$ with derivative $W$ for every $M(W)=0$, since the correction coefficients have zero first derivatives. The maps are smooth in these finitely many parameters by boundedness and the lower bound on the normalization denominator. Thus (1) holds up to a free scalar shift of $A$. Choose its smallest eigenvalue to be zero.

Rotate the active coordinates to diagonalize $A$, with diagonal $a_i$ extended by zero. Testing (1) with $\Phi-(V\cdot\Phi)V$ yields, for bounded $H^1$ tests,

$$
 -\operatorname{div}(\rho\nabla V_i)=\rho(Q-a_i)V_i,\qquad
 Q=|\nabla V|^2+V\cdot AV\in L^1,\quad Q\ge0.
 \tag{2}
$$

## 3. Proving the level ordering

For every real bounded $f\in H^1$ I claim

$$
 \int (|\nabla f|^2-Q f^2)\,d\mu+c^TAc\ge0,\qquad
 c=\int fY\,d\mu.
 \tag{3}
$$

Adjoin a fresh coordinate and take

$$
 V_t=\left(\sqrt{1-t f^2}\,\frac{V+tW}{|V+tW|},\ \sqrt t f\right),
 \qquad R=\int f^2 Y\otimes Y\,d\mu.
$$

For $t\downarrow0$ the active block of $I-B_t$ is $t(R-M(W))+O(t^2)$. Its off-diagonal blocks to the old inactive space and the new coordinate are $O(t)$ and $-\sqrt t\,c+O(t^{3/2})$, respectively. On their sum the complementary block has inverse converging in norm to the old inverse direct-summed with $1$. Thus the Schur complement is

$$
 t(R-M(W)-cc^T)+o(t).
$$

These estimates hold in operator norm by boundedness and the Gram integral. Select $M(W)=R-cc^T-L$ with $L>0$, ensuring feasibility for small positive $t$.

* For $m<N$ take $L=\epsilon I$, with the empty block omitted if $m=0$.
* For $m=N$ we need $\operatorname{tr}L=\|f\|_{L^2(\mu)}^2-|c|^2$. If positive, choose positive definite matrices of this trace approaching one supported on a zero eigenvector of $A$. If zero, $f$ already belongs to the active span and (3) holds with equality by (2).

In both cases $\operatorname{tr}(AL)$ can approach zero. For each fixed choice, the energy derivative from the right equals

$$
 \int|\nabla f|^2\,d\mu+K'(V)W-\int f^2|\nabla V|^2\,d\mu
 =\int (|\nabla f|^2-Qf^2)\,d\mu+c^TAc+\operatorname{tr}(AL).
$$

Here $V\cdot\nabla V=0$ removes the derivative of the scalar rescaling in the cross term. The first-order expansion of the old coordinates holds in $H^1$ by boundedness and the product rule. Minimality, then the limit in $L$, prove (3). Dropping the Schur correction $cc^T$ would miss the occupied-level term.

## 4. Removing the singular multiplier

Let $a=\max_i a_i$. By Bessel's inequality (3) implies positivity of the form with integrand $|\nabla f|^2+(a-Q)f^2$ on bounded $H^1$ functions. A component with $a_i=a$ attains zero by (2), and so does its absolute value $h$. Polarization against bounded tests gives (2) for $h$ with $a_i=a$.

In particular $h$ is bounded below by a positive constant. Indeed $h(x)\cos(\sqrt a\,s)$ on a thin slab about $s=0$ is a nonnegative nonzero supersolution of $-\operatorname{div}_{x,s}(\rho\nabla_{x,s})$ because the residual is $\rho Qh\cos(\sqrt a\,s)\ge0$. The weak Harnack inequality on overlapping interior balls and compactness give the assertion. Only a supersolution inequality with bounded uniformly elliptic coefficient is used here.

Set $w_i=V_i/h$ and $b=\rho h^2$. Subtracting the two weak equations tested by $h\phi$ and $V_i\phi$ gives

$$
 -\operatorname{div}(b\nabla w_i)=(a-a_i)b w_i.
 \tag{4}
$$

The $w_i$ are nonzero and mutually orthogonal in $L^2(b\,dx)$. The coefficient is bounded above and below, so the operator of this form has compact resolvent there. Since $a-a_i\in[0,a]$, only finitely many components remain. Moreover $e^{\sqrt{a-a_i}\,s} w_i(x)$ solves the homogeneous divergence equation with coefficient $b$ in one extra dimension. Interior De Giorgi–Nash regularity gives Hölder continuous representatives. Hence $h=(\sum_i w_i^2)^{-1/2}$ is Hölder continuous (the sum is at least one), and $b$ is continuous. For the two local elliptic steps see the [density and oscillation estimates, Theorems 2 and 3](https://www.math.stonybrook.edu/~cschnell/pdf/notes/nashmoser.pdf). For the density estimate one can add a positive constant to the lifted supersolution, rescale a positive-measure superlevel set, then let the constant decrease to zero.

Here are details of the endpoint bootstrap. For (4) with bounded right side $F$, continuity of $b$ gives $\nabla w\in L^r$ for every finite $r\ge2$. To see this, localize by a smooth cutoff $\eta$ in a ball with $|b-b_0|\le\delta$ for a fixed positive $b_0$. For $u=\eta w$,

$$
 -b_0\Delta u=\operatorname{div}((b-b_0)\nabla u)
 -\operatorname{div}(bw\nabla\eta)+\eta F-b\nabla w\cdot\nabla\eta .
$$

Set the first coefficient difference to zero outside the ball. If $\nabla w\in L^p$, the last two scalar terms together have zero mean and lie in $L^p$. Applying $\nabla(-b_0\Delta)^{-1}$ on the torus, their contribution is in $L^r$ for $1/r>1/p-1/d$ by the Laplace $W^{2,p}$ estimate and Sobolev embedding. The cutoff divergence contributes to all finite $L^r$ by Calderón–Zygmund. The first term is an operator on $\nabla u$ of norm $\le C_r\delta$ on $L^r$, also small on $L^2$. Pick $\delta$ small for both and invert by the same Neumann series. Uniqueness in $L^2$ identifies the $L^r$ result. Starting at $p=2$, finite covers and finitely many increases of exponent prove the claim for each fixed $r$. Consequently $\nabla h,\nabla V_i$ also lie in every finite $L^r$, so $Q\in L^{d/2}$. For smooth $\rho$ one can now expand (4) as a Laplace equation with right side $(a-a_i)w_i+\nabla\log b\cdot\nabla w_i$ for $-\Delta w_i$. This belongs to every finite $L^p$. Taking $p>d$ and using $b=\rho/\sum_i w_i^2$ gives smoothness by repeated elliptic regularity.

## 5. Recovering the physical Hamiltonian

Put $s_0=\sqrt\rho$ and

$$
 v=\Delta s_0/s_0-Q.
$$

The chain rule, $\nabla\rho\in L^d$ and the positive lower bound give $v\in L^{d/2}$. Multiplication by $s_0$ maps $L^2(\mu)$ unitarily onto $L^2(dx)$ and is an isomorphism on $H^1$ by Sobolev embedding, also for the reciprocal. Integration by parts gives

$$
 \int (|\nabla(s_0 f)|^2+v|s_0 f|^2)\,dx
 =\int (|\nabla f|^2-Q|f|^2)\,d\mu.
$$

All forms now extend continuously to $H^1$ by Hölder and Sobolev, and real inequalities extend to complex tests by splitting real and imaginary parts. By (2), $s_0 V_i$ have energies $-a_i$. By (3) the form is nonnegative on the orthogonal complement of those with $a_i>0$. Thus every negative level is filled, only zero levels can be fractionally occupied, and the occupations $\int V_i^2d\mu$ sum to $N$. This is precisely ground filling, including the case of a gap after the last occupied negative level.

The occupations on the zero shell are a convex combination of zero-one occupations with the same integer sum (a vertex cannot have two fractional entries). Mixing the corresponding Slater determinants produces $\rho=s_0^2|V|^2$ and attains the Lieb supremum by the variational principle. The compact torus and uniform positivity were essential here. The reasoning makes no assertion for decaying densities in free space or interacting ground ensembles.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
