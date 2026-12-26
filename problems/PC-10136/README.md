# PC-10136 | A regulated Airy front carried by a protected channel

**Partial result.** For a family of homogeneous nearest-neighbor spin chains at fixed finite inverse temperature, two *local single-spin* probes have outermost small-level separation proportional to $t^{1/3}$. We obtain the entire regulated scaling function, including its temperature-dependent prefactor. The model contains an interacting XYZ chain in a field, but a nonlocal change of variables separates out a free channel. Its protection is a substantial restriction. This does **not** settle generic diffusion, or give a counterexample under a definition of nonintegrability that excludes every such channel.

## Model and theorem

Each site carries a charge spin with Pauli $Z_j=1-2n_j$ and a bath spin with Pauli $X^b_j,Y^b_j,Z^b_j=1-2m_j$ (the last equality defines $m_j$). Start on a finite open segment, with
\[
 H_c=\mu\sum n_j-\sum_j(\sigma_j^+\sigma_{j+1}^-+\text{h.c.}),\qquad
 G=\sum_{j,u=x,y,z}J_u\sigma^b_{u,j}\sigma^b_{u,j+1}
        +g\sum_j Z^b_j,\quad
 L=(-1)^{\sum_{i<j}n_i m_j}.
\]
Here the field term in $G$ occurs only once. The physical Hamiltonian is $H=L(H_c+G)L$. Explicitly, each hopping term acquires $Z^b_{j+1}$, each bath $XX,YY$ term acquires $Z_j$, and diagonal terms are unchanged. These signs follow by flipping the two participating bits in the exponent of $L$. This specifies translation-invariant bulk interactions without any string in $H$. Take $W=X^b_0,V_x=X^b_x$. All limits below take the boundaries to infinity at fixed $x,t$ first.

Choose nonzero $J_x,J_y,J_z,g$ with $J_x\ne J_y$. Choose the overall scale of $G$ small enough that a Lieb–Robinson velocity of the bath is less than 2 and $2\beta j_*<1$, with $j_* = |g|+2\sum |J_u|$. This is a nonempty open set of bath parameters for every fixed $0<\beta<\infty$. The second condition simplifies the imaginary-time estimates. $\mu$ is any fixed real number. The standalone bath has the absence of translationally invariant finite-range higher charges proved by [Shiraishi](https://arxiv.org/pdf/1803.02637). That result does not transfer to the full system, which retains the charge-sector integrals.

There is a precise sense in which local integrals cannot resolve the bath in every sector. Close the physical bulk terms periodically on $N$ sites for this observation only. They commute with the charge number. For fixed bath couplings, outside a countable set of $\mu$ the energy spectra of different number sectors are disjoint for every finite $N$. Indeed each sector's eigenvalues shift linearly with its own integer slope. Every conserved operator then preserves the empty-charge sector, where the Hamiltonian is exactly the periodic XYZ bath. Projecting a translation-invariant range-$k$ sum onto this sector gives a translation-invariant bath sum of range at most $k$. By the cited theorem, for $k\le N/2$ its range can always be reduced to at most two. Consequently the dimension of the span of these restricted charges is bounded independently of $N$, even when the allowed ranges grow up to $N/2$. This observation neither removes the free integrals on other sectors nor proves chaotic transport.

Let $h$ be one-particle hopping on the infinite line with symbol $\mu-2\cos k$, $D=e^{-\beta h/2}$, $S_0=1-2\,1_{j\ge0}$, and define
\[
 f=(1+e^{\beta\mu})^{-1},\quad
 d=\det\!\left[1+(1+D^2)^{-1}D(S_0 D S_0-D)\right],\quad
 b=\lim_{\Lambda\uparrow\mathbb Z}
 \operatorname{Tr}\big(\rho_G^{1/2}X^b_0\rho_G^{1/2} X^b_0\big).
\]
Here $\rho_G$ is the normalized finite bath Gibbs state. Both $d,b$ are positive. On $L^2(0,\infty)$ let $H_s$ have kernel $\mathrm{Ai}(s+u+v)$ and $K_s=H_s^2$. At $x=2t+s t^{1/3}+o(t^{1/3})$ the regulated squared commutator of the question has limit
\[
 \boxed{\mathcal C_\beta(s)=2 b^2 d^2
  \left\{1-\det[1-16 f(1-f)K_s(1-K_s)]\right\}.}
\]
Convergence holds locally uniformly in $s$ for integer-rounded $x$. For $0<c_1<c_2<\mathcal C_\beta(0)$, set $x_c(t)=\max\{x\ge 0:C_\beta(x,t)\ge c\}$. Then
\[
 x_{c_1}(t)-x_{c_2}(t)
   =[\mathcal C_\beta^{-1}(c_1)-\mathcal C_\beta^{-1}(c_2)]t^{1/3}
        +o(t^{1/3}),
\]
using the decreasing branch on $s\ge0$. The profile has $\log\mathcal C_\beta(s)=-4s^{3/2}/3+O(\log s)$ at large positive $s$. This gives $p=1/2$ in the edge-scaling sense. The tail statement takes the edge limit first.

## Derivation

### 1. The bath stays behind this front

Conjugating by $L$ turns $X^b_j$ into $X^b_j$ times charge parity strictly to its left. In the transformed Gibbs state, charge and bath are independent. Write $Y=X^b_0(t)$ under $G$, $V=X^b_x$, and call the two parity operators $A,B$, with $A$ evolved by $H_c$. Near and ahead of $2t$ the commutator is
\[
 [A\otimes Y,B\otimes V]=[A,B]\otimes YV+BA\otimes[Y,V].
\]
The remainder has exponentially small operator norm by the [Lieb–Robinson bound](https://arxiv.org/pdf/math-ph/0506030). Its regulated norm is at most its operator norm by Schatten Hölder. The squared norm thus factorizes up to an exponentially small additive error.

For the bath factor write $\theta(O)=e^{\beta G/2} O e^{-\beta G/2}$. Its regulated square is $\langle\theta(V)\theta(Y)YV\rangle_G$. To control locality, starting at a single site, the sum of norms in the $r$th nested commutator with $G$ is at most $(2j_*)^r r!$ because each branch has support on at most $r+1$ sites after $r$ steps. The imaginary-time series therefore has exponentially small tails outside radius $R$. Since $\theta(Y)=\theta(X^b_0)(t)$, truncate the initial imaginary-time series at a small fixed fraction of $t$, then use the real-time locality bound to approximate both evolved operators inside radius $v't$ with $v_{\rm LR}<v'<2$. This last approximation follows by averaging over exterior site unitaries and summing the commutator bound. The two groups around 0 and $x$ are separated by a distance proportional to $t$. Commuting them into pairs and using [one-dimensional thermal clustering, Theorem I](https://arxiv.org/pdf/2104.04419) leaves $b^2+o(1)$ by stationarity. The same argument gives the thermodynamic limit at fixed time by quasi-locality. In the energy basis $b$ is the limit of the average of $e^{-\beta(E_j-E_i)/2}$ with weights $p_i |X^b_{ij}|^2$. Jensen gives the uniform lower bound $\exp[-\beta\|X^b_0 G X^b_0-G\|/2]$.

### 2. Keep both copies of the regulator

The open-chain Jordan–Wigner map gives $H_c=d\Gamma(h)$ in fermion notation. Put
\[
 U_t=e^{iht},\quad P=U_t1_{j<0}U_t^\dagger,\quad Q=1_{j\ge x},
 \quad R=1-2P,\quad S=1-2Q,\quad a=SR.
\]
$A=\Gamma(R)$ while $B$ can be taken as $\Gamma(S)$ since total parity is central for these operators and cancels in the squared norm. In finite volume the exterior-power trace identity $\operatorname{Tr}\Gamma(M)=\det(1+M)$ gives the charge answer $2\operatorname{Re}(T-U)$ with
\[
 T=\frac{\det(1+D a D a^\dagger)}{\det(1+D^2)},\qquad
 U=\frac{\det(1+D a D a)}{\det(1+D^2)}.
\]
Indeed the two diagonal norm terms coincide by cyclicity, and the cross terms are conjugates. See also [Klich](https://arxiv.org/pdf/cond-mat/0209642). Set $G_c=D a D a^\dagger$ and $W_2=a^2-1=4(QP-PQ)a$. Then
\[
 T=\det[1+(1+D^2)^{-1}(G_c-D^2)],\qquad
 U/T=\det[1+(1+G_c)^{-1} G_c W_2].
\]
No extensive determinants are divided in infinite volume. The expressions on the right are relative Fredholm determinants. At fixed $x>0,t$, the cut commutators of $D,U_t$ are trace class by expanding the exponentials and using the finite-rank commutator of $h$ with a cut. For the same reason they converge in trace norm from open segments, as every fixed polynomial commutator stabilizes and the exponential series tails are uniformly summable. $QP$ uses just a cut commutator of $U_t$ since the unevolved half-lines are disjoint. Other bounded factors converge strongly together with their adjoints, sufficient when multiplying a trace-class factor. The inverse of $1+G_c$ is uniformly bounded since $G_c$ is similar via $D^{1/2}$ to the positive operator $D^{1/2}a D a^\dagger D^{1/2}$. This also proves $d\ne 0$ for the single cut. Positivity follows by continuity from $\beta=0$.

### 3. Trace-norm localization of the overlap

Write $\ell=t^{1/3}$ and $s_t=(x-2t)/\ell$. From $-1-k$ to $x+j$, $j,k\ge0$, the matrix of $Q U_t1_{j<0}$ is, up to the phase $e^{i\mu t}(-i)^{x+1+j+k}$,
\[
 (H_t^{\rm lat})_{jk}=J_{x+1+j+k}(2t).
\]
For the phase-stripped matrix use the integral of $\exp[i n\theta-2it\sin\theta]$ over a period, divided by $2\pi$, and shift to $\theta=(u+i)/\ell$. Periodicity cancels the sides. The integrand is a rank-one kernel built from the two factors $\ell^{-1/2}e^{(iu-1)j/\ell}$ and $\ell^{-1/2}e^{(iu-1)k/\ell}$ and a scalar bounded by
\[
 C e^{-s_t-c u^2},\qquad |u|\le\pi\ell.
\]
This follows from $2t\sinh(1/\ell)=2t/\ell+O(1)$ and $1-\cos(u/\ell)\ge 2u^2/(\pi\ell)^2$. Both vectors have bounded norm. Embedding lattice coordinates as normalized step functions of mesh $1/\ell$, the vectors converge in $L^2$ for each $u$. The scalar including $1/(2\pi)$ converges to $\exp[i s(u+i)+i(u+i)^3/3]/(2\pi)$ if $s_t\to s$. Dominated convergence in trace norm gives $H_t^{\rm lat}\to H_s$. In particular $\|QP\|_1\le C e^{-s_t}$ uniformly even far ahead, and the overlap of any single fixed input site near the left cut with the right half-line has norm $O(\ell^{-1/2}e^{-s_t})$ (a fixed displacement merely shifts the index).

For bounded $s_t$, reinserting phases gives
\[
 \|(h-\mu)QP\|_1+\|(h-\mu)PQ\|_1=o(1).
\]
For the first term apply $h-\mu$ to the left vector with phase $(-i)^j$. Its bulk neighbors cancel to $O_u(1/\ell)$ in norm and the boundary costs $O(\ell^{-1/2})$. For the adjoint overlap the conjugate phase $i^k$ at negative sites gives the same estimate. The extra $U_t$ in $PQ$ commutes with $h$. Integrate using the same domination. This is the step that allows a single Fermi factor at energy $\mu$ despite the regulator.

### 4. Separate the cut factors from the front

Write
\[
 a D a^\dagger-D=S(RDR-D)S+(SDS-D).
\]
The first defect inside parentheses is a fixed trace-class cut defect transported by $U_t$ and the second is a translated copy. In the first term the outer $S$ factors can be dropped to $o(1)$ in trace norm by the single-site estimate of step 3 and finite-rank approximation. After left multiplication by $(1+D^2)^{-1}D$, the product of the two resulting defects tends to zero in trace norm. Indeed one may approximate both underlying trace-class operators by finite sums of localized dyads. Matrix elements between translated and evolved fixed vectors vanish by the Bessel bound for localized pairs, extended by density since the propagator is unitary. The left multiplier commutes with translation and evolution. Multiplicativity and trace-norm continuity of the Fredholm determinant now give $T\to d^2$.

For $F_0=D^2/(1+D^2)$, step 3 implies $\|(F_0-f)W_2\|_1=o(1)$ by the bounded divided difference on the band. Also
\[
 \|(G_c-D^2)(1+D^2)^{-1}W_2\|_1=o(1).
\]
To see this, insert the same two finite-rank approximations. For an evolved or translated test vector on the left of $W_2$, project first onto $|h-\mu|<\epsilon$. Its projected norm goes to zero with $\epsilon$ uniformly in translation and evolution because $h$ has no atom at $\mu$. On the complement use $\|(h-\mu)W_2\|_1/\epsilon$. The bounded function of $h$ causes no change. The inverse resolvent identity thus allows replacing $(1+G_c)^{-1}G_c W_2$ by $fW_2$ in the determinant to $o(1)$.

In each nontrivial two-projection plane with eigenvalue $\lambda$ of $QPQ$, $a$ rotates by twice the angle whose squared cosine is $\lambda$. The two-dimensional determinant of $1+f(a^2-1)$ is $1-16 f(1-f)\lambda(1-\lambda)$. Common eigenspaces contribute one. This argument applies first in finite volume and passes to the relative determinants by the convergence above. The eigenvalues used are the squared singular values of $H_t^{\rm lat}$. Step 3 now gives the stated result.

### 5. Fixed levels and the scope of the exponent

$K_s$ is the compression to $[s,\infty)$ of the Airy kernel $\int_0^\infty\mathrm{Ai}(u+w)\mathrm{Ai}(v+w)\,dw$ in translated coordinates. Hence each eigenvalue decreases weakly with $s$ by min–max, while the trace $\int_0^\infty r\,\mathrm{Ai}(s+r)^2 dr$ decreases strictly. For $s\ge0$ all eigenvalues are less than $1/2$ since the shifted Airy contour gives $|\mathrm{Ai}(z)|\le e^{1/3-z}/(2\sqrt{\pi})$ for real $z\ge0$. Consequently the displayed profile is strictly decreasing there and tends to zero. The trace estimate $\|QP\|_1\le Ce^{-s_t}$, bounded regulator inverses, $0<T\le1$, and the bath commutator bound exclude distant outer crossings. Local uniform convergence then proves the claim about fixed levels without assuming finite-time monotonicity.

At large $s$, the determinant deficit is asymptotic to $16 f(1-f)\operatorname{Tr}K_s$. Shifting the Airy contour to height $\sqrt z$ gives $\mathrm{Ai}(z)\sim z^{-1/4}e^{-2z^{3/2}/3}/(2\sqrt\pi)$ by Gaussian rescaling. Inserting this into the trace, whose contributing $r$ scale is $s^{-1/2}$, gives the logarithmic tail stated above.

## What is and is not inferred

The free-particle Airy edge itself is familiar from [Eisler and Rácz](https://arxiv.org/pdf/1211.2321). The calculation here treats **two thermal half weights** and a local spin commutator, with two nontrivial cut factors, a bath norm, and the polynomial $K_s(1-K_s)$. It gives a finite-height contour test, which the broadening of a single decaying propagator alone would not imply. [Xu and Swingle](https://arxiv.org/pdf/1805.05376) motivate the front-exponent comparison and [Sahu and Swingle](https://arxiv.org/pdf/2005.10814) discuss temperature and regulator dependence. The result persists under variations of the specified couplings preserving the decomposition and velocity gap. It offers no stability argument for scattering between the two transformed legs. The generic question remains open.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The checks compare exact Fock-space traces and one-particle determinants, test the string transformation, and compare the reduced lattice overlap with its Airy limit. They are independent finite tests of parts of the proof.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
