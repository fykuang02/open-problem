# PC-3651 · A slow mode inside the perturbed light cone

**Partial result.** I give a homogeneous qubit gate with mixing on *every fixed-width light ray* at the dual-unitary point. After changing every gate by the same $e^{i\epsilon W}$ a two-point function at displacement $n-2$ after $n$ layers has decay exponent tending to $-\log(0.96402758\ldots)$, slower than the exponent from the one-site right-moving channel spectral radius $-\log(0.76159416\ldots)$. This compares channel rates, since the chosen $Y,Y$ probes have zero right-edge signal at the reference. The interior leading amplitude vanishes quadratically at the reference. At $n\sim\epsilon^{-2}$, $\epsilon\downarrow0$, every fixed Taylor truncation of the correlator has relative error tending to one. Expanding a logarithmic rate through order two instead gives relative error $O(\epsilon)$ there. The method treats arbitrary fixed setbacks under a finite spectral condition.

The setback stays fixed. I do not obtain a gap uniform in the setback, control throughout the interior at fixed velocity, or a common expansion also treating the OTOC and form factor. Failure of the ordinary Taylor truncation leaves room for other resummations.

## 1. Transfer with two retained wires

Propagate operators by $X\mapsto U X U^\dagger$, with the gate direction chosen accordingly. Start at site 0. The first layer acts on even-odd pairs, subsequent layers stagger. Normalize the Hilbert–Schmidt pairing and each partial trace by the relevant dimensions. Let
$$
 F(A\otimes B)=\mathrm{tr}_1[U(A\otimes B)U^\dagger],
 \qquad G(B)=U(B\otimes I)U^\dagger,\qquad
 T=(F\otimes 1)(1\otimes G).
$$
Here $1$ denotes the identity superoperator. For the two-point coefficient of $A_0$ at $B_{n-2}$,
$$
 C_n=\langle B\otimes I,T^{n-1}(I\otimes A)\rangle.
 \tag{1}
$$
Indeed retain the last three sites $j-2,j-1,j$ at step $j$. No influence from farther left can enter this window moving at unit speed. At the right is a fresh identity. At the next step apply the two gates, discarding the first wire. This acts as $(1\otimes G)(F\otimes 1)$. The first step on $I,I,A$ returns $I,G(A)$, and in the final measurement $G$ is traced, preserving the trace. This proves (1) even away from dual unitarity. For a general fixed setback retain a sufficiently long odd window, using the same update on all its pairs. Trace preservation and unitality allow removal of the all-identity direction.

## 2. The reference and its mixing

Write $X,Y,Z$ for Pauli matrices and $R_a(u)=e^{-iu\sigma_a/2}$. Set
$$
 x=e^{-1},\quad \theta=2\arctan x,\quad
 \phi=\pi-2\arctan x^2,\quad
 V=R_y(\phi),\qquad R=R_y(\theta)R_z(-\pi/2).
$$
Use
$$
 U_0=(V\otimes R)\,\mathrm{SWAP}\,e^{-i\pi Z\otimes Z/4},
 \quad W=-(I+X+Y)\otimes Y,\qquad U=U_0e^{i\epsilon W}.
$$
The swap with phases is a permutation with phases under space reshuffling, and the local rotations preserve its dual unitarity.

Here is a check of the mixing assumption beyond single sites. For any fixed odd window on the right-moving ray, the update just described is a Hilbert–Schmidt contraction. In Pauli coefficients its matrix entries are rational functions of $x$ with rational coefficients, by the half-angle formulas for the rotations on three-vectors. Use the analogous update on the opposite ray. On the traceless space of dimension $D$, for either update $S$, the condition
$$
 \det[I-(S^D)^\dagger S^D]\ne0
$$
suffices for exponential decay. Since $e^{-1}$ is transcendental, it suffices to check the condition at $x=1$, separately for each size.

At 1 both rotations are Clifford. The update sends each Pauli string to zero or another signed Pauli string. If a nonidentity string survives $D$ steps, a string must repeat up to sign because there are $D$ possibilities. Moreover no nontrivial output was ever discarded, since tracing it would have killed the string. Thus there would be a nonzero finite bit pattern evolving periodically in a light-speed frame.

For completeness, in a gate let $(a,b)$ be the exponents of $X,Z$ on the left input and $(u,v)$ those on the right, over $\mathbb F_2$ and ignoring phases. The right and left outputs, in this order, are
$$
 M(a,b,u,v)=(b+u,a,\ v+a+u,u).
$$
This follows by adding $a+u$ to each $Z$ exponent before the swap, then applying the rotations. Encode finite patterns by Laurent polynomials in a delay variable $z$, one cell per gate. In a right-moving frame the right output feeds the next left input in its cell, the left output the next right input one cell behind. The update is $\operatorname{diag}(1,1,z,z)M$. For left motion use $\operatorname{diag}(z,z,1,1)M$ with the cell orientation reversed. A nonzero finite periodic pattern would give an eigenvalue $\lambda$ over an algebraic closure of $\mathbb F_2(z)$ with $\lambda^m=1$ for some $m$, hence constant. Evaluating the characteristic polynomial at $z=0$ forces $\lambda=1$ for the first update and $\lambda^2+\lambda+1=0$ for the second. But at $z=1$ the equations for $M$ imply
$$
 (\lambda+\lambda^{-1})a=u,\qquad
 (\lambda+\lambda^{-1}+1)u=a ,
$$
excluding both possibilities. This proves the determinant test, as distinct surviving basis strings remain orthogonal. Arbitrary fixed local probes on either ray fit in a sufficiently large window after a fixed shift of its endpoint to match the pairing. The argument gives no uniform decay rate in that width.

## 3. Why a wider mode wins

Also denote by $R,V$ the corresponding three-dimensional rotations. Put $c=\cos\theta$, $h=\cos\phi<0$, $s=\sin\phi$, $M_1=R e_z e_z^\mathsf{T}$ and $N=R(e_z\times\cdot)$. At $\epsilon=0$, identifying a traceless matrix with a three-vector,
$$
 \begin{aligned}
 F(A\otimes I)&=M_1 A, & F(I\otimes B)&=0,\\
 F(A\otimes B)&=B_z N A,\qquad&
 G(B)&=I\otimes M_1 B+(Ve_z)\otimes N B .
 \end{aligned}
$$
These follow by conjugating the Pauli basis. Hence $T_0$ on the traceless pair is block diagonal, with two copies of $M_1$ and a block $M_1\otimes M_1+h N\otimes N$. On the last block $Y\otimes Y$ is both left and right eigenvector with eigenvalue $h$. The two sectors with exactly one $Y$ have only $hc,0$. In the remaining plane product space the nonzero eigenvalues are those of
$$
 \begin{pmatrix}
 hc^2 & 1-c^2\\ h(1-c^2)&c^2
 \end{pmatrix}
$$
by taking the $XX,ZZ$ components (the inputs $XZ,ZX$ are killed). The bounds $0.76<c<0.77$, $-0.97<h<-0.96$ put these last two roots in $(-0.5,0.5)$ by the quadratic formula. Thus $h$ is simple, larger in modulus than every competing mode, and is invisible to both boundaries of (1).

Use $A=B=Y$ in (1). Write $l=Y\otimes I$, $r=I\otimes Y$, $v=Y\otimes Y$. Then $l^\dagger T_0=0$ and $T_0r=0$. With the dagger indicating the normalized dual vector,
$$
 l^\dagger T'_0 v=2s,\qquad v^\dagger T'_0 r=-2s,\qquad
 v^\dagger T'_0 v=-2s.
$$
Indeed the gate derivative inserts $i[W,\cdot]$ before the reference action. In $G'(Y)$ it gives $-2(Ve_x)\otimes I$, with $(Ve_x)_z=-s$. In $F'(I\otimes Ve_z)$ its $Y$ component is $-2s$, and the $Y$ component of $F'(Y\otimes Ve_z)$ is again $-2s$. In particular dual unitarity is broken at every gate for small nonzero $\epsilon$, since it would require $F(I\otimes B)=0$ on traceless inputs.

Let $\lambda$ and $\Pi$ be the continued eigenvalue and projector, and $a=l^\dagger\Pi r$. Differentiating the two eigenvector equations, or using $a=\lambda^{-2}l^\dagger T\Pi T r$, gives
$$
 \lambda=h-2s\epsilon+O(\epsilon^2),\qquad
 a=-4s^2\epsilon^2/h^2+O(\epsilon^3).
 \tag{2}
$$
In particular, despite the absence of any direct signal at this interior site at the reference, the long-time exponent for nonzero $\epsilon$ is $-\log|\lambda|$ and has the limit stated above. Even a truncation keeping the single-site modes at their exact perturbed rates would miss a slower channel if all wider modes were omitted.

## 4. Relative control and failure of ordinary Taylor truncation

This argument applies to any fixed window with a simple strictly dominant nonzero eigenvalue on the traceless space and a boundary amplitude of finite vanishing order $p$. Analytically continue finite matrix entries by using $U^{-1}$ for the inverse. A contour enclosing just the remaining spectrum with radius $r_0<|h|$ around zero yields, on a fixed complex disk in $\epsilon$,
$$
 C_n=a(\epsilon)\lambda(\epsilon)^{n-1}+O(r_0^{n-1}).
$$
The resolvent is uniformly bounded there after shrinking the disk by continuity. A small separate contour around $h$ defines the analytic rank-one projection. Put $a=a_p\epsilon^p(1+O(\epsilon))$, $b=\log(\lambda/h)$ with $b(0)=0$, and let $b_{[m]}$ denote its Taylor polynomial of degree $m$. Then for some $\rho<1$,
$$
 \frac{C_n}{a_p\epsilon^p h^{n-1}\exp((n-1)b_{[m]}(\epsilon))}
 =1+O\left(|\epsilon|+n|\epsilon|^{m+1}+|\epsilon|^{-p}\rho^{n-1}\right)
$$
when $n|\epsilon|^{m+1}\le1$ and $|\epsilon|$ is sufficiently small. This follows by bounding the analytic remainder in the exponent, and choosing $\rho$ strictly between $r_0/|h|$ and one before further shrinking the disk. Thus $m=2$ suffices on the kinetic scale, and $m\ge j$ on scales $n\asymp|\epsilon|^{-j}$ for integers $j\ge2$.

In contrast, each fixed Taylor coefficient of $C_n$ in this example is bounded by $O_m((1+n)^m |h|^{n-1})$ through order $m$, by expanding the exponential and using Cauchy's estimate on the rest. For positive $\epsilon$ the log rate shift begins with $(-2s/h)\epsilon>0$, so at $n\sim\epsilon^{-2}$ the true magnitude divided by $|h|^{n-1}$ exceeds any polynomial in $1/\epsilon$. This proves the relative failure, even though the absolute signal is exponentially small.

## Sources and checks

[Bertini, Kos and Prosen](https://arxiv.org/pdf/1904.02140) give the one-site light-ray channel. [Holden-Dye, Masanes and Pal](https://arxiv.org/pdf/2312.14148) analyze wider solitons. [Kos, Bertini and Prosen](https://arxiv.org/pdf/2006.07304) develop the path expansion and discuss the clean dense regime. The present result isolates a larger-width pole and its amplitude in that regime at fixed setback. [Rampp, Moessner and Claeys](https://arxiv.org/pdf/2210.13490) and [Riddell et al.](https://arxiv.org/pdf/2402.19096) treat the other observables of the question.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [output](check_output.txt) checks (1) against full Pauli evolution, the Clifford rule on all inputs, (2), and relative convergence for the exact pole. For the quadratic log coefficient the code uses $T=T_0+\epsilon T_1+\epsilon^2T_2+\cdots$ and the second eigenvalue coefficient $v^\dagger(T_2+T_1 S T_1)v$, where $S$ is the inverse of $h-T_0$ off $v$, set to zero on $v$. This follows by solving the first-order eigenvector equation with derivative orthogonal to $v$.
