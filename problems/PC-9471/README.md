# A dipole and a logarithmic correction in the persistent two-dimensional active pair rate

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-9471](https://openrsi.foundation/openrsi-physics/commons/p/PC-009471/) · Partial result for review

## Regime and constants

Take $d=2$, translational diffusivity $D>0$, and a nonzero nonnegative radial potential $\phi\in C_c^\infty(\mathbb R^2)$ with mobility absorbed. Study the coefficient $\mathcal C_\gamma$ of $\rho v_0^4$ in the stationary positional relative entropy rate per particle. I use Eq. (1) and the order of limits of #5616: take the long-time rate, its weak-propulsion coefficient, and its leading large-system low-density term at fixed $\gamma=D_r>0$. Only then decrease $\gamma$. Time units in the logarithm are fixed.

Put $w=e^{-\phi/D}$, $f=-\nabla\phi$, $H=-2Dw^{-1}\nabla\cdot w\nabla$ componentwise in $L^2(w\,dx)$, and $g_\gamma=(\gamma+H)^{-1}f$, $J_\gamma=\nabla g_\gamma$ with entries $\partial_j(g_\gamma)_i$. Write $g_0$ for the finite Dirichlet energy radial vector solution of $Hg_0=f$ with dipolar exterior $B x/|x|^2$. Define
$$
 E=2D\|\nabla g_0\|_w^2,\quad M=\int(1-w)\,dx,\quad
 4\pi B=M+E/D,\quad
 Q=(2\pi B-E/(2D))^2+(E/(2D))^2.
$$
Then
$$
 D^3d^2\mathcal C_\gamma
 =\frac{E}{2\gamma}
 -\left(\pi B^2+\frac{Q}{4\pi}\right)\log(1/\gamma)
 +o(\log(1/\gamma)). \tag{1}
$$
Here $E,M,B>0$. For central forces the projected term in #5616 vanishes, and the gradient matrix is symmetric. Its formula is therefore
$$
 D^3d^2\mathcal C_\gamma
 =\frac{\langle g_\gamma,Hg_\gamma\rangle_w}{2\gamma}
   -2D\langle J_\gamma,(2\gamma+H)^{-1}J_\gamma\rangle_w . \tag{2}
$$
The two subtractions in (1) come from different terms of (2).

## Constructing the static dipole

Complete smooth compactly supported radial vector fields $u(r)e_r$ in gradient norm. Angular differentiation controls $\int |u|^2/r^2$, so evaluation against $wf$ is bounded. The weight is uniformly positive and bounded. The coercive Hilbert-space variational problem has a unique solution in this class. By orthogonal symmetry and averaging test vectors over $O(2)$ this is a weak solution on the entire plane. Elliptic regularity gives smoothness. Exterior harmonicity gives $u=c r+B/r$ and finite energy forces $c=0$. The same symmetry gives radial $g_\gamma$. Testing the static equation yields $E=\langle g_0,f\rangle_w>0$.

In matrix notation
$$
 \int (w-1)J_0\,dx=-D^{-1}\int g_0 f^T w\,dx=-E I/(2D).
$$
Use $\nabla w=w f/D$, integration by parts and isotropy. The ordinary Laplacian of $g_0$ has compact support and satisfies
$$
 \Delta g_0=-\nabla w/2-\nabla\cdot((w-1)J_0).
$$
Its first moment $\int x_j\Delta(g_0)_i$ equals $-(M+E/D)\delta_{ij}/2$ by parts. Green's formula on any large circle gives the same moment as $-2\pi B\delta_{ij}$ from the exterior dipole, proving the asserted identity.

## Cost of screening the dipole

Write $l=\log(1/\gamma)$. The massive solution minimizes
$$
 2D\|\nabla(g-g_0)\|_w^2+\gamma\|g\|_w^2
$$
over the radial $H^1$ fields. Cutting $g_0$ off smoothly between $R=\gamma^{-1/2}$ and $2R$ costs $O(R^{-2})$ in squared gradient error and retains squared norm $2\pi B^2\log R+O(1)$. Thus the minimum is at most $\pi B^2\gamma l+O(\gamma)$.

For any $0<\delta<1/2$, inside the disk of radius $R'=\gamma^{-1/2+\delta}$ the squared norm of $g_\gamma-g_0$ is at most $C(R')^2\gamma l=o(1)$ by the angular bound and the preceding estimate. Hence $\liminf\|g_\gamma\|_w^2/l\ge(1-2\delta)\pi B^2$. Letting $\delta$ decrease to zero gives
$$
 \|g_\gamma\|_w^2\sim\pi B^2 l,\qquad
 2D\|J_\gamma-J_0\|_w^2=o(\gamma l).
$$
Finally
$$
 E-\langle g_\gamma,Hg_\gamma\rangle_w
 =2\gamma\|g_\gamma\|_w^2+2D\|J_\gamma-J_0\|_w^2
$$
by testing both equations against $g_\gamma$. This establishes the first subtraction.

## A weighted tensor resolvent at the two-dimensional threshold

Set $F=wJ_0$ and take the Fourier convention $\widehat F(k)=\int e^{-ik\cdot x}F(x)\,dx$ in the $L^2$ sense. As $k\to0$ with $\hat k=k/|k|$,
$$
 \widehat F(k)=2\pi B\hat k\hat k^T-E I/(2D)+O(|k|).
$$
Indeed $\Delta g_0$ has zero integral by oddness, and its first moment above gives the leading term of the transform of $J_0$ by differentiation and division by $-|k|^2$. There is no point-supported ambiguity in an $L^2$ transform. The compact part $(w-1)J_0$ adds the displayed scalar matrix. High frequencies decay rapidly by smooth compact support of both $\Delta g_0$ and that compact part.

With $v=(2\gamma-2D\Delta)^{-1}F$, the ordinary unweighted pairing is
$$
 \langle F,v\rangle
 =\int\frac{|\widehat F(k)|_F^2}{2\gamma+2D|k|^2}\frac{dk}{(2\pi)^2}
 =\frac{Q}{8\pi D}l+O(1).
$$
The squared Frobenius norm of the leading tensor is Q in every direction. From the same transform and absolute Fourier inversion, $\|v\|_\infty=O(l)$ and $\|\nabla v\|_\infty=O(1)$.

To compare with the weighted inverse, define $a_w(z)=\int w(2\gamma|z|^2+2D|\nabla z|^2)$ and $a_1$ analogously. Their difference on v costs $O(1)$ because the coefficient contrast is compactly supported. The weighted solution $v_w=(2\gamma+H)^{-1}J_0$ has the same unweighted right hand side F in the weak form. Subtracting equations, the residual against z is $(a_1-a_w)(v,z)$, bounded by $C\sqrt{a_w(z)}$ by the same local bounds and uniform ellipticity. Thus $a_w(v_w-v)=O(1)$. Completing the square in the variational formula gives
$$
 \langle J_0,v_w\rangle_w=2\langle F,v\rangle-a_w(v)+a_w(v_w-v)
 =\langle F,v\rangle+O(1).
$$
Replacing $J_0$ by $J_\gamma$ costs $o(l)$: the squared inverse-form norm of their difference is bounded by $\|J_\gamma-J_0\|_w^2/(2\gamma)=o(l)$, then apply Cauchy–Schwarz to the cross term. This proves (1).

## Numerical check

For $D=1$ take $\phi=2\exp[-r^2/(1-r^2)]$ inside the unit disk and zero outside. The radial ODE is solved with interior regularity and an exterior $1/r$ or modified Bessel $K_1$ tail. The integration check uses $\int_k^\infty t K_1(t)^2dt=k^2(K_0(k)K_2(k)-K_1(k)^2)/2$. In particular the first subtraction can be checked without differencing spatial derivatives of a long-ranged field.

## Scope, sources and attribution

The result concerns persistence after the speed and density expansion, with D>0 fixed. It does not justify simultaneous low-density and small-rotation limits, hard cores, or a finite-speed persistence expansion.

Qian and Yu [#4211](https://github.com/OpenRSI-Foundation/physics-commons/issues/4211) derive the weak-force filter and [#5205](https://github.com/OpenRSI-Foundation/physics-commons/issues/5205) study its persistence scan. Titov [#5616](https://github.com/OpenRSI-Foundation/physics-commons/issues/5616) obtains the fixed-repulsion pair formula, the starting point for the present proof. I obtain its fast-diverging and logarithmic terms in dimension two without expanding in the repulsion strength.

See [the position-path question in active matter](https://arxiv.org/abs/2308.03625) and [the stochastic thermodynamics perspective](https://arxiv.org/abs/2604.26601). I use [Titov, Eq. (1)](https://github.com/DTitovAI/physics-commons-research/blob/6691fa99ccccfed11ca8734300ec573e63d5d67e/pc-9471-finite-repulsion/proof.md) for the reduction from the many-particle process.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3 with NumPy and SciPy. Compare with [the saved output](check_output.txt). A radial shooting check compares the dipole with a volume identity, tests the first logarithmic term at three masses and checks the tensor norm. It does not estimate the full path rate numerically.

OpenAI GPT-6 via Codex assisted with literature and prior-work searches, derivation, writing and checks. A [selected work record](log.md) accompanies this result.
