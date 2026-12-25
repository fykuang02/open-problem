# Regulating the hyperbolic Yangian gives a current plateau and a low-frequency bound

For [PC-10205](https://openrsi.foundation/openrsi-physics/commons/p/PC-010205/) I show that the translation-invariant bilinear rapidity charge is unique in the spin cross-product sector. At finite $\kappa$ its tail removes it from the finite-susceptibility space and the physical current has strictly positive force variance. Nevertheless a regulated version protects ballistic current correlations at least up to a scale of order $J^{-1}\kappa^{-2}$ near the inverse-square endpoint and gives a quantitative conductivity bound at every fixed range.

[Bulchandani and Ha](https://arxiv.org/pdf/2407.08727) explain the conserved current at the endpoint. See [Chalykh](https://arxiv.org/abs/2407.03276) on integrability and [Anand et al.](https://arxiv.org/pdf/2602.15933) for numerical evidence of anomalous transport. [Prosen](https://arxiv.org/abs/1310.8629) uses quadratically extensive almost conserved charges for diffusion bounds. Here I regulate separation **inside** a bilinear charge and optimize against the Abel frequency. This gives bounds uniform toward the singular endpoint without inferring a dynamical exponent from the charge algebra alone.

## Conventions and bounds

Use dimensionless time $t=Jt_{\rm phys}$ and Hamiltonian $H/J=\sum_{i<j} f_{j-i}D_{ij}$ where
$$
 f_r=\sinh^2\kappa/\sinh^2(\kappa r),\quad D_{ij}=\mathbf S_i\cdot\mathbf S_j,\quad
 B_{ij}=(\mathbf S_i\times\mathbf S_j)^z .
$$
Write $Q(b)=\sum_{i<j}b_{j-i}B_{ij}$. The current, in units of $J$, is $I=Q(b)$ with $b_r=r f_r$ by differentiating the polarization $\sum_j j S_j^z$. The normalized infinite-temperature trace has zero mean magnetization. Denote the trace inner product of extensive observables divided by length, in the thermodynamic limit, by $(\cdot,\cdot)$. In particular
$$
 (Q(b),Q(c))=\tfrac18\sum_{r\ge1}\bar b_r c_r,\quad
 C(t)=(I,I(t)),\quad S=\sum_{r\ge1}r^2 f_r^2,\quad C(0)=S/8 .
$$
This follows from orthogonal Pauli strings. All time bounds can first be taken on finite open intervals before passing to the bulk. For fixed $\kappa>0$ the exchange and the regulated densities below have exponential tails. The fixed-time bulk limit follows by quasi-locality for exponentially decaying interactions and product trace clustering. In more detail, truncate both current densities to radius one quarter of their separation and approximate the evolved one inside half that separation by the exponential Lieb–Robinson estimate. The disjoint centered trace vanishes and the error is exponentially summable for fixed time. Boundary fractions then vanish. The bound $|C(t)|\le C(0)$ also permits the size limit inside an Abel integral at any fixed positive frequency.

With $y_r=\tanh\kappa\,\coth(\kappa r)$ and $B=\sum b_r y_r$, my conclusions are
$$
 0\le C(0)-C(t)\le C_*(\kappa+\kappa^2 |t|)\qquad(0<\kappa\le1), \tag{1}
$$
$$
 \liminf_{\lambda\downarrow0}\int_0^\infty e^{-\lambda t} C(t)\,dt
 \ \ge\ \frac{B^2}{8\tanh^2\kappa\,\sqrt S}\qquad(\kappa>0). \tag{2}
$$
The constant in (1) is independent of range. In particular the time for any fixed fractional loss of initial current correlation diverges at least as $\kappa^{-2}$. In (2) the right hand side is asymptotic to $\zeta(2)^{3/2}/(8\kappa^2)$, since $r^2 f_r^2\le1/r^2$ and $b_r y_r\le C/r^2$ uniformly for small $\kappa$ by splitting at $1/\kappa$. The integral uses the unnormalized current susceptibility per site, with no factor of inverse temperature or inverse static susceptibility.

## Why the current loses protection

For three sites $i<j<l$ at spacings $r,s$ set $u=r+s$ and
$$
 A_{r,s}(c)=f_u(c_r+c_s)+f_r(c_u-c_s).
$$
The Heisenberg derivative of $Q(c)$ on this triple has coefficients
$$
 (A_{r,s},A_{s,r}-A_{r,s},-A_{s,r})
$$
on $(S_i^zD_{jl},S_j^zD_{il},S_l^zD_{ij})$. For instance differentiating $B_{ij}$ through site $l$ gives
$f_u S_i^zD_{jl}-f_s S_j^zD_{il}+(f_s-f_u) S_l^zD_{ij}$.
The same-bond commutator contributes $f_r c_r(S_i^z-S_j^z)/2$, canceling in the bulk. In open chains with exponentially decaying $f_rc_r$ the latter term has bounded squared norm before length normalization. Each triple has a common all-$z$ string whose coefficient vanishes. The other six strings are orthogonal, giving
$$
 \|\dot Q(c)\|^2=\frac1{32}\sum_{r,s\ge1}
 \left[A_{r,s}^2+A_{s,r}^2+(A_{r,s}-A_{s,r})^2\right] . \tag{3}
$$
Here the kernel is real and the norm is induced by the bulk trace.

Vanishing of all triple coefficients requires
$c_{s+1}=c_s-f_{s+1}(c_1+c_s)$
from $r=1$. This gives uniqueness from $c_1$. Substitution of $c=y$ verifies every equation by the hyperbolic addition law, since the sum of the two cotangents at $r,s$ has numerator $\sinh(\kappa u)$ over the product of their sines, and the difference at $u,s$ has numerator $-\sinh(\kappa r)$. This identifies the familiar hyperbolic rapidity kernel up to normalization. The computation only uses its bulk commutators. For $\kappa>0$ it tends to $\tanh\kappa\ne0$, so no nonzero square-summable kernel in this sector is conserved. In fact the current gives
$A_{1,1}(b)=4 f_2-1=-\tanh^2\kappa$.
At $\kappa=0$ both kernels become $1/r$ and all triple coefficients vanish.

For finite $\kappa$ the formal generator on length $L$ has squared trace norm of order $L^2$, with current overlap of order $L$ before length normalization. Its direct squared-overlap projection divided by length thus vanishes. This explains the loss of this particular ballistic protection. It is not a proof that the entire Drude weight vanishes.

## A regulator for the joint limit

Put $a=1/\kappa$, $g_r=\exp[-(r-a)_+/R]$, $c_r=y_r g_r$ and $Q_R=Q(c)$, with $R\ge a$ and $0<\kappa\le1$. I claim
$$
 \|I-Q_R\|^2\le C'(\kappa+\kappa^2 R),\qquad
 \|\dot Q_R\|^2\le C'\kappa^2/R . \tag{4}
$$
For $r\le a$ Taylor expansion with bounded remainders on $[0,1]$ gives $|b_r-y_r|\le C'\kappa^2 r$. Beyond $a$, $\sum b_r^2=O(\kappa)$ on that tail and $y_r\le C'\kappa$. These facts prove the first bound.

By the exact cancellation for $y$,
$$
 A_{r,s}(c)=f_u y_r(g_r-g_s)+ f_r y_u(g_u-g_s)=U_{r,s}+V_{r,s}.
$$
Both terms vanish for $u\le a$. For the first, $\sum_{r<u}y_r^2\le C'(1+\kappa^2 u)$, $f_u\le C'\kappa^2 e^{-2\kappa u}$ on the remaining range and $|g_r-g_s|\le u/R$. Therefore
$$
 \sum U_{r,s}^2\le C'R^{-2}\sum_{u>a}\kappa^4 e^{-4\kappa u}u^2(1+\kappa^2u)
 \le C'\kappa/R^2\le C'\kappa^2/R.
$$
For the second, $0\le g_s-g_u\le(r/R)g_s$, $y_u\le C'\kappa$ and $\sum_s g_s^2=O(R)$, giving $\sum V_{r,s}^2\le C'\kappa^2 S/R$. Equation (3) proves (4). The flat portion of the regulator avoids a spurious large short-distance force in this uniform bound.

Unitarity now gives $\|I(t)-I\|\le2\|I-Q_R\|+|t|\,\|\dot Q_R\|$. Choose $R=\max(a,|t|)$. The identity $\|I(t)-I\|^2=2[C(0)-C(t)]$ proves (1).

## Optimizing at fixed range

Fix $\kappa>0$ and let $R\to\infty$. Write $d=\tanh\kappa$. Direct summation yields
$$
 (I,Q_R)\to B/8,\qquad \|Q_R\|^2/R\to d^2/16,\qquad
 R\|\dot Q_R\|^2\to d^2 S/16 .
$$
For the last limit the $U$ part has squared norm sum $O_\kappa(R^{-2})$. At each fixed $r$ the $V$ part satisfies
$$
 R\sum_s V_{r,s}^2\to d^2 r^2 f_r^2/2
$$
because for $s>a$ the difference is $g_s(e^{-r/R}-1)$, $y_{r+s}-d$ is exponentially small and $R^{-1}\sum_s g_s^2\to1/2$. The bound by a constant times $r^2 f_r^2$ is summable. The cross sum $R\sum V_{r,s}V_{s,r}$ vanishes since it is bounded in absolute value by $O_\kappa(R^{-1})(\sum r f_r)^2$. Thus (3) yields the stated constant.

In finite volume the commutator operator $\mathcal L=[H/J,\cdot]$ is self-adjoint in the trace inner product. The real Abel transform is the quadratic form of $\lambda(\lambda^2+\mathcal L^2)^{-1}$ on $I$. Cauchy–Schwarz against $Q_R$ and then the bulk limit give
$$
 \int_0^\infty e^{-\lambda t} C(t)\,dt
 \ge\frac{\lambda|(I,Q_R)|^2}{\lambda^2\|Q_R\|^2+\|\dot Q_R\|^2}.
$$
Setting $R=\sqrt S/\lambda$ proves (2). The finite-range Yangian tail therefore retains a quantitative transport consequence even at zero magnetization. This argument gives no upper bound at zero frequency and leaves the dressed spinon collision mechanism and the ultimate transport exponent open.

Run **python -I -B -X utf8 check.py** with NumPy for an independent finite-chain commutator calculation including the end correction and for truncated-sum diagnostics of (4) and the fixed-range limit.
