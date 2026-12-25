# Spin rings of both parities. Continuation from XX to XXX

## Precise endpoint statement

Let $N=2M+\delta\ge5$ with $\delta\in\{0,1\}$. Work in the sector with $M$ down spins of the spin-$1/2$ Hamiltonian
$$
 H_\Delta=\sum_{j=1}^N\left[
 \frac{\eta_j}{2}(S_j^+ S_{j+1}^-+S_j^- S_{j+1}^+)
 +\Delta(S_j^z S_{j+1}^z-1/4)\right],
 \quad S_{N+1}=S_1,\quad
 \eta_j=1\ (j<N),\quad \eta_N=(-1)^N.
$$
Thus even rings are periodic and odd rings have a $\pi$ twist in the transverse exchange. Set $J_a=a-(M+1)/2$ for $1\le a\le M$. There is a finite strictly increasing symmetric list $x_a=-x_{M+1-a}$ solving
$$
 N\,2\arctan x_a-\sum_b 2\arctan((x_a-x_b)/2)=2\pi J_a
 \tag{O1}
$$
whose energy $-2\sum_a(1+x_a^2)^{-1}$ is the lowest eigenvalue of $H_1$ in this sector. This is the spin equation of [(F1)](finite.md) at $t=0$. The proof below needs neither a norm identity at XXX nor global smoothness of roots as functions of $\Delta$. It asserts existence and energy, leaving regularity and nonvanishing of the endpoint wave to a separate argument.

## 1. Real coordinates

For $0\le\Delta\le1$ take $\gamma=\arccos\Delta$ and set
$$
 q_a=\tanh(\gamma y_a/2)\cot(\gamma/2),\qquad
 p_a=2\arctan q_a,\qquad
 D_{ab}=1+\Delta-(1-\Delta)q_a q_b .
$$
At $\Delta=1$ use $q_a=y_a$. The physical domain for $\Delta<1$ is $|q_a|<\sqrt{(1+\Delta)/(1-\Delta)}$, and at $\Delta=1$ all finite real $q_a$ are allowed. There $D_{ab}>0$. The scattering phase is
$$
 \Theta_{ab}=2\arctan\frac{\Delta(q_a-q_b)}{D_{ab}}
 =2\arctan\left[\tanh(\gamma(y_a-y_b)/2)\cot\gamma\right],
$$
with the first expression also at $\Delta=1$. The identity follows by the hyperbolic tangent subtraction formula. Consider
$$
 Np_a-\sum_b\Theta_{ab}=2\pi J_a .
 \tag{O2}
$$
These are nonsingular real analytic expressions in $q,\Delta$ throughout the stated domain. At XX the unique solution there is
$q_a^0=\tan(\pi J_a/N)$, of modulus below one because $|J_a|\le (M-1)/2<N/4$. The Jacobian in $q$ is diagonal with positive entries $2N/(1+(q_a^0)^2)$. There is a unique local real analytic branch, strictly ordered and symmetric by reflection and label reversal.

## 2. Direct check of the twist, signs and energy

Take the actual plane-wave multiplier
$$
 z_a=e^{ik_a}=-e^{-ip_a}=-\frac{1-iq_a}{1+iq_a}.
$$
In increasing down-spin coordinates $1\le n_1<\cdots<n_M\le N$ use
$$
 \psi(n)=\sum_P A(P)\prod_j z_{P_j}^{\,n_j}.
$$
Set the identity coefficient to one. When adjacent labels $a,b$ are interchanged, multiply that term's coefficient by
$$
 -\frac{1+z_a z_b-2\Delta z_b}{1+z_a z_b-2\Delta z_a}
 =-\frac{D_{ab}+i\Delta(q_a-q_b)}{D_{ab}-i\Delta(q_a-q_b)}
 =-e^{i\Theta_{ab}} .
 \tag{O3}
$$
The factors are nonzero scalars with reciprocal reverse factors. The product over inversions thus gives consistent coefficients.

In the free coordinate equation each particle hops with amplitude $1/2$ and contributes $-\Delta$ on the diagonal. The plane waves have energy
$$
 E(q,\Delta)=\sum_a(\cos k_a-\Delta)
 =-\sum_a\left[\frac{1-q_a^2}{1+q_a^2}+\Delta\right].
 \tag{O4}
$$
For adjacent particles at $j,j+1$ the physical equation drops the two coincident-coordinate hops and gains $\Delta$ in diagonal energy, by counting unlike bonds. Equality with the free equation requires
$$
 \psi(\ldots,j,j,\ldots)+\psi(\ldots,j+1,j+1,\ldots)
 =2\Delta\,\psi(\ldots,j,j+1,\ldots).
$$
Here the plane-wave sum defines the auxiliary coincident entries. Pairing the two permutations at those positions gives precisely (O3). The corrections add over adjacent pairs even in longer clusters.

Cycling the first coordinate to the end and adding $N$ multiplies the term with first label $a$ by
$$
 z_a^N(-1)^{M-1}\exp(i\sum_{b\ne a}\Theta_{ab})
 =(-1)^{N+M-1}\exp(-2\pi i J_a)=(-1)^N=\eta_N.
$$
The last sign uses $2J_a=2a-M-1$. This termwise relation applies also to the auxiliary coordinates. It implements the boundary hop with sign $\eta_N$ and allows the same adjacent-pair check across the seam by unwrapping there. Hence whenever the vector is nonzero it has energy (O4).

At XX this wave is a Slater determinant. The centered equally spaced labels cancel the Vandermonde's position-dependent phase, so up to a fixed nonzero factor its entries are
$$
 (-1)^{\sum n_j}\prod_{l<j}\sin\!\left(\pi(n_j-n_l)/N\right).
$$
All sine factors are strictly positive. The diagonal gauge $(-1)^{\sum n_j}$ makes every allowed hopping matrix element negative. An interior move changes the sum by one, while a seam move changes it by $N-1$ and gives the net sign $\eta_N(-1)^{N-1}=-1$. The fixed-number hopping graph is connected even using only interior moves. Perron–Frobenius gives a simple ground eigenvalue $E_0(\Delta)$ for every real $\Delta$, and the XX wave is its ground vector at $\Delta=0$. The simple eigenvalue is real analytic by the implicit function theorem for the characteristic polynomial. Near XX the wave stays nonzero, and continuity and the finite XX spectral gap give $E(q,\Delta)=E_0(\Delta)$ on the initial arc.

## 3. Continuing a single algebraic branch

Define the polynomial
$$
 B_a=(1+iq_a)^N\prod_{b\ne a}\left[D_{ab}-i\Delta(q_a-q_b)\right].
$$
Exponentiating (O2) gives $B_a/\overline{B_a}=(-1)^{M+1}$ on real coordinates. Impose one real polynomial equation per $a$, the vanishing imaginary part of $B_a$ when that sign is positive and the vanishing real part when it is negative. The derivatives at XX are nonzero row multiples of the logarithmic derivatives, since $B_a\ne0$ there. In particular the point lies on exactly one smooth one-dimensional germ, also over the complex numbers. Its irreducible curve is defined over the reals by uniqueness under conjugation.

Take the nonsingular projective model of this curve, using [Stacks Project, Theorem 53.2.6](https://stacks.math.columbia.edu/tag/0BXX). Over the smooth XX point there is exactly one point $P$. Its real component is a circle, because the real locus of a smooth projective curve is a compact smooth one-manifold without boundary near each real point. The functions $q_a$ and $\Delta$ are meromorphic on the model, $\Delta$ is a local coordinate with a simple zero at $P$, and symmetry of the roots holds identically by the initial open arc.

Follow the circle from $P$ on the side $\Delta>0$. Stop at the first $\Delta=1$, the next zero of $\Delta$, or an exit from the finite physical root domain. A pole of $\Delta$ would first require crossing 1. A stopping point exists since the other side near $P$ has negative $\Delta$. Before stopping, the nonvanishing factors allow the continuous real logarithms of (O2) as written. Their integer labels cannot change. Thus roots stay strictly ordered, since coinciding roots would give identical left sides for two different labels.

No physical-domain exit is possible, including right at either candidate endpoint. Indeed $|p_a|<\pi-\gamma$ and $|\Theta_{ab}|\le\pi-2\gamma$. If the top root reaches the upper edge at some limiting $\gamma_*\in[0,\pi/2]$, including a pole as $\Delta\to1$, its driving phase tends to $\pi-\gamma_*$. Then the limiting lower bound on its left side in (O2) is
$$
 N(\pi-\gamma_*)-(M-1)(\pi-2\gamma_*)
 =(M-1)\pi+(2+\delta)(\pi-\gamma_*)>
 (M-1)\pi=2\pi J_M.
$$
This contradiction also excludes the lower edge by symmetry. A pole with limiting $\Delta<1$ is already excluded by the finite domain bound. All limits therefore remain strictly internal and ordered. In particular a return to $\Delta=0$ could only be the unique XX point with the same labels. This would be $P$ itself, impossible from its other side by the simple zero.

The arc thus reaches $\Delta=1$. On its open part $E(q,\Delta)$ and $E_0(\Delta)$ are real analytic functions of a local coordinate on the normalized real curve. Their equality on the initial arc continues by the identity theorem and extends to the endpoint by continuity. This remains valid at turns in $\Delta$ or zeros of a chosen wave normalization. Setting $x_a=q_a$ at that endpoint gives (O1) and the claimed ground energy.
