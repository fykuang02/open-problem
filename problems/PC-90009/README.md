# The stability threshold of a three-mode near-optimal amplifier

**PC-90009, partial result.** The scalar comparison was disproved by [Titov #309](https://github.com/OpenRSI-Foundation/physics-commons/issues/309). The unrestricted exponent was determined in [Nilsson #625](https://github.com/OpenRSI-Foundation/physics-commons/issues/625) and [Tang #652](https://github.com/OpenRSI-Foundation/physics-commons/issues/652). For $0<q\le1/2$, [Zhang and Cui #1619](https://github.com/OpenRSI-Foundation/physics-commons/issues/1619) established that three modes are necessary and sufficient to approach this value. Their [construction](https://github.com/DelicateNorman/pc-90009/blob/75ec7d3c63970adbcd22973af5e4346c2920c013/proof.md) used a sufficient fast onsite scale growing as $t^{-10}$ at fixed parameters (Section 3, $W=O(t^{-2})$, $\delta$ of order $t^4$, $e$ of order $t^6$). Here I compute the limiting stability margin throughout a smaller scaling window, including its **sharp transition in the prefactor**, and derive a cost bound for approaching the optimal amplification with finite onsite norm. The transition pertains to this family. No universal optimality of its onsite cost is asserted.

## Statement

Use $J=1$, $0<q\le1/2$, $0<s<1-q$. Set
$$
 \kappa=1/(2s),\quad x=\kappa t,\quad y=\sqrt{1-x^2},\quad
 b=1-q-2t,\quad a=1-b,\quad c=\min(a,b),\quad D=b-c+q+2t.
$$
Take $t>0$ small. Use exactly the core and rotation of #1619,
$$
 Q=\begin{pmatrix}x&y^2&-xy\\0&x&y\\y&-xy&x^2\end{pmatrix},\quad
 H(z)=-i Q^T\begin{pmatrix}t&D+cz-b/z&0\\ az&t&0\\0&0&M\end{pmatrix}.
$$
My scaling is $M=Ct^{-5}$ with $C>0$ fixed. Write $p_0=q(1-q)$ and $\Omega=\sqrt{p_0}/\kappa$. For $L\ge2$, denote the smallest real part of an eigenvalue of $iH_L$ by $m_L$. Then
$$
 \lim_{t\downarrow0}m_L
 =\frac{1}{\kappa}\left(1-\cos(\pi/L)\sqrt{\frac{\Omega^3}{2C}}\right),
\qquad
 \lim_{t\downarrow0}\inf_{L\ge2}m_L
 =\frac{1}{\kappa}\left(1-\sqrt{\frac{\Omega^3}{2C}}\right).          \tag{1}
$$
Thus every $C>2\Omega^3$ works for all lengths for sufficiently small $t$, and every $0<C<2\Omega^3$ fails even at a suitable fixed length. This test leaves the equality case of the finite-$t$ inequality open.

## Reduction to a scalar-coefficient band pencil

Let $w$ be the eigenvalue parameter for $iH_L$ and $S$ the $L$ by $L$ shift with upper diagonal one. Put $u=1-wx^2/M$. In any fixed left half-plane $\operatorname{Re}w\le B$ the fast block $Mu$ is invertible for small $t$. Multiply the eigenvalue pencil on the left by $Q$ in each cell and eliminate the fast coordinate. The remaining equal diagonal blocks are $pI$, where
$$
 p=t-wx(1-w/M)/u.
$$
The lower left block is $aS-hI$, the upper right $V_0I+cS-bS^*$, with $h=w^2y^2/(Mu)$ and $V_0=D-wy^2/u$. Its determinant is that of $p^2I-(aS-hI)(V_0I+cS-bS^*)$, by polynomial continuation even when $p=0$.

Apply a diagonal similarity sending $S$ to $\delta S$ and $S^*$ to $S^*/\delta$, then multiply the resulting $L$ by $L$ matrix by $u$. Use
$$
 \delta=\sigma t^2,\qquad \sigma=\sqrt{\frac{(1-q)\Omega}{qC}}.
$$
Singularity is now equivalent to singularity of
$$
 E=d I+ab u SS^* +
 \delta\left[-a(Du-wy^2)+cw^2y^2/M\right]S
 -ac\delta^2uS^2-\frac{b w^2y^2}{M\delta}S^*,
$$
where
$$
 d=u(p^2+hV_0)
 =t^2u-2txw(1-w/M)+w^2(x^2-w/M+Dy^2/M).
$$
The cancellation giving the last line follows from $x^2(1-r)^2-r y^4=(x^2-r)(1-rx^2)$ at $r=w/M$. The similarity tests invertibility only.

## Uniform location of relevant zeros

Allow arbitrary lengths along a sequence $t\downarrow0$ with a zero in $\operatorname{Re}w\le B$. All estimates below use $\|S\|\le1$ and constants independent of length. Write $z=tw$ temporarily for the rescaled frequency.

* $|z|$ cannot tend to infinity. The real part of $x^2-w/M+Dy^2/M$ is at least $\kappa^2t^2/2$. Thus the last term in $d$ has modulus at least $\kappa^2|z|^2/2$. The remaining terms of $d$ and all other matrix terms are $o(|z|^2)$ in norm, since $|u|\le 1+O(t^6|z|)$ and the opposite off-diagonals cost $O(t^2|u|+t|z|+t^5|z|^2)$ and $O(t|z|^2)$.
* Pass to a convergent subsequence of $z$. The diagonal is $\kappa^2z^2 I+ab SS^*+O(t)$ and the non-diagonal part is $O(t)$. Thus the only limits are $0,\pm i\Omega$.
* Near $z=0$, the upper $(L-1)$-square principal block is uniformly invertible because it approaches $p_0 I$. The last row off-diagonal has norm $O(t|z|^2)$ and its column off-diagonal has norm $O(t^2+t|z|)$. The scalar Schur complement therefore requires $d=o((t+|z|)^2)$. But $d=(t-\kappa z)^2+o((t+|z|)^2)$. This forces $w\to1/\kappa$.
* Near $i\Omega$ let $\Omega_t=\sqrt{ab}/\kappa$. The diagonal estimate forces $z=i\Omega_t+t v$ with $v$ bounded. Indeed the last diagonal is bounded away from zero and the first $L-1$ diagonal entries must have modulus $O(t)$. The negative branch follows by conjugation.

## Splitting of the resonant block

Eliminate the final coordinate near $i\Omega$. The product of its couplings is $O(t^2)$, so after dividing by $t$ the Schur complement on the remaining $L-1$ coordinates has the form
$$
 2i\kappa^2\Omega(v-1/\kappa)I + h_0(i S_0+S_0^*)+O(t),
\qquad h_0=\sqrt{p_0\Omega^3/C},
$$
where $S_0$ is the upper shift of size $L-1$. This follows by expanding $d+abu$ around $i\Omega_t$ and using $q\Omega\sigma=(1-q)\Omega^2/(C\sigma)=h_0$. The remainder is uniform for bounded complex $v$, including when $L$ varies. The path matrix $i S_0+S_0^*$ is $e^{i\pi/4}$ times a unitary diagonal conjugate of $S_0+S_0^*$. Thus the principal pencil is normal. At singularity one of its eigenvalues must be $O(t)$, giving
$$
 v=\frac1\kappa+
 i e^{i\pi/4}\frac{h_0}{\kappa^2\Omega}
     \cos(j\pi/L)+O(t),\qquad 1\le j<L .
$$
The real part is bounded below by the first expression of (1) up to $O(t)$. The near-zero branch cannot lower the limit.

For each fixed $L$ the scaled determinant of this Schur complement converges uniformly on compact $v$ sets to the determinant of the displayed principal pencil. Its zeros are simple by the path spectrum. Small circles around them therefore capture actual eigenvalues by Rouché's theorem. Here the algebraic reduction is valid on each compact set by taking $B$ large enough. This proves the first limit of (1). The preceding sequence argument bounds the liminf of the infimum over lengths from below, and the fixed-length upper bounds for arbitrarily large fixed $L$ bound its limsup. This proves (1) without assuming a uniform spacing of the path eigenvalues.

## Amplification and onsite cost

For clarity, the remaining facts are from #1619, Sections 3–4. The rotation is orthogonal, the hopping norms sum to one, and the off-diagonal core before adding $tI$ has circle singular values at least $q+2t$ by $a=q+2t$ and $\operatorname{Re}(D+cz-b/z)\ge q+2t$. Hence the winding remains one by homotopy and the gap is at least $q$. Orthogonality preserves the physical inverse end-block norms. The core inverse uses the upper-triangular polynomial
$$
 P_t(S)=(t^2+ab)I-aDS-acS^2
$$
with a first-row or last-column rescaling, as proved in #1619. Its positive root $r_t$ is inside the disk, the other below $-1$, and partial fractions give $\alpha=-\log r_t$ for each fixed small $t$.

At $t=0$ the positive root is simple and solves $qr_0^2=(1-q)(1-r_0)$. All coefficients are one-sided smooth at zero. Consequently with onsite budget $R$ one can take $t=(C/R)^{1/5}$ for any fixed $C>2\Omega^3$ and large $R$. The onsite norm is then exactly $R$ since the other block is bounded. This gives a three-mode excess exponent $O_{q,s}(R^{-1/5})$ over the unrestricted infimum. No limit in length is interchanged with the amplification limit in $t$.

See also [the hidden-mode analysis](https://arxiv.org/abs/2405.09728) and [background on response](https://arxiv.org/abs/2304.14438). Run `python -I -B check.py` with NumPy for the pencil identity and four fixed-length numerical comparisons. The asymptotic claim is analytic.
