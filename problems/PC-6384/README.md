# Low-frequency bounds and a necessary condition for superdiffusive PXP return

[PC-6384](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6384) · Partial result.

## 1. Thermodynamic bounds

Use the flip amplitude as unit of energy. Take the infinite-volume limit of the normalized trace on allowed configurations of periodic rings. Write $h=h_0=P_{-1}X_0P_1$, $H=\sum h_i$, $T$ for right translation by one site and $D=i[H,\cdot]$. The means vanish. Define $C(t)=\omega(h(t)h)$, $\chi=C(0)$, and let $\mu$ be the **probability** spectral measure with Fourier transform $C(t)/\chi$. Put

$$
R(s)=\frac{s}{\chi}\int_0^\infty e^{-st} C(t)\,dt
=\int\frac{s^2}{s^2+\nu^2}\,d\mu(\nu).
$$

I obtain the following bounds for the undeformed PXP model.

$$
\begin{aligned}
\chi&=1-1/\sqrt5,\qquad
v_*^2=\frac{597864446815-118817061023\sqrt5}{774098503058},\\
\liminf_{s\downarrow0} R(s)/s &\ge 1/(2v_*) > 0.76327,\\
\liminf_{a\downarrow0} \mu([-a,a])/a &\ge 2/(3\pi v_*) > 0.32394 .
\end{aligned}
$$

The bare continuity equation gives only $0.63601$ (rounded) in the first bound. A family of *local current corrections* gives the improvement. Section 3 gives a constraint on the convergence rate of any such family if the limiting exponent is strictly above $1/2$. No assumption of a scaling function or positivity of $C(t)$ is needed in the bounds.

## 2. Local current corrections

For local observables with zero matrix diagonal define the seminorm

$$
\|A\|_k^2=\sum_x e^{ikx}\omega(A^\dagger T^x A).
$$

Disjoint supports give zero because the flipped sets cannot agree. This trigonometric polynomial is the limit of the squared norm of the ring sum $L^{-1/2}\sum_x e^{ikx}T^x A$ at allowed momenta tending to $k$. Translation acts as $e^{-ik}$ in this convention. The transfer matrix of allowed words is $\left(\begin{smallmatrix}1&1\\1&0\end{smallmatrix}\right)$, with Perron vector $(\varphi,1)$, $\varphi=(1+\sqrt5)/2$. Both choices of the central bit occur equally often when the two neighbors are empty, so $\chi=2/(1+\varphi^2)$. Distinct $h_i$ flip distinct sites and $\|h\|_k^2=\chi$.

The current $j=i[h_0,h_1]$ satisfies $Dh=T^{-1}j-j$, since all other commutators vanish. Let $p$ be any local, constrained-space preserving real symmetric matrix changing the parity of the number of excitations. Then $B=j-Dp$ is imaginary antisymmetric with zero diagonal. Set

$$
d=e^{ik}-1,\quad A=h-dp,\quad
v=\|B\|_0/\sqrt\chi,\quad P=\max_k\|p\|_k/\sqrt\chi,\quad
M^2=\chi^{-1}\sum_{x>0} x^2|\omega(B T^x B)|.
$$

In each momentum sector $DA=dB$. Reality and evenness of the autocorrelation coefficients give $\|B\|_k^2/\chi\le v^2+M^2 k^2$.

On a ring, $D$ is skew-adjoint in trace norm (here and below the Hilbert norm induced by the normalized trace). Apply Cauchy–Schwarz to the positive operator $1+D^\dagger D/s^2$ and its inverse between $A$ and $h$. Sum over momenta, using Fourier inversion for the local autocorrelation. Passing to infinite volume gives

$$
R(s)\ge\int_{-\pi}^{\pi}
\frac{(1-|k|P)_+^2}{(1+|k|P)^2+(k/s)^2(v^2+M^2 k^2)}
\frac{dk}{2\pi}. \tag{1}
$$

Indeed the finitely many nonzero equal-time tracial coefficients converge by the transfer matrix. At fixed time the local correlation converges by finite-range locality on the full spin chain (the Hamiltonian preserves the allowed sector), then by convergence of the constrained trace on every fixed interval. The trace inequality $|C_L(t)|\le\chi_L$ permits taking the Laplace transform. The same argument gives weak convergence of the probability spectral measures by continuity of the limiting characteristic function at zero.

In (1) put $k=su$ and apply Fatou's lemma. This gives $1/(2v)$ for the first lower bound. For the spectral projection $E$ onto $|\nu|\le a$, the orthogonal complement obeys $\|(1-E)A\|_k^2\le\|DA\|_k^2/a^2$. Thus $\|Eh\|_k/\sqrt\chi$ is bounded below by

$$
\left(\sqrt{\left[(1-|k|P)_+^2-(k/a)^2(v^2+M^2 k^2)\right]_+}-|k|P\right)_+ .
$$

Use this first on rings, square and integrate, and use the closed-set inequality for weak convergence to pass the lower bound to the limit. Scaling $k=au$ now gives the integral of $(1-v^2u^2)_+/(2\pi)$, hence $2/(3\pi v)$. For $v=0$ both lower bounds mean infinity.

## 3. What a superdiffusive exponent would force

Let $Q=1+P+M$. From (1), restricting to $|k|\le\frac12\min(Q^{-1},s/v,\sqrt{s/Q})$ gives

$$
R(s)\ge (24\pi)^{-1}\min(Q^{-1},s/v,\sqrt{s/Q}). \tag{2}
$$

The numerator is at least $1/4$ and the denominator below 3. Omit $s/v$ when $v=0$. Suppose $|C(t)|\le C_0(1+t)^{-\gamma}$ for some $1/2<\gamma<1$. Then $R(s)\le K_\gamma s^\gamma$ for $s\le1$, with $K_\gamma$ independent of the trial matrix. In particular $v=0$ is impossible. For $0<v\le1$ use $s=v^2/Q$ in (2) to get

$$
v^{2\gamma-1} Q^{1-\gamma}\ge(24\pi K_\gamma)^{-1}. \tag{3}
$$

The existence of the log-derivative limit $\beta\in(1/2,1)$ in the question implies the power upper bound for every $\gamma<\beta$, by integrating the derivative where the logarithm is defined. Consequently, **if** a sequence has $Q\to\infty$ and $v=O(Q^{-\eta})$ for some $\eta>0$, then

$$
\beta\le \frac{1+\eta}{1+2\eta}.
$$

For example $\eta>1$ would exclude $2/3$. Convergence faster than every inverse power would exclude the entire open interval $(1/2,1)$. This criterion includes the spatial cost $M$ of the residual as well as the size of the trial matrix. Merely proving that the current has zero persistent component does not provide these rates.

## 4. Exact evaluation of the first three corrections

Let $m_{2r}=\|D^r j\|_0^2$. Use $p=-\sum_{\ell=0}^{n-1} c_\ell (-D^2)^\ell Dj$, which has the required symmetry and parity. Integration by parts in the translation sum reduces least squares to

$$
G_{\ell r}=m_{2(\ell+r+2)},\quad b_\ell=m_{2(\ell+1)},\quad
Gc=b,\quad \chi v_n^2=m_0-b^\top G^{-1}b .
$$

The exact check computes $m_0,\ldots,m_{12}$ (even indices), verifies positivity of the leading minors and solves the equations in $\mathbb Q(\sqrt5)$. It yields $v_0^2=1/\varphi$, $v_1^2=(27-7\sqrt5)/22$, $v_2^2=(2025+4799\sqrt5)/27786$ and $v_3^2=v_*^2$ above.

Here are details of the finite computation. Drop the common powers of $i$ in each commutator. Start with the two signed transitions of $[h_0,h_1]$ on four sites. Each step extends the two words of a transition by identical allowed exterior bits and commutes with all flips centered in the interior of the extended interval. The old endpoints never change, so further centers commute. The new endpoints again never change. In $\omega(A^\dagger T^q A)$ keep pairs of matching input and output words on the overlap, requiring all changes to be there. Multiply their coefficients and weight by the probability of the joint input word $w$ of length $l$,

$$
\frac{u_{w_1}u_{w_l}}{(1+\varphi^2)\varphi^{l-1}},\qquad (u_0,u_1)=(\varphi,1).
$$

This is the Perron limit of the periodic count. Grouping by overlap and the two outer bits implements the contraction without diagonalizing a finite ring. Every matrix is off-diagonal by parity for odd derivatives and antisymmetry for even derivatives. The computation therefore terminates at shifts smaller than the word length.

Run `python -I -B check.py` with Python 3.10+ and SymPy. See [output](output.txt) for all moments and matrix sizes. The calculation certifies the finite trial constants. It supplies no large-order estimate for (3), and both diffusion and superdiffusion remain possible.

## Sources and relation to earlier work

- [Superdiffusive Energy Transport in Kinetically Constrained Models](https://arxiv.org/abs/2210.01146) and [Superdiffusive to ballistic transport in nonintegrable Rydberg simulator](https://doi.org/10.1038/s41534-024-00884-z) motivate the question about finite-time effective exponents.
- [Finite-temperature crossover from coherent magnons to energy superdiffusion in the PXP model](https://arxiv.org/abs/2605.19281) gives additional dynamical evidence.
- [Absence of local conserved quantities in the PXP model](https://arxiv.org/abs/2403.02335) concerns exact conservation. The bounds here use approximate current cancellation with a measured cost. No assumed transport exponent enters the calculation.
