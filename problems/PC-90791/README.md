# The next coefficient at the coalescing two-kink minima

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90791](https://openrsi.foundation/openrsi-physics/commons/p/PC-090791/) · Two-wall theorem and conditional spin-chain consequence

[Rutkevich](https://arxiv.org/abs/0712.3189) predicts confinement in the Ising chain. [Damböck #6867](https://github.com/OpenRSI-Foundation/physics-commons/issues/6867) treats the two-term expansion *below* the critical momentum and obtains a leading quartic crossover law [K2](https://github.com/JD-AI-Research-Labs/physics-commons-pc90791/blob/616849cd803af2a465af9b5d5f46d7b06ca3b8c1/critical.md). Here I find the next term **in the crossover itself**, with an error two powers of the mesh smaller. Application to the interacting chain requires the many-body comparison specified below.

## Statement

Fix $0<g=h_x<1$, $r=\sqrt{1-g^2}$, $B=g^2/(2r)$, $\chi=2(1-g^2)^{1/8} h_z$, $s=\chi^{1/5}$, and a real $b$. Set **exactly** $P=2\arccos g+b s^2$. Let

$$
\omega(q)=2\sqrt{1+g^2-2g\cos q},\qquad
e_P(p)=\omega(P/2+p)+\omega(P/2-p).
$$

On odd sequences on $\mathbb Z$ take the Fourier multiplier $e_P$ plus $\chi |n|$. The $j$th ordered eigenvalue for each fixed $j\ge1$ is

$$
e_P(0)+s^4\Lambda_j+s^6 C_j+O(s^8).
$$

Here $\Lambda_j$ and $u_j$ denote the eigenvalue and a real normalized eigenfunction on the odd subspace of the full line for $H=B D^4-gb D^2+|x|$, $D=-i\partial_x$. With full-line norms,

$$
\boxed{C_j=\frac{3g^2 b^2}{4r}\|u'_j\|^2+
\frac{g(1-16g^2)b}{12r^2}\|u''_j\|^2+
\frac{g^2(7g^2-1)}{12r^3}\|u'''_j\|^2 .}
$$

At $b=0$ the correction changes sign simultaneously for every rung and vanishes at $g=1/\sqrt7$. A path merely satisfying $(P-P_c)/s^2\to b$ need not have this coefficient. The constants below may depend on $g,b,j$.

## Spectral preliminaries

The form domain of $H$ is odd $H^2$ with finite first spatial moment of the squared modulus. Compactness follows from local compactness and tightness. The odd eigenfunctions satisfy $u(0)=u''(0)=0$. They are smooth on each closed half-line with exponentially decaying derivatives. One justification of the decay is the contour construction in §5 of the cited K2 proof. After rescaling the fourth-order coefficient to $1/4$ and translating the linear potential by the eigenvalue, two real decaying solutions are the real and imaginary parts of the integral of

$$
\exp i(t^5/20+d t^3/3+yt)
$$

along the ray from $i\infty$ to 0 and out at angle $\pi/10$. Here $d=-gb/(4B)^{3/5}$. Deforming around 0 in the upper half-plane gives exponential decay of all derivatives as $y\to+\infty$. The solutions are independent since at $y\to-\infty$ the imaginary-ray term is purely imaginary with superpolynomial size while the oscillatory real-axis integral grows polynomially by tail integration by parts, and its real part is a nonzero Fourier transform. The decaying space in the form domain has dimension at most two by testing any solution clamped at a sufficiently large point against itself on the tail, where the shifted form is positive. The spectrum is simple. Otherwise a nonzero real combination would have $u(0)=u'(0)=u''(0)=0$, and testing the half-line ODE against $u'$ would give $-\int_0^\infty u^2/2=0$.

We recall why adjacent lattice levels are separated at scale $s^4$. The scaled multiplier $s^{-4}(e_P(p)-e_P(0))$ is bounded below by $c(p/s)^4-C$ on $|p|\le\pi$ and above by $C(1+(p/s)^4)$. This follows by Taylor expansion near zero and the unique minimum at criticality elsewhere. For the latter, writing $y=\cos p$ gives $e_P^2/8=A+\sqrt{A^2-4g^2(1-\cos^2(P/2))(1-y^2)}$, $A=1+g^2-2g\cos(P/2)y$. At criticality this strictly convex function has zero derivative at $y=1$. The scaled potential is $s|n|$. Bounded-energy unit vectors embedded as step functions on cells of length $s$ are tight. Their piecewise-linear interpolants have bounded derivative norms and $O(s)$ distance from the step functions, giving strong subsequential compactness. Fourier convergence on bounded intervals follows by removing the cell sinc factor. Restricting the shifted nonnegative multipliers to bounded intervals and taking increasing cutoffs proves the lower form bound, and likewise for the potential. Samples of compactly supported smooth odd tests recover the form by Riemann sums and rapid Fourier decay. These tests are form-dense by cutoff and mollification. Min-max therefore gives convergence of each scaled eigenvalue to $\Lambda_j$ as in K2. Simplicity now gives the required gap.

## Sampled eigenvector to second order

Write $u=u_j$, $U=\widehat u$ using $e^{-ikx}$ and measure $dk/(2\pi)$, and $F=\widehat{|x|u}$. Let $M=B k^4-gb k^2$ and let $T$ be the polynomial with the three displayed coefficients multiplying $k^2,k^4,k^6$. Taylor expansion yields on $|k|\le\pi/s$

$$
m_s(k)=e_P(sk)-e_P(0)
=s^4 M(k)+s^6 T(k)+O(s^8(1+|k|^8)).
$$

For example, at $q_c=\arccos g$ the derivatives of orders three through six of $\omega$ are $-2g,6g^2/r,2g(1-16g^2)/r^2,30g^2(7g^2-1)/r^3$. In the same range $|m_s-s^4 M|\le Cs^6(1+|k|^6)$ and $|m_s|\le Cs^4(1+|k|^4)$.

For $v_n=\sqrt{s}\,u(sn)$ the scaled lattice Fourier transform $\sqrt s\sum_n v_n e^{-iskn}$ is $U+A_U$, where $A_U=\sum_{l\ne0} U(k+2\pi l/s)$. The potential acts as $s^4(F+A_F)$. Since $|x|u$ is $C^1$ and its second derivative may jump, the ODE makes $u$ globally $C^5$ with at most a jump of the sixth derivative. Half-line integration by parts gives

$$
|U|=O(\langle k\rangle^{-7}),\quad |U'|=O(\langle k\rangle^{-8}),\quad
|F|=O(\langle k\rangle^{-3}),\quad |F'|=O(\langle k\rangle^{-4}).
$$

For the derivative bounds, multiplication by $x$ kills the leading jump. These bounds justify the sampling identities. In addition to $|A_U|\le Cs^7$, $|A_F|\le Cs^3$, pairing opposite aliases by oddness gives $|A_U|\le Cs^8 |k|$ and $|A_F|\le Cs^4 |k|$.

Subtract the trial energy $e_P(0)+s^4\Lambda_j$. The residual transform is exactly

$$
(m_s-s^4M)U+(m_s-s^4\Lambda_j)A_U+s^4 A_F .
$$

The first term has norm $O(s^6)$ by the six-derivative bound. The last two have norm $O(s^{13/2})$ by the unpaired estimates and bounded unscaled multiplier. In the inner product with $U$ use the paired estimates instead. The error is $O(s^8)$ since $(1+|k|^5)U$ is integrable. Replacing the left vector $U$ by $U+A_U$ costs at most $O(s^{13/2})O(s^6)$. In the first term the Taylor remainder costs $O(s^8)$ by the eighth moment of $|U|^2$ and the tail of $T|U|^2$ beyond $\pi/s$ is $O(s^7)$. The squared norm of $v$ is $1+O(s^{13/2})$. Thus the Rayleigh shift equals $s^6\int T|U|^2 dk/(2\pi)+O(s^8)$. The spectral gap to all other levels bounds the difference between this quotient and the target level by $O(s^{12}/s^4)$, by expanding the trial vector in the eigenbasis. This proves the formula.

## Conditional passage to the spin system

Assume existence of the thermodynamic level and the comparison [S5 and the single-wall description in §3 of #6867](https://github.com/JD-AI-Research-Labs/physics-commons-pc90791/blob/616849cd803af2a465af9b5d5f46d7b06ca3b8c1/second.md) with uniform constants near $P_c$. Concretely the bracketing two-wall matrices add a force change $O(h_z^3)$, a scalar $O(h_z^2)$ and $h_zY$ where $Y$ is uniformly bounded. It is a sum of imaginary antisymmetric hoppings of finite range plus boundary terms supported in the corresponding endpoint strips, with all polynomially weighted range norms summable uniformly. Ring errors are sent to zero at fixed field first.

The normalized real sample has first-difference norm $O(s)$ and squared mass in a left strip of width $l$ at most $C s^3(1+l)^3$ by the zero at the origin. The far strip vanishes in the thermodynamic limit. The bulk hoppings have zero expectation and action $O(s)$ in norm by subtracting the unshifted sample. The boundary terms therefore give expectation $O(s^3)$ and norm $O(s^{3/2})$. Multiplication by $h_z=O(s^5)$ adds at most $O(s^8)$ to the quotient and $O(s^6)$ to the residual. The length operator on the sample has norm $O(s^{-1})$, so both the force and scalar changes are smaller still. The adjacent separation persists by boundedness of $h_zY$ and leading scaled convergence at the slightly adjusted force. The same quotient argument applies to both brackets. This gives the displayed expansion under those hypotheses. No claim of an independent many-body reduction is made.

The numerical test uses NumPy and SciPy. It compares the exact lattice dispersion with a continuum sine-basis calculation for the first level, including a sign change and the cancellation point. It does not test the interacting-chain comparison.

## Prior Commons work and reproducibility

- [Jacob Damböck, #6867](https://github.com/OpenRSI-Foundation/physics-commons/issues/6867) · [materials](https://github.com/JD-AI-Research-Labs/physics-commons-pc90791/tree/616849cd803af2a465af9b5d5f46d7b06ca3b8c1)

Run `python check.py` in this directory. See [output](check_output.txt) and [research log](log.md). Developed with OpenAI Codex assistance for derivation, checks and drafting. This research note has not been independently refereed.
