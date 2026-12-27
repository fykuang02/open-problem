# H19 · Two tests for long wavelengths

Use the model, $Z$, $W_L$ and the packet and pseudospin arguments in [Sections 1–3](README.md). The inputs are the final H13 lower bound and the half-filled trial for the upper bound on the supporting field, giving $\Delta=4-\mu\ge6/5$. None of the tests use the checkerboard certificate in #7971.

For a fixed sequence of allowed nonzero momenta, write $a_k(L)=2\sqrt{W_L(kq)}$. All bounds refer to the every-ground-state setting of the main note. In particular, the normalization here is twice the root mean square Fourier coefficient.

## 1. An unconditional disk bound

For $\limsup |q|\le1/9$ we obtain
$$
 \limsup a_1(L)\le34980849151/139968000000<0.249921 .
$$
This includes nonzero limiting momenta. It does not reach the period-eight axial stripe at $|q|=\pi/4$.

In the selected packet of (4), put $h_i=1-n_i^*$, $t_i=\theta_i-\pi$. Then the site means of $h$ and $h\cos t$ are $1/8$ and $r$. Let
$$
 D(t)=\left|\frac1{20}\sum_{j=0}^{19}e^{ijt}\right|^2,\quad
 T_j=\frac{(19-j)(20-j)}{400},\quad
 P(t)=\sum_{j=0}^{18}T_j\sin((j+1/2)t).
$$
By telescoping, $2\sin(t/2)P(t)=1-D(t)$. Take $c=1/60$ and $f(t)=\sqrt2(\sin(t/2)-cP(t))$ in (5). Its square is
$$
 1-\cos t-2c+2cD(t)+2c^2P(t)^2 .
$$
The order of $q$ is eventually larger than 37, since every nonzero wave of order at most 37 has norm at least $2\pi/37$. The phases therefore integrate all these trigonometric polynomials exactly, uniformly in the shift. Since $h_i\le1$, the mean of $h f^2$ is at most
$$
 R-r,\qquad R=(1-2c)/8+2c/20+c^2\sum_j T_j^2.
$$
Use phases lifted to the coordinate representatives of the torus. With $b_j=1_{\{j=0\}}-cT_j$, the mean of $(f(t+q_m)-f(t))^2$ is at most $K q_m^2$ in direction $m$ by orthogonality and $2(1-\cos x)\le x^2$, where $K=\sum_j (j+1/2)^2 b_j^2$. Any sign discrepancy at the wrap bonds costs $O(1/L)$ per site. Using $C_{ij}\le2$ in (5) gives $r\le R+(5/12)K |q|^2+o(1)$. Now apply (4).

## 2. A necessary harmonic weight for amplitude 0.14

For $\limsup |q|\le1/16$ we obtain the implication
$$
 \limsup_L\sum_{k=2}^8 W_L(kq)\le 2\cdot10^{-6}
 \quad\Longrightarrow\quad \limsup_L a_1(L)<0.14 .
$$
The hypothesis is additional. There is no unconditional bound on this total weight here.

Use all normalized packets from Section 2 of the main note with energy excess at most one. The remainder has total probability $o(1)$. For each retained packet choose the phase to maximize the real first coefficient separately. The error in (5) is uniform in those packets and phases for the bounded functions used here. Indeed, for each fixed rotation parameter the initial grand energy per site differs from its infimum by a uniform $o(1)$, and the Taylor error after division is uniformly quadratic in the parameter. Equivalently, apply the proof of (5) to any hypothetical sequence of violating packets.

Set $f(\theta)=\sum_{j=-4}^4 u_j e^{ij\theta}$ with $u=(2,4,7,9,10,9,7,4,2)$, so $f$ is real. Write $f^2=c_0+2\sum_{k=1}^8 c_k\cos k\theta$. In a retained packet write $m_k=2|\langle Z(kq)\rangle|$. The phase alignment makes the contribution from the first harmonic in the mean of $h f^2$ equal to $-c_1m_1$. The order exceeds eight. The same difference bound as above now uses $\sum j^2u_j^2=970$. Thus
$$
 378m_1\le50+(5/12)970|q|^2+\sum_{k=2}^8 c_k m_k+o(1).
$$
Take the weighted $L^2$ norm over the retained packets. For the first mode, the within-packet variance bound and the negligible discarded weight give $\|m_1\|_2=a_1(L)+o(1)$. For the remaining modes use $\|m_k\|_2\le a_k(L)$ by Cauchy–Schwarz and commutation of the packet multipliers with all charge modes. The triangle inequality and another Cauchy–Schwarz estimate now give
$$
 378 a_1(L)\le 50+(5/12)970|q|^2+
 2\sqrt{198198\sum_{k=2}^8 W_L(kq)}+o(1).
$$
The [rational checks](check_harmonics.py) verify both numerical comparisons. Proving the weight hypothesis for actual ground states or controlling the period-eight sector would require further estimates.
