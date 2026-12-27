# H14 · A slow phase can separate the annular and uniform correlations

This appendix tests the distinction between the two measurements. We give an explicit spin singlet at exactly the H14 counts with
$$
 P_L\longrightarrow0,\qquad
 \lim_{L\to\infty}\sqrt{Q_L}>0.023 .
$$
Its energy density stays strictly above the ground energy density. A separate conditional construction at the end concerns states with vanishing excess energy **per site**. Neither construction gives a counterexample for exact zero-field Hubbard ground states.

## Conventions

On a periodic square of side $L\in6\mathbb N$, set $V=L^2$ and use
$$
 s_{xy}=(c_{x\uparrow}c_{y\downarrow}-c_{x\downarrow}c_{y\uparrow})/\sqrt2,\qquad
 \Delta_x=\tfrac14\sum_e\eta_e s_{x,x+e},\qquad
 B_q=V^{-1}\sum_x e^{iq\cdot x}\Delta_x .
$$
Here $e$ runs over the four unit steps, with horizontal sign $+1$ and vertical sign $-1$. The CAR give $s_{xy}=s_{yx}$. For $q_j=2\pi j/L$ define $P_L(j)=\langle B_{q_j}^\dagger B_{q_j}\rangle$, $P_L=P_L(0)$ and
$$
 \mathcal A_L=\{r: \operatorname{dist}_{\rm torus}(r,0)\ge L/(2\sqrt2)\},\qquad
 Q_L^{\rm raw}=\frac1{V|\mathcal A_L|}\sum_x\sum_{r\in\mathcal A_L}
       \langle\Delta_x^\dagger\Delta_{x+r}\rangle .
$$
Distance is Euclidean with shortest periodic representatives. The annulus is inversion symmetric, so the average is real. Write $Q_L$ for the [connected average](DISTANCE.md) after subtracting products of normal one-body contractions. For the explicit state below the subtraction vanishes. Section 4 also deals with this subtraction in the general case.

## 1. An exact fixed-count state

Use the $D=V/2$ disjoint horizontal dimers $d=((2u,v),(2u+1,v))$. Let $y_d=v$, $M=5V/12$ and $\zeta=\exp(4\pi i/L)$. Define a phased Dicke state
$$
 |\Psi_L\rangle=\binom DM^{-1/2}
 \sum_{\substack{I\subseteq\{1,\ldots,D\}\\ |I|=M}}
 \zeta^{\sum_{d\in I}y_d}\prod_{d\in I}s_d^\dagger|0\rangle .
$$
The even creation operators on different dimers commute. Each product is normalized and different sets have different site occupations. Every term is a spin singlet with $N_\uparrow=N_\downarrow=M$. There is no double occupancy. Put
$$
 f=M/D=5/6,\qquad
 \gamma=\frac{M(D-M)}{D(D-1)},\qquad
 \delta=\frac{M(M-1)}{D(D-1)}=f-\gamma .
$$
For a dimer $d$ one has $\langle s_d^\dagger s_d\rangle=f$. For $d\ne d'$ the only contributions transfer a singlet from $d'$ into the empty dimer $d$. Hence
$$
 \langle s_d^\dagger s_{d'}\rangle
 =\frac{\binom{D-2}{M-1}}{\binom DM}\,\zeta^{y_{d'}-y_d}
 =\gamma\,\zeta^{y_{d'}-y_d}.
$$

On any other bond $b$, the vector $s_b|\Psi_L\rangle$ has exactly two dimers with a single remaining electron. The positions of these electrons determine the two removed sites by taking their dimer partners. This vector is therefore orthogonal to the transfer vectors for all distinct undirected bonds, including dimers. Its squared norm is $\delta/4$. Indeed both endpoint dimers must be occupied, with probability $\delta$. The two endpoint spins then have the maximally mixed two-spin marginal, on which the singlet projector has expectation $1/4$.

There are $2V-D=3D$ bonds outside the dimer covering. Since $B_0=(2V)^{-1}\sum_b\eta_b s_b$ and $\sum_d\zeta^{y_d}=0$,
$$
 P_L=\frac{D(f-\gamma)+3D\delta/4}{4V^2}
     =\frac{7\delta}{32V}.
$$
At a displacement in $\mathcal A_L$ the two local pair fields have disjoint supports, because $L/(2\sqrt2)>2$. Only the two covering dimers contribute. The phase depends on the vertical coordinate, which is the same at the two ends of each dimer. We obtain exactly
$$
 \langle\Delta_x^\dagger\Delta_{x+r}\rangle
   =\frac{\gamma}{16}\zeta^{r_2},\qquad
 Q_L^{\rm raw}=\frac{\gamma}{16}w_L(0,2),\qquad
 w_L(j)=\frac1{|\mathcal A_L|}\sum_{r\in\mathcal A_L}e^{-2\pi i j\cdot r/L}.
$$
Here $w_L(0,-2)=w_L(0,2)$ by inversion symmetry. The one-body matrix is site diagonal because an intersite hop changes dimer parity or creates double occupancy. Thus its disconnected products vanish at these displacements and $Q_L=Q_L^{\rm raw}$. One can also average over translations without changing either observable.

## 2. An explicit gap to the ground energy

For the H14 Hamiltonian this state's energy is zero by the preceding one-body and double-occupancy facts. On the same covering, put one electron in the bonding orbital of each of $V/6$ dimers, half of them spin up and half spin down. On the remaining $V/3$ dimers put one up electron and one down electron at distinct sites in an occupation vector. This has the same two counts. Interdimer hopping has zero mean by fixed dimer counts, and only the one-electron dimers contribute energy, each $-1$. In particular $E_0/V\le -1/6$.

Even a test of density uniformity alone would not distinguish the two pair measurements in the explicit state. Two sites on different dimers have occupation covariance $-f(1-f)/(D-1)$, while each site and its dimer partner have covariance $f(1-f)$. Consequently the variance of the normalized density Fourier mode is $O(1/V)$ at every momentum.

## 3. The annular multiplier

In the unit square of centered representatives let $R=1/(2\sqrt2)$. The omitted disk has area $\pi/8$. Since its boundary has zero area, the sums defining $w_L(0,2)$ converge to the normalized annular integral. The whole square integrates the nonconstant Fourier mode to zero. In polar coordinates the disk average of the cosine of $4\pi y$ is
$$
 S=\sum_{j=0}^\infty\frac{(-\pi^2/2)^j}{j!(j+1)!},
 \qquad
 w(0,2)=\lim_L w_L(0,2)=-\frac{\pi}{8-\pi}S .
$$
Indeed the angular mean of $\sin^{2j}\theta$ is $\binom{2j}{j}/4^j$, and the disk mean of the radial power is $R^{2j}/(j+1)$. Termwise integration is justified by absolute uniform convergence.

From $j=1$ onward the ratio of successive absolute terms is $(\pi^2/2)/((j+1)(j+2))<1$. Truncations through $j=7$ and $8$ therefore enclose $S$ from below and above. Using $3.14159<\pi<3.14160$ gives
$$
 \frac{626}{10000}< w(0,2)<\frac{627}{10000},\qquad
 \lim_L Q_L=\frac5{576} w(0,2)>\left(\frac{23}{1000}\right)^2 .
$$
The [exact checker](verify_twist.py) verifies the rational bounds and the finite singlet identities by direct occupation-basis calculations on a separate $4\times3$ torus. These small-volume checks supplement the argument for all $L$.

## 4. A conditional example at small energy density excess

Suppose a sequence of exact-count states has energy $E_0+o(V)$ and satisfies
$$
 P_L\to m^2>0,\qquad
 P_L(j)\to0\quad\text{for each fixed }j\in\mathbb Z^2\setminus\{0\}.
$$
Here $m$ may be the response after removal of the pairing field. No positivity of this response is assumed elsewhere in the example of Sections 1–3.

Apply the unitary
$$
 U_L=\exp\left(i\sum_x p\cdot x\,n_{x\uparrow}\right),\qquad p=2\pi(0,2)/L .
$$
Both counts are unchanged. Only vertical spin-up hopping changes, with a phase difference of order $1/L$ even at the periodic cut. Hence the energy change in absolute value is $O(L)$. Since $U_L^\dagger c_{x\uparrow}U_L=e^{ip\cdot x}c_{x\uparrow}$, the local pair field transforms into $e^{ip\cdot x}\Delta_x$ up to an operator of norm $O(1/L)$, uniformly in $x$. The transformed momentum weight at each fixed grid index $j$ is thus the old one at $j+(0,2)$ up to $O(1/L)$.

For arbitrary states, Fourier inversion gives $Q_L^{\rm raw}=\sum_j w_L(j)P_L(j)$ with one representative per momentum. Parseval gives $\sum_j P_L(j)=V^{-1}\sum_x\langle\Delta_x^\dagger\Delta_x\rangle\le1$ since $\|s_{xy}\|=1$. With centered representatives, $|w_L(j)|\le C/\|j\|_\infty$ for $j\ne0$. To see this, translate the window by one lattice step along a maximal component. At most $2L$ sites change membership, by counting intervals in each row of the disk. The Fourier difference factor has magnitude $2|\sin(\pi\|j\|_\infty/L)|\ge4\|j\|_\infty/L$. Also $|\mathcal A_L|/V\to1-\pi/8$. These bounds make the contribution from all indices beyond any fixed cutoff uniformly small as that cutoff increases.

In exact-count states, possible normal disconnected subtractions in this average cost $O(1/V)$. Each product of two normal contractions summed over all pairs of sites costs $O(V)$ in absolute value by Cauchy–Schwarz and $\operatorname{Tr}G^\dagger G\le2V$ for the one-body contraction $0\le G\le I$. The denominator $V|\mathcal A_L|$ is of order $V^2$ and only finitely many bond and spin choices occur. Anomalous one-point functions vanish at fixed counts.

It follows that the transformed sequence has $P_L\to0$ and $Q_L\to w(0,2)m^2>0$. The twist can move a macroscopic Fourier weight by two grid steps at vanishing cost per site. This inference applies to near-minimizers under the stated hypotheses and does not identify the exact zero-field ground space.

## 5. Exact extrema of the nonzero annular multipliers

Let $D_R$ be the disk of radius $R=1/(2\sqrt2)$ centered at zero in $[-1/2,1/2]^2$. For any fixed integer vector $j\ne0$, its squared Euclidean length $n=|j|^2$ determines the limiting multiplier. The disk integral is invariant under rotations and the whole-square integral is zero. The radial calculation in Section 3 gives
$$
 \begin{aligned}
 w(j)&=-\frac{1}{1-\pi/8}\int_{D_R}\cos(2\pi j\cdot x)\,d^2x\\
 &=-\frac{\pi}{8-\pi}\sum_{r=0}^{\infty}
       \frac{(-n\pi^2/8)^r}{r!(r+1)!}.
 \end{aligned}
$$
The minimum and maximum over all nonzero integer $j$ are respectively
$$
 \begin{aligned}
 c_-&=w(1,0)=-\frac{1}{1-\pi/8}\int_{D_R}\cos(2\pi x_1)\,d^2x,\\
 c_+&=w(2,1)=-\frac{1}{1-\pi/8}\int_{D_R}\cos(2\pi(2x_1+x_2))\,d^2x .
 \end{aligned}
$$
They satisfy the strict rational bounds
$$
 \begin{aligned}
 -0.321838835345 &< c_- < -0.321838835344,\\
 \phantom{-}0.084285664414 &< c_+ < \phantom{-}0.084285664415 .
 \end{aligned}
$$

To verify the extrema, integrate first along chords parallel to $j$. The absolute cosine integral on each chord is at most $1/(\pi |j|)$ by evaluating the sine at both ends. The transverse interval has length $2R$. For $n\ge20$ this gives
$$
 |w(j)|\le\frac{2R}{\pi\sqrt{20}(1-\pi/8)}<0.083 .
$$
For $0<n<20$, enumeration with $0\le j_2\le j_1\le4$ gives exactly the eleven squared lengths
$$
 1,\ 2,\ 4,\ 5,\ 8,\ 9,\ 10,\ 13,\ 16,\ 17,\ 18 .
$$
For these lengths the series terms decrease in absolute value from $r=4$ onward, since $n\pi^2/8<30$. Truncations through $27$ and $28$ give lower and upper bounds on the series. The checker encloses $\pi$ between $3.141592653589793238$ and $3.141592653589793239$ using Machin's identity with the alternating arctangent series. It bounds each term by evaluating its signed endpoints and propagates the prefactor using all four products of interval endpoints. This gives the stated enclosures for $n=1,5$ and $-0.12<w(j)<0.083$ for the other nine lengths. These comparisons prove the global extrema.
