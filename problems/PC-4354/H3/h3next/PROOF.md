# Proof of the density and long-wavelength bounds

## 1. Conventions and the grand energy

Take the square-lattice Hubbard Hamiltonian with one hopping per undirected nearest-neighbor edge in each direction, coefficient $-1$ for each spin, and site term $8 n_{x\uparrow}n_{x\downarrow}$. There is no diagonal hopping. Use
$$
 \Delta_x=\frac{1}{4\sqrt2}\sum_{u=\pm e_1,\pm e_2}\eta_u
 (c_{x\uparrow}c_{x+u,\downarrow}-c_{x\downarrow}c_{x+u,\uparrow}),
 \quad \eta_{\pm e_1}=1,\quad \eta_{\pm e_2}=-1 .
$$
Let $r=7/8$. Densities count both spins. Write $e(n)$ for the thermodynamic ground energy per site, $h$ for a one-site density of the Hamiltonian and $n_0$ for the number operator at the origin. We use the thermodynamic limit and convexity from [Wang's energy argument](https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H03-pair-order-ceiling/energy/proof_energy_bounds.md) and the following consequence from [#5902, Lemma 2](https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H03-pair-order-ceiling/proof.md). Every even translation-invariant state $\omega$ satisfies $\omega(h)\ge e(\omega(n_0))$. Restricting to an open box, separating number sectors and using convexity gives the statement after removal of the surface terms. Thus if $\omega(n_0)=n$ and $\omega(h)=e(n)$, the state minimizes $h-\mu n_0$ for each $\mu\in\partial e(n)$. The subdifferential is nonempty for the interior densities used here.

Use the energy bounds from [the input list](SOURCES.md). The lower affine line
$$
 e(s)\ge l(s)=-0.813065+\mu_0(s-r),\qquad
 \mu_0=1041466727786596844/576460752303423488
$$
is the grand lower bound behind the H13 energy theorem. Only its value at $r$ is needed for results stated solely at $r$. For target densities in a closed interval $I=[n_-,n_+]$, all supporting $\mu$ satisfy
$$
 \max_{t<n_-}\min_{n=n_\pm}\frac{l(n)-u_t}{n-t}
 \ \le \mu\le\
 \min_{t>n_+}\max_{n=n_\pm}\frac{l(n)-u_t}{n-t},\tag{1}
$$
where $u_t\ge e(t)$ ranges over the trial list. Indeed $e(n)+\mu(t-n)\le u_t$ and the fractional linear functions are monotone or constant on this interval. At $r$ the resulting window is $[0.444897672,2.662735024]$ with the exact fractions printed by the checker taking precedence. All windows used are below 4. Particle-hole conjugation on the bipartite lattice gives $e(2-s)=e(s)+8(1-s)$. Therefore a minimizer at these fields has density at most 1, since any density $2-s>1$ has grand energy greater than that at $s$ by $(8-2\mu)(1-s)$. This relation on the infinite lattice also follows by taking even tori in the thermodynamic limit.

## 2. A single state at the given density

We extend the single-state construction of [#7079, §1](https://github.com/wjw12/hubbard-2d-certificates/blob/d2e8216be7214436e6b59752c5c8da72d0a76362/H03-pair-order-ceiling/proof.md) to states of asymptotically minimal energy density. Put $D=V^{-1}\sum_x\Delta_x$. Pass to a subsequence on which $\langle D^\dagger D\rangle\to A^2/4$. For $A=0$ the uniform bound is immediate. Purify the finite states on an auxiliary factor if needed, with the fixed number condition on the physical factor. Denote the vectors by $\psi$ and the finite fixed-number minimum by $E_N$.

On the $N$ sector the spectrum of $(H-E_N)/V$ lies in a fixed bounded interval $[0,C]$. Our energy hypothesis and the thermodynamic limit imply
$$
 \|(H-E_N)\psi/V\|^2\le C\langle(H-E_N)/V\rangle=o(1).
$$
The locality of the even fields gives $\|D\|=O(1)$, $\|[H,D]\|=O(1)$ and $\|[D,D^\dagger]\|=O(V^{-1})$. Thus for each fixed $k$, $\|(H-E_N)D^k\psi/V\|=o(1)$. Also $m_k=\|D^k\psi\|^2=\langle(D^\dagger D)^k\rangle+O_k(V^{-1})$ by reordering. Jensen bounds the limiting inferior by $(A^2/4)^k>0$. By the nonnegative covariance of $x^k$ and $x$ for the spectral measure of $D^\dagger D$, $\liminf m_{k+1}/m_k\ge A^2/4$.

Take $K$ fixed. For sufficiently large $V$ the vectors $\chi_k=D^k\psi/\sqrt{m_k}$, $0\le k<K$, are orthonormal by charge. Their equal real superposition $\Phi=K^{-1/2}\sum_k\chi_k$ has energy density tending to $e(n)$ and density tending to $n$. Moreover
$$
 \langle\Phi,D\Phi\rangle=K^{-1}\sum_{k=0}^{K-2}\sqrt{m_{k+1}/m_k}.
$$
Average over translations and take a local limit first in volume, then in $K$. This gives an even translation-invariant minimizer at density $n$ with $\omega(\Delta_0)\ge A/2$. The two limits need no uniform estimates in $K$.

## 3. An inequality common to both collections of certificates

For any even translation-invariant minimizer at field $\mu$, let $s$ be its density and $d=s-r$. Rotate the overall charge phase to make the local pair expectation nonnegative. Average over spin rotations, over the square group accompanied by a charge rotation squaring to the $d$-wave sign, and over complex conjugation. These averages preserve that expectation, $s$ and the energy. In the averaged state $\phi$,
$$
 F=\phi(c_{0\uparrow}c_{e_1,\downarrow})=|\omega(\Delta_0)|/\sqrt2\ge0 .
$$
The factor follows by the four signed bonds and the two singlet terms. We use the *same* averaged state for all rows. Grand minimality gives stationarity for every local monomial and positivity $\phi(X^\dagger[H-\mu N,X])\ge0$ for homogeneous parity $X$. These follow from the widely separated copies of local channels in #5902, Lemma 4. This latter condition matters for the older rows.

The inputs in the scalar tables have the form $(a,b,\lambda;(c_0,\nu_0),(c_m,\nu_m),(c_1,\nu_1))$. For $a\le\mu\le b$, $p=(\mu-a)/(b-a)$, set $B_\mu(v)=(1-p)^2 v_0+2p(1-p)v_m+p^2v_1$. The source identities of #7079 §§2–7 and #5902 §§6–7 give
$$
 \lambda F\le\phi(h)-B_\mu(c)-B_\mu(\nu)d .\tag{2}
$$
To see the scope of (2), the terminal operator reduction bounds each remaining word by its norm estimate and keeps the identity and one-spin density coefficient. Its expectation is bounded below by $c_j+\nu_j d$, since the one-spin density is $s/2$. The constant $r$ just specifies the expansion point. In particular the even centered plane-wave blocks use a positive extended matrix including the identity and require no prescribed value of $\phi(n_0)$.

For clarity, write the two endpoint expressions as $h'-\lambda P-H_i+\mu_i C_i$ in expectation, where $P$ represents the pair, $h'$ represents the energy, and $H_i-\mu C_i$ is a sum of stationarity terms and any grand positive terms of the older checker. Its expectation at the actual field is nonnegative. Subtract their convex combination with weights $1-p,p$ at the **actual** field. Expanding leaves the two endpoint expressions with squared weights and a middle expression $h'-\lambda P-(H_0+H_1)/2+(b C_0+a C_1)/2$ with weight $2p(1-p)$. The middle has its own certificate, allowing additional neutral stationarity terms. This argument does not impose stationarity at the endpoint fields.

For each trial $t$, $\phi(h)-\mu s\le u_t-\mu t$. Consequently the common upper lines are
$$
 F\le g(\mu,d)=\frac{u_t-\mu(t-r)-B_\mu(c)+(\mu-B_\mu(\nu))d}{\lambda}.\tag{3}
$$
For the state of §2 we have $s=n$ and $A\le\sqrt8 F$. On each field subinterval in [verify.py](verify.py), choose a trial and a valid row. Maximize the right side of (3) over $n$ at the two endpoints of $I$ because it is affine in $n$. For each endpoint maximize the quadratic exactly, checking its stationary point when interior and concave. The least of these upper bounds over available rows is valid throughout that cell. The largest nonnegative part over all cells, multiplied by $\sqrt8$, gives the table. Comparisons are made after squaring positive bounds.

### 3.1. Nonuniform phases and a moving peak

The single-mode table also applies to $D(f)=V^{-1}\sum_x f_x\Delta_x$ for any deterministic, possibly state-dependent weights with $|f_x|\le1$ and
$$
 g_L=V^{-1}\sum_{\langle xy\rangle}|f_x-f_y|\longrightarrow0.
$$
This covers $f_x=e^{-iq_Lx}$ for every $q_L\to0$, including the maximizing single peak in any shrinking neighborhood.

Indeed choose integer $b_L\to\infty$ with $b_L/L+b_L g_L\to0$ and partition into rectangles of sides between $b_L$ and $2b_L$. Replace $f$ on each by its average. The mean absolute error is at most $O(b_L g_L)$. On each rectangle bound the deviation from the mean by the mean pairwise difference, then join each ordered pair by a horizontal and a vertical segment. Each internal edge is traversed by at most $(2b_L)^3$ paths, divided by the rectangle area of at least $b_L^2$. The corresponding change in $D(f)$ is $o(1)$ in operator norm.

Each complex cell average in the closed disk is a convex combination of two unimodular values. Expanding independently by cells, the resulting operator is a convex combination of operators with unimodular cell weights. For such a weight $z$ multiply each annihilator on the cell by a common square root of $z$. This is a number-preserving unitary change of variables. Only boundary bonds contribute to the difference between the transformed $D_0$ and the desired operator, hence the norm error is $O(1/b_L)$. The Hamiltonian density changes by the same order in norm. Choose at each size the combination member maximizing the norm on the purified state. The transformed sequence still has asymptotically minimal energy density and the prescribed charge, so the single-mode table applies. The triangle inequality gives the same bound for the original weights. The square roots need no global smooth branch.

## 4. Spectral mass near zero

Here $n=r$. The finite measures on the reciprocal torus with atom weights $\langle D_q^\dagger D_q\rangle$ and $\langle R_q^\dagger R_q\rangle$ have bounded total mass by Parseval. Translation averaging preserves them. Extract a subsequence with simultaneous weak limits and a local limit $\omega$ of the translation-averaged states. The Fourier coefficients of the limits are the local two-point functions, with the appropriate displacement sign. The state is even, translation invariant and minimizing for the same supporting $\mu$ by §1. Let $m,w$ be the two limiting measures' masses at zero.

For any closed set shrinking to zero, the limiting superior along this subsequence is bounded by the atom, by first using fixed closed neighborhoods. More explicitly, to treat the double limit $M$ in the main note choose radii tending to zero and increasing volumes whose pair masses approach $M$, and then extract as above. This gives $M\le m$. Conversely, for any such weak limit, each fixed open ball gives a limiting inferior along its subsequence at least its limiting measure's mass on the ball. Hence $m\le M$ and $w\le W$. No common sequence maximizing both observables is assumed.

Take the translation-ergodic decomposition of $\omega$ on the even algebra as in #5902, Lemma 3, extending the components by zero on odd words. All components minimize the same affine grand functional almost surely, by its minimum property and the barycenter identity. Write $\mathbb E$ for the component average. The squared box averages of the respective local fields converge in expectation to $m,w$ by integrating the squared normalized Fourier sums of boxes against the two measures. These bounded kernels converge pointwise to the indicator of zero. In a translation-ergodic component the same squared averages converge to the squared one-point means by the mean ergodic theorem and asymptotic commutativity of the even algebra. Dominated convergence and the componentwise symmetrization of §3 give
$$
 4m=8\mathbb E F^2,\qquad w=\mathbb E d^2,\qquad
 \mathbb E d=0,\qquad -r\le d\le1-r .\tag{4}
$$
No decomposition of the finite samples into spatial phases is assumed.

## 5. Joint scalar certificates and the coexistence criterion

On a field cell $[a',b']$ inside a row's interval, restrict (3) to the three Bernstein coefficients there, written $h_j+k_jd$. These are computed by evaluating the symmetric polarization at $(a',a'),(a',b'),(b',b')$. At $d=\sigma u$, $\sigma=\pm1$, $u\ge0$, the row has the upper bound $\max_j h_j+u\max_j(\sigma k_j)$. Take the minimum over valid rows, and its positive part, to get $G_\sigma(u)\ge F$. This continuous piecewise affine envelope has possible breakpoints only at crossings of the listed lines and zero.

For each cell we exhibit a rational $s_*$ such that
$$
 8G_\sigma(u)^2<C+s_*\sigma u+q u^2
$$
over both signs and their entire ranges in (4). For $(C,q)=(0.22371^2,0)$, [verify.py](verify.py) checks the intersections and endpoints. On any interval between intersections the square of a positive part of an affine function is convex. For $(C,q)=(0.218818897^2,0.515)$, [trade.py](trade.py) also checks each interior quadratic maximum, recomputing it exactly after the slope has been chosen. The respective files [witness.json](witness.json) and [trades.json](trades.json) store closed intervals and slopes. There are finitely many compact cells, so the strict inequalities have positive uniform slack. Average and use (4), $m=M$ and $w\le W$ to prove the claimed two bounds.

If $2\sqrt M\ge0.22$, the same argument gives $w>(0.22^2-0.218818897^2)/0.515>0.00100638$. The law of the component density thus has essential endpoints $\alpha<r<\beta$. The common supporting line touches $e$ at almost every component density, hence at both endpoints by continuity, and then everywhere between by convexity. Integrating $(s-\alpha)(\beta-s)\ge0$ yields $w\le(r-\alpha)(\beta-r)\le(\beta-\alpha)^2/4$. Since $0.06344^2/4<0.00100638$, the claimed minimum width follows. If $e$ has no affine segment straddling $r$, every weak limit has $w=0$ by the same reasoning. Extracting a subsequence maximizing charge mass in place of pair mass now gives $W=0$.
