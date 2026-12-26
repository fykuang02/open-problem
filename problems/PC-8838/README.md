# PC-8838 · Beyond every fixed power for the localized random-mass chain

## Statement and scope

For the pinned random-mass chain, the upper-half harmonic energy fraction remains small on every fixed polynomial time scale, in the thermodynamic-first weak-coupling limit, for the extensive random-phase preparation specified below. This gives a **superpolynomial lower bound** on the equipartition time. A separate appendix tracks the order dependence to obtain the lower scale $\exp(c[\log(1/g)]^{4/3})$. These results permit a succession of drifting effective powers. They do not prove a sequence of plateaus, a matching upper scale or eventual equilibration.

Use fixed ends, or periodic ends. The masses are independent uniform on $[1-\delta,1+\delta]$, $0<\delta<1$. Fix $b>0$. Divide energy by the initial energy density $\varepsilon$ and coordinates and momenta by $\sqrt{\varepsilon}$. The dimensionless Hamiltonian is
$$
 H=H_0+gV=\frac12 p^TM^{-1}p+\frac12 q^TKq+\frac g4\sum_x q_x^4,\qquad
 K=bI-\Delta,\quad M=\operatorname{diag}(m_x),\quad g=\beta\varepsilon>0 .
$$
Here $\Delta$ is the discrete Laplacian with the stated ends. This rescaling does not change time. Put $u=M^{1/2}q$, $v=M^{-1/2}p$, $A=M^{-1/2}KM^{-1/2}$, with orthonormal real eigenvectors $e_j$, eigenvalues $\lambda_j=\omega_j^2$ in increasing order and harmonic energies
$$
 E_j=\tfrac12[(e_j^Tv)^2+\lambda_j(e_j^Tu)^2].
$$
All eigenvalues are in the fixed interval $[l,L]=[b/(1+\delta),(b+4)/(1-\delta)]$. Frequencies therefore stay uniformly positive.

Conditional on the masses choose initial harmonic energies summing to $N$, each at most a constant independent of $N,g$, supported on the lowest $\lfloor N/2\rfloor$ modes. Take independent uniform phases. This includes equal harmonic energy on the lowest fixed positive fraction below one half. Multiply all initial coordinates and momenta by a common factor in $(0,1]$ to make $H=N$ exactly. The conclusion for the harmonic normalization alone follows by the same proof, as $H/N=1+o_{\mathbb P}(1)$ in the limit used below.

**Result.** With probability over masses and phases, for every fixed $P>0$ and $\eta>0$,
$$
 \lim_{g\downarrow0}\limsup_{N\to\infty}
 \mathbb P\left\{\sup_{0\le t\le g^{-P}}
 \frac1N\sum_{j\le\lfloor N/2\rfloor}\big(E_j(0)-E_j(t)\big)>\eta\right\}=0 .
 \tag{1}
$$
The initial rescaling loses $o_{\mathbb P}(N)$ of harmonic energy. Positivity of the quartic potential gives $H_0(t)\le N$. Thus (1) controls the upper energy fraction even with a denominator of *instantaneous harmonic* energy. The same holds for any nonnegative normalized time averaging within that window. Since $\exp S$ cannot exceed the number of modes in the upper half, the question's indicator is at most twice the upper fraction, up to rounding. Consequently
$$
 \lim_{g\downarrow0}\limsup_{N\to\infty}\mathbb P\{T_{\rm eq}\le g^{-P}\}=0 .
$$
This statement concerns typical times in probability, with no assumption on the time-evolved phase distribution. Constants can deteriorate with $P,b,\delta$. Concentrating the initial energy on a subextensive number of modes with growing modal energies is outside the hypotheses.

### Relation to earlier work

[The numerical classification of thermalization](https://doi.org/10.1103/PhysRevE.111.024122) motivates distinguishing a final power law from a sequence of crossovers. [De Roeck, Huveneers and Prośniak](https://arxiv.org/pdf/2308.11243) develop perturbation around localized harmonic modes for random pinning and prove slow equilibrium relaxation. Their §2.5 treats nonequilibrium data under a dynamical moment assumption. The mass disorder here multiplies the spectral parameter in the eigenfunction equation. I give the local small-divisor estimate for that pencil in §2. The other essential step is controlling amplitudes on polynomial-size windows by almost conserved energies between good cuts, so no uniform-in-time moment hypothesis is imposed. [Work on localized finite-energy packets](https://arxiv.org/abs/2502.02344) concerns a different preparation and observable.

## 1. Uniform harmonic estimates on Dirichlet windows

All intermediate spectral estimates concern an arbitrary Dirichlet interval of length $s$. Put $\phi_j=M^{-1/2}e_j$. At site $i$ the recurrence and variation formulas are
$$
 \phi_j(i+1)=(2+b-\lambda_j m_i)\phi_j(i)-\phi_j(i-1),\qquad
 \partial_{m_i}\lambda_j=-\lambda_j\phi_j(i)^2 .
 \tag{2}
$$
The tridiagonal spectrum is simple. Varying one mass is a rank-one perturbation of $K^{-1/2} M K^{-1/2}$, whose eigenvalues are the reciprocals of $\lambda_j$. The ordered eigenvalue curves have nonoverlapping range interiors by interlacing. In particular integrating (2) at a fixed site gives
$$
 \mathbb E_{m_i}\sum_j \phi_j(i)^2 1_{\{\lambda_j\in I\}}\le C|I|.
$$
Writing $\nu$ for the count in $I$, summing over $i$ gives $\mathbb E\nu\le Cs|I|$. For an independent replacement of $m_i$ let the count be $\nu'$. Then $\nu-1\le\nu'$ by interlacing. Multiply the site summand above by $\nu-1$, bound it by the corresponding expression with $\nu'$, and integrate the original $m_i$ first. Since $\sum_i m_i\phi_j(i)^2=1$, this gives $\mathbb E\nu(\nu-1)\le Cs^2|I|^2$. Cover the spectrum by overlapping intervals of length $2\tau$ to get
$$
 \mathbb P\{\min_{j\ne k}|\lambda_j-\lambda_k|<\tau\}\le Cs^2\tau .\tag{3}
$$

We also need the uniform estimate
$$
 \mathbb E\sum_j |e_j(x)e_j(y)|\le C e^{-c|x-y|}.\tag{4}
$$
Here are details specific to random masses. The transfer matrices $T_i(\lambda)$ have rows $(2+b-\lambda m_i,-1),(1,0)$. The group contains nontrivial upper shears by taking ratios, and the only line with finite orbit under the shears is moved by $T_i$. For each fixed $\lambda\in[l,L]$ the Lyapunov exponent is strictly positive by [Furstenberg's theorem, e.g. Theorem 3.4 here](https://personal.science.psu.edu/jzd5895/docs/trieste.pdf). All norms and inverse norms of a single matrix are bounded uniformly.

There is a fixed block length $k$ such that $\inf_{\lambda,\|a\|=1}\mathbb E\log\|T_k\cdots T_1 a\|>0$. Indeed otherwise take lengths tending to infinity with nonpositive average drift, and pass to a limiting parameter and a weak limit of the averaged laws of the incoming projective directions. By telescoping their one-step evolution the limit is stationary for that parameter, and its mean logarithmic increment is nonpositive by continuity. Any such stationary law has no atoms since the finite set of heaviest atoms would be invariant. Under that law the mean increment equals the positive Lyapunov exponent by the multiplicative ergodic theorem: a direction independent of the future misses the contracting line almost surely and bounded increments allow taking expectations. This contradicts nonpositive drift. Taylor expansion for the fixed block and iteration now give, for some $0<\sigma<1$,
$$
 \sup_{\lambda,\|a\|=1}\mathbb E \|T_k\cdots T_1 a\|^{-\sigma}\le 1-c .
$$

For $x<y$, use the left Dirichlet solution $w$ with first value one. At an eigenvalue with $\phi_j(y)\ne0$ the ratio $\phi_j(x)/\phi_j(y)$ equals $w_x/w_y$, independent of $m_y$ at fixed spectral parameter. Integrating $m_y$ by (2) bounds
$$
 \mathbb E\sum_{\phi_j(y)\ne0}\phi_j(y)^2
 \left|\frac{\phi_j(x)}{\phi_j(y)}\right|^\sigma
 \le C\int_l^L \mathbb E|w_x/w_y|^\sigma\,d\lambda .
$$
To bound the integral, average first over $m_{y-1}$. Uniformly in $(a,d)\ne(0,0)$,
$\mathbb E |(2+b-\lambda m_{y-1})a-d|^{-\sigma}\le C\|(a,d)\|^{-\sigma}$ by direct integration when $|a|$ is comparable to the norm, and by domination by $|d|$ otherwise. Apply this to $(w_{y-1},w_{y-2})$ and the block estimate to the product from $x$ to $y-2$, conditional on $(w_x,w_{x-1})$. Leftover lengths less than $k$ cost a constant. This yields exponential decay. The opposite ratio uses the right Dirichlet solution. Each product $|\phi_j(x)\phi_j(y)|$ is bounded by one of these two weighted ratios (take the larger component as denominator), proving (4).

## 2. A finite-order small-divisor estimate for the mass pencil

For each fixed integer $D$ there are constants $C,A_0,c>0$ such that, for all sufficiently long Dirichlet intervals and $0<z<1$,
$$
 \mathbb P\left\{\min_{a\in\mathbb Z^s,\ 0<\|a\|_1\le D}
 \left|\sum_j a_j\omega_j\right|\le z\right\}
 \le C s^{A_0} z^c .\tag{5}
$$
Only logarithmic-size intervals will need (5). I detail the transversality argument since a uniform shift of all masses does not add a scalar matrix to $A$.

### Squared solutions and independent blocks

Consider $1\le d\le D$ deterministic parameters $\lambda_j\in[l,L]$ separated by $\tau$, real solutions $w_j$ to (2) at those parameters, and signs $\epsilon_j$. Their starting pairs are bounded by a constant and the largest starting absolute value is at least $c_0/\sqrt{s}$. We generate the recursion on a **fixed** segment of independent masses. We claim that the probability of
$$
 \left|\sum_{j=1}^d\epsilon_j w_j(i)^2\right|\le h
 \quad\text{throughout this segment}
$$
is at most $(C s h\,\tau^{-D^2})^{\alpha J}$ for a segment of $J$ successive blocks, with $\alpha>0$ depending on $D$. Constants may depend on the chosen fixed $J$. The starting values are $w_j(i_0-1),w_j(i_0)$ and the first unrevealed mass is $m_{i_0}$.

At the start $i$ of each block of $D+1$ masses, bounded inverse transfers over this finite segment leave a pair with maximum at least $c_J/\sqrt{s}$. If the maximum at $i$ is at least $c'_J/\sqrt s$, start at $a=i$. Otherwise expose $m_i$ and start at $a=i+1$. The recurrence guarantees that the new maximum at $a$ is at least $c'_J/\sqrt{s}$ if the constant is chosen small. At this point $m_a$ and subsequent masses are still independent. For $t=0,\ldots,d-1$, the coefficient of $\prod_{v=0}^{t-1}m_{a+v}^2$ in the squared-solution sum at $a+t$ is exactly
$$
 \sum_{j=1}^d\lambda_j^{2t}\epsilon_j w_j(a)^2 .
$$
The Vandermonde matrix on the squared parameters has inverse norm at most $C\tau^{-D^2}$ by its determinant and bounded entries. At least one of these polynomials thus has a coefficient of size $\ge c_J\tau^{D^2}/s$.

For a polynomial on a fixed product of uniform intervals of bounded degree and dimension, a coefficient of magnitude $\ge M$ gives a sublevel probability at height $h$ of at most $C(h/M)^\alpha$. In one variable this follows by interpolating at degree-plus-one points of the sublevel set separated by a constant times its measure. For induction take the corresponding coefficient polynomial in the other variables. Exclude the set where its absolute value is below $\sqrt{hM}$ by induction, then apply the one-variable estimate. A constant polynomial is immediate. This proves the block bound conditionally on all earlier blocks and hence proves the claim by iteration.

Now the spectral parameters and starting data may be random. Cover the **deterministic** admissible set of parameters and starting pairs by a net of radius $c_J' h$, with centers in that set. Its size is at most $C_J h^{-3D}$. Solutions and their squared sums on the fixed segment have uniformly bounded parameter derivatives, so the tested threshold merely doubles on the net. Take $\tau=h^{1/(2D^2)}$ and choose fixed $J$ with $\alpha J/2>3D+1$. Summing over all choices of signs, lengths $d$, starting locations and orientations, the failure probability is at most $C s^{A_0} h$. This union bound is what allows application to actual eigenvectors despite their dependence on every mass.

### From gradients to energies

For $F=\sum_j a_j\omega_j$ in (5), (2) gives
$$
 \partial_{m_i}F=-\tfrac12\sum_j a_j\omega_j \phi_j(i)^2 .
$$
Absorb $\sqrt{|a_j|\omega_j}$ in the initial data of each nonzero term, leaving just a sign in the preceding argument. One such normalized mode has a component at least $c_0/\sqrt s$. Start there, orienting the fixed segment toward the longer side. A Dirichlet zero can serve as the preceding value. Thus outside the preceding failure set and the gap event (3), **all** these gradients have some component of magnitude $\ge h/2$.

Fix a coefficient vector and a coordinate of such size, and vary that mass alone. Partition its interval into pieces of length at most $c h\tau$, with $O(1/(h\tau))$ pieces. In any piece containing a qualifying point, Weyl's inequality keeps the gaps at least $\tau/2$, and the absolute second derivative of $F$ is at most $C_D/\tau$. Indeed $A$ and its first two derivatives have bounded norm, and differentiating a simple eigenvector uses the reduced inverse with norm at most $2/\tau$. Thus for small fixed $c$ the first derivative has constant sign and magnitude $\ge h/4$ on that piece. The conditional length giving $|F|\le z$ is at most $C z/(h^2\tau)$ in total. Sum over $O_D(s^{D+1})$ vectors and coordinates. Taking $h=z^{1/4}$ and adding (3) and the net failure bound proves (5).


## 3. Good cuts and polynomial-time control in a finite window

Use $T=g^{-P}$, a Dirichlet window of length $W=\lceil g^{-8(P+1)}\rceil$, and let $r$ be a fixed integer greater than $2P+8$. Take
$$
 D=2r+2,\qquad a=\theta=1/32,\qquad
 B=\lceil g^{-a}\rceil,\quad R=\lceil C_*\log(1/g)\rceil .
$$
Write $\mathcal L$ for factors bounded by some fixed power of $\log(1/g)$ times a constant, which may depend on $P$. Below, the probability of failure of a good window tends to zero as $g\downarrow0$, uniformly in the size of the larger chain.

### Localization and local tests

Center each Dirichlet mode at a site $x_j$ of maximum absolute component. Given any fixed $Q$, for sufficiently large $C_*$, (4) and a union bound imply with probability $1-o(1)$
$$
 |e_j(x)|\le g^Q\quad\text{whenever }|x-x_j|>R,\quad\text{for all modes}.
 \tag{6}
$$
In fact $|e_j(x_j)|\ge W^{-1/2}$ and $W$ is only polynomial. Choose $Q$ arbitrarily large compared with $P,r$ so all occurrences of (6) below allow polynomial losses in $W$. For specificity $Q=1000(r+1)(P+1)$ suffices. By orthogonality the number of centers in an interval of length $u$ is at most $2(u+2R)$, using the mass enclosed in the enlarged interval.

Set $D_0=20(r+1)R$. Call a site good if, on the Dirichlet subinterval of radius $2D_0$ about it, all nonzero divisors in (5) exceed $2g^\theta$. Do not test sites within $2D_0+1$ of the window ends. By (5) the individual failure probability is $O(g^{c_1})$ for some $c_1>0$, absorbing logarithms. On (6), passing this test implies the corresponding bound $g^\theta$ for all combinations of the **window** modes centered within $D_0$ of the site. To see this, restriction to the test interval gives normalized vectors up to errors $O(\sqrt W g^Q)$, with eigenvalue residual $O(g^Q)$ by the boundary recurrence. Each has a nearby test eigenvalue. The two-term differences in (5) ensure separation of distinct test eigenvalues by at least a constant times $g^\theta$, so the restricted vector has norm $o(1)$ outside that one eigenspace. Distinct nearly orthogonal restrictions therefore use distinct test eigenvalues. Transfer (5) by closeness of the frequencies.

Two events now hold simultaneously with probability $1-o(1)$.

* At most $O(Wg^{c_2}+R)$ sites are bad or untested, for some $0<c_2<c_1$, by Markov's inequality. Their modes number at most $\mathcal L(Wg^{c_2}+R)$.
* Internal cuts can be chosen at good sites so the segments between successive cuts, including the two end segments, have length at most $3B$. For example partition into lengths between $B$ and $2B$, distributing the leftover evenly so lengths are at most $B+1$ for small $g$. Find a good cut in the middle third of each, selecting candidate sites with disjoint test intervals. The probability of failure for one search is at most $(C g^{c_1})^{cB/D_0}$ by independence. Summing over the polynomial number of searches still gives $o(1)$.

The block partition will refer to the ordered **centers**, with all modes of the same center kept together.

### Local finite normal form

Let $z_j=(\omega_j e_j^Tu+i e_j^Tv)/\sqrt{2\omega_j}$, so $E_j=\omega_j|z_j|^2$. First discard from $V$ all quartic monomials whose centers have diameter greater than $2R$. Each discarded coefficient is $O(Wg^Q)$ by (6), because at any site at least one factor is a tail. The Poisson bracket of $g$ times the discarded part against any of the degree-$D$ observables below is negligible even after integration to $T$. We quantify this after the construction.

For either one segment of modes or one mode at a good site, write $S$ for the selected modes and $U$ for the set of its internal cut sites or the single good site. Construct an approximate first integral with leading term $\sum_{j\in S}E_j$. The following formal conjugation works separately for each $S$.

1. Work in polynomials in $g$ modulo $g^{r+1}$. Starting with the truncated Hamiltonian, at each successive order $k=1,\ldots,r$ eliminate every monomial at that order which touches the $6(r+1)R$ neighborhood of $U$ and is not a product of actions. Use a Lie transform generated by a real order-$k$ polynomial, dividing the coefficients to be removed by the eigenvalue of the homological operator, up to sign. In complex variables this eigenvalue is $i$ times the signed frequency sum. Conjugate monomials have conjugate divisors. The new order-$k$ terms from the generator come only from its bracket with $H_0$.
2. All order-$k$ terms have degree $2k+2$ and center diameter at most $2kR$. Indeed a nonzero bracket must share a mode, so diameters at most add. Each division in step 1 uses modes within $D_0$ of one good site, so the divisor has magnitude at least $g^\theta$. These transforms are formal polynomial identities, with no need for existence of a global normal-form flow.
3. In the transformed Hamiltonian $H'$ take $H'_S$ to be the sum of all terms supported entirely in $S$. Terms supported wholly outside commute with it. A crossing term must meet $U$ within distance $2rR$ in center coordinates, hence is an action product. Every term sharing a mode with this crossing term also touches that neighborhood and is an action product. Thus $\{H',H'_S\}=0$ modulo $g^{r+1}$. For a single selected mode crossings include every mixed term involving that mode, so the same conclusion holds.
4. Apply the inverse Lie transforms to $H'_S$ modulo $g^{r+1}$. Denote the result by $I_S$. Lie transforms preserve brackets modulo the truncation by the Jacobi identity. Hence the bracket of $I_S$ with the truncated Hamiltonian vanishes through order $r$.

Here are quantitative bounds on these formal manipulations. Original retained coefficients are $O(1)$ by Hölder and bounded frequencies and masses. At each fixed order the number of possible monomials involving a fixed mode is $\mathcal L$ by the diameter and center-count bounds. A bracket giving any one coefficient sums at most $\mathcal L$ local choices by the common-mode rule, even if the contracted mode disappears. At order $k$ coefficients are at most $\mathcal L g^{-(2k-1)\theta}$ for the transformed Hamiltonian, and $\mathcal L g^{-2k\theta}$ for a generator. For this induction bracket a generator at order $k$ against a positive-order term of order $j$. The cost exponent in units of $\theta$ is at most $2k+2j-1$. Against a quadratic order-zero sum use the **sharper** homological identity when this sum is $H_0$. For an arbitrary partial sum of quadratic energies in the inverse transforms that identity need not save a divisor. Thus more precisely one uses $2k-1$ for the Hamiltonian and $2k$ for the pulled-back observable $I_S$. The latter estimate propagates by addition and suffices below. At most $\mathcal L B$ terms are involved at each order of $I_S$, because every term meets a fixed $O(rR)$ enlargement of the segment and the degree and range are fixed in units of $R$.

On $\max_j |z_j|\le g^{-a}$ these estimates give
$$
 \left|I_S-\sum_{j\in S}E_j\right|
 \le \mathcal L B\sum_{k=1}^r
 g^{k(1-2\theta)-(2k+2)a}=o(1).
$$
The sole remaining order in its bracket with $H_0+gV_{\rm retained}$ is $r+1$, from the quartic part and the highest correction. Its time integral in absolute value is bounded by
$$
 \mathcal L B g^{r+1-2r\theta-(2r+4)a-P}=o(1).
$$
For the tail omitted at the start a crude bound on the integral is $\mathcal L W^7 g^{Q-P-2r\theta-(2r+4)a}$, using at most $W^4$ discarded monomials, $O(Wg^Q)$ per coefficient, and the $\mathcal L B$ bound for the observable. The chosen $Q$ more than compensates. All estimates are uniform in the selected segment or good mode. The homological divisions depend on $g$ through the configuration selected for the construction. They are fixed numbers throughout any one trajectory.

### Closing the amplitude bound

The window's initial condition is the restriction of the full initial state, without any new phase randomization. Conditional on the masses, every norm-one linear projection of initial $u$ or $v$ has a uniform sub-Gaussian tail. Before the common rescaling it is a sum of independent bounded centered phase functions with sum of squared ranges bounded by a constant, by orthogonality and the modal energy bound. Multiplication by a common factor at most one preserves the tail bound. Thus with probability $1-o(1)$ all initial window modes have energy at most $C\log W$. Each segment initially has total harmonic energy $O(B\log W)$.

Until the first time $\max |z_j|=g^{-a}$ or $T$, whichever comes first, the approximate integrals just proved give total harmonic energy in each segment at most $O(B\log W)+o(1)$. The threshold itself would require at least $\sqrt l\,g^{-2a}$ in one segment, impossible for small $g$. Hence the bound holds up to $T$, and every good mode has $|E_j(t)-E_j(0)|=o(1)$ there, uniformly. Bad modes together have initial energy $o(W)$ by the count above. For **any** weights $0\le f_j\le1$ we therefore have
$$
 \inf_{0\le t\le T}\sum_j f_j(E_j(t)-E_j(0))\ge-o(W). \tag{7}
$$
This uses only nonnegativity of the final bad energies. Also (6) and the amplitude bound imply a pointwise estimate $|u_x|+|v_x|\le\mathcal L g^{-a}$ throughout the truncated system, including the window boundary. Here the evolution in (7) uses the original quartic Hamiltonian on the Dirichlet window, with the discarded terms included in the error estimate.


## 4. Removing the window boundaries and measuring the original modes

### Comparing trajectories

Tile the physical chain by windows of length $W$ with a leftover of fewer than $W$ sites. For each full window use the exact restricted initial data in its auxiliary Dirichlet chain. Only a typical window needs to satisfy the estimates, not every window in an arbitrarily large chain.

Let $h_i$ be the nonnegative onsite energy plus half each incident spring energy, including the appropriate fixed-end terms. The energy flux through a bond has magnitude bounded by $C(h_i+h_{i+1})$, from the product of velocity and spring displacement. For a window $J$ let $w_i=\exp[-\operatorname{dist}(i,J)/W]$ in the full chain. The local energy balance implies
$$
 \left|\frac{d}{dt}\sum_i w_i h_i\right|\le C W^{-1}\sum_i w_i h_i .
$$
The initial weighted expectation is at most $CW$ by the phase bounds on site variables and $\sum w_i=O(W)$. Thus except with probability $o(1)$ it stays below $C W\log W$ up to $T$, by Markov's inequality and $T/W=o(1)$. The auxiliary window total energy has the same bound by conservation and the initial pointwise phase estimate, including its end springs.

For the difference of full and window trajectories write $d_i=|\Delta q_i|+|\Delta p_i|$ inside $J$. The onsite force derivative is at most $C(1+\sqrt{gW\log W})$ between the two values, since the quartic contribution to either site's energy is bounded by $C W\log W$. The nearest-neighbor derivative is constant. The initial difference vanishes and the end forcing is at most $C\sqrt{W\log W}$. Multiply the difference inequality by $\exp(\operatorname{depth}(i))$, where depth is distance to the nearer endpoint in the window. Neighboring weights differ by at most a factor $e$. Gronwall's inequality in the sup norm gives
$$
 d_i(t)\le C(1+T)\sqrt{W\log W}
 \exp\{CT(1+\sqrt{gW\log W})-\operatorname{depth}(i)\}.
$$
The chosen power of $W$ makes this smaller than every power of $g$ throughout the core of depth at least $W^{3/4}/2$.

### A local test for the lower spectral half

For a real polynomial $p_*$ satisfying $|p_*|\le1$ on $[l,L]$, put
$$
 \Phi=\tfrac12\big(\|p_*(A)v\|^2+
  [p_*(A)u]^T A[p_*(A)u]\big)=\sum_j p_*(\lambda_j)^2 E_j .
$$
This is a sum of **nonnegative local terms** of fixed range. Indeed use the kinetic squares, the onsite squares of $M^{-1/2}p_*(A)u$ multiplied by $b$, and squared differences across springs. The same decomposition holds on any auxiliary window.

On each successful window, (7) bounds the loss of its total $\Phi$. The terms omitted on restricting to its core of depth $W^{3/4}$ contribute at most $\mathcal L W^{3/4}g^{-2a}=o(W)$ by the pointwise bound, including the fixed range of $p_*$. In the core the full and auxiliary local terms agree to superpolynomial accuracy by the comparison estimate. Hence the final full-system contribution from each successful core, uniformly in time, is at least its initial contribution minus $o(W)$. All omitted final terms are nonnegative. For the omitted **initial** terms each local contribution has uniformly bounded second moment by the phase bound. In a failed window the expected loss per site is thus $o(1)$ by Cauchy–Schwarz and the uniform failure probability. In the omitted layers and leftover sites the total expected loss divided by $N$ is $O(W^{-1/4}+W/N)$ plus fixed-range edge corrections. No independence between windows is assumed. Markov's inequality yields
$$
 \sup_{0\le t\le T}(\Phi(0)-\Phi(t))/N=o_{\mathbb P}(1)
 \tag{8}
$$
in the iterated limit. This proof is uniform for deterministic polynomials with fixed degree and uniformly bounded coefficients.

Choose a small fixed $0<\xi<1/10$. For length $N$ let $y_N$ be a deterministic quantile where the **expected normalized Dirichlet** eigenvalue count below $y_N$ is $1/2-\xi$. Such a quantile exists by the interval estimate of §1. That estimate gives expected fraction at least $1/2-2\xi$ below $y_N-c\xi$ for small fixed $c>0$. At either threshold the actual count concentrates to within $\xi/2$ of the expected fraction, with probability tending to one, by bounded differences and interlacing. Periodic ends change the counts by at most two by rank. In particular all eigenvalues strictly below $y_N$ are in the lower half, and at most $3\xi N+O(1)$ lower-half eigenvalues are above the lower threshold.

Choose $p_*$ between zero and one, at least $1-\xi$ below $y_N-c\xi$, and at most $\xi$ above $y_N$, on $[l,L]$. Bernstein approximation of the piecewise linear ramp gives such polynomials, uniformly bounded in degree and coefficients for fixed $\xi$, since the Lipschitz constants are uniform. Then $\Phi(0)$ misses at most $C\xi N+O(1)$ of the initial lower-half energy by the initial modal cap. At any time $\Phi(t)$ exceeds the lower-half energy by at most $\xi^2 H$. Finally, before rescaling, $\mathbb E(gV(0)/N)\le Cg$ by the phase bound, so the common rescaling factor tends to one in probability. Apply (8) and then let $\xi$ decrease. This proves (1).

## Appendix · A quantitative lower scale

The argument can be made uniform in a growing order. Under the same assumptions, for a constant $c_*>0$ depending on the fixed model and preparation bounds,
$$
 \lim_{g\downarrow0}\limsup_{N\to\infty}
 \mathbb P\left\{T_{\rm eq}\le
 \exp\!\big(c_*[\log(1/g)]^{4/3}\big)\right\}=0. \tag{9}
$$
Here are the estimates on the order dependence. In this section write $X=\log(1/g)$, take $P=\lfloor c_0 X^{1/3}\rfloor$, $r=3P+10$, $D=2r+2$ and keep the definitions of $a,\theta,B,W,Q$ from §3. Take $R=\lceil C Q X\rceil$ for a sufficiently large constant $C$ independent of the order. In particular $R$, the radius $D_0$ and the local test length $s=4D_0+1$ are polynomial in $X$, while $\log W=O(X^{4/3})$. The following checks justify (1) with this $P$, so $c_*=c_0/2$ works for small $g$.

### Tracking the local test

Take $z=2g^\theta$, $h=z^{1/4}$, $\tau=h^{1/(2D^2)}$ as in §2. Write $H=\log(1/h)\sim\theta X/4$. For a sufficiently large absolute constant $A_1$, take $J=\lceil A_1 D^2\rceil$ blocks and total length $K_0=J(D+1)$. Choose $c_0$ sufficiently small *after* $A_1$. Then $K_0\ll s$ and $C'K_0\le H/16$ for any of the fixed constants $C'$ below. All constants in this paragraph outside displayed $D$-dependent factors can be chosen using just the fixed single-site law, spectral range and transfer bounds.

The initial pairs after absorbing the coefficients have sizes at most $C\sqrt D$. The transfer matrices and their inverses are uniformly bounded. Thus in each block the scalar starting value in the polynomial test can be taken of magnitude $\ge e^{-C K_0}/\sqrt{s}$. The Vandermonde inverse bound including cofactors is at most $\exp(CD\log(2D))\tau^{-D^2}$. Consequently the selected polynomial has a coefficient of magnitude at least $s^{-1}e^{-C K_0}\tau^{D^2}$. It has degree at most two in each individual mass and total degree at most $2D$. Its supremum $M$ on the mass cube obeys the same lower bound with a larger $C$, by tensor interpolation at three fixed points per coordinate. In particular $\log(M/(2h))\ge H/3$.

For this growing degree use the following refinement of the sublevel estimate. Take a point attaining the supremum and rays from it to the boundary of the cube. On any ray segment the relative length at level $2h$ is at most $C D(2h/M)^{1/(2D)}$, by univariate interpolation: on the unit segment with sublevel length $a_0$, choose $2D+1$ points separated by $a_0/(4D+2)$ and bound the Lagrange factors at the origin. The relative volume is at most $D$ times the maximal relative length, by the radial Jacobian in at most $D$ dimensions. Thus the conditional failure bound in **each** block is at most $e^{-H/(8D)}$ for large $X$, including the polynomial prefactor. The conditional tests can again choose the block's starting position before testing its fresh variables.

The solution derivatives with respect to starting data and spectral parameters are bounded by $e^{C K_0}$ on the segment, by the product rule and the uniform transfer bound. A net of mesh $h e^{-C K_0}$ thus suffices, with at most $\exp(6DH)$ points for large $X$ by making $c_0$ small. This bound can include the sign choices and choice of initial site and orientation, since $\log s=O(\log X)$. The product failure bound $e^{-JH/(8D)}$ therefore beats the net size for, say, $A_1=200$. In the final gradient mesh argument the Hessian bound is at most $CD/\tau$, so the total conditional small-set cost after summing is at most
$$
 \exp(O(D\log(sD)))\,z/(h^2\tau)=e^{-\Omega(X)}.
$$
Indeed the number of coefficient vectors is at most $(2s+1)^D$ by writing a vector as a sum of at most $D$ signed units. The largest remaining error is the spacing probability $Cs^2\tau$. Altogether the test failure probability is bounded by $\exp(-c X^{1/3})$. No unspecified fixed-order small-divisor constant has been used at growing order.

### Tracking the dynamics

The failure probability in (6) is bounded by $C W^{5/2}g^{-Q} e^{-cR}$ from §1 and a union bound over site pairs. The residual and projection errors in the test transfer remain negligible, even multiplied by $D$. Replace $g^{c_2}$ in the bad-site count by $\exp(-c X^{1/3}/2)$. This absorbs polynomial factors in $X$, including the initial $O(\log W)$ energy bound. Searches for good cuts use at least $c B/D_0$ independent tests per segment. Even the union bound over $W$ searches tends to zero because $B$ is exponential in $X$.

For the coefficient bounds in §3, all combinatorial and spatial factors in place of $\mathcal L$ can be taken at most
$$
 \exp\{C r^2\log(2rR)\}=e^{o(X)} ,
$$
without changing the explicit divisor powers or the single factor $B$ for the segment size. To see this, expand a Hamiltonian coefficient at order $k$ into repeated brackets of earlier generators acting on a quartic or a quadratic term. For a quadratic base replace the innermost bracket by the homological identity, that is, a signed projection of the pre-step Hamiltonian coefficient at that generator's order. If there is no further bracket in this term, combine it with the original coefficient into the complementary projection. Thus a pre-step positive-order Hamiltonian coefficient expands into a tree with $k$ quartic leaves. At a node of order $j>1$ a quartic base and at least one generator split $j$ into $1$ and the positive generator orders. A quadratic base followed by at least two brackets splits it into the order of its projected innermost term and the remaining generator orders. Every split has at least two children of strictly smaller positive order. Projection and division labels attach to the edges and roots. The total number of brackets and labels is $O(k)$, as the sum of all child counts is at most $2k-2$. Each node also records the last available transform order so that a pre-step coefficient is expanded only using earlier steps. For the pullback of the observable one extra chain of brackets acts on a restricted Hamiltonian coefficient or on the restricted quadratic base, costing at most $k$ additional brackets with total generator order at most $k$. This last quadratic base is the one where no divisor saving is assumed.

Ordered trees and order labels thus cost at most $(Cr)^{Cr}$, and Lie factorial coefficients are at most one. Per local output, all indices in any connected term lie within $O(rR)$ of the output by the original quartic leaves and the shared-index rule. There are $O(rR)$ available labels there by (6). Even assigning $O(r)$ indices per node independently and paying derivative factors of order $O(r)^2$ per bracket gives the displayed bound. Counting all outputs adds at most $O(B)$ anchor choices and another local factor. This also controls the bracket with the retained quartic term. The discarded tail estimate is still negligible because $Q=1000(r+1)(P+1)$ dominates the fixed powers of $W$.

In particular the order-one correction estimate retains an exponentially small margin in $X$, and the integrated remainder retains one of order $rX$ in its negative logarithm. Initial sub-Gaussian bounds use $\log W=O(X^{4/3})$. The window buffer comparison remains valid because $T=g^{-P}$ and $W^{1/4}/T\to\infty$. Pointwise site control uses directly (6) and the amplitude bootstrap, losing only polynomial factors in $X$. For each fixed accuracy the polynomial filter is of fixed degree. These estimates complete (9) in the same limit order. They give no matching upper timescale.

## What this distinguishes

At fixed positive pinning and mass spread, no finite final exponent for typical $T_{\rm eq}$ is compatible with this extensive, bounded-energy-per-mode ensemble. The proof does not identify the leading resonance order at an accessible energy or exclude fits with slopes 2, 4 and 6 on finite ranges. The estimates deliberately take $N$ large first. Their very large cut lengths and small-divisor constants make them unsuitable for predicting crossover locations. Extending the result to a vanishing excitation fraction, removing pinning or taking the clean limit would require new controls.

## Reproduction

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [The checks](check_output.txt) test finite identities for the mass derivatives, Vandermonde coefficient, partial normal-form cancellation and polynomial-filter localization. They do not estimate a large-time exponent. See also the [research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
