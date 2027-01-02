# From a single file of bistable rods to a facilitated chain with an error uniform in time

[Downton and Kennett](https://arxiv.org/abs/0704.1497) discuss the difficulty of inferring mobility from microscopic trajectories. [Bowles and Saika-Voivod](https://arxiv.org/abs/cond-mat/0511381) give an off-lattice geometric example. The [soft East process](https://arxiv.org/abs/1210.1614) is an established model. Here I construct a reversible continuum process for which one can derive such a process, including the density dependence of the rates and a uniform-in-time semigroup bound. The construction deliberately puts a directional preference in the molecular transition state. It tests a sufficient mechanism and does not establish it for standard bulk liquids.

## A solvable microscopic model

Consider $n\ge2$ ordered polar rods of length $a$ confined to a segment of length $na+D$. Write $0\le y_1\le\cdots\le y_n\le D$ for their left endpoints minus $(i-1)a$ and $d_i=y_i-y_{i-1}$ with $y_0=0$. Each has an internal conformation $x_i\in[0,3]$. The left well $[0,1]$ carries bit 0, the right well $[2,3]$ carries bit 1, and $I=(1,2)$ is the transition interval. A molecule in conformation 1 can facilitate the next molecule. Use an excited fixed boundary $x_0=3$. The energy consists of:

- $E>0$ per right well and $H>E$ per transition interval,
- an extra $B\ge0$ for each $x_i\in I$ unless both $x_{i-1}\ge2$ and $d_i\ge d$, with $0<d<D$.

It is a hard-rod potential plus local internal and pair terms. For finite inverse temperature $\beta$ use reversible Smoluchowski diffusion in diffusion-time units, reflecting at the hard walls. Specify its Dirichlet form precisely by
$$
 \mathcal E(F,G)=\int \nabla F\cdot\nabla G\,d\mu,\qquad
 d\mu=\frac{e^{-\beta U}}{(1+z)^n}\,d\lambda(y)\,dx,\qquad
 z=e^{-\beta E},\quad h=e^{-\beta H},\quad \epsilon=e^{-\beta B},
$$
where $\lambda$ is uniform probability on the ordered simplex. The form domain is $H^1$ on the product domain. This fixes the transmission rule at potential steps by continuity of value and weighted normal flux. The weight is bounded above and away from zero for fixed finite parameters. Write $P_t$ for this self-adjoint Markov semigroup. The scaling of $\mu$ gives the union $W$ of the $2^n$ well boxes unit mass. The physical stationary measure is $\mu/\mu(1)$, where $\mu(1)$ denotes total mass.

Use one material cell per rod. At the chosen observation times mark the conformation bit, retaining a transition flag when any $x_i$ lies in $I$. Bit 1 denotes the ability to open a gate, independent of how far that rod translates. Conditional on no flag, the equal-time law is **exactly** product $\pi$ with probability $p=z/(1+z)$ of bit 1. At stationarity the probability of any flag is at most $(1+h/(1+z))^n-1$, by dropping the extra penalties. Thus any binary assignment on flags changes this product law in total variation by at most that much.

## Rates and comparison theorem

For configuration $\omega$ let
$$
 g=(1-d/D)^n,\qquad \alpha=\epsilon+(1-\epsilon)g,\qquad
 a_i(\omega)=\epsilon+(\alpha-\epsilon)\omega_{i-1},\quad \omega_0=1.
$$
Here $g$ is the exact fraction of the positional simplex with $d_i\ge d$, by shifting rod $i$ and all successors by $d$. In particular $g\to e^{-d/\ell}$ if $D=n\ell$ with $n\to\infty$. The derived rates are
$$
 0\to1:\ h a_i(\omega),\qquad
 1\to0:\ (h/z)a_i(\omega).
$$
Let $S_t$ denote this reversible chain. Map a chain function $f$ to $Kf$ constant on each well box and zero off $W$, an isometry from $L^2(\pi)$ to $L^2(\mu)$. Define
$$
 P_*=\max(1,D^2)/\pi_{\rm circ}^2,\qquad
 \eta=\sqrt{(1+h/(2z))^n-1},\qquad
 \delta=2\sqrt{(h/z)(1+n P_*)},
$$
where $\pi_{\rm circ}=3.14159\ldots$. Then
$$
 \sup_{t\ge0}\|P_tK-K S_t\|_{2\to 2}\ \le\ 6\eta+\delta/2 . \tag{1}
$$
In particular the error vanishes for fixed mean free length when $n^3 e^{-\beta(H-E)}\to0$, uniformly in the blocking penalty. Time need not be bounded by an inverse rate or a mixing time. Products of a fixed number of bounded bit observables at arbitrary sampled times can be compared by telescoping (1) with multiplication by $Kf$, using $(Kf)(Kg)=K(fg)$. Normalizing the microscopic stationary measure and counting flagged observations adds at most a constant times the number of observations times the stationary flag probability, for observables bounded by one. This covers propagation tests such as an initial facilitation event at one site and an observed flip at a downstream site in a later sampling interval. For conditioning on rare initial events the additive error must be divided by their probability. No assertion about the number of continuous-time recrossings is needed.

## Proof

Extend $K$ to an interpolation operator $J$ by affine interpolation across $I$ in each coordinate, multilinearly when several are in transition. Write $B_*=J-K$. Then
$$
 \|B_*\|\le\eta,\qquad
 \int_{\# I\ge2}|\nabla Jf|^2\,d\mu\le\eta^2\,\mathcal D(f), \tag{2}
$$
where $\# I$ counts coordinates in transition and $\mathcal D$ is the chain form. For the first bound, fix a nonempty subset of $s$ transitioning coordinates and drop all extra penalties. Jensen's inequality on the interpolant gives a convex combination of endpoint squares. Integration assigns $1/2$ per endpoint in each interval. Relative to the well weight, each replaced coordinate therefore costs at most $h/(2z)$. Sum over subsets.

For the gradient bound, differentiate in a transitioning coordinate $i$. Its derivative is the interpolated difference $\Delta_i f=f(\omega^{i=1})-f(\omega^{i=0})$ over the other transitioning coordinates. There are no positional derivatives. Keep the penalty at $i$ and drop the others. If $i-1$ is in transition, the rate multiplier at $i$ is $\epsilon$, no greater than at either endpoint. Otherwise averaging over positions gives $a_i$. Thus the same Jensen comparison for the nonempty set of other transitions costs at most $(1+h/(2z))^{n-1}-1$ times the corresponding one-interval form, which proves (2). In particular the estimate does not involve $1/\epsilon$.

For exactly one transition at $i$, write $\tau$ for the other bits and $w_\tau=z^{|\tau|}/(1+z)^n$, with $|\tau|$ the number of ones. The density relative to $d\lambda\,dx$ is $h w_\tau\kappa_i(y)$ with $\kappa_i\in\{\epsilon,1\}$ and spatial mean $a_i$. Hence the one-interval contribution to $\mathcal E(Jf,Jf)$ is
$$
 \sum_{i,\tau}h w_\tau a_i(\Delta_i f)^2=\mathcal D(f).
$$
Dividing edge conductance by well probability gives exactly the two rates above.

For $F\in H^1$, integrating $\partial_i F$ across the single interval gives the difference of the two face traces of $F$. Replacing each trace by its box mean gives $\mathcal D(f,K^*F)$. To bound the error, on a well box with uniform probability denote its mean by $\bar F$. Integrating the unit-interval fundamental theorem of calculus and using the box Poincaré inequality yields, for an endpoint face perpendicular to coordinate $i$,
$$
 \mathbb E_{\rm face}|F-\bar F|^2
 \le 2\mathbb E_{\rm box}|\partial_i F|^2
       +2P_* \mathbb E_{\rm box}|\nabla F|^2 .
$$
The simplex Poincaré bound follows by extending through sorting to the full $D$-cube. Sorting is a permutation locally almost everywhere, and the cube bound follows by the cosine expansion. The other coordinates are unit intervals. Cauchy–Schwarz in the one-interval term, bounding the squared trace difference by twice the two squared errors and using $h w_\tau\kappa_i\le(h/z)\pi(\omega)$ for either endpoint, gives error at most $\delta\sqrt{\mathcal D(f)\mathcal E(F,F)}$. With (2) this proves
$$
 |\mathcal E(Jf,F)-\mathcal D(f,K^*F)|
 \le(\delta+\eta)\sqrt{\mathcal D(f)\mathcal E(F,F)}. \tag{3}
$$

Let $A$ denote the nonnegative chain generator ($S_t=e^{-tA}$). Differentiate $\langle P_s F,J S_{t-s} f\rangle_\mu$ for $0<s<t$ with both initial norms one. By (3) the form error integrates to at most $(\delta+\eta)/2$ using dissipation of squared norms. The remaining term is
$$
 \int_0^t\langle P_s F,B_* A S_{t-s}f\rangle_\mu\,ds .
$$
On $[0,t/2]$ it costs at most $\eta\log(2)/e$ since $\|A S_u\|\le1/(eu)$. On $[t/2,t]$ integrate by parts, paying $2\eta$ at the endpoints plus $\eta\log(2)/e$ by the corresponding estimate for $P_s$. Strong continuity supplies the original endpoints. Replacing $J$ by $K$ there costs another $2\eta$. This proves (1).

## A propagation and relaxation consequence

Let $f_i=(\omega_i-p)/\sqrt{p(1-p)}$. The correlation $\langle Kf_i,P_t Kf_i\rangle_\mu$ equals the measured two-time product starting in equilibrium conditioned on $W$ and setting its second factor to zero on a flag. Its initial value is one. By (1) its error relative to the chain autocorrelation is at most $6\eta+\delta/2$, even as $p$ vanishes. The chain correlation is exactly
$$
 C_i(t)=\mathbb E_\pi \exp\left[-h(1+1/z)\int_0^t a_i(\omega(s))\,ds\right],
$$
since site $i$ is refreshed from its equilibrium law at the indicated instantaneous rate, and its predecessors evolve autonomously. Thus the structural lifetime at the next site is governed by propagation of refresh opportunities, despite product static weights.

Take $D=n\ell$ and fixed $0<d<\ell$ in the vanishing-error regime, with $\beta\to\infty$ and $B>E$ fixed. For $u>0$ the **microscopic** correlation at $t=u/(h\alpha)$ tends to zero at site 1 and to $\exp(-u/2)$ at site 2. Indeed site 1 decays at rate $h\alpha(1+1/z)$. For site 2, in the scaled time, the positive decay matrix acting on functions of the first bit is
$$
 \begin{pmatrix}
  1+(1+1/z)\epsilon/\alpha & -1\\
  -1/z & 1+2/z
 \end{pmatrix}.
$$
Its small eigenvalue tends to $1/2$ by determinant over large eigenvalue, as $\epsilon=o(z)$ and $\alpha$ stays bounded away from zero. The spectral weight of the fast mode tends to zero because the mean initial decay rate in these units is bounded. This separates the two relaxation scales by a factor of order $1/z$ and supplies an explicit coefficient for the slower relaxation.

This is a quasi-one-dimensional model with specified interactions, internal rather than positional structural relaxation, an excited boundary and an order of limits restricting chain growth. It does not predict a macroscopic translational glass transition or infer a kinetic constraint from an ordinary isotropic three-dimensional liquid.

## Research record

[PC-1852](https://openrsi.foundation/openrsi-physics/commons/p/PC-001852/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Checks a two-rod finite-volume analogue with six positional states, using its own discrete gate probability. Compares correlations to the chain and checks the two-state decay limit. This fixed mesh tests the mechanism only.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
