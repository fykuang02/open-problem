# High-bias endpoint of the nickelate sweep and a single-layer reduction with a d-wave source

## Scope

Take the density-interaction bilayer in PC-8363, in eV with $k_B=1$. [Wei, Liu, Yang and Jiang, Figs. 3–4](https://arxiv.org/pdf/2604.07185) report the increasing top $x$ occupancy in their bias window and discuss a possible pairing dome. [The field-induced pairing study](https://www.nature.com/articles/s41467-025-67880-5) also uses reduced models. For context see [Qiu and Yao](https://arxiv.org/abs/2603.11235). Here both orbitals and both interplane hops are kept.

My results concern the large positive bias end of the sweep. With $N$ cells write $f_E(n,h)$ for free energy per cell at fixed **mean** density $n$, with a real source $-h(\Delta+\Delta^\dagger)$ on top. Take
$$
 \Delta=\sum_k (\cos k_x-\cos k_y) x_{-k\downarrow}x_{k\uparrow}
$$
with top annihilators. This is a uniform nearest-neighbor spin singlet source. Use ordinary finite-volume Gibbs variational free energy including the von Neumann entropy, taking periodic squares and then the thermodynamic limit. At zero temperature minimize energy over states with the same mean constraint. Temperatures are bounded independently of $E$. The orbital and layer densities below are at $h=0$.

* A specified single-layer problem reproduces the finite-source response $2[f_E(n,0)-f_E(n,h)]/h^2$ with additive error $O(E^{-3}/h^2)$. It includes modified hopping, interaction and pair vertices. There is an extension to arbitrary fixed inverse powers.
* At each fixed temperature the spin-summed bottom occupation per cell is $C/E^2+o(E^{-2})$ with a well-defined coefficient, even if the isolated top layer has coexisting phases. I give a variational formula and the bounds
$$
 0.253009(n-2)\le C\le 0.521394 .
$$
* Every limiting top $x$ occupancy as $E\to\infty$ satisfies the following conservative bounds. The upper endpoints here apply for $0\le T\le0.020$ eV. The lower endpoints hold at every bounded temperature.

| $n$ | Lower | Upper |
|---|---:|---:|
| 2.8 | 0.800010 | 1.996 |
| 3.0 | 1.000005 | 1.992 |
| 3.2 | 1.200002 | 1.994 |

Thus linear continuation of the observed occupancy cannot describe the entire sweep. The reduction controls response at shrinking but finite sources. The order of limits needed for the zero-source Bethe–Salpeter instability is stronger. I do not extract that critical temperature or its monotonicity.

## 1. Finite-source reduction

Let $a,b$ denote columns of all top and bottom annihilators respectively. Write $d=\cos k_x-\cos k_y$ and use the matrix
$$
 V(k)=\begin{pmatrix}0&-.062d\\-.062d&-.503\end{pmatrix},\qquad G=V^\dagger V.
$$
It is spin diagonal. Let $D_t$ denote the full top Hamiltonian with source and chemical potential $-\mu N_t$, and $B$ the one-body matrix of the bottom at zero bias including $-\mu$. The effective grand Hamiltonian through order two is
$$
 D_{\rm eff} =
 D_t\!\left[\left(1-\frac{G}{2E^2}\right)a\right]
 - E^{-1}a^\dagger G a + E^{-2}a^\dagger V^\dagger B V a . \tag{1}
$$
The square brackets mean substitution into each **normally ordered** monomial, also on adjoints, dropping terms beyond order two. In particular the $\mu$ corrections cancel. At first order the change in $x$–$z$ hopping is $-.031186d/E$ and the relative one-body $z$ level moves down by $.253009/E$. A common dispersion shift $-.003844d^2/E$ also remains. The change is more than a chemical potential adjustment. At order two the two $x$ legs in the source acquire both a form-factor correction and $z$ admixtures.

Here is a volume-uniform derivation using local Schrieffer–Wolff expansions, cf. [Bravyi, DiVincenzo and Loss](https://arxiv.org/abs/1105.0675). Put $\lambda=1/E$, $Q=N_b$, $C_+=b^\dagger V a$, $S=C_+-C_+^\dagger$, $U=C_++C_+^\dagger$. Let $D$ contain both planes' decoupled grand Hamiltonians without bias, including the source only on top. The full operator is $\lambda^{-1}Q+D+U$. Since $[S,Q]=-U$, conjugation by $e^{\lambda S}$ gives
$$
 \lambda^{-1}Q+D+\lambda([S,D]+\tfrac12[S,U])
 +\lambda^2(\tfrac12[S,[S,D]]+\tfrac13[S,[S,U]])+O(N\lambda^3).
$$
Decompose terms by the integer change of $Q$. At order $\lambda$ the nonzero changes occur only in $[S,D]$. Remove them by conjugating with $e^{\lambda^2 S_2}$, where $S_2$ sums the nonzero grades divided by their grade. It is anti-Hermitian by pairing opposite grades. The additional term $[S_2,D]$ at second order has zero vacuum compression, as does $[S,[S,U]]$. Remove the remaining second-order off-diagonal grades by the same rule at power three. In the bottom vacuum, $\tfrac12[S,U]$ reduces to $-a^\dagger G a$. For the double commutator with $D$ use the linear rotation of the annihilators. Top annihilators transform into $a+\lambda V^\dagger b-\lambda^2 G a/2$ through order two and bottom ones into $b-\lambda V a-\lambda^2 V V^\dagger b/2$. Vacuum compression of normally ordered products drops every remaining bottom leg. Four bottom legs in a bottom interaction cost at least four powers. This proves (1).

At each fixed order commutators involve only overlapping even terms of finite support. Each additional commutator costs a bounded number of choices per previous term for fixed order. Grading is local by integrating the on-site charge rotations. The norm of each resulting extensive operator is $O(N)$ with constant depending on order and bounded parameter ranges. The integral Taylor remainders use the same nested commutators conjugated by unitaries, proving the claimed norm estimate despite the extensive generator. The same recursion works to order $p$ for any fixed positive integer $p$. No convergence of an infinite series is needed.

After discarding the $O(N E^{-p-1})$ remainder, subtract $E Q$ and the top vacuum compression. Remaining local terms preserve bottom number and vanish on their local bottom vacuum. Indeed one may subtract the local vacuum compression of each grade-zero term tensor the bottom identity. For a term on a set $X$ its absolute quadratic form is bounded by its norm times $\sum_{i\in X}n_i^b$, since it acts within the complement of the local vacuum. Summing gives bounds $\pm cQ$ with a volume-independent $c$. The grand free energy per cell therefore differs from the top effective value by at most
$$
 O(E^{-p-1})+4T\log(1+\exp(-(E-c)/T)),
$$
by comparison with decoupled bottom modes of energy $E\pm c$. Use zero for the thermal term at $T=0$ and large $E$. This uses the variational principle on the full Fock space, with no small many-body bandwidth assumption.

For the mean-number constraint take the supremum of grand free energy plus $\mu n$, valid by convex duality in finite volume. A fixed compact interval of $\mu$ suffices for the bilayer since the vacuum and the full top with empty bottom give upper bounds tending uniformly to minus infinity at opposite ends for $0<n<4$. The value at $\mu=0$ is bounded below by bounded nonbias terms and finite entropy per cell. The same applies to (1). For orders beyond two take the corrected grand energy supremum on that same compact interval. The error bound persists under this operation and thermodynamic limits. Finite-range free energies have these limits by tiling boxes with a boundary norm cost and taking the grand supremum on a compact interval (uniformity follows from uniform Lipschitz bounds there).

Consequently the finite-source response has an $o(1)$ additive error if $E^{3/2}|h|\to\infty$ at order two. Higher fixed orders can resolve any specified polynomial source scale by taking $p+1$ greater than twice its exponent. A finite-difference divergence in that limit would still need to be connected to a divergence at $h=0$ for each **fixed** bias.

## 2. A leakage coefficient independent of phase selection

At zero source use only order one. Write $g(u)$ for the single-layer constrained free energy with perturbation $-u\,a^\dagger G a$. This is concave and Lipschitz since it is the infimum of affine functions with bounded slopes. Thus
$$
 f_E(n,0)=g(1/E)+O(E^{-2})=g(0)-C/E+o(E^{-1}),\qquad C=-g'(0+).
$$
The one-sided derivative handles possible nondifferentiability. At each momentum the larger eigenvalue of $G$ is at least $.503^2$, as seen on the $z$ basis vector. The smaller band can hold at most two electrons per cell including both spins. The Pauli bound $0\le\gamma\le I$ on the one-particle density matrix gives the stated lower coefficient in every constrained top trial state. The upper bound is the full-band trace $2(.503^2+2\cdot.062^2)$ since the average of $d^2$ is one.

The original $f_E$ is concave in $E$ and every equilibrium bottom density is a supergradient by the same variational principle, also for limiting densities by passing to the limit in the supporting-line inequality. Compare the forward and backward secants at $(1\pm s)E$ for fixed $0<s<1$. After multiplication by $E^2$ the limiting lower and upper bounds are $C/(1+s)$ and $C/(1-s)$. Take $s\downarrow0$. This proves the leakage law without differentiating the remainder.

## 3. Endpoint orbital bounds

The unrotated reduced top states approach the isolated-layer free energy at mean filling $n$. To see this, bottom kinetic and interaction energies per cell without bias are $O(n_b)$, and the interlayer energy is $O(\sqrt{n_b})$ by Cauchy–Schwarz. Bottom entropy per cell is bounded by four times the binary entropy at $n_b/4$ by subadditivity. The bias costs $E n_b=o(1)$. Subadditivity of the joint entropy, or the entropy triangle inequality, gives the required comparison. The top filling tends to $n$ and the isolated free energy is continuous at this interior filling by convexity. These arguments can be applied on finite periodic squares along diagonal subsequences approaching the thermodynamic limits.

Write $h_x,h_z$ for the two limiting orbital hole densities relative to full occupation. Then $h_x+h_z=H=4-n$. The lower table bounds use a stationarity constraint. Set $w=.442d$ and $S(k)=\operatorname{sgn}w(k)$, zero at nodes. In the original stationary state take the commutator with $\sum_{k\sigma}S(k)x_{k\sigma}^\dagger z_{k\sigma}$. The interplane contribution vanishes in the limit by Cauchy–Schwarz since it has one bottom leg. With $h_a(k,\sigma)$ the vacancy expectation and $\int$ denoting the per-cell sum including spin, the resulting inequality is
$$
 \left|\int |w| (h_x(k,\sigma)-h_z(k,\sigma))\right|
 \le 10.195\sqrt{h_x h_z}. \tag{2}
$$
Use limiting inequalities if the individual distributions have no limit. The difference of orbital dispersions has sup norm at most $.367+1.256+.300+.272=2.195$. Its expectation against the off-diagonal coherence is bounded by this number times $\sqrt{h_x h_z}$ using hole contractions. Each interaction commutator costs at most another $4\sqrt{h_x h_z}$. Indeed the local coefficient multiplying a creator is a sum of three other densities with weights $4,2.4,1.6$, between 0 and 8. Subtract 4 on both sides, which cancels. The real-space kernel of $S$ has zero diagonal by square symmetry, so the other leg can be anticommuted past that dressed creator on a different site. Apply Cauchy–Schwarz to the two hole vectors summed over sites, using $\|S\|\le1$. This also works with $x,z$ interchanged.

The sum of the two positive terms on the left before subtraction is bounded below by filling the cheapest $H$ slots with cost $|w|$ and capacity four per momentum. For a rational lower sum fold each momentum angle to $[0,\pi]$ and divide into $m=256$ equal bins. On bins $0\le i,j<m$ a lower cost is
$$
 .884\,\min(i+j,2m-2-i-j)\max(0,|i-j|-1)/m^2
$$
by the sine product for a difference of cosines and the chord lower bounds for sine. Each bin pair has limiting capacity $4/m^2$. Filling just the first $\lfloor Hm^2/4\rfloor$ complete pairs in increasing cost order gives lower bounds $M=0.037,0.024,0.014$ respectively. Combining (2) with $|w|\le.884$ gives
$$
 M\le1.768 h_z+10.195\sqrt{H h_z}.
$$
This excludes $h_z$ at or below $10^{-5},5\cdot10^{-6},2\cdot10^{-6}$ respectively. Use $n_x^{\rm top}=n-2+h_z$.

For the upper table bounds, switch the isolated top to holes. Subtract the constant full-band energy and common linear interaction term $-8H$. Remaining hole repulsions have the same coefficients and dispersions are negated. Each hole pair costs at least 1.6 on site, giving interaction energy at least $1.6(H-1)_+$. The $z$ dispersion has centered root-mean-square $\sqrt{.262^2+.030^2+.022^2}<.265$. Subtracting mean occupancy $h_z/2$ from each spin-momentum occupation and applying Cauchy–Schwarz bounds its centered energy below by $-.265\sqrt{h_z(2-h_z)}$. The $x$ dispersion is bounded below by $-3.004$. The mixing costs at most $2\sqrt{2\cdot.442^2 h_x}$ by Cauchy–Schwarz. Thus the shifted top free energy is at least
$$
 1.6(H-1)_+-.389H-.265-2.615h_x-1.251\sqrt{h_x}-4T\log 2 .
$$
Use the following pure trial upper bounds at the three fillings.

* For $H=1.2$ fill one polarized $x$ band and a same-spin $z$ strip of fraction $.2$ centered at $k_x=\pi$, all $k_y$. This gives $-.756-.2\cdot.389-.262\sin(\pi/5)/\pi+.022\sin(2\pi/5)/(2\pi)+.32<-.559$.
* For $H=1$ use isolated two-site $x$ singlet Hubbard dimers with two holes each, energy per cell $-.756-(\sqrt{16+16\cdot.445^2}-4)/4<-.850$. The singlet and symmetric double-occupation state couple by $2|t_1^x|$ with diagonal energies 0 and 4 after subtracting orbital energy. Hops between dimers average to zero by fixed dimer number.
* For $H=.8$ take a single polarized $x$ band excluding the strip of fraction $.2$ centered at zero. The energy is $-.756\cdot.8-.89\sin(\pi/5)/\pi+.114\sin(2\pi/5)/(2\pi)<-.754$.

All strips have zero interorbital coherence. The comparisons exclude $h_x\le.004,.008,.006$ respectively at the indicated temperatures. The bounds are loose, but neither orbital can be treated as exactly filled at these endpoints.

## Research record

[PC-8363](https://openrsi.foundation/openrsi-physics/commons/p/PC-008363/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Integer and rational checks bound the orbital costs and trial comparisons. NumPy tests the second-order compression against transformed source and interaction legs, and compares finite-block free energies at four biases. This is a transformation check only.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
