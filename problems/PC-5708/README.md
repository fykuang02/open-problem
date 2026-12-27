# A logarithmic shift of the vacuum boundary missed by site mean field

[PC-5708](https://openrsi.foundation/openrsi-physics/commons/p/PC-005708/) · [Work log](log.md) · [Checks](check.py) · [Output](check_output.txt)

## 1. The comparison

We obtain a phase boundary error with a nonzero coefficient for one incommensurate slice. Background includes the contrast between one-dimensional simulations and two-dimensional mean field in [Habibian et al.](https://arxiv.org/abs/1306.6898), the [cavity review](https://arxiv.org/abs/2102.04473) and [two-dimensional calculations for infinite-range coupling](https://arxiv.org/abs/1701.01624). We use the specified constant coupling without density-dependent detuning.

Let $\theta$ solve $\tan\theta=2\theta$ in $(0,\pi/2)$ and put
$$
 \alpha=\theta/\pi,\quad m_*=\sin\theta/\pi,\quad
 \mu_*=-g\sin(2\theta)/\pi,\qquad v_*=2g m_*\sin\theta .
$$
Strict increase of $\tan x/x$ gives uniqueness, and $\pi/3<\theta<\pi/2$. The frequency $\alpha$ is irrational since for rational $\alpha$ the tangent would be algebraic by roots of unity, whereas $2\pi\alpha$ would be transcendental.

Take growing open squares of $N$ sites with $\varphi_i=2\pi\alpha x_i+\varphi_0$, $A_i=\cos\varphi_i$. Static pump shifts are zero in both models. Take $g>0$, fixed $U\ge16g$, chemical potential $\mu$, and $J>0$. With $Q=\sum A_i n_i$ use
$$
 H=-J\sum_{\langle ij\rangle}(b_i^\dagger b_j+b_j^\dagger b_i)
   +\sum_i[U n_i(n_i-1)/2-\mu n_i]-gQ^2/N .
$$
There is no occupancy cutoff. Site mean field minimizes over product states with global energy $-g\langle Q\rangle^2/N$ and bond energies given by products of first moments. Every site parameter may vary. Define $\mu_c$ as the upper endpoint of zero limiting energy density with vacuum energy zero. With the thermodynamic limit first, as $J/g\downarrow0$,
$$
 \begin{aligned}
 \mu_{c,\mathrm{MB}}&=\mu_*-\frac{J^2}{2\pi v_*\alpha}\log(g/J)
                 +o\big((J^2/g)\log(g/J)\big),\\
 \mu_{c,\mathrm{MF}}&=\mu_*+O(J^2/g).
 \end{aligned}                                                   \tag{1}
$$
MB denotes the full model, MF the site calculation. Neighboring columns whose atomic addition energies vanish together with opposite slopes cause this discrepancy.

## 2. Isolating the global coupling

Divide energies by $g$, write $j=J/g$, $u=U/g$ and $\mu$ for the rescaled chemical potential. Hence $g=1$ below, including in $\mu_*,v_*$. Work near $\mu_*$ with $-1<\mu<0$, $j<1/8$. Replace $-Q^2/N$ with $Nm^2-2mQ$ to get $H(m)$. In both calculations the limiting energy density equals the minimum of the limiting auxiliary densities over $|m|\le2$.

Indeed for $M=\sum n_i$, the hopping is bounded below by $-4j M$ and $Q^2\le M^2$. Thus
$$
 H\ge (u/2-1)M^2/N-(u/2+\mu+4j)M .
$$
A ground vector can be chosen in a number sector with $M\le2N$ by comparison to vacuum. The same bound on mean number holds for an optimizing product state by Jensen and $|\langle Q\rangle|\le\langle M\rangle$, so the site assertion follows by scalar minimization. For the full model $H\le H(m)$. For the reverse estimate localize a ground vector in the value of $Q$ by multiplication in the number basis with
$$
 f_a(Q)=(2\pi N)^{-1/4}\exp[-(Q-a)^2/(4N)],\quad a\in\mathbb R.
$$
Averaging over $da$ preserves diagonal terms and squared norms. Each hop changing $Q$ by $b$ is multiplied by $\exp(-b^2/(8N))$ with $|b|\le2$. The sum of absolute hopping contributions is at most $4jM$ by the hopping bound on the vector of absolute coefficients. Thus the averaged cost is at most $2jM/N$. Clip $a/N$ to $[-2,2]$ to get $m(a)$. The further cost $(Q-Nm(a))^2/N$ averaged in the localized states is at most one by the Gaussian second moment. Consequently the total energies differ by at most $1+4j$. Localization weights outside any neighborhood of the minimizing set vanish in the thermodynamic limit if the auxiliary density has a strict gap there. The averaged mean square error of $Q/N$ relative to the clipped parameter is at most $1/N$.

To verify the limits, put $a_i=\mu+2m A_i$. Auxiliary local occupations are uniformly bounded on all finite subgraphs, since
$$
 0\le \langle b_i^\dagger[H(m),b_i]\rangle
 =a_i\langle n_i\rangle-u\langle n_i(n_i-1)\rangle
       +j\sum_{l\sim i}\langle b_i^\dagger b_l\rangle .
$$
Apply this at a largest mean occupation using Cauchy–Schwarz and convexity. For the product minimum use the same calculation on the one-site ground Hamiltonian with neighboring operators replaced by their means. Minima exist by coercivity, compact number truncations and lower semicontinuity in finite volume. Bounded second moments of numbers give uniform tail control in the first moments. For an untruncated one-site ground vector, the eigenvalue equation gives square summability after multiplication by $n^2$ since its linear source has finite second norm, and iteration gives every polynomial moment.

These bounds apply also after deleting bonds. Comparing variational energies before and after deleting block boundaries costs $O(j)$ per deleted edge. Tile by squares of side $l$. Their mean energy density tends to its phase average by irrational rotation with step $2\pi l\alpha$ (sum the geometric series on each nonconstant Fourier mode and approximate continuous functions uniformly). The block density is continuous in initial phase by the occupation bound. The residual strips have vanishing fraction. Thus limsup and liminf differ by at most $Cj/l$ for every $l$. Uniform Lipschitz bounds in $m,\mu$ give uniform convergence on compact ranges.

## 3. The atomic minimum

At fixed $m$ only occupations zero and one occur at $j=0$, since $a_i\le4<u$. Write
$$
 F_0(m,\mu)=m^2-\int_0^{2\pi}(\mu+2m\cos\varphi)_+
                        \frac{d\varphi}{2\pi}.
$$
Equivalently at occupied fraction $\rho$, ordering the cosine values maximizes absolute weighted density at $\sin(\pi\rho)/\pi$. Minimize $-\mu\rho-\sin^2(\pi\rho)/\pi^2$ over $[0,1]$, since the optimal scalar for each binary pattern is admissible. Maximizing $\sin^2(\pi\rho)/(\pi^2\rho)$ gives uniquely $\rho=\alpha$ by the defining equation of $\theta$. Thus at $\mu_*$ the only minimizing fields are $0,\pm m_*$. The latter give density $\alpha$ and squared order $m_*^2$.

At $m=m_*$ we have $\partial_m^2 F_0=2-2\cot^2\theta>0$ and $\partial_\mu F_0=-\alpha$. The minimum near this branch is $-\alpha(\mu-\mu_*)+O((\mu-\mu_*)^2)$. For sufficiently small $|m|$, all $a_i$ are uniformly negative so the vacuum minimizes $H(m)$ by the hopping bound, and the minimum over that neighborhood is zero. Away from the three neighborhoods compactness gives a positive cost since hopping changes the density by at most $Cj$. At $j=0$ the occupied side close to coexistence has $d\rho/d\mu=1/(-2\cos(2\pi\rho))$ in these units and zero stiffness.

## 4. Site error and the two-column reduction

Work near the positive occupied minimum. A phase translation by $\pi$ handles the negative one. Define $c_i=|0\rangle_i\langle1|$, $B_i=b_i-c_i$, $q_i=\langle B_i^\dagger B_i\rangle=\langle n_i{\bf1}_{n_i\ge2}\rangle$. The onsite energy above $-(a_i)_+$ is at least
$$
 |a_i|\langle D_i\rangle+3q_i,\qquad
 D_i=\begin{cases}|0\rangle\langle0|&a_i>0,\\
 |1\rangle\langle1|&a_i\le0.\end{cases}
$$
For example at $n\ge2$ the onsite energy is at least $(u/2-4)n$. Every hopping expectation containing a $B$ costs at most $2j$ times $\sqrt{q_i}$, $\sqrt{q_l}$ or $\sqrt{q_i q_l}$ by Cauchy–Schwarz. The degree bound and Young's inequality absorb these into $3\sum q_i$ with error $Cj^2 N$. This holds also for products of means. The remaining hopping on a product state is bounded below by $-4j\sum_i|\langle c_i\rangle|^2\ge-4j\sum_i\langle D_i\rangle$. The phase measure of $|a_i|\le4j$ is $O(j)$ uniformly by the two simple zeros. Hence the auxiliary site energy is $F_0+O(j^2)$, using the atomic product as upper trial.

For a general state the vertical bonds have equal onsite coefficients. On each such bond the projected hopping can only exchange occupations $10,01$, so its lower bound is $-j(D_i+D_l)$. Retain penalties $d_i=(|a_i|-2j)_+$ at a total cost in density of $O(j^2)$ by the same phase measure argument.

Fix a small constant $b>0$. Keep the horizontal bonds starting at phase $-\theta+s$, $|s|<b$ modulo $2\pi$. The right endpoints have phase $\theta+s$. These dimers are disjoint. Every other horizontal bond has at least one endpoint outside both phase strips, since $2\theta$ takes the first strip to the second and takes the second to a disjoint strip. This outside site is unused by the dimers and has $d_i\ge c_b>0$ when the parameter neighborhood is small. The projected hopping expectation on that bond has modulus at most $2j\sqrt{\langle D_i\rangle}$ at this endpoint by Cauchy–Schwarz on the $10,01$ sectors. There are at most two such charges per site, absorbed by its penalty at total cost $O_b(j^2 N)$.

If the two $a$'s on a retained bond have opposite signs, the lower eigenvalue relative to the atomic minimum with the retained penalties is $-G_j(d_1+d_2)$, where
$$
 G_j(x)=\frac{\sqrt{x^2+4j^2}-x}{2}.
$$
Indeed the $10,01$ diagonal entries are zero and $d_1+d_2$, with coupling $-j$. For equal signs the entries are $d_1,d_2$ and the gain is zero unless $d_1 d_2<j^2$. Even then it is at most $j$, and this case occupies $O(j)$ phase measure. Sectors containing higher local occupations have zero projected hopping and nonnegative retained penalties. On replacing $d_i$ by $|a_i|$, the error integrated over phase is $O(j^2)$. On the opposite-sign set the sum of the absolute onsite terms is at least $c|s|$ by subtracting the cosines. Use $|G'_j(x)|\le\min(1,j^2/x^2)$ outside $|s|\le Cj$, and $G_j\le j$ inside.

For the matching upper bound use a product of one-particle dimer ground states on the opposite-sign set and atomic states elsewhere. Every omitted bond has zero hopping expectation because the factors have fixed number. Thus uniformly near the occupied minimum the full auxiliary density is
$$
 F_0(m,\mu)-
 \frac{1}{2\pi}\int_{\substack{|s|<b\\a(-\theta+s)a(\theta+s)<0}}
 G_j(4m\sin\theta\,|\sin s|)\,ds+O_b(j^2),
 \qquad a(y)=\mu+2m\cos y .                                   \tag{2}
$$
Phase averaging is justified by the same rotation argument, with finitely many discontinuities. Missing end bonds have zero limiting cost.

## 5. Extracting the phase boundary

Dropping the sign restriction in (2) gives an upper bound on the energy gain. For $|s|\ge j$ replace $G_j(x)$ by $j^2/x$ with error bounded by $j^4/x^3$, integrable there at cost $O(j^2)$. Inside $|s|<j$ use $G_j\le j$. Thus the unrestricted gain is
$$
 \frac{j^2\log(1/j)}{4\pi m\sin\theta}+O_b(j^2).
$$
Let $\mu=\mu_*+\lambda j^2\log(1/j)$ for fixed real $\lambda$. At $m=m_*$ the sign restriction discards only $|s|\le C|\mu-\mu_*|$, for a cost $o(j^2)$. Every minimizer restricted to the occupied neighborhood tends to $m_*$ by uniform convergence and isolation. The preceding upper bound on the gain and the trial at $m_*$ therefore give the occupied minimum
$$
 \left(-\alpha\lambda-\frac1{2\pi v_*}+o(1)\right)j^2\log(1/j).
$$
Compare with zero and use monotonicity in $\mu$ to bracket the threshold. The site calculation instead has error at most $Cj^2$ about the atomic branch. Bracketing at $\mu_*\pm C'j^2$ proves its claim. Restoring units gives (1).

At fixed $-1/(2\pi v_*\alpha)<\lambda<0$ in the rescaled convention, the full model selects the occupied branch and site mean field selects vacuum for small $j$. By Section 2, taking first the box limit and then $j\downarrow0$, $\langle Q^2\rangle/N^2$ tends to $m_*^2$ in the full ground state. The density tends to $\alpha$ by bounding it between the two negative secant slopes of the concave energy at nearby values of $\lambda$ inside the interval and using the expansion. These assertions hold as bounds on all subsequential limits. No stiffness or compressibility conclusion for $j>0$ follows from the energy-density bounds at this resolution. The result concerns this tuned irrational frequency and the onset from vacuum. Generic modulation, other pump shifts and the full stiffness diagram remain open.

## Reproduction

Run `python -B -I -X utf8 check.py` here with Python 3. The standard-library script brackets the root numerically, checks the dimer formula and integrates its resonant contribution. It does not estimate the thermodynamic limit by finite-size fitting. No official checker is supplied.
