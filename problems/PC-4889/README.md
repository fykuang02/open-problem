# A transverse binding obstruction to single molecular rows

For [PC-4889](https://openrsi.foundation/openrsi-physics/commons/p/PC-004889/) I find that a row with bounded rms width, ordinary longitudinal pair counts and nonzero linear density **cannot** achieve the ground energy per molecule. This holds at every fixed $C_3,C_6>0$ for $\xi=\pi/12$, including the dimer-bound side. The comparison uses two parallel copies. The main issue with using such copies for quantum states is that overlapping tails can cost infinite positive potential energy. A localization bound below removes the overlap at less than the binding gain.

[Wang, Shi and Cui](https://arxiv.org/pdf/2511.09856) motivate a single array from few-body binding. [Ciardi et al.](https://arxiv.org/pdf/2606.30589) discuss arrays of chains in their many-body study. My comparison uses only the potential in the question, with no assumed separation of transverse and longitudinal motion.

## Operational test and statement

Take any fixed length unit. Write $r_i^\perp=(x_i^2+z_i^2)^{1/2}$ about the chosen row axis. Let $E_N$ be the free-space infimum, $e=\inf_{n\ge1}E_n/n$. The argument below gives stability, and separation of compactly supported clusters gives subadditivity, so $E_N/N\to e$. In particular $e\le E_2/2$ and $e$ allows all fragmentations.

Consider states with the following bounds uniform in $N$, with fixed $B,C<\infty$ and $\alpha>0$.
$$
 \left\langle\sum_i (r_i^\perp)^2\right\rangle\le CN,\quad
 \left\langle\sum_{ij}{\bf1}_{|y_i-y_j|\le1}\right\rangle\le CN,\quad
 \left\langle\sum_i{\bf1}_{|y_i|\le BN}\right\rangle\ge\alpha N. \tag{1}
$$
One can localize the free center of mass in a fixed packet at kinetic cost $O(1/N)$ in total, translating the origin as needed. Bounds on the intrinsic width and an intrinsic length bound carry over with enlarged constants. The second test measures the number of longitudinal near neighbors per particle, irrespective of transverse coordinates. Neither periodic crystalline order nor a particular pair distribution is imposed.

**Claim.** For any sequence satisfying (1),
$$
 \liminf_{N\to\infty}\frac{\langle H_N\rangle}{N}>e .
$$
Thus even energy-minimizing sequences must fail at least one row test. This does not decide between multilayer aggregates, fragments, and more diffuse states, or rule out structures with an unbounded width due to large-scale wandering.

## A bounded positive-definite lower potential

For a relative displacement put $r^2=x^2+y^2+z^2$, $u=(x^2+3y^2)/(2r^2)$. Then $0\le u\le3/2$ and
$$
 V=C_3(2-3u)/r^3+C_6 u(2-u)/r^6.
$$
The negative part satisfies $V^-\le C'(1+r)^{-3}$, since a negative dipole factor requires $u>2/3$. Constants below may depend on the fixed potential and (1).

Use a smooth nonnegative radial probability density supported in the ball of radius $\sigma/2$ obtained by rescaling a fixed bump, and let $\rho$ be its self-convolution. Write $U=\rho*|\cdot|^{-1}$ and
$$
 W=-C_3(\partial_x^2+3\partial_y^2)U/2 .
$$
This is bounded, continuous and positive definite by Fourier transformation. The multiplier is $2\pi C_3(k_x^2+3k_y^2)\widehat\rho(k)/|k|^2\ge0$ under the unscaled angular-frequency convention. With $M(r)$ the enclosed mass, $U'=-M/r^2$ gives
$$
 W=C_3[M(r)(2-3u)/r^3+4\pi\rho(r)u].
$$
Outside the support this equals the dipole. Inside, $4\pi r^3\rho(r)$ is uniformly bounded independently of $\sigma$. In $V-W$ the term $(1-M)(2-3u)$ is bounded below by $-3u$, and $u(2-u)\ge u/2$. Choosing $\sigma$ small thus gives $W\le V$ everywhere off coincidence. In particular for arbitrary nonnegative weights $d_i$,
$$
 \sum_{i<j}d_i d_j V_{ij}\ \ge\ -\tfrac12 W(0)\sum_i d_i^2. \tag{2}
$$
Taking $d_i=1$ proves stability. The weighted form is needed because dropping a cut through the row costs a signed interaction.

## Removing transverse tails

Suppose a subsequence satisfying (1) has energy per particle tending to $e$. Use radii $R=2^k$ and split each particle into a core and exterior by smooth multipliers $\cos\theta_i,\sin\theta_i$ with $\theta_i=\theta(r_i^\perp/R)$, equal to zero below 1 and $\pi/2$ above 2 in the argument, with bounded derivative. For each assignment of labels to the two regions take the product multiplier acting on the wavefunction. Use the squared norms as probabilities and normalized states when nonzero. This is just the partition of unity in the kinetic energy identity, not a hypothesis of independence in the incoming state. Conditional on an assignment we can trace out each region in turn. The remaining density matrices are bosonic in their own groups. The argument also applies to mixtures.

The extra mean kinetic energy is bounded by a constant times $R^{-2}$ times the expected count in the transition shell. For a pair the expected indicator of opposite assignments at fixed positions is
$$
 p_i(1-p_j)+p_j(1-p_i)=(p_i-p_j)^2+d_i^2+d_j^2,\quad
 p_i=\sin^2\theta_i,\quad d_i=\sin\theta_i\cos\theta_i .
$$
Write $d_i^2+d_j^2=2d_i d_j+(d_i-d_j)^2$. By (2) the expected cross potential is bounded below by minus a constant times the shell count and minus
$$
 C'\left\langle\sum_{i<j}\frac{\min(1,|{\bf r}_i-{\bf r}_j|^2/R^2)}
 {(1+|{\bf r}_i-{\bf r}_j|)^3}\,{\bf1}_{\rm active}(i,j)\right\rangle. \tag{3}
$$
Here pairs both below $R$ or both beyond $2R$ are inactive. Consequently the energy of the incoming state is at least the average of the two separated group energies minus these errors and the kinetic cost.

We need the combined error to be little-oh of $N/R^2$, first taking $N\to\infty$ on a subsequence, then taking selected $R\to\infty$. Here are details of the choice. Let $n_{\ell,s}$ count particles in $2^\ell\le r^\perp<2^{\ell+1}$ and longitudinal bin $s\le y<s+1$, $\ell\ge0$, and let $n_s$ count all transverse radii there. Define
$$
 a_\ell(N)=N^{-1}\sum_s\langle n_{\ell,s}^2\rangle,\qquad
 b_\ell(N)=N^{-1}4^\ell\sum_s\langle n_{\ell,s}\rangle .
$$
The sums of both sequences and $N^{-1}\sum_s\langle n_s^2\rangle$ are bounded by (1). Pass to a further subsequence with pointwise limits $a_\ell,b_\ell$, both summable. The shell count at $k$, divided by $N/R^2$, tends to $b_k$.

For (3) distinguish the largest transverse radius of the pair.

* If it is in $[R,4R)$, one particle is in shell $k$ or $k+1$. For longitudinal bin separation $h$ the kernel is bounded by $C'/[R^2(1+|h|)]$ for $|h|\le 4R$ and $C'/(1+|h|)^3$ beyond. To avoid losing a square root at the logarithm, split again. If the smaller radius is below $R/2$ the transverse separation is at least $R/2$ and the kernel can instead be bounded by $C'/(R+|h|)^3$. Summing over $h$ and using Cauchy–Schwarz on the bin counts and state gives a bound $C'\sqrt{a_k(N)+a_{k+1}(N)}$ in units $N/R^2$. Otherwise both particles are in shells $k-1,k,k+1$. The first kernel bound summed over $h$ costs at most $C'(1+k)\sum_{\ell=k-1}^{k+1}a_\ell(N)$ in the same units.
* For largest radius in shell $\ell\ge k+2$ an active pair has smaller radius at most $2R$. Use $C'/(2^\ell+|h|)^3$ and the same bin inequality to get at most $C'4^{k-\ell}\sqrt{a_\ell(N)}$ in those units. The geometric factor permits taking the pointwise limit inside this sum.

After the size limit the geometric tail tends to zero as $k$ grows. By summability there exist arbitrarily large $k$ along which $(1+k)\sum_{\ell=k-1}^{k+1}a_\ell\to0$, since otherwise the harmonic series would force divergence. All the other error coefficients vanish there as well.

## Competing two-row trial state

For a normalized core state with $n$ particles in $r^\perp\le2R$ take two independent copies and displace one by $16R$ along $x$ and by $Y$ along $y$. Their supports are disjoint. Symmetrizing has no exchange cost because distinct core assignments lie on disjoint supports separated by a gap. Average over $Y$ with density $N^{-1}\varphi(Y/N)$ where $\varphi$ is a smooth probability density positive on $[-2B,2B]$ with bounded derivative. A mixture suffices for the variational bound.

For each cross pair $12R\le |x|\le20R$ and $|z|\le4R$. Direct integration gives
$$
 \int_{\mathbb R} C_3(2-3u)r^{-3}\,dy
   =C_3\frac{z^2-x^2}{(x^2+z^2)^2}\le-\frac{C_3}{1352R^2}.
$$
The positive term contributes at most $3\pi C_6/(8(12R)^5)$, so the sum is uniformly negative of order $R^{-2}$ for large $R$. Also $\int |y|\,|V|\,dy\le C'/R$. Replacing the shift density under the integral by its value at the shift canceling the initial longitudinal difference therefore costs at most $C'/(N^2 R)$ per pair. The constant-density contribution is nonpositive for every pair and at most $-c/(NR^2)$ when both original coordinates are in $[-BN,BN]$, with $c>0$ independent of large $R$.

Let $M$ be the expected number of such core particles for the chosen assignment and $F$ its core energy. Independence between copies and $n\le N$ imply
$$
 2ne\le E_{2n}\le 2F-\frac{cM^2}{NR^2}+\frac{C'}{R}.
$$
Use the same inequality trivially at $n=0$. The other group has energy at least $(N-n)e$. Averaging over assignments gives $\mathbb E M\ge \alpha N-CN/R^2$ by (1), so $\mathbb E M^2\ge\alpha^2 N^2/4$ for large $R$. Together the groups exceed $Ne$ by at least $c\alpha^2 N/(8R^2)-C'/(2R)$. Along the selected radii the localization cost is smaller than half the extensive gain after taking the size limit at each fixed radius. This contradicts convergence to $e$.

The obstruction therefore survives quantum tails with exactly the two moment controls and nonvanishing row density in (1). It does not give the size at which a finite cluster stops resembling a string or prove which competitor attains $e$.

Run **python -I -B -X utf8 check.py** with SymPy and SciPy to verify the angular identities, transverse bounds, pair splitting and line integral.
