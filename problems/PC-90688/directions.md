# Arbitrary directions and microscopic bonds

Use the critical lattice, conventions and symbols of [the bubble bound](bubble.md). For a bond $e=\{u,v\}$ let $X_e=\sigma_u\sigma_v$. If $e$ is incident to $0$ and $f$ is incident to $x$, with $r=\|x\|_\infty$ sufficiently large, then uniformly in both bonds and $x$,
$$
 c r^{-4}
 \ \le\ c_1\frac{g(r)^2}{B(r)^2}
 \ \le\ c_2 h(\|x\|_1)
 \ \le\ c_2\langle\varepsilon_0\varepsilon_x\rangle
 \ \le\ \operatorname{Cov}(X_e,X_f)
 \ \le\ \langle\varepsilon_0\varepsilon_x\rangle
 \ \le\ h(r) \ \le\ C g(r)^2.                                    \tag{9}
$$
The last bound follows from Lebowitz and spin scale control. The penultimate bound is [W, Lemma 2.3(c)](https://github.com/wwwbxy123/physics-commons-solutions/blob/fb54f634ea744f66d525a4c361557495300e6956/pc-90688/proof.md). The first two inequalities use (1)–(2) in the bubble bound and $B(3r)\lesssim B(r)$. The remaining comparisons follow below. The constant $c_2$ is small, independent of scale. No positive constant lower bound for $h(3r)/h(r)$ follows from this argument.

## Diagonal reflection of stars

This extends the spin argument in W, Lemma 2.4, to the energy itself. Given $x_1\ge x_2\ge1$, set $m=x_1-x_2+1$ and reflect through the plane $P=\{z:z_1-z_2=m\}$ by $\theta$. Both nearest-neighbour stars at $0,x$ lie in the closed half with $z_1-z_2\le m$. Work first in any $\theta$-symmetric finite induced graph containing the stars and their images. The map $\theta$ takes lattice sites to lattice sites. Each edge stays in one of the two closed halves.

In the selected half fix the overlaps $s_z=\sigma_z\sigma_{\theta z}$, equal to $+1$ on $P$. Conditional on these overlaps, the spins $\sigma_z$ in that half form a zero-field ferromagnet. An edge outside the plane paired with its reflection has coupling $\beta_c(1+s_zs_w)$. An edge within the plane has the original coupling. Write $Y_i=\sum_{z\sim i}X_{\{i,z\}}$. For $i=0,x$,
$$
 Y_i-Y_{\theta i}=\sum_{z\sim i}(1-s_i s_z)\sigma_i\sigma_z .
$$
All coefficients are nonnegative. By the first Griffiths inequality and reflection symmetry,
$$
 \operatorname{Cov}(Y_0,Y_x)-\operatorname{Cov}(Y_0,Y_{\theta x})
 =\tfrac12\langle(Y_0-Y_{\theta 0})(Y_x-Y_{\theta x})\rangle\ge0 .
$$
Now exhaust to the infinite volume. Since $\theta x=(x_1+1,x_2-1,x_3)$, repeated transfers and signed permutations give $\langle\varepsilon_0\varepsilon_x\rangle\ge h(\|x\|_1)$.

## Uniform comparison to one bond

A local comparison, by a different method, appears in [Goel, Lemma 3.4](https://hexagonmath.org/pdf/2612.03280v2#page=9). Here is a direct two-replica proof. It works in any finite nearest-neighbour graph containing the entire induced cube $Q=\{-1,0,1\}^3$, with all bond strengths in a compact subinterval of $(0,\infty)$. For $u,v\in Q$, $a,b\notin Q$ and any fixed bond $e$ inside $Q$,
$$
 0\le \operatorname{Cov}(\sigma_u\sigma_v,\sigma_a\sigma_b)
 \le C\operatorname{Cov}(X_e,\sigma_a\sigma_b).                \tag{10}
$$
Only the lower and upper strength bounds enter the constant.

Take independent Gibbs samples $\sigma,\tau$ at zero field. Given the overlap $s_i=\sigma_i\tau_i$, the $\sigma$ spins in the two sign classes are independent Ising systems with all surviving bonds doubled. Write $G_\pm^s$ for these pair functions. If $s_u\ne s_v$ write $u_\pm$ for the endpoint of that sign and similarly for $a_\pm$ from $a,b$. Then
$$
 \operatorname{Cov}(\sigma_u\sigma_v,\sigma_a\sigma_b)
 = 2\,\mathbb E\!\left[
 {\bf1}_{s_u\ne s_v,\ s_a\ne s_b}\,
 G_+^s(u_+,a_+) G_-^s(u_-,a_-)\right].                        \tag{11}
$$
In fact twice the covariance is the expectation of the product of the two differences between replicas, giving (11) on conditioning.

Freeze the exterior overlaps. Unless $s_a\ne s_b$ both sides vanish at this conditioning. For a fixed interior choice with unlike signs at $u,v$, apply the inner-boundary Simon–Lieb estimate of [§2](bubble.md) to the exterior of $Q$ in each sign graph. Drop each factor connecting the interior starting point to a boundary site by bounding it by one. The product in (11) is bounded by the sum over ordered exit bonds $(p_\pm,z_\pm)$ with $p_\pm\in Q$, $z_\pm\notin Q$, signs $\pm$ throughout the respective bonds, of
$$
 G_+^{s,\mathrm{out}}(z_+,a_+)G_-^{s,\mathrm{out}}(z_-,a_-).
$$
These two pair functions use only exterior sites. Enlarge the sum to all pairs of exits with $p_+\ne p_-$ and prescribed exterior signs, independently of the interior configuration.

For any such pair, there are two vertex-disjoint paths inside $Q$ matching the two endpoints of $e$ to $p_+,p_-$ in some order. Indeed the cube remains connected after deletion of any one site. One can check this using its three square layers, of which two remain intact and every site in the affected layer can step into an intact layer. The intact layers are connected to each other, if necessary via a column avoiding the deletion. Apply vertex Menger for disjoint two-element sets. If one site belongs to both sets, use a length-zero path and connect the remaining two in its complement. Two common sites require only trivial paths.

Prescribe plus overlaps along the first path ending at $p_+$, minus along the second ending at $p_-$. Any fixed interior overlap assignment costs at most a constant factor uniformly in the exterior. To see this, even conditional on both full exterior spin configurations each prescribed pair of configurations in $Q$ has probability at least $2^{-2|Q|}\exp(-4K_{\max} N_Q)$ with $N_Q$ the number of edges incident to $Q$. At least one such pair realizes the requested signs. Average over the exterior spin configurations keeping just their overlaps.

On this event the two endpoints of $e$ have opposite signs. The Griffiths product bound along each chosen path and its exit, followed by Griffiths monotonicity for the exterior pair, bounds the corresponding product in (11) for $e$ below by the summand times $\tanh(2K_{\min})^{2|Q|}$. Each exit pair is thus individually bounded by a constant times the conditional expectation for $e$. There are at most $54^2$ ordered exit pairs. This proves (10) after averaging.

Apply (10) at $0$ and again at $x$ in disjoint cubes, then use exhaustion. All 36 terms in the energy covariance are nonnegative by Griffiths and each is bounded above by a constant times $\operatorname{Cov}(X_e,X_f)$. This proves (9).
