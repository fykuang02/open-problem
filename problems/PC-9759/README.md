# Exponential cost of large positional overlap in two dimensions, including optimal alignment

[Berthier et al.](https://arxiv.org/abs/1805.09035) and the [review of the Kauzmann question](https://arxiv.org/abs/2209.11049) discuss a possible singularity at zero temperature. The [small-system study, Supplement VI, (S27)–(S29)](https://arxiv.org/pdf/2507.03590) uses matching, rotations, reflections and translations. This calculation bounds the probability of such high overlaps in a class of two-dimensional canonical fluids. It uses logarithmic translations in the spirit of [Richthammer's symmetry theorem](https://arxiv.org/abs/0706.3637). The distinction between local and positional order matters because of [long-wave fluctuations](https://pmc.ncbi.nlm.nih.gov/articles/PMC5338416/).

## Statement

Work on a square torus of area $V=L^2$, with $N=\rho V$ labelled particles and fixed types. Let $\mu$ have density proportional to $\exp(-\beta U)$ relative to uniform product measure. Assume $\beta\ge 1$, fixed density, and translation-invariant pair energies $v$ that are nonnegative, vanish outside radius $a$, are uniformly positive on $0<|u|\le a_0$ and are uniformly bounded away from the origin in the sense $\sup_{|u|\ge d} v(u)<\infty$ for each $d>0$. Assume $C^2$ away from zero and uniformly
$$
 |u|^2 \sup_{|w-u|\le |u|/2} \|\nabla^2 v(w)\| \le C(1+v(u)),\qquad 0<|u|\le 2a .
$$
These assumptions allow smoothly truncated repulsive inverse powers with type-dependent parameters in compact positive ranges. There is no external pinning, center-of-mass constraint or hard restriction to a metastable basin. Application to a particular amorphous branch requires that this equilibrium description applies to it.

Fix a reference $Y$ and a nonincreasing Lipschitz score $F:[0,\infty)\to[0,1]$ integrable on the plane as a radial function. Put $f_Y(x)=\max_j F(|x-y_j|)$ using periodic distance. Let $Q$ be any overlap bounded by
$$
 \max_{g,t,\pi} N^{-1}\sum_i F(|x_i-g y_{\pi(i)}-t|),
$$
where $g$ runs over the eight square symmetries, $t$ over translations and $\pi$ over all permutations. This includes matching by squared distances and then scoring with $F$, even with an additional uniform shift. An upper envelope $F$ independent of temperature suffices, e.g. a Gaussian of width $a_*$ when both widths of the averaged Gaussians in (S29) are $\le a_*$. For normalized disk averaging $K_\ell$ at radius $\ell\ge1$ define
$$
 B=\rho\int_{\mathbb R^2}F(|u|)\,du,\qquad
 e_Y(\ell)=\|K_\ell*f_Y-\overline{f_Y}\|_{2,V},
 \qquad \|h\|_{p,V}^p=V^{-1}\int |h|^p.
$$
Here the bar is spatial average. For each $B<q\le1$ there are constants $\eta,c,C>0$ independent of $\beta,\ell,L,Y$ such that whenever $e_Y(\ell)\le\eta$,
$$
 \mu\{Q(X,Y)\ge q\}\le C V\exp[-cV/R^2],
 \qquad R=C(1+\ell)\exp(C\beta\ell^2),\quad L\ge 8R. \tag{1}
$$
Enlarging $C$ throughout is allowed. Thus for a fixed averaging length passing this test the excess constrained free energy per area, measured against the unconstrained ensemble, has thermodynamic lower bound $c/(\beta R^2)$. This controls high-overlap bins, not just a single chosen alignment. For example, the Gaussian envelope gives $B=\pi\rho a_*^2$. The bound needs a fixed threshold strictly above this value.

## Cost of forcing a local density pattern

Let $\nu$ be any tilt with $h=D(\nu\Vert\mu)/V\le1$. For a fixed small $b>0$ set
$$
 X_z=(\pi b^2)^{-1}\sum_i {\bf 1}_{|x_i-z|<b},\qquad m(z)=\mathbb E_\nu X_z .
$$
We prove for $|u|\le\ell$ and $r=4(1+a+b+\ell)$,
$$
 \|m(\cdot+u)-m\|_{1,V}
 \le C_b\left(h R^2+\frac{(1+\beta)\ell^2}{\log(R/r)}\right)^{1/2},
 \qquad e r\le R\le L/8. \tag{2}
$$

First $\mathbb E_\nu U\le C V$. Place particles successively, excluding small disks of fixed radius $d$ about previous centers with $\rho\pi d^2<1/2$. This event has uniform product probability at least $2^{-N}$ and costs at most $CN$ by packing and finite range. Consequently $\log Z\ge-C\beta V$ and $hV\ge\beta\mathbb E_\nu U+\log Z$. The count of pairs within any fixed distance $s$ is bounded by $C_s(N+U)$: partition into squares with diameter below $a_0$ and side bounded below, and sum products of occupancies using twice their product bounded by the sum of their squares. Thus
$$
 V^{-1}\int\mathbb E_\nu X_z^2\,dz \le C_b
$$
by integrating pair intersections for $s=2b$. No uniform local cutoff on particle counts is imposed.

Place $M=\lfloor L/(4R)\rfloor^2$ evenly spaced centers $z_j$ on a square grid, and translate the whole grid uniformly. Let $\chi_z$ equal one inside radius $r$, zero outside $R$ and $\log(R/|x-z|)/\log(R/r)$ in the annulus. Put $\chi=\sum_j\chi_{z_j}$. Define maps $T_\pm:x\mapsto x\pm u\chi(x)$ on every particle. These are bijections as the displacement is Lipschitz with constant $\le1/4$. Each ball maps onto itself. Write $\nu_\pm=(T_\pm)_*\nu$.

For each grid the entropy difference averaged over signs equals
$$
 \tfrac12\sum_\pm D(\nu_\pm\Vert\mu)-D(\nu\Vert\mu)
 =\mathbb E_\nu\left[
 \tfrac{\beta}{2}(U(T_+X)+U(T_-X)-2U(X))
 -\tfrac12\sum_i\log(1-(u\cdot\nabla\chi(x_i))^2)\right].
$$
The determinant is the rank-one Jacobian. A pair of separation $w$ with $|w|>2a$ cannot contribute. Otherwise the symmetric energy difference is at most
$$
 C(1+v(w))|u|^2\int_0^1|\nabla\chi(x_i+sw)|^2\,ds
$$
by the Hessian bound and Cauchy–Schwarz along its shortest segment. Grid averaging sends each gradient square to $2\pi M/[V\log(R/r)]$. The pair count and energy bounds now give
$$
 \mathbb E_{\rm grid}\tfrac12\sum_\pm D(\nu_\pm\Vert\mu)
 \le hV+C(1+\beta)M\ell^2/\log(R/r). \tag{3}
$$

Condition on exterior positions **and on the list of particle labels in each ball**. The reference conditional law factors across balls since their separation exceeds the interaction range. This conditioning variable has the same marginal under $\nu,\nu_+,\nu_-$. Denote by $D_j(P)$ the relative entropy of the joint law of this variable and the $j$th ball under $P$ against the law obtained by keeping its marginal and regenerating the ball with the reference conditional law. By the entropy chain rule and conditional product structure,
$\sum_j D_j(P)\le D(P\Vert\mu)$ for each of these three tilts. In particular the local comparison laws are identical for the three tilts.

For $P=\nu$ and $P'=\nu_+$ the expectation difference of $X_{z_j}$ is bounded by
$$
 \sqrt{2(\mathbb E_P X_{z_j}^2+\mathbb E_{P'} X_{z_j}^2)}
 \left(\sqrt{D_j(P)}+\sqrt{D_j(P')}\right).
$$
Indeed factor the difference of densities into the sum and difference of square roots and use the triangle inequality through the common comparison law. Squared Hellinger distance in the unhalved convention is bounded by relative entropy by Jensen's inequality. Since $X_{z_j}(T_+ X)=X_{z_j-u}(X)$, averaging over the grid and the index gives the left side of (2). A second Cauchy–Schwarz inequality, (3), nonnegativity of the minus entropy and $V/M\le64R^2$ give (2).

## Applying (2) to a matched score

Choose a net of translations of mesh at most $b$, with at most $C_b V$ points. If $Q\ge q$, at some net point and symmetry the mean of the corresponding transformed $f=f_{gY+t}$ on the particles is at least $q-b\,{\rm Lip}(F)$. Condition $\mu$ on this latter event for **one** alignment to obtain $\nu$. If $h>1$ its probability already suffices. Otherwise smoothing over $b$ gives
$$
 q-2b\,{\rm Lip}(F)\le \rho^{-1}\overline{fm}
 \le B + \rho^{-1}\left(\|m\|_{2,V} e_Y(\ell)
 +\|m-K_\ell*m\|_{1,V}\right).
$$
We used $\bar m=\rho$, $\bar f\le B$, and self-adjointness of the disk average. Fix $b$ small to absorb at most one quarter of $q-B$, then $\eta$ small to absorb another quarter using the second moment bound. By (2) the remaining half forces $h\ge c/R^2$ if $\log(R/r)$ is a sufficiently large multiple of $\beta\ell^2$. The conditional entropy is minus the log probability. Union over the net gives (1).

## Entropy and order of limits

A sufficient test for typical references at a fixed temperature is $\mu\{e_Y(\ell)>\eta\}=o(1)$ for some fixed $\ell$ as $L\to\infty$. For compactly supported $F$ this follows, for example, from convergence of empirical averages of bounded continuous local fields to a stationary ergodic law: first choose $\ell$ large using the spatial mean ergodic theorem, then use empirical convergence on the square of the disk average and on $f_Y$. Continuous decaying $F$ admits uniform truncation. One can also just measure the test. The required $\ell$ need not stay bounded on cooling.

Let $C_0$ be a discrete state label sampled from an equilibrium configuration, possibly via a randomized kernel. Draw independent $X,Y$ given a shared label, with the equilibrium conditional law. If the resulting pair law $P$ has $P(Q\ge q)\ge p>0$ uniformly in size and the typical-reference test holds, data processing gives
$$
 H(C_0)\ge I_P(X;Y)\ge (p-o(1))(cV/R^2-\log(CV))-\log 2 .
$$
For the last step use the binary event that the overlap is high **and** the reference passes the test. This yields an extensive label entropy at fixed temperature for states that retain such positional overlap. If $\ell$ is uniform, the lower bound on entropy density decays at worst exponentially in inverse temperature. It is a bound on a particular definition of states. A state defined modulo local distortions need not have this intra-state property.

Neither the existence of a collective singularity at zero temperature nor the true decay law of configurational entropy follows. The estimates do not control a small simulated box at low temperature. They exclude a high positional-overlap peak of subexponential cost in the specified thermodynamic regime, even when the matching procedure removes global drift.

## Research record

[PC-9759](https://openrsi.foundation/openrsi-physics/commons/p/PC-009759/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks annulus energy quadrature, a Jacobian estimate, a weighted entropy comparison and the separation of a four-particle matching score from its one-body upper envelope.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
