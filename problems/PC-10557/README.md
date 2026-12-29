# Thermal fermionic toric order with sparse strong defects and sublinear light cones

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-10557](https://openrsi.foundation/openrsi-physics/commons/p/PC-010557/) · Research extension · Not independently refereed

## Statement

The positive answer for sufficiently weak perturbations is due to [#3123](https://github.com/OpenRSI-Foundation/physics-commons/issues/3123). Here I improve a sufficient temperature condition and allow a second perturbation with **no local norm bound**. This is a consequence of specific intermediate results in the [pinned proof of #3123](https://github.com/QingyunQian/OpenProblemHunter/blob/64591e5c83950a1e5bee6afc4cf66a2c729d6d80/problems/PC-010557-3d-fermionic-toric-code-thermal-lre/proof.md), denoted P. I assume its algebra, polymer and exchange lemmas as detailed below. I do not invoke the general local-erasure claim questioned in [#8367](https://github.com/OpenRSI-Foundation/physics-commons/issues/8367). See also [the physics of the unperturbed phase](https://arxiv.org/abs/2503.02928).

Use the cubic three-torus, unit checks and edge norm of P. Let $V$ have fixed integer range $r$ and uniformly bounded local strength $\epsilon$. Set
$$
 M(0)=12,\quad M(r)=36(r+2)^3\ (r\ge1),\quad
 H=r+4,\quad N=3(4H+6)^3,\quad K=2(H+2)+4,\quad
 M_*=\sum_{j\ge1}3(2Kj+2)^3e^{-2j}.
$$
For fixed $\beta>0$ assume
$$
 \lambda=\beta\epsilon e^{2\beta M(r)}\le1,\quad
 c=2e^4N\lambda\le1,\qquad
 \tau=2\beta-2M_*c-\tfrac14\log621>0. \tag{1}
$$
Thus every $\beta>\log(621)/8\simeq0.8039164$ permits a strictly positive $\epsilon$ independent of side length. P's sufficient threshold was $\log 10$. Neither value is asserted critical.

Let $R=R_L=o(L)$ be a bound on the preparation light-cone radius. Write $\rho$ for the Gibbs state of $H_0+V$. If states $\omega_L$ satisfy
$$
 D(\omega_L\Vert\rho)=o\big(L^3/(1+R)^2\big), \tag{2}
$$
their half trace distance from mixtures of states prepared by such circuits tends to one, uniformly over the mixtures. This permits arbitrary local ancillas initialized in a site product and discarded at the end. In particular take $\omega_L$ to be the Gibbs state with an additional arbitrary Hermitian perturbation $W$ with $\|W\|=o(L^3/(1+R)^2)$, by the Gibbs variational principle, which gives $D\le2\beta\|W\|$. For any fixed power saving in the volume norm, this works for every polylogarithmic preparation depth with bounded gate range. For example a sheet with order-one perturbations on $O(L^2)$ sites is allowed. No locality of $W$ is needed. The entropy criterion does not settle stability under general extensive perturbations.

## 1. An extensive tail estimate for dirty regions

In the notation of P use the auxiliary ensemble of all closed dual edge sets conditional on a vertex syndrome, with weights proportional to $e^{-2\beta|E|}\mathcal W_{\rm loc}(s_A,E)$. P Lemma 4(3)–(4) gives positive weights, the change of their log dressing under deleting a component of length $j$ bounded by $2M_*cj$, and a uniform relative error at most $1/4$ on physical syndromes for large $L$. These conclusions use $\lambda,c\le1$, without the later counting assumption $\beta>\log10$. By deleting a fixed collection of distinct specified components one at a time, an injective map on the event of their occurrence, its probability is at most
$\prod_{\gamma}\exp[-(2\beta-2M_*c)|\gamma|]$. Incompatible lists have probability zero.

The components are connected **even** subgraphs. Instead of a doubled spanning-tree walk use an Euler circuit traversing each edge once. For $L\ge6$ a directed first edge has $6L^3$ choices. Each following block of four steps, conditional on the preceding directed edge along $v$, has at most $5^4-4=621$ choices. Of the nonbacktracking continuations the four words $w,-v,-w,v$ with $w$ perpendicular to $v$ repeat that edge. There are at most three final steps, so the number of possible components of size $j$ is at most $C L^3\,621^{j/4}$. In particular the chance of a component of size at least $L$ is $O(L^3 e^{-\tau L})$. Any closed configuration without such a component has zero homology. Thus restricting to physical configurations and restoring the true weights increases any nonnegative expectation by at most four for large $L$, uniformly in $s_A$. We can average over its true distribution.

Let $Y_b$ count **edges** in components of size at least $b$. In the auxiliary law expand
$\prod_{\gamma:|\gamma|\ge b}[1+(e^{\theta|\gamma|}-1)\mathbf1_{\gamma\ {\rm component}}]$.
Use the joint bound, then $1+z\le e^z$. With $\theta=\tau/2$ we get after the preceding transfer
$$
 \mathbb E_\rho e^{\theta Y_b}
 \le 4\exp[C_\tau L^3 e^{-\tau b/2}]. \tag{3}
$$
This is a statement on the measured commuting plaquette syndrome of a possibly noncommuting Gibbs state.

## 2. Many local tests

Choose integers $b\to\infty$ with $R+1\le b=o(L)$. P Lemma 5 with cutoff $b$ gives an eight-layer channel with unitary dilation of radius at most $C b$. The geometric construction there uses blocks of width $2(b+5)$ and works for every such cutoff. It measures the syndrome, deletes entire interior components and creates none. Thus every remaining defect belongs to an original component of size at least $b$, even if the configuration contains larger components. This implication also follows directly from the syndrome Kraus representation in P §5.

Take an integer $u=\lceil R+Cb\rceil+2$ bounding the combined radius plus two. Lay down $m=\lfloor L/(40u)\rfloor^3$ patches of side $28u$ with gaps at least $12u$, using the same spacing periodically with the remainder in the last gap. In each patch after the channel test whether all plaquettes on the six rectangular filling surfaces of P Lemma 6 are positive. These surfaces are contained in the translated $[9u,20u]^3$ box.

For clarity the needed single-patch conclusion follows from the **local step** of that lemma. If a circuit output passes the patch projection with probability $p>0$, project, normalize and pull back the projected vector through the combined circuit. Its patch reduction has trace norm distance at most $2\sqrt{1-p}$ from the initial pure product on that patch, by contraction. The exchange argument in P Lemma 6, Steps 1–3, requires only the eigenvalue $+1$ on those six surfaces to contradict distance at most $10^{-7}$. All dressed strings are supported inside the patch. There is no assumption on other syndromes. Thus the failure probability is at least $\epsilon_*=(10^{-7})^2/4$. Within each pure preparation, pulling back the commuting tests gives disjoint supports on the product input. Outcomes are independent for that preparation. By the lower-tail Chernoff bound the event $G$ of fewer than $\epsilon_*m/2$ failures has probability at most $\exp(-\epsilon_*m/8)$. The same bound holds after mixing by linearity.

For the Gibbs state, a failed patch must meet an edge of a surviving component. A component of length $j\ge b$ hits at most $2j/b$ patches. Split an Euler tour into at most $\lceil j/b\rceil$ segments of length at most $b$, each meeting at most one patch by separation, including the unit displacement to the dual edge. Thus failure of $G$ requires $Y_b\ge\epsilon_*mb/4$. Equation (3) gives
$$
 \Pr_\rho(G^c)\le
 4\exp[C_\tau L^3 e^{-\tau b/2}-\theta\epsilon_*mb/4]
 \le e^{-c_1 L^3/b^2}
$$
eventually, since $mb\asymp L^3/b^2$ and $b\to\infty$. This argument tolerates many defects in absolute number. Requiring a globally empty syndrome would lose this volume-dependent bound.

## 3. Transfer

By (2) one can choose the above $b$ so slowly growing relative to $R+1$ that $b^2 D(\omega_L\Vert\rho)/L^3\to0$. For instance multiply $R+1$ by a diverging factor whose square times $(1+R)^2(1+D)/L^3$ tends to zero and which is $o(L/(1+R))$, then round up. Data processing for the binary measurement including the channel gives
$$
 \Pr_{\omega_L}(G^c)\log(1/\Pr_\rho(G^c))
 \le D(\omega_L\Vert\rho)+\log2.
$$
Hence $\Pr_{\omega_L}(G)\to1$, whereas its probability in the circuit class tends uniformly to zero as $m\to\infty$. The difference bounds half trace distance from below.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The finite checks count forbidden trail continuations, construct Euler tours in a cube, and check patch separations. They do not validate the prior quantum exchange or cluster expansion proofs. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
