# A circle of overlap vectors from a deterministic sequence of Ising boundaries

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-4163](https://openrsi.foundation/openrsi-physics/commons/p/PC-004163/). Related threads include [#4963](https://github.com/OpenRSI-Foundation/physics-commons/issues/4963).

I use the [staggered magnet in Qian and Yu, #4963](https://github.com/QingyunQian/OpenProblemHunter/blob/324d86b288f8f5232dc23296e4d9342b48c63cc8/problems/PC-004163-staggered-metastate/README.md) as an input. Their NS construction has two points and an odd translation exchanges them. Taking independent copies in layers and coding their boundaries by an irrational rotation gives an **uncountable** homogeneous overlap space. Only countably many rotations can be induced by fixed spatial relabelings preserving the construction. All rotations act on the overlap space.

The price is an exactly layered interaction. This is an example in the independent short-range class allowing deterministic zero couplings between layers. It leaves [Read's generic-disorder question](https://arxiv.org/abs/2406.13071) open for genuinely coupled layers or when all cluster types must have nondegenerate disorder.

## Model and limits

In $\mathbb Z^{d+1}$, $d\ge3$, write sites $(x,k)$ with $k\in\mathbb Z$. Within each layer independently use the same parameters of #4963. In brief, the physical fields are positive independent uniforms on $[\epsilon,2\epsilon]$, with the same optional constant offset in every layer. The pairs are ferromagnetic in staggered variables $\eta_x\sigma_{x,k}$, $\eta_x=(-1)^{\sum x_j}$, with strong nearest-neighbor bonds and exponentially small more distant ones. Use exactly the higher interactions and smallness choices of the section “Disorder and order” there, and zero interlayer terms.

I use these conclusions of #4963 at coexistence, with $J_k$ denoting the disorder in layer $k$.

* Staggered exteriors of signs $+$ and $-$ give distinct ordered limits $\Gamma_{J_k}^\pm$ almost surely. Horizontal odd translations exchange the signs and even translations preserve them, with the disorder translated as well.
* The expected squared difference $D$ of the one-site magnetizations in these two limits is strictly positive. Finite coupling changes within a layer act by the normalized local exponential tilt.

Fix an irrational $\alpha$ and let $s(t)=+1$ on the half-open semicircle $[0,1/2)$ modulo one and $-1$ on the remainder. In boxes $[-L,L]^{d+1}$ impose the single deterministic exterior rule
$$
 \sigma_{x,k}=\eta_x s((L+k)\alpha).
$$
Take the Newman–Stein empirical limit over integer $L$. For almost every disorder the resulting probability on Gibbs states is the image of circle Haar measure under
$$
 t\ \longmapsto\ \Gamma_J(t)=\bigotimes_{k\in\mathbb Z}
 \Gamma_{J_k}^{s(t+k\alpha)} . \tag{1}
$$
Indeed cylinder functions involve only finitely many layers. The convergence of the finite-box expectations with each of the finitely many sign patterns fixed is uniform over that finite set. Substitute the actual signs and apply equidistribution of $L\alpha$ to a step function. Products and a countable convergence-determining family give (1). The product specification gives the DLR equations and the local tilt covariance within the allowed disorder family. If desired, changes of finitely many zero interlayer terms are dealt with by tilting each sampled state, directly from the finite boxes.

Horizontal odd translations act by $t\mapsto t+1/2$ and translation one layer in the stacking direction by $t\mapsto t\pm\alpha$, with the sign depending on convention. This gives translation covariance. An invariant event lifted to disorder and $t$ is independent of the disorder modulo null sets by ergodicity of horizontal even shifts on the product of the iid anchored couplings. The remaining event in $t$ has probability zero or one by irrational rotation. Hence the joint measure is ergodic, giving indecomposability.

## The directing measure

For a finite cluster $X$ put $m_X(J,t)=\Gamma_J(t)(\sigma_X)$ where $\sigma_X$ is the product of spins. Let $w_X>0$ be summable weights on the countably many cluster shapes, normalized to sum one. For two independent draws of the Gibbs state, the total overlap is the weighted average over shapes of spatial averages of products of cluster expectations.

For any **fixed** phase difference $u$, the same ergodic action on $(J,t)$ applies to $m_X(J,t)m_X(J,t+u)$. The cube ergodic theorem gives its expectation as the spatial overlap for almost every $(J,t)$. Integrate in $u$ for independent phases and apply separately at $u=0$ for self overlaps. Countably many clusters and draws suffice, with the weighted tails bounded by summability. Thus the Gram representation is provided by the deterministic vectors
$$
 v_t=(\sqrt{w_X}\,m_X(J',t+z))_X\in
 \bigoplus_X L^2(d\mathbb P(J')\,dz)
$$
where $z$ is uniform on the circle and $J'$ an integration variable. Their scalar products depend only on the phase difference. In particular the Dovbysh–Sudakov law for off-diagonal overlaps can be taken to be the Haar pushforward under $t\mapsto v_t$.

If $\Delta$ is circular distance in turns, the two sign codes at any one layer disagree on a fraction $2\Delta$ of $z$. For a singleton the contribution to squared distance is exactly $2w_{\{0\}}D\Delta$. For a cluster meeting $j$ layers it is bounded by $4w_X\min(1,2j\Delta)$ by the union bound. Consequently $t\mapsto v_t$ is a continuous injection, hence a homeomorphism onto its compact image. The support is that full image and the rotations act transitively by isometries. With $\sum_X w_X |X|<\infty$ the distance is comparable to $\sqrt{\Delta}$.

## Physical symmetries and perturbations

No nonidentity site-wise spin relabeling is a symmetry. Each such relabeling flips some spin and reverses a strictly positive field. A spatial symmetry still explains a dense subgroup. More precisely, consider any fixed site permutation preserving the disorder law and inducing a measure-preserving isometry on the circle of sampled states, in the sense that permuting (1) gives the family at the permuted disorder and the transformed phase for almost every $(J,t)$. The strong-bond graph is a union of connected cubic layers, so each target layer comes from a single layer by a graph isomorphism. The bipartition is preserved or exchanged. Within the transformed layer the staggered maximal and minimal states are therefore transported with a fixed sign, since they are characterized by the order. In particular the sign in target layer zero is $\pm s(t+k\alpha)$ for some fixed $k$.

A continuous Haar-preserving bijection of the circle is a rotation or reflection, since it maps arcs to arcs preserving their measure and either preserves or reverses cyclic order. For either form $t\mapsto\pm t+c$, equality of the target sign $s(\pm t+c)$ with the above sign almost everywhere forces $c\in\mathbb Z\alpha+\{0,1/2\}$ modulo one by comparing discontinuity sets. This countable family cannot act transitively on the circle. This statement concerns permutations acting on the sampled states, without identifying arbitrary abstract symmetries of the Gibbs simplex with physical relabelings.

Finally add the same positive field at every site before the thermodynamic limit. For sufficiently large shift the layer uniqueness estimate in #4963 makes (1) a singleton with unchanged boundary rule. The full specification then has a unique Gibbs state by taking finite unions of layers and exhausting the horizontal directions. The arbitrarily close coexistence and uniqueness offsets constructed in #4963 give arbitrarily small such changes if the starting parameters can depend on the desired size. The construction supplies no claim of instability under infinitesimal perturbation of a fixed magnet.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
