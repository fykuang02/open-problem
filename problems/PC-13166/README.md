# Every ordered Potts mixture using only genuine spins and single-site holes on one ray

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-13166](https://openrsi.foundation/openrsi-physics/commons/p/PC-013166/) · Research extension · Not independently refereed

[Coquille, §1.2.1](https://arxiv.org/abs/1411.3265) discusses biasing phases through boundary spins. [Qingyun Qian, #6935](https://github.com/OpenRSI-Foundation/physics-commons/issues/6935) resolves the stated question with a free outer box and pinning paths screened by free sites. The [prior proof](https://github.com/QingyunQian/OpenProblemHunter/blob/08ce4a6e1b601a07ac3d578158ff3daa74828337/problems/PC-013166-solution/proof.md) explicitly leaves open doing without the free symbol. We retain its separated-device limit but remove **every** free site, including on the outer boundary.

## Statement

For every $q\ge3$, finite $\beta>\log(1+\sqrt q)$ and probability vector $\alpha$, there is a single coloring $\omega\in\{1,\ldots,q\}^{\mathbb Z^2}$ and an increasing connected exhaustion $\Lambda_j$ with
$$
 P^{\omega}_{\Lambda_j}\ \Longrightarrow\ \sum_i\alpha_i\mu_i,
$$
where $\mu_i$ are the ordered pure states. Each volume is a square centered at zero with finitely many **single sites** deleted on the positive horizontal axis. The distances between the deleted sites, from them to the origin, and from them to the outer boundary can all tend to infinity. This does not resolve the restriction to unperforated boxes.

We use the [classification of planar Potts Gibbs states](https://arxiv.org/abs/1205.4659), the standard ordered-phase Edwards–Sokal representation, and the translation invariance and extremality of the ordered phases. Their one-site probability vectors are
$$
 p_i(a)=\frac{1-m}{q}+m\,{\bf1}_{a=i},\qquad 0<m<1.
$$
Here $m$ is the wired probability of membership in the infinite cluster. Finite energy gives the strict upper bound. The matrix with these rows is invertible.

## 1. Obtain a deterministic full-support starting mixture

In a fixed centered square, list the $N$ distinct exterior sites neighboring the square. Associate them with consecutive unit bins in $[0,N]$. For $x$ in the probability simplex divide $[0,N]$ into $q$ consecutive color intervals of lengths $Nx_i$. Assign each bin independently a color with probabilities equal to its lengths of intersection with the intervals. At most $q-1$ bins have any randomness. The exact ordering of the bins is immaterial.

Let $F_i(x)$ be the average, over these auxiliary boundary samples, of the normalized finite-volume probability of color $i$ at the origin. Then $F$ is continuous. If $x_i=0$ no exterior site has color $i$, and $F_i(x)\le 1/q$. Indeed in the bond expansion with prescribed exterior spins, incompatible wirings have weight zero. A cluster meeting the exterior receives its prescribed color and an interior cluster has a uniform color. This argument uses only the finite expansion $e^{\beta{\bf1}_{a=b}}=1+(e^\beta-1){\bf1}_{a=b}$.

Write $u=(1/q,\ldots,1/q)$. Brouwer applied to $x\mapsto\operatorname{proj}_{\Delta}(x+u-F(x))$ yields a point with $F(x)=u$. To see this, at a fixed point $x$ the vector $d=u-F(x)$ satisfies $d\cdot(y-x)\le0$ on the simplex. All positive coordinates of $x$ therefore lie among maximizers of $d_i$. At the remaining coordinates $d_i\ge0$. If $x$ has full support all $d_i$ are equal. Otherwise their maximum is nonnegative and every coordinate is nonnegative. In both cases their zero sum gives $d=0$.

Take the averaged Gibbs measure at such a point for every square. Any local limit is DLR since the interaction is finite range. Its origin marginal is $u$, hence its phase weights are uniform by invertibility. Now select **one** deterministic boundary of positive sampling probability in each square. Two possible samples differ at most on $q-1$ exterior sites. Their unnormalized weights differ by factors between $e^{-4\beta(q-1)}$ and $e^{4\beta(q-1)}$, so every chosen normalized measure dominates the averaged one times $c=e^{-8\beta(q-1)}$. Extract a subsequence with deterministic limit $\mu=\sum_i w_i\mu_i$. Then $\mu\ge c\sum_i\mu_i/q$ as measures. The positive difference, normalized, is DLR by linearity. Classification and invertibility imply $w_i\ge c/q$ for each $i$.

## 2. A weak bias from separated pairs

Deleting a site and prescribing its exterior color is precisely conditioning the original box on that spin, for observables on the remaining sites. For $z=Le_1$ define
$$
 R_i(a,b;L)=\frac{\mu_i(\sigma_0=a,\sigma_z=b)}{p_i(a)p_i(b)} .
$$
These ratios tend to one uniformly over the finitely many indices by pure-phase mixing. For completeness, reverse martingale convergence to the trivial tail gives $L^1$ convergence of conditional expectations of any bounded local observable given the exterior of expanding boxes to its mean. Testing against remote translates gives the mixing used here and in the separated-device limits.

For every $L$ some pair $(a,b)$ makes the vector of ratios nonconstant. Otherwise write the common ratios as $R(a,b)$. Summing the joint law in $b$ gives $\sum_b R(a,b)p_i(b)=1$ for each $i$, so $R(a,b)=1$ by invertibility. This contradicts strict correlation in an ordered phase. In fact the indicators of color $i$ in phase $i$ have conditional covariance $(q-1)/q^2$ when the two sites are in the same finite cluster, and zero otherwise. Their conditional means are increasing functions of the bonds, hence have nonnegative covariance by wired FK positive association. The specified finite-cluster event has positive probability by opening a finite path and closing its edge boundary, using finite energy.

To implement $R_i$ with positive numbers of pins, use the pair $(a,b)$ at separation $L$, together with one isolated pin of each color other than $a$ and a second list omitting $b$. Separate the pair as a unit and the $2(q-1)$ other pins from one another. In the separated limit their likelihood in phase $i$ equals
$$
 R_i(a,b;L)\left(\prod_{c=1}^q p_i(c)\right)^2 .
$$
The last factor is independent of $i$. All components are positive by finite energy. Hence the log bias, modulo constants, is the vector $v=(\log R_i)_i$. Permuting the colors realizes every permutation of $v$.

## 3. Steering and exhaustion

Choose $v_h>v_l$ among these entries, and put $\delta_L=v_h-v_l$. Then $\delta_L>0$ and $\delta_L\to0$. The sum over all $q!$ permutations of $v$, counted with multiplicity, is constant. Consequently **minus** any one permutation is available modulo constants by using all the others. Subtracting two permutations that exchange the positions of $v_h,v_l$ realizes $\delta_L(e_i-e_j)$ for any distinct $i,j$. This works in either direction with nonnegative device counts. No ratio has been implemented by conditioning on a negative event.

For positive $\alpha$ subtract the coordinate average from $(\log(\alpha_i/w_i))_i$, giving a zero-sum vector $b$. For $i<q$ round $b_i/\delta_L$ to the nearest integer and use these multiples of $\delta_L(e_i-e_q)$. The error is at most $(q-1)\delta_L/2$ in every coordinate. After normalization the resulting weights have log ratios to $\alpha$ bounded by $(q-1)\delta_L$. For zero target entries first replace $\alpha$ by $(1-\epsilon)\alpha+\epsilon u$.

At each stage fix the finite device counts. Under $\mu$ use iterated limits of translations to $+\infty$ on the horizontal axis to factor the joint pin event and each tested cylinder against it within each pure phase. The denominator tends to a strictly positive number. Thus actual finite locations, all beyond the previous square, can realize the desired accuracy for finitely many tests. The pair separation $L$ and all other distances can be made at least the stage number plus two. Now take a sufficiently large outer square from the deterministic subsequence in section 1. Local convergence for these fixed pin events gives the required conditional probabilities. The new square includes the previous boundary layer and the new holes lie strictly beyond that layer. Removing isolated points as specified leaves a connected region. The boundary sites used at different stages are disjoint, so the successive assigned colors extend to one deterministic $\omega$ by arbitrary completion. Increasing the tested windows to the plane and sending the errors to zero gives the stated conclusion.

The program checks the missing-color inequality by direct spin summation in a small box and the normalized-pair bias in finite interacting examples. No finite example is used to infer an infinite-volume mixing rate.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See [output](check_output.txt) and the [dated record](log.md). OpenAI Codex assisted research, verification and writing. The grade of the earlier submission does not apply to this note.
