# Free ends and both spin twists on the cylinder

Take $N$ sites around the horizontal circle and $M$ rows $0,\ldots,M-1$, with free ends. Put $u=M/N$, $D=\min(N,M)$ and $V=NM$. For $\varepsilon=+1$ or $-1$ extend spins by
$$
 \sigma_{x+N,y}=\varepsilon\sigma_{x,y}.
$$
Use the interactions and critical branch of [the torus argument](torus.md), Eq. (9). Include exactly the translates whose spin sites are in the strip, counted once modulo horizontal periods. Evaluate each product on a common lift of its bounded-range shape using the stated extension. Translating the lift by a period does not change an even product. In particular, for $\varepsilon=-1$ the prescription twists the weak interactions as well as the nearest-neighbor bonds. Write $Z^\varepsilon_\lambda$ for this spin partition function.

There is a single number $s_\lambda$ per site of **one** free end, the same for both twists, such that for some $\omega>0$ and all sufficiently small real $|\lambda|$ and sufficiently large $D$,
$$
 \left|\log\frac{Z^\varepsilon_\lambda}{Z^\varepsilon_0}
      -V(p_\lambda-p_0)-2N(s_\lambda-s_0)\right|
 \le C|\lambda|\,\frac{V}{D^2}D^{-\omega}.                     \tag{U1}
$$
Here $p_\lambda$ is the bulk log pressure. In particular, at fixed shape, combining (U1) with [the reference calculation, (C4)–(C7)](reference.md) gives
$$
 \log Z^\varepsilon_\lambda=Vp_\lambda+2Ns_\lambda+z_\varepsilon(u)+o(1),
 \qquad
 z_+(u)=\tfrac12\log\frac{\theta_3(q)}{\eta(q)},\quad
 z_-(u)=\tfrac12\log\frac{\theta_2(q)}{\eta(q)},\qquad q=e^{-2\pi u},
 \tag{U2}
$$
where $\eta(q)=q^{1/12}\prod_{n\ge1}(1-q^{2n})$. Thus the ratio $Z^-_\lambda/Z^+_\lambda$ tends to $\sqrt{\theta_2(q)/\theta_3(q)}$ with $q$ evaluated at the limiting aspect ratio. The proof of (U1) does not require a product formula for the reference model.

## 1. Inputs and the local rule at a free edge

We use the [absolute local estimates (1)–(5)](local.md) and the plane trajectory (10) of [torus.md](torus.md). The outside analytic inputs are Propositions 6.2 and 4.6 of the OpenAI preprint [*Conformal universality of bulk Ising correlations under weak interactions*, 23 September 2026](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf), abbreviated BU. For the boundary we need only the flat, even, free case of Proposition 4.6, as used in Proposition 5.4, Eq. (5.24). We give the half-plane and cylinder deductions below. This proof depends on those preprint bounds. We have not independently proved their radial estimates. The critical interpretation and the qualification about the temperature branch are as in [torus.md](torus.md).

Let $r_j=r_0 b^j$ for a sufficiently large fixed integer $b$, followed by a sufficiently large fixed $r_0$. Use $m_*=\lceil(\log b)^2\rceil$ for the short-carrier threshold called $M$ in the local note. In the plane and the half-plane the ambient lattice is $\mathbb Z^2$. On the cylinder use the **entire** ambient lattice $(\mathbb Z/N\mathbb Z)\times\mathbb Z$. All carriers, neighborhoods, rooted blocks, sizes $n_r$ and distances use this ambient geometry, including outside the free ends. The available spins lie in the physical set $\Lambda$, respectively the whole plane, $y\ge0$, or $0\le y<M$.

Use the same microscopic carriers and anchors as in the plane, deleting an interaction if a spin site is missing. Its auxiliary carrier may extend beyond the edge. In the step from $r$ to $R=br$, the short-singleton conditional mean $P_{R,z}$ integrates the available spins strictly inside $B_R(z)$ with the critical nearest-neighbor reference law. It retains the available cutting contour and uses free boundary at the physical edge. The resulting carrier is the whole ambient $B_R(z)$. The long singleton is unchanged. The higher-order carrier is the connected union $Q$ of protective neighborhoods, as in the local note. At every projection we subtract the independent uniform mean over available spins, assigning the scalar to the same output index. The preliminary step uses radius $r_0$ as there. Every actual output carrier contains all its input carriers, including in the short rule. Consequently every nonzero entry, scalar or otherwise, has a carrier meeting $\Lambda$.

The geometric and tree bounds in the local note hold in these ambient lattices. For the cylinder we use only $R\le\vartheta D$ for a sufficiently small constant $\vartheta$. The exact list integral identity (2) applies on the cylinder because isolated cutting interiors are conditionally independent under the reference law. This uses locality and positivity of the finite spin measure, both valid for the negative twist too. Though ambient carriers are not bounded in height, the full absolute sum is finite at fixed $N,M$ whenever the rooted bound holds. Cover the **physical** sites by finitely many root blocks and use the preceding intersection property. This also justifies the identity by truncation and absolute convergence.

In a small chart on the cylinder choose lifts and use the corresponding lifted spins. The seam signs of all microscopic terms and of the reference cuts disappear in these coordinates. Uniform-spin projection and sup norms commute with this change of spin signs. The two possible choices differing by a global sign act identically on even functions. Every step preserves evenness.

## 2. A single free end

Write $h_j$ for the plane nonscalar lists with $\|h_j\|_{r_j}\le C|\lambda|\gamma_0^j$, and $h_j^H$ for those of the half-plane. Here $\gamma_0<1$ is the rate in BU (6.5). We keep the order of choices in BU, with a boundary contraction constant $\rho<\gamma_0$ and a rate $\gamma_0<\gamma<1$. Call a carrier intact if $A+B_1\subset\Lambda$, and let $\operatorname{Res}$ keep just the intact plane entries.

The half-plane lists agree exactly with the plane on intact indices. For the microscopic list this follows from the free prescription. For any intact output, each contributing input is inside the output carrier, and all conditional kernels used in the coefficient see the same spins in both geometries. In particular the short output includes the contour. The projection removes identical constants. This proves the claim by induction, also for the generated scalar lists. Thus
$$
 h_j^H=\operatorname{Res} h_j+v_j,
$$
where every carrier of $v_j$ meets the physical boundary layer. Indeed it meets the physical set, is connected and is not intact. Each entry is even. The preliminary rooted estimates give $\|v_0\|_{r_0}\le C|\lambda|$.

Here is the needed half-plane contraction. For a short boundary term at radius $r$, the anchor lies within $C m_*r$ of the straight boundary and its support is inside a square of that radius. Represent $y\ge0$ by the open continuous half-plane $y>-1/2$ in lattice units. Take support radius $s=C_1 m_*r$ for a fixed sufficiently large $C_1$ covering both the support and anchor-to-line distance. By BU Proposition 4.6, with this $s$ and cut radius $R$, the sup norm of its conditional mean modulo constants is at most $C(m_*/b)^2$ times the input sup norm. This bound allows the anchor to be slightly outside the physical region. The ratio is fixed after choosing $b$, and $r_0$ can meet its scale threshold. The straight chart has unrestricted length. Uniform projection off constants costs at most two. The relevant anchors for one rooted output block lie in a strip of length $O(R)$ and width $O(m_*r)$, covered by $O(b(1+m_*))$ input blocks. Their short output weights are bounded by an absolute constant. For long inputs $n_R(A)\le C(1+n_r(A)/b)$, so the linear weight ratio costs at most $C e^{-c m_*}$, with at most $C b^2$ blocks to cover. The resulting linear norm bound
$$
 C b(1+m_*)(m_*/b)^2+C b^2 e^{-c m_*}
$$
is below $\rho$ for sufficiently large $b$. These arguments use only a rooted sum on the flat edge, never its total length.

Write $\mathcal R^H$ for the half-plane nonscalar step. As in BU (6.10)–(6.11), the leakage
$\mathcal R^H(\operatorname{Res} h_j)-\operatorname{Res} h_{j+1}$
has norm at most $C_b\|h_j\|_{r_j}$ by the full one-step bounds. It receives no contraction factor. In the remaining difference the linear term on $v_j$ has the bound just proved, and every nonlinear term has at least one $v_j$ and one more input. The absolute tree sum with a distinguished changed occurrence therefore gives, for $t_j=\|v_j\|_{r_j}$,
$$
 t_{j+1}\le \rho t_j+C_b\|h_j\|_{r_j}
        +C_b(\|h_j\|_{r_j}+t_j)t_j .
$$
On a sufficiently small ball absorb the last term into $(\alpha-\rho)t_j$ with $\rho<\alpha<\gamma$. Iterating the resulting inequality, and shrinking the coupling interval to stay in the ball, gives
$$
 \|h_j^H\|_{r_j}\le C_H|\lambda|\gamma^j .                       \tag{U3}
$$
No assertion about a finite-domain partition function in BU is needed to obtain this estimate.

## 3. Matching the cylinder and controlling large carriers

Let $k$ be the largest index with $r_k\le\vartheta D$ and take $D$ large enough for $k\ge0$. Call an output index small in this section if its carrier has diameter $<D/100$, regardless of the short-singleton threshold. Split the ambient cylinder into lower and upper parts at $y=(M-1)/2$, assigning a possible tie to the lower part. Compare the lower part with the half-plane $y\ge0$ and the upper part with its reflection $M-1-y\ge0$.

For a root $x$ in either part, the small entries whose carriers meet $B_{r_j}(x)$ match exactly the small entries at the lifted half-plane root, including their weights. This applies to the nonscalar list at scale $j$ and the scalar list produced at that scale. To justify the matching, take $\vartheta<1/1000$. The whole carrier and the margins needed for its norm neighborhoods and individual tests are inside a single horizontal lift and do not see the opposite end. Use the lift near the root, so every such index is counted once. Within this chart prove equality recursively on all subcarriers of the chosen carrier. At the microscopic input all physical sites, even products and their anchors agree. At higher order all inputs and the protective neighborhoods in a contributing nonlinear tuple are inside its output $Q$. At order one a short output contains its input and cut, and a long output is simply its input. All smaller-scale tests of shortness use the same ambient thickened sizes. Thus both directions of the coefficient comparison use identical input tuples, contact relations, lifted kernels, splittings and projections. In particular, an earlier large output cannot later generate a small one. The argument applies unchanged far outside the physical strip since only carriers meeting the physical sites are present.

Let $h_j^C$ denote the actual cylinder list for either twist. At $j=0$ its norm is at most $C_0|\lambda|$. Suppose the small-ball bounds apply at scale $j-1$. The part at scale $j$ with diameter at least $D/100$ is bounded by
$$
 C_b\|h_{j-1}^C\|_{r_{j-1}} e^{-cD/r_j}
$$
in rooted norm, by (5) of [local.md](local.md), since the test union contains the output. The matching of the small part and (U3) give
$$
 \|h_j^C\|_{r_j}\le C_H|\lambda|\gamma^j+
             C_b e^{-cD/r_j}\|h_{j-1}^C\|_{r_{j-1}} .
$$
Take $\vartheta$ smaller if needed so that $C_b e^{-c/\vartheta}<\gamma/2$. Induction now gives
$$
 \|h_j^C\|_{r_j}\le C_*|\lambda|\gamma^j,\qquad 0\le j\le k,    \tag{U4}
$$
with $C_*\ge\max(C_0,2C_H)$. A single decrease of the allowed $|\lambda|$ keeps all inputs in the analytic balls. This argument does not require boundary contraction for a carrier wrapping around a cylinder.

## 4. A summable scalar per end

For $j\ge0$ let $R=r_{j+1}$, $a_j=\gamma^j$. Include the preliminary step as $j=-1$, with $R=r_0$ and $a_{-1}=1$. For each step in each geometry distribute a discarded scalar $c_{A,z}$ uniformly over **all** points of $A+B_R$, including points outside the physical domain. Denote the resulting density by
$$
 d_j(x)=\sum_{A,z}\frac{{\bf1}_{\{x\in A+B_R\}}}{|A+B_R|}\,c_{A,z}.
$$
In the plane it is a constant $p_j$, equal by translation invariance and absolute summability to the plane scalar per anchor from [torus.md](torus.md), Eq. (11). In particular $\sum_{j\ge-1}p_j=p_\lambda-p_0$. Write $d_j^H(y)$ for the half-plane density, independent of the horizontal coordinate. In the cylinder write $d_j^C(x,y)$.

Each density has absolute bound $C|\lambda|a_j R^{-2}$ at any root. Indeed $|A+B_R|\ge cR^2$ and the numerator selects terms counted by the rooted bound for the scalar output. If only carriers of diameter at least $t$ are counted, the bound gains $e^{-ct/R}$ by (5), (U3) and (U4). These bounds hold also for the preliminary step. For points a distance $t$ outside the physical set the same gain holds since a contributing carrier must reach both the physical set and the $R$-block of the point, hence has diameter at least $t-R$ when $t>R$.

Put
$$
 e_j(y)=d_j^H(y)-{\bf1}_{\{y\ge0\}}p_j,\qquad
 \Delta s_j=\sum_{y\in\mathbb Z}e_j(y).
$$
For $y\ge0$ intact contributions cancel. All other contributing carriers in either list have diameter at least $y-R-1$ when this is positive. For $y<0$ use the exterior estimate. Therefore
$$
 |e_j(y)|\le C|\lambda|a_j R^{-2}e^{-c|y|/R},
 \qquad |\Delta s_j|\le C|\lambda|a_j R^{-1}.                 \tag{U5}
$$
This identifies a single absolutely convergent surface correction
$s_\lambda-s_0=\sum_{j\ge-1}\Delta s_j$ per end. Reflection symmetry makes the top correction identical.

For the cylinder let $y_*=y$ in the lower part and $y_*=M-1-y$ in the upper part. The matching in Section 3 cancels all small terms in $d_j^C(x,y)-d_j^H(y_*)$, with the same distribution weights. Thus its absolute value is at most
$C|\lambda|a_j R^{-2}e^{-cD/R}$.
For the infinitely many points outside the strip we also have the exterior bound with $e^{-c|y_*|/R}$. Using the geometric mean of the two bounds there costs at most $C R e^{-c'D/R}$ after summing these exponentials in height. Inside the strip their sum costs at most $M e^{-cD/R}$. Finally the two half-plane excesses truncated at the middle differ in total from $2\Delta s_j$ by $O(|\lambda|a_j R^{-1}e^{-c'M/R})$, by (U5). Since $R\le\vartheta D\le M$, the full scalar increment $C_j^\varepsilon=\sum_{x\bmod N,\,y\in\mathbb Z} d_j^C(x,y)$ satisfies
$$
 |C_j^\varepsilon - Vp_j -2N\Delta s_j|
 \le C|\lambda|a_j V R^{-2}e^{-c'D/R},\qquad -1\le j<k.      \tag{U6}
$$
The sum includes all scalar contributions assigned outside the physical rows.

## 5. The last scale

Every remaining nonscalar carrier meets the strip. Cover the strip by $O(V/r_k^2)$ root blocks and apply (U4). The sum $H_k^C$ of the entries has sup norm at most $C|\lambda|\gamma^k V/r_k^2$. Positivity of the spin law gives the same absolute bound for $\log\mathbb E_0^\varepsilon e^{H_k^C}$. Iterating the exact identity (2) of [local.md](local.md) gives
$$
 \log(Z^\varepsilon_\lambda/Z^\varepsilon_0)
     =\sum_{j=-1}^{k-1}C_j^\varepsilon+\log\mathbb E_0^\varepsilon e^{H_k^C}.
$$
The tails of the bulk and two surface series together cost at most
$C|\lambda|\gamma^k(V/r_k^2+N/r_k)$, bounded by the same order since $r_k\le M$. Summing (U6) costs at most
$$
 C|\lambda|\gamma^k\frac{V}{r_k^2}
 \left[1+\sum_{m\ge0}(b^2/\gamma)^m e^{-c'b^m/\vartheta}\right].
$$
Here $m=k-j-1$, with the preliminary term included at $m=k$ after a constant adjustment. Since $\vartheta D/b<r_k\le\vartheta D$, this proves (U1) with $\omega=-\log\gamma/\log b>0$. All constants in (U1) are independent of both side lengths and the twist. The fixed-shape assertion (U2) follows along every sequence with $u$ tending to a positive finite value.
