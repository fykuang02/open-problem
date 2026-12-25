# Boundary estimates at the vertices of a rectangle

The critical reference on the square lattice has strength $K_c=\tfrac12\log(1+\sqrt2)$. Use a lattice rectangle $\Lambda$ with scale $a$ and with the lengths of both sides converging in physical units to strictly positive constants. The primary cases are free boundary, all exterior spins fixed plus, and all exterior spins fixed minus. We give the estimates allowing also finitely many changes of boundary type along the sides. Those extra cases are not needed for homogeneous boundaries.

## Rules and input

In the free case retain the unordered interactions whose sites are all in $\Lambda$. In the fixed cases retain those meeting $\Lambda$, substituting the common prescribed sign at the other sites. In the version with changes, the exterior sites within the interaction range take the prescription of the closest boundary point, with a fixed tie convention. A free exterior site deletes any interaction using it. We require that vertices and changes, collectively called special points, have a fixed positive mutual separation in physical units (coincident ones count once). Thus near each ordinary edge the prescription is precisely that for a homogeneous half-plane. All constants for smallness of the interaction below can be fixed before the rectangle and the number of special points. How small a mesh is required can depend on their separation.

Use the map, carriers and rooted norm of [local.md](local.md). Throughout, metric balls, connected carriers and rooted blocks are in the **ambient** lattice, including outside $\Lambda$. An entry is a function only of its variable spins. Keep the original microscopic carrier and anchor when substituting fixed spins. The short rule integrates the variable interior of the cutting square in the reference law with the physical boundary prescription, keeping its variable contour. The scalar projection uses independent uniform values of the available spins. The tree proof and the exact expectation identity (2) are unchanged. Every output carrier contains all of its input carriers. In particular every nonzero nonscalar entry meets the physical rectangle. Covering the rectangle by finitely many root blocks controls absolute summability at fixed mesh.

The inputs for the straight geometries are the plane trajectory and the flat case of the boundary estimate from [OpenAI, *Conformal universality of bulk Ising correlations under weak interactions*, Propositions 6.2 and 4.6](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf) (BU). We use the maps of that preprint with $b$ denoting its large block ratio, $m_*=\lceil(\log b)^2\rceil$ and $r_j=r_0 b^j$. The scale ratio is fixed before the initial radius and coupling threshold. At the analytic temperature of BU, the plane background obeys
$$
 \|h_j\|_{r_j}\le C|\lambda|\gamma_0^j,\qquad 0<\gamma_0<1 .       \tag{B1}
$$
The background is the change in the exponent relative to the critical nearest-neighbor reference. Its microscopic coupling on each nearest-neighbor bond from the temperature shift is $\beta_c J-K_c$, split equally between endpoint anchors. The perturbation terms have coefficients $\beta_c\lambda V(A)$ with the finite symmetric carrier convention of BU. Both are $O(|\lambda|)$ per shape.

## Matching and straight edges

An output on a specified carrier is determined by the input entries on its subcarriers and the local kernels on that carrier. For a nonlinear term all its protective neighborhoods are contained in its union carrier. For a short linear term the input is contained in the output cutting square and the local conditional law only uses its interior and contour. The long linear term needs no kernel. This observation also applies at the preliminary step, taking $r_0$ larger than all microscopic diameters. Therefore on a carrier whose one-site enlargement sees just one and the same local geometry and boundary prescription in two problems, the coefficients agree exactly, provided their microscopic entries agree on subcarriers. Induct on scale, including the subtraction of scalars. This comparison is about conditional kernels, and does not identify any distant marginals.

For completeness consider a homogeneous half-plane, with boundary line midway between grid rows, and write $H_j$ for its nonscalar list. The intact carriers $A$ with $A+B_1$ inside the half-plane have the plane entries by the preceding argument. Thus $H_j=\operatorname{Res}h_j+v_j$, with $\operatorname{Res}$ retaining the intact carriers and $v_j$ supported on carriers meeting the boundary layer. The preliminary bound is $\|v_0\|_{r_0}\le C|\lambda|$. The free half-plane list is spin-flip even. No parity restriction on the fixed half-plane list is used.

In a step $r\to R=br$, every short boundary carrier is within distance $C m_*r$ of the boundary and fits in a square centered at its anchor of that radius. Take support radius $s=C_1 m_*r$ with a fixed large enough $C_1$ to include the anchor-to-line distance. BU Proposition 4.6 bounds the projected short average by $C(s/R)^2$ times the input norm, for even inputs at a free edge and all inputs at a fixed edge. The relative separation $R/s$ is fixed once $b$ is chosen. The scale threshold is met by taking $r_0$ sufficiently large. For a given rooted output block the short input anchors lie in a band of length $O(R)$ and width $O(m_*r)$, covered by $O(b(1+m_*))$ input blocks. Short output weights are bounded. For long carriers the change of weight in (3) of [local.md](local.md) costs at most $C e^{-c m_*}$ relative to the input and the root requires at most $C b^2$ blocks. Thus the operator bound on the boundary part is
$$
 C b(1+m_*)(m_*/b)^2+C b^2 e^{-c m_*}=o_{b\to\infty}(1).
$$
Choose it smaller than $\rho<\gamma_0$ in the order of choices of BU. Writing $t_j=\|v_j\|_{r_j}$,
$$
 t_{j+1}\le \rho t_j+C_b\|h_j\|_{r_j}
             +C_b(\|h_j\|_{r_j}+t_j)t_j .
$$
Here the map on the restricted plane input minus the restricted next plane input is bounded by the full local norm estimates. Only terms containing an actual boundary input use the restricted linear bound, and the nonlinear difference is bounded by the tree series with one such input distinguished. Pick $\gamma_1\in(\gamma_0,1)$, absorb the last term into the linear coefficient on a small ball keeping it below $\gamma_1$, and sum the geometric recurrence. Decreasing the coupling once closes the induction, with
$$
 \|H_j\|_{r_j}\le C|\lambda|\gamma_1^j .                        \tag{B2}
$$

## The corner estimate

Write $H_j^\Lambda$ for the rectangular list. At scale $r$ put every long entry in an exceptional list, as well as every short entry whose anchor is within $C_2m_*r$ of a special point. Use a fixed large $C_2$. For all scales $ar\le\eta$ with $\eta$ sufficiently small depending on the geometry, every other short carrier and its one-site enlargement can be matched to the plane or a single homogeneous half-plane. In fact a short carrier has diameter at most $C m_*r$. If it comes within one lattice step of two adjacent sides of the rectangle, it is within a constant times this distance of their vertex. Opposite sides cannot both be close. A change point within a carrier's boundary chart likewise forces its anchor into the exceptional set. The matched sublist has norm at most $C|\lambda|\gamma_1^j$ by (B1)–(B2). For each root only a bounded number of the homogeneous lists need be used, since each straight side admits at most three boundary types. In particular a matched free-edge term is even regardless of the prescription on distant sides.

The following much weaker estimate suffices for a short exceptional input $f$, without assuming any parity. For $s=C_1m_*r$ containing the support and $R=br$,
$$
 \|\pi P_{R,z} f\|_\infty\le C(s/R)^\alpha\|f\|_\infty
 \qquad(\alpha>0).                                               \tag{B3}
$$
This is a direct use of [OpenAI, *Buffered comparison and stopping-band resolution in critical Ising*, Lemma 2.2 and Corollaries 2.5–2.6](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Buffered-comparison-and-stopping-band-resolution-in-critical-Ising-September-23-2026/paper.pdf). A derivation from ferromagnetic inequalities and critical crossing estimates is in [annulus.md](annulus.md). To spell out the comparison, condition on two arbitrary configurations on the variable cutting contour. Spins fixed at physical boundaries act as common fields. For every inner configuration the absolute log ratio of its two probabilities is at most $4\operatorname{arctanh} q_0$, where $q_0$ is the zero-field FK connection probability with the inner set and cutting contour contracted separately. Common pins are deleted in the comparator. Filling missing edges and sites out to a full lattice annulus can only increase this probability. Uniform critical FK dual crossings give separating circuits with probability bounded below in successive disjoint annuli, even under conditioning on the other annuli. Hence $q_0\le C(s/R)^\alpha$. This gives (B3) by the oscillation of the conditional means, also for complex functions by taking real and imaginary parts. If a terminal set is empty the projected mean is zero. Only the ordinary nearest-neighbor reference is used here. The same reasoning handles a corner exactly on a cut. No smooth-boundary radial estimate is applied across a corner.

For a fixed root at the output scale the relevant short exceptional anchors are in at most a bounded number of boxes of radius $C_2m_*r$ around special points, by taking $aR\le\eta$ sufficiently small. They require only $O((1+m_*)^2)$ input blocks. Thus the linear operator on the entire exceptional list has norm at most
$$
 C(1+m_*)^2(m_*/b)^\alpha+C b^2e^{-c m_*}=o_{b\to\infty}(1).
 \tag{B4}
$$
Here the long part uses the same weight gain as above. The ratio $b$ can be taken large enough for both contractions and all BU inputs before fixing $r_0$. The constants in (B3) are uniform in this choice.

Finally let $x_j=\|H_j^\Lambda\|_{r_j}$. Apply the unrestricted linear bound to the matched list, (B4) to the rest and the uniform quadratic estimate to the full nonlinear remainder. With $\rho<\gamma_1$ as an upper bound on (B4),
$$
 x_0\le C|\lambda|,\qquad
 x_{j+1}\le C_b|\lambda|\gamma_1^j+\rho x_j+C_b x_j^2 .
$$
On a small ball absorb the quadratic term so the new linear coefficient is still below $\gamma_1$. Summing and taking $|\lambda|$ small closes the induction. In particular for some $\gamma<1$,
$$
 \boxed{\displaystyle \|H_j^\Lambda\|_{r_j}\le C|\lambda|\gamma^j
                  \quad\text{whenever }ar_j\le\eta.}            \tag{B5}
$$
The bounded number of special points per rooted block allows the use of (B3) without a tangent line at the corner.
