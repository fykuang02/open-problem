# A necessary overlap-tail condition for unequal metastate exponents and a layered comparison

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-3542](https://openrsi.foundation/openrsi-physics/commons/p/PC-003542/) · Partial result

For any short-range spin glass with positive pure-state mean-square contrast, I bound the cost of a fixed positive centered overlap between independent MAS replicas by the window information. If ζ′>ζ then the macroscopic tail must be exponentially heavier than a Gaussian estimate at the measured variance scale. A separate finite-range proxy realizes identical squared correlations of order |x|⁻² with window informations of orders W and W².

## A necessary condition in the actual spin-glass setting

Use the definitions of PC-3542, including its pure-state labels before any quotient. In a window of $V=W^d$ sites consider two sampling laws, each including the same disorder $J$. Under $P$ take independent replicas of the MAS at that disorder. Under $Q$ select a common pure state from its extremal decomposition and sample independently in that state. With $m_x=\rho_J(\sigma_x)$ put

$$
T=\frac1V\sum_x(\sigma_x-m_x)(\tau_x-m_x),\qquad I_W=E_J K_{\rho_J}(\Lambda_W).
$$

Write $q=E_Q T$, the disorder and site average of the pure-state variance of the local magnetization. Suppose $q\ge q_0>0$ eventually. This excludes information stored entirely in higher spin products. Direct expansion and conditional data processing give

$$
E_P T=0,\qquad E_P T^2=V^{-2}\sum_{x,y} C_{\rm MAS}(x-y),\qquad
D(Q\Vert P)=E_J I_Q(\sigma;\tau\mid J\ \mathrm{fixed})\le I_W.
$$

For the last step the marginals agree at each $J$, and the replicas are conditionally independent given the pure-state index and $J$. For any fixed $0<\delta<q_0$, set $p_W=P(T\ge\delta)$ and $u=(q_0-\delta)/(4-\delta)$. Since $T\le4$, the corresponding event under $Q$ has probability at least $u$. Projecting the divergence to this binary event gives the finite-window sandwich

$$
\exp[-(I_W+\log 2)/u]\le p_W\le E_P T^2/\delta^2.
$$

The lower bound uses binary entropy at most $\log 2$. For $0<\zeta<d$ the variance is of order $W^{-(d-\zeta)}$ by summing the correlation law over displacements, using separations below $W/2$ for a lower bound. Consequently

* $I_W\ge u(d-\zeta)\log W-O(1)$ unconditionally under these assumptions.
* If $\zeta'>\zeta$, the rate $-\log p_W$ is at most of order $W^{d-\zeta'}$, hence $(-\log p_W) E_P T^2=O(W^{\zeta-\zeta'})\to0$. In particular a Gaussian-scale exponential upper bound at just one such fixed threshold would imply $\zeta'\le\zeta$.
* The obstruction extends to high moments. For integers $m\ge1$, $\|T\|_{2m,P}\ge\delta\exp[-(I_W+\log2)/(2mu)]$. When $\zeta'>\zeta$, even the estimate $\|T\|_{2m,P}\le C\sqrt{m E_P T^2}$ cannot persist through $m=\lceil W^{d-\zeta'}\rceil$. This conclusion concerns the common-disorder **annealed** distribution. A concentration estimate for a typical sample without control of exceptional disorder would not suffice.

No Gaussian assumption is used to derive the sandwich. The question of proving a sufficiently strong tail estimate, and the opposite exponent inequality, remain open. The following comparison explains why extrapolating the variance to an exponential estimate is risky even in a local model. It is not offered as a counterexample in an Edwards–Anderson spin glass.


## Comparison model with a radial asymptotic

Use a random orthonormal two-row frame $B$ in four dimensions. For each of the six pairs $j$ of coordinates put $\Delta_j=|\det B_j|$ and let $p_j$ be proportional to $(\Delta_j-1/4)_+$, normalized to sum to one at fixed frame. Cauchy–Binet gives $\max\Delta_j\ge 1/\sqrt6$. Take joint density $p_j/(Z\Delta_j)$ relative to Haar measure times counting measure on the six pairs, defining it to be zero on $\Delta_j\le 1/4$ and choosing $Z$ by normalization. Write a site as $(u,v)$ with $v$ the chosen pair and $u$ the others, in fixed internal order. Set $A=B_v^{-1}B_u$. Its entries have modulus at most four by the minor rule. With an independent uniform $h\in[0,1)^2$ use the sheet labels

$$
i=v+\lfloor Au+h\rfloor\in\mathbb Z^2.
$$

Each sheet contains exactly one site for each $u$. Connect nearest neighbors in $u$ within a sheet. All bonds have length at most $\sqrt{33}$. Translation shifts the phase $h$ modulo one and adds a common integer vector to all labels. Hence the construction is stationary.

For a sign disorder with no net site bias, take independent triples of fair signs conditioned on product $+1$ on successive disjoint triples along the first $u$ axis of each row on each sheet. Use an independent uniform offset modulo three in each row. Denote these gauge signs by $\epsilon_x$. Bond strengths are $J_{xy}=\epsilon_x\epsilon_y$ on the edges and zero elsewhere. Each sheet's gauge can almost surely be recovered from its bonds. The two possible orientations differ in the sign of the large-box average of the product on three consecutive sites, which is $+1/3$ for the original orientation by independence across rows and the randomly shifted triple law. The pivot and first $u$ direction can also be read from the support graph. Indeed the two $u$ indices are precisely the coordinates whose projected increments on every bond are in $\{-1,0,1\}$ and which as a pair project every edge to a unit step. Any pivot coordinate with a slope of modulus greater than one takes increments of magnitude at least two sometimes and cannot be used. For each $u$ direction, on the pivot coordinates still eligible, simultaneous zero increments occur with positive density by generic torus equidistribution (the exceptional integer relations among the slopes are null for this absolutely continuous frame law in slope coordinates). Thus omitting that $u$ coordinate cannot work. Sheet labels up to a common shift can be read where $u=0$.

## Two measures for the same bonds

Take a temperature where the plus phase of a sheet has positive spontaneous magnetization $m$. For each choice of sheet signs $S_i$, take the product over sheets of the corresponding pure Ising phases in the gauge variables $\epsilon_x\sigma_x$. The product is pure. A tail event is independent of every finite cylinder by conditioning outside growing boxes and using sheet purity on the finitely many sheets of that cylinder. Signs are recovered by large sheet averages. Use either independent fair $S_i$, or

$$
S_{ij}=R_i C_j
$$

with independent fair row and column families. Both laws on pure states are translation covariant, including random relabelings by common shifts. They can be transported under a finite bond perturbation by the usual normalized local Gibbs tilt of **each pure state**, retaining its sampling weight. Such a tilt preserves purity by invertibility on extreme states and does not change the tail signs. Equivalently, use the representative of the original pure product outside the defect and weight it locally by the change of energy. Two typical support graphs differing on finitely many bonds must coincide. The same projection is recovered from recurrent edge increments and each step at fixed $u$ repeats across all transverse translations in $v$. Removing finitely many edges of a square sheet leaves only one infinite component. Finite changes to a gauge affect only finitely many spins after recovery of its orientation, so the same prescription holds if the modified couplings still have Mattis form. The disorder law is supported on a constrained family. No assertion about disorder-independent physical boundary selection is needed.

Distinct signs are pairwise independent under either law. The average spin is zero, and the two-point functions vanish between different sheets. On the same sheet they are the plus-phase two-point function times $\epsilon_x\epsilon_y$. The squared factor tends uniformly to $m^4$ at large physical separation on one sheet, since the $u$ distance then tends uniformly to infinity. In fact reverse martingale convergence of the conditional expectation at the origin given the exterior, with trivial tail, bounds its covariance with any bounded single spin there.

For a displacement $re$ with $|e|=1$, averaging over $h$ gives same-sheet probability at fixed frame

$$
F(B_v^{-1}rBe),\qquad F(y)=\prod_{j=1}^2(1-|y_j|)_+.
$$

Under the untilted law $Be$ is uniform on the unit disk (the first two coordinates of a uniform point of the three-sphere). Condition on $Be=z/r$. The limiting conditional frame at zero is a Haar two-frame in $e^\perp$. The conditional frame can be represented by
$B=(I-zz^T/r^2)^{1/2} B_0+(z/r)e^T$ with $B_0$ the uniform frame perpendicular to $e$. The integrands vanish outside $|z|\le\sqrt2$. The soft choice of pivot makes each integrand continuous even across ties and permits dominated convergence. Under the tilted law the limit of $r^2$ times the same-sheet probability is

$$
\frac1{\pi Z} E_{B_0}\sum_j \frac{p_j(B_0)}{\Delta_j(B_0)}
\int F((B_0)_j^{-1}z)\,d^2z=\frac1{\pi Z},
$$

since $\int F=1$. Zero-weight terms are omitted. This argument also works along any sequence of directions converging to $e$ by rotating the limiting frame continuously. Compactness gives a radial asymptotic, hence $C_{\rm MAS}(x)\sim m^4/(\pi Z |x|^2)$.

## Recovering the entropy powers

Put $D=[0,1]^2+A[0,1]^2$ and denote its coordinate widths by $w_1,w_2$. Labels in a window of side $W$ lie in $WD$ up to bounded boundary rounding. Every label in a fixed inner homothetic contraction of $WD$ about its center has a square patch of side at least $cW$ on its sheet in the window for all sufficiently large $W$. Indeed the contracted polygon is the image of the correspondingly contracted four-cube. Vary the representing $u$ in a small box, round it to integers, and take $v=i-\lfloor Au+h\rfloor$. The margin in both $u,v$ absorbs the rounding. The gauge-corrected majority on that patch has error $o(1)$ by the correlation clustering above and Chebyshev. Thus the conditional entropy of each such sheet sign given the window is $o(1)$ by binary entropy, uniformly for this contraction.

For independent signs this recovers $|D|W^2\log 2+o(W^2)$ nats, by subadditivity of conditional entropy, polygon lattice counts and then letting the contraction tend to one. The upper bound uses all intersected sheets, since the observation factors through their signs.

For products view the labels as edges of a bipartite graph with row and column vertices. A spanning tree's edge products are independent fair signs by fixing one root and propagating. The graph of inner labels contains a connected subgraph covering $(w_1+w_2)W-o(W)$ coordinates in the limit of vanishing contraction. More explicitly take two nested fixed contractions. Every consecutive row of the smaller projection has a common column with the next row in the larger polygon, since a ball of radius proportional to $W$ fits in the larger polygon around each point of the smaller one. The same holds for columns. The two connected pieces meet near the center. Take a spanning tree in this component of the larger contraction. It has order $W$ edges, each estimable with error $o(1)$. The resulting information lower bound tends to $(w_1+w_2)W\log 2$ at leading order as the contractions are removed. The upper bound counts all row and column signs. Uniform bounded slopes permit disorder averaging of both limits. Thus the two leading coefficients are $\log 2$ times $E|D|$ and $E(w_1+w_2)$, respectively. The extra dependence can first be seen on a rectangle of four sheets whose sign product is always one in the second ensemble.

## Scope and prior work

The overlap inequality holds for the spin-glass question itself. It gives a necessary test and a conditional ordering, not equality. The explicit separation is in a correlated Mattis proxy with disconnected sheets and a global orientation variable, outside the usual frustrated spin-glass class.

No earlier solution to PC-3542 was identified in the accepted list or the all-state issue search. [Earlier feedback on PC-11482](https://github.com/OpenRSI-Foundation/physics-commons/issues/11714#issuecomment-8171892357) explains why a gauge-removable layered model by itself cannot answer a spin-glass question. Only the information inequality and tail consequences here are asserted for genuine spin glasses.

[Höller and Read](https://arxiv.org/abs/1909.03284), [Read](https://arxiv.org/abs/2108.11849) and [Metastates and Replica Symmetry Breaking](https://arxiv.org/abs/2204.10345) motivate comparing correlation and information. The calculation uses the classical ordered plus/minus phases of the square-lattice Ising model at sufficiently low positive temperature.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The finite example enumerates all row and column signs and checks the entropy, pair moments and a four-sheet distinction. The radial and large-window limits are analytic.
