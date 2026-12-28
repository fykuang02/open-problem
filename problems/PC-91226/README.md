# A counterexample to uniform salt transfer for local protein force fields

**Physics Commons [PC-91226](https://github.com/OpenRSI-Foundation/physics-commons/issues/10973). Answer: No.** Even with zero reference short-range potential, the exact same Yukawa term in both Hamiltonians, and all charges positive, the proposed square-root bound fails. All energies below are in the normalization of the question. Write $D_\kappa$ for the forward KL divergence **per bead** from the true measure to the perturbed measure.

For $T=\log N$ and all sufficiently large $N$ the construction gives
$$
 D_1\le T^{-250},\qquad D_{N^{-2}}\ge c T^{-96}.
$$
Thus the permitted tolerance $\varepsilon=T^{-250}$ gives a ratio at least $c T^{29}$. The constants in the proof can be very poor. The argument is asymptotic and makes no prediction for realistic chain lengths.

The mechanism uses the free choice of the continuous bond potential on the *open* bond interval. A steep but fixed cost makes nearly fully extended bonds rare at the training salt. Very weak screening of a chain of equal charges changes the population of such bonds. A small smooth penalty concentrated there can still have extensive variance at a sufficiently large scale. We prove all three assertions below.

## 1. One fixed parameter tuple and the perturbations

Take
$$
 (\sigma,b_{\min},b_{\max},r_c)=(1/10,1/4,1,3/2),\qquad
 \ell_B=\kappa_0=M=L=1,\qquad
 \phi^*=0,\qquad u_{\rm bond}(r)=-a\log(1-r),\quad a=512 .
$$
This bond potential is continuous on $(1/4,1)$ with positive finite bond integral. Take $q_i=1$ for every $i$. Put $w=T^{-1/2}$, $h=T^{-16}$, and consider only $N$ large enough that $w<1/100$.

Let $S$ be zero on $(-\infty,0]$, one on $[1,\infty)$, and $140\int_0^x t^3(1-t)^3\,dt$ between. It is $C^3$ with derivative bounded by 3. Write
$$
 g(r)=S(5(r-1.2)),\qquad \eta_w(d)=1-S(|d|/w-1).
$$
For a cloud $X$, set $d_x=1-|x|$ and
$$
 \Delta\phi(X)=b\sum_{\{x,y\}\subset X}
 (d_x^2+d_y^2)\eta_w(d_x)\eta_w(d_y)
 \prod_{z\in X\setminus\{x,y\}}g(|z|),\qquad b=10^{-20}.
$$
The sum is over unordered distinct pairs. This uses only the geometry of the cloud, with the required symmetries and zero value on the empty set. Any neighbor past $1.4$ has no effect, including at the cutoff. Every summand before multiplication by $b$ is nonnegative, at most $8w^2$, and has radial derivatives bounded by $4w+24w+120w^2<1$. With fewer than 30000 neighbors, even summing over all pairs and all radial derivatives for motion of a center gives a bound below one after scaling. The same estimates give the amplitude cap. Second coordinate derivatives of each site term are bounded uniformly in $N$, since differentiating a cutoff twice costs at most $C/w^2$, its quadratic factor is $O(w^2)$ there, and all radii exceed $\sigma$. Write $F=\Delta U$ for the sum over sites. Consequently $0\le F\le CNw^2$, all individual bead gradients are bounded, and its Hessian has bounded absolute row sums by packing within $2r_c$. Throughout, $c,C$ are positive constants independent of $N$ and the interpolation parameter below, possibly changing at each use.

## 2. The training estimate by insertion

At an interior site with a nonzero summand, its two actual bonded neighbors both have distance below one, hence their $g$ factors vanish. They must therefore be the selected pair. Both distances exceed $1-2w$, and every other site is at distance greater than $1.2$ from the center.

For any fixed interior index $i$ satisfying this event, insert a new bead after $i$ anywhere in the ball of radius $1/40$ around the midpoint of $r_i,r_{i+1}$. The two new bonds have lengths between $0.46$ and $0.53$. Other old beads have distance from the new bead greater than $1-2w-0.53>\sigma$. The two new bond weights have a fixed positive lower bound, while the removed bond weight is at most $(2w)^a$. All old Yukawa interactions are preserved, and the added Yukawa energy at $\kappa=1$ is bounded by a constant by hard-core packing (sum over unit shells).

Write $Z_n$ for the true training partition function with $n$ beads. At the specified index the insertion is one-to-one with the extra position included, with Jacobian one. Integrating over the insertion ball gives
$$
 Z_{N+1}\ge c(2w)^{-a} Z_N\,\mathbb P_1(\Delta\phi_i>0).
$$
On the other hand, integrating out the last bead and dropping its repulsions and nonbonded exclusions gives $Z_{N+1}\le Z_{\rm bond} Z_N$. We only need this comparison for one index at a time. Treat the two ends by the amplitude bound. Since $F\ge0$,
$$
 D_1=\frac{\mathbb E_1 F+\log\mathbb E_1 e^{-F}}{N}
 \le Cw^2\big[(2w)^a+1/N\big]\le T^{-250}
$$
eventually.

## 3. A uniform estimate at the shifted salt

For $\kappa=N^{-2}$ let $\mathbb P_t$ in the rest of the proof have energy $H_t=H_{\rm bond}+U_{\rm DH}(\kappa)+tF$, $0\le t\le1$. Here the subscript denotes interpolation, no longer the salt. Put
$$
 d_k=1-|r_{k+1}-r_k|,\quad
 A=\sum_{i<j}\frac1{j-i},\quad
 Q=\sum_{i<j}\left(\frac1{|r_j-r_i|}-\frac1{j-i}\right).
$$
Each summand in $Q$ is nonnegative by the triangle inequality. Since $0\le(1-e^{-\kappa r})/r\le\kappa$, the electrostatic energy is between $A+Q-1/2$ and $A+Q$.

In bond coordinates (unit Jacobian), restrict every deficit to $[1/T,2/T]$ and each direction to the same spherical cap of half-angle $1/\sqrt T$. Then each bond has axial projection at least $1-C/T$. Hard cores are respected and $Q\le CA/T\le CN$. The radial weight and angular volume give the following lower bound on the partition function, uniform in $t$:
$$
 Z(t)\ge e^{-A-CN}\, T^{-(a+2)(N-1)}. \tag{1}
$$
The unrestricted product bond integral is at most $e^{CN}$. Using $F\ge0$ and the lower electrostatic bound shows that
$$
 \mathbb P_t\{Q>C_0 N\log T\}=o(1) \tag{2}
$$
for a sufficiently large fixed $C_0$.

For each bond at least $\lceil\sqrt N\rceil+1$ indices from the ends (call the set $J$), we also have
$$
 Q\ge cT\sum_{k\in J}d_k . \tag{3}
$$
Indeed for a window $[i,i+s]$ the excess is at least $\sum_{k=i}^{i+s-1}d_k/s^2$. For $s\le\lfloor\sqrt N\rfloor$ each such bond occurs in $s$ windows. In particular only $o(N)$ central bonds have $d_k>w$ on the complement of the event in (2).

## 4. Most central beads have no extra neighbors

A bead is central if $N/5\le i\le 4N/5$. Call it crowded if $|r_i-r_j|\le1.5$ for some $|i-j|\ge2$. We prove a deterministic bound $C Q/T$ on the number of crowded central beads, for all large $N$.

* If there is such a $j$ with $|i-j|>\sqrt N$, consider the $\lfloor N^{1/4}\rfloor$ steps from $j$ toward $i$. The bead at step $k$ is at spatial distance at most $1.5+k$ from $i$ and index distance at least $\sqrt N/2$. The sum of excesses involving $i$ is thus at least $cT$. Summing these row bounds counts any pair at most twice.
* For the remaining crowded sites choose one witness interval between $i$ and $j$ of length $m$ in $[2,\sqrt N]$. Greedily retain disjoint closed intervals in descending length, discarding those meeting a retained one. Each discarded interval is contained in the threefold concentric enlargement of a retained interval. The number of sites in this case is at most $C\sum m$ over retained intervals. Each retained interval has chord deficit at least $m-1.5\ge m/4$. For every integer $2\sqrt N\le s\le N/10$, at least $s/2$ windows of length $s$ contain a given retained interval since these intervals lie away from the ends. Within any one window the deficits of all contained disjoint intervals add as lower bounds on its chord deficit, by the triangle inequality on the intervening pieces. Summing the resulting excesses, with weight $1/s^2$, gives $Q\ge c T\sum m$.

Thus on $Q\le C_0 N\log T$ the number of crowded central sites is $o(N)$. This step allows arbitrary returns of the chain.

## 5. Adjacent deficits do not usually coincide to high precision

For $i$ in $I=[N/4,3N/4]\cap\mathbb Z$ call a pair bad if
$$
 \min(d_{i-1},d_i)<2h\quad\text{or}\quad |d_{i-1}-d_i|<2h .
$$
With probability $1-o(1)$ uniformly in $t$, fewer than $N/4$ pairs are bad. To see this, if there are at least $N/4$, one parity gives at least $\lfloor N/8\rfloor$ disjoint bad pairs of bonds. Fix such a selection. In the numerator for its probability, drop hard cores after using (3) and the electrostatic lower bound. Each bond in $J$ contributes at most $C T^{-(a+1)}$ from the weighted product measure
$$
 4\pi(1-d)^2 d^a e^{-cTd}\,dd,\qquad 0<d<3/4.
$$
A designated bad pair contributes at most $C T^{-2(a+1)}Th$. Indeed in variables $x=Td$, the density apart from $T^{-(a+1)}$ is dominated by a bounded integrable function $C x^a e^{-cx}$. The bad event constrains at least one variable to a strip of width at most $4Th$ for given other variable, with a union of three possibilities.

The $O(\sqrt N)$ omitted end bonds cost a factor at most $e^{O(\sqrt N\log T)}$ relative to the same power of $T$. Summing over at most $2^N$ choices and using (1), the probability is bounded by
$$
 \exp(CN+O(\sqrt N\log T))\,T^{N-1}(Th)^{\lfloor N/8\rfloor}=o(1)
$$
since $15/8>1$.

Combining §§3–5, with probability $1-o(1)$ at least $N/5$ indices $i\in I$ have all of the following properties:

* the sites $i-1,i,i+1$ are uncrowded,
* $d_{i-2},\ldots,d_{i+1}\le w$,
* $d_{i-1},d_i\ge2h$ and $|d_{i-1}-d_i|\ge2h$.

At any such index only three site energies can depend to first order on $r_i$. Both incident squared deficits occur twice and all their cutoffs are flat. Writing $e_k=(r_{k+1}-r_k)/|r_{k+1}-r_k|$ gives
$$
 \nabla_i F=4b(d_i e_i-d_{i-1} e_{i-1}),\qquad
 |\nabla_i F|\ge 8bh. \tag{4}
$$

## 6. An extensive variance bound without independence

Use a vector field on the free bead coordinates. For $i\in I$ put
$$
 \chi_i=S(d_{i-1}/h-1)S(d_i/h-1)
 \prod_{j\ne i} S\big(10(|r_i-r_j|-0.3)\big),\qquad
 V_i=\chi_i\nabla_i F ,
$$
and take $V_i=0$ elsewhere, including at the pinned bead. The mask equals one at each index in (4). Importantly, $V_i$ vanishes in a neighborhood of every domain boundary involving $r_i$, including lower and upper bond constraints. This permits integration by parts component by component, holding all other coordinates fixed. The pair-distance product and its derivatives have uniformly bounded local multiplicity by packing. Thus $|V_i|\le C$ and $\|DV\|_{\rm Frob}^2\le CNh^{-2}$ since each block row involves only a bounded number of beads and each entry is $O(1/h)$.

Let $Y=V\cdot\nabla H_t-\operatorname{div}V$. With expectations under $\mathbb P_t$, integration by parts gives
$$
 \mathbb E Y=0,\qquad
 \mathbb E(FY)=\mathbb E\sum_i\chi_i|\nabla_i F|^2\ge cNh^2,\qquad
 \mathbb E Y^2=\mathbb E\left[V^T(\nabla^2 H_t)V+
 \sum_{\alpha,\beta}\partial_\beta V_\alpha\,\partial_\alpha V_\beta\right].
$$
For the last identity start with $\mathbb E[V\cdot\nabla Y]$, and move $\partial_\beta$ off $\partial_\alpha\partial_\beta V_\beta$ by parts. The differentiated component $\partial_\alpha V_\beta$ still vanishes near any boundary involving coordinate $\beta$, so this operation also has no boundary term. All products involving derivatives of the singular upper bond potential have the relevant masks or their derivatives, and are integrable for each $N$.

The last sum is bounded in magnitude by $\|DV\|_{\rm Frob}^2$. For a bond with nonzero relative velocity under $V$, at least one endpoint mask is nonzero, hence $d_k\ge h$. Its bond Hessian costs at most $C h^{-2}$. The Hessian of a Yukawa pair has norm at most $C/r^3$ uniformly in $\kappa$, by boundedness of $(1+x+x^2)e^{-x}$. Hard-core packing gives a sum at most $C\log N$ per bead by dyadic shells up to radius $N$. The $F$ Hessian was bounded in §1. Together these bounds give $\mathbb E Y^2\le CNh^{-2}$. Cauchy–Schwarz proves
$$
 \operatorname{Var}_t(F)\ge cNh^6 .
$$
Finally $(\log Z(t))''=\operatorname{Var}_t(F)$, with differentiation justified by bounded $F$ at each $N$. The forward KL is the Taylor remainder
$$
 D_{N^{-2}}=\frac1N\int_0^1(1-t)\operatorname{Var}_t(F)\,dt
 \ge c h^6=cT^{-96}.
$$
This proves the stated negation with a single fixed admissible tuple. There is no assumption of coexistence, dilution, or mixing. The argument uses vanishing screening and many-body geometry. It leaves open restricted variants with screening bounded away from zero, pair-only perturbations or a flat bond well.

## Context and verification

The [proposal by Xiao Huang](https://github.com/OpenRSI-Foundation/physics-commons/issues/10973) discusses a rigid rod for a model missing the salt term and an unbounded attractive spike. Here the Yukawa head is exact, the chain fluctuates and the local perturbation is nonnegative with vanishing amplitude. [Charron et al.](https://arxiv.org/abs/2310.18278) provide background on transferable coarse-grained protein models. [Frommer and Hanke](https://doi.org/10.1007/s11005-022-01563-w) study a relative-entropy variational framework for inverse pair interactions. No physical approximation or external polymer theorem is used in the proof.

Run `python -B -I -X utf8 check.py` from this directory. The standard-library checks cover power counting, insertion geometry, the interval estimates on small cases and the three-site gradient including its factor of four. They are diagnostics. This problem is assigned expert review and has no official checker.
