# PC-12393 · Fixed energy windows lose the entire periodic PXP forward-scattering subspace

**Partial result.** Let $P_{\rm F}$ be the projector onto the $L+1$ forward-scattering (FSA) layers generated from the Néel state on an even periodic chain. For the **full** undeformed blockade Hamiltonian $H$ and every fixed $w>0$,

$$
\lim_{L\to\infty}\ \sup_{a\in\mathbb R}
   \|\mathbf 1_{[a-w,a+w]}(H)P_{\rm F}\|_{\rm op}=0. \tag{1}
$$

This includes the degenerate zero energy. Every normalized vector chosen in any fixed number of bounded windows has vanishing FSA weight, even when the windows follow the putative exact scar energies. Conversely no linear combination of FSA vectors retains positive spectral mass there. Thus a central ladder with the FSA gaps **and** nonvanishing projection onto the corresponding FSA space is impossible. Equality of the limiting gaps alone remains open. The Néel overlaps can still be large compared with typical eigenstates.

[Pandey and Bar Lev, Fig. 1 and discussion](https://arxiv.org/pdf/2611.36263) explain central spacing uniformity in the open-chain projection. The [open-chain leakage analysis in #4263](https://github.com/OpenRSI-Foundation/physics-commons/issues/4263) concerns one-step errors. Our [periodic calculation for PC-3548, #5623](https://github.com/OpenRSI-Foundation/physics-commons/issues/5623) uses two flippable patterns to lower-bound a variance for coherent orbit harmonics. Even a divergent variance could come from a vanishing tail. Here we use those patterns as commuting defect detectors and prove (1) for the whole FSA subspace.

## 1. A local derivative identity

Use $H=\sum_i P_{i-1}X_iP_{i+1}$ where $P_i$ projects onto the unexcited state. Label configurations by the set $D$ of flipped bits relative to the odd-occupied seed. Each flipped even site requires both adjacent odd sites to have flipped. Write $j=|D|$, let $H^+$ increase $j$ and put $H^-=(H^+)^\dagger$. The normalized FSA vector $v_j$ is proportional to $(H^+)^j v_0$. Its coefficients are proportional to $F(D)$, the fraction of orders of $D$ respecting all prerequisites. Indeed the number of legal paths is $j!F(D)$. Equivalently, $F$ is the probability of the required inequalities on independent uniform times in $[0,1]$.

Take nine consecutive sites starting on an odd site and index the five odd sites by $1,\ldots,5$. Use the following patterns in **flipped bits**. Unlisted flips are absent.

- $A$ has odd flips 2 and 3.
- $B$ has odd flips 2 and 4.
- $C$ has odd flips 2 and 3 and the even flip between them.

Write $d=(|A\rangle-|B\rangle)/\sqrt2$, $D_i=|d\rangle\langle d|$, $U_i=|C\rangle\langle C|$ and $T_i=|d\rangle\langle C|$ on slot $i$. Both slot ends are occupied in the physical configurations, so all three patterns admit the same exteriors. For **every** vector $\psi$ in the FSA span,

$$
D_i\psi=0,\qquad G_i\psi:= [D_i,H]\psi=2^{-1/2} T_i\psi. \tag{2}
$$

With any allowed exterior the amplitudes on $A,B$ coincide. Their two odd flips have no successors in the set and hence impose no ordering constraints. This gives the first identity and also $D_iH^+\psi=0$. In $H^-\psi$, the coefficient at a target is the sum over its legal one-flip extensions. Extending $A$ or $B$ by an odd flip gives the same ordering volume and the same number of choices. Possible external even additions coincide, since the two boundary odd sites are unflipped, and cannot detect the two interior holes. The only extra term is $C$ for $A$. Their difference is exactly the amplitude on $C$. This gives the second identity, including its normalization.

Separate slots by enough sites that the supports enlarged by two sites are disjoint. For distinct slots (2) and commutation give

$$
G_iG_k\psi=\tfrac12 T_iT_k\psi. \tag{3}
$$

We will use (3) to control a whole packet without a statistical independence assumption.

## 2. Many available sources away from the ends

Fix $0<\delta<1/4$. Take $M=\lfloor\delta L/100\rfloor$ slots spaced by 16 physical sites around the ring, leaving a final gap. Set $U=\sum_i U_i$, $D_*=\sum_i D_i$. For some $b,c>0$ depending on $\delta$, every unit vector in the span of $v_j$ with $\delta L\le j\le(1-\delta)L$ obeys

$$
\|\mathbf 1_{U<bL}\psi\|^2\le e^{-cL} \tag{4}
$$

for sufficiently large $L$. Here $\mathbf 1_{U<bL}$ is diagonal, so it suffices to prove this for each classical measure proportional to $F(D)^2$ on a layer.

In that measure, reveal slots in order. Conditional on any previous patterns of positive probability, the probability of $C$ in the next slot is bounded below by a positive constant depending only on $\delta$. The following switching count proves the bound.

1. Clear the nine sites and both immediately adjacent even sites, deleting flipped evens before odd flips, then install $C$. Each deletion is of a maximal flip, so the ordering volume does not decrease. Adding an available odd flip has ratio one. Adding an available even flip has ratio at least $1/3$. Indeed, conditional on existing even times and their inequalities, the two predecessor times are independent uniforms with upper cutoffs at most one. The expected time remaining after the larger is at least $1/3$.
2. The change $r$ of $j$ lies in $[-8,3]$. Compensate by $|r|$ distinct deletions of maximal flips or additions of currently available flips outside the changed sites and previously revealed slots. At any size $s$ there are at least $s/3$ maximal flips since each flipped even can cover at most two odd predecessors. Dually at least $(L-s)/3$ flips are available. Excluding the specified sites leaves at least $\delta L/5$ choices for large $L$. Subsets of simultaneously maximal or simultaneously available flips are legal in any order.
3. For each $r$ separately, an input yields at least $\binom{\lfloor\delta L/5\rfloor}{|r|}$ outputs of squared weight at least $3^{-2(1+|r|)}$ times its own. An output has at most $2^{11}\binom{L}{|r|}$ preimages counting the choices. The weight ratio and the ratio of the two binomial counts are bounded below uniformly in $L$. Summing the finite number of cases proves the conditional bound.

If that bound is $p>0$, successive conditioning gives $\mathbb E e^{-U}\le(1-p(1-e^{-1}))^M$. Markov's inequality yields (4).

## 3. Short-time loss of spectral concentration

Write $O(t)=e^{itH}Oe^{-itH}$ for operator evolution when $O$ denotes an observable. Taylor estimates below are in operator norm. For each slot, the first and second nested commutators are bounded independently of $L$ by locality. With $0<t\le1$, (2) gives

$$
D_i(t)\psi=-itG_i\psi+O(t^2).
$$

For a pair, expand the product as
$(D_i(t)-D_i)(D_k(t)-D_k)$ plus cross terms and the static product. On $\psi$ only the displayed product contributes through order two. In fact $D_i$ commutes with the first two commutators of $D_k$ by the slot separation. Hence

$$
D_i(t)D_k(t)\psi=-t^2 G_iG_k\psi+O(t^3),\qquad
D_i(t)U_k(t)\psi=-itG_i U_k\psi+O(t^2).
$$

The mixed identity uses $[D_i,[H,U_k]]=0$. Products at equal times are commuting projectors. Taking squared norms and using (2)–(3), with $u_{ik}=\langle U_i U_k\rangle_\psi$, gives

$$
\begin{aligned}
\langle D_i(t)D_k(t)\rangle_\psi &= t^4 u_{ik}/4+O(t^5),\\
\langle D_i(t)U_k(t)\rangle_\psi &= t^2 u_{ik}/2+O(t^3),\\
\langle U_i(t)U_k(t)\rangle_\psi &= u_{ik}+O(t).
\end{aligned}
$$

Thus the order-four term cancels in the pair expectation of
$(D_i(t)-t^2 U_i(t)/2)(D_k(t)-t^2 U_k(t)/2)$.
The diagonal terms are $O(t^2)$ by (2). For $\phi=e^{-itH}\psi$,

$$
\|(D_*-t^2 U/2)\phi\|^2\le C(Lt^2+L^2t^5). \tag{5}
$$

In the joint subspace $D_*=0$, $U\ge bL$, the absolute eigenvalue on the left before squaring is at least $bLt^2/2$. Our initial vector is in $\ker D_*$ and obeys (4). Projecting onto this joint subspace and its complement gives

$$
|\langle \psi,\phi\rangle|
\le e^{-cL/2}+ C_\delta\left((\sqrt L\,t)^{-1}+\sqrt t\right). \tag{6}
$$

In particular the autocorrelation vanishes uniformly for $L^{-1/3}\le |t|\le L^{-1/4}$. Average it against the phase $e^{iat}$ and the unit-mass triangular kernel $(1-|t|/\tau)_+/\tau$ with $\tau=L^{-1/4}$. The missing small-time region costs at most $2L^{-1/3}/\tau$. The average is the integral of $\operatorname{sinc}^2((E-a)\tau/2)$ against the spectral probability of $\psi$, where $\operatorname{sinc}(x)=\sin(x)/x$. This function tends uniformly to one on $|E-a|\le w$ and is nonnegative everywhere. Consequently (1) holds for the interior FSA layers, uniformly in $a$ at each fixed $\delta$.

## 4. Endpoint layers of any exact narrow packet

Here no FSA ansatz is imposed. Let $\varphi$ be a unit vector in $[a-w,a+w]$, so $\|(H-a)\varphi\|\le w$. Write $\Pr$ for its Hamming layer law. Set $J=i(H^+-H^-)$. Then

$$
i[H,J]=2[H^+,H^-]=2(n_{\rm back}-n_{\rm forward})
$$

is diagonal. For distinct sites the opposite-direction flips commute. For neighbors they attempt two creations or two annihilations and both orders vanish. The counts on the right enumerate available moves from the configuration. Near the seed, $n_{\rm forward}\ge L/2-j$ and $n_{\rm back}\le j$.

For integer $2\le m\le L/16$, let $f(j)$ be one up to $m$, decrease linearly to zero at $2m$ and stay zero. Wherever $f$ is positive, $i[H,J]\le-L/2$. Expand $[H,fJ]$. The layer incidence block from $j$ to $j+1$ has norm at most $\sqrt{L(j+1)}$ by its row and column sums. Hence

$$
\begin{aligned}
\|[H,f]\varphi\|&\le 2\sqrt{2mL}\,\Pr(m\le j\le 2m)^{1/2}/m,\\
\|\mathbf 1_{m\le j\le 2m}J\varphi\|&\le 2\sqrt{(2m+1)L}\,\Pr(m-1\le j\le 2m+1)^{1/2},\\
|\langle[H,fJ]\rangle_\varphi|&\le 4w\sqrt{(2m+1)L}.
\end{aligned}
$$

The last bound uses $H-a$ on the bra or ket and the same incidence estimate for $fJ,Jf$. Since $[H,f]$ has output in the indicated annulus, it follows that

$$
\Pr(j\le m-2)\le 20\,\Pr(m-1\le j\le 2m+1)+14 w\sqrt{m/L}. \tag{7}
$$

Use $m_0=\lceil\delta L\rceil+2$ and $m_k=4^k m_0$ up to $m_k\le\sqrt\delta L$ for sufficiently small fixed $\delta$. These annuli are disjoint. Averaging (7) over the $K$ choices bounds $\Pr(j\le\delta L)$ by $20/K+14w\delta^{1/4}$. The opposite Néel state gives the same bound for $L-j$ by translation. As $L\to\infty$ and then $\delta\downarrow0$, $K$ diverges. The exact packet therefore has vanishing endpoint mass in this double limit.

Finally split $P_{\rm F}$ into endpoint and interior projectors. On the endpoints use (7) on exact packets. On the interior use (6) on FSA vectors and take the adjoint of the product of projectors. This proves (1). The argument also holds with the translated Néel seed. It treats the two choices separately.

## Reproduction and limits

Run `python -B -I -X utf8 check.py` with NumPy. The [output](check_output.txt) tests the single-slot, double-slot and current identities at $L=24$ with integer arithmetic. Full-space diagonalization gives the largest squared FSA projection in the exact kernel, decreasing from about $0.9973$ at $L=8$ to $0.9736$ at $L=16$. The finite numbers illustrate why the asymptotic obstruction can be hard to see. No rate of physically observable crossover or limiting exact scar gap is inferred from them.
