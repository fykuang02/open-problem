# A weak-exchange confinement window for the end-injected hole

Partial result for [PC-5458](https://openrsi.foundation/openrsi-physics/commons/p/PC-005458/). The observable here is the entire normalized charge distribution. Take zero rung hopping and fix $j=J/t_\parallel>0$, including the benchmark $j=5$. Use $s=t_\parallel\tau\ge 0$ and $\hbar=1$. Let $\mu_{\alpha,s}$ be the distribution of the hole rung $X$ on the half-line. The spins on initially occupied sites are maximally mixed. Hopping preserves the initial hole leg, and either choice of leg gives the same law.

## Result

Write $L(u)=1+\log(e+u)/\log\log(e^e+u)$ and use total variation in the convention $\sup_A|\mu(A)-\nu(A)|$. Then

$$
\begin{aligned}
\mathbb E_{0,s}X^p &\le C_{j,p} L(s)^p \qquad (p>0),\\
d_{\rm TV}(\mu_{\alpha,s},\mu_{0,s})
 &\le C_j \alpha^2(1+s)^2 L(1/\alpha)
 \qquad (0<\alpha\le 1).
\end{aligned}
$$

Thus as $\alpha\downarrow 0$, uniformly up to $s=o(1/[\alpha\sqrt{L(1/\alpha)}])$, the charge distribution retains its Ising form to vanishing total variation error. If $s\to\infty$ in this window, $X/\sqrt{s}$ converges in law to a point mass at zero. In fact $X/w$ does so for **any** $w/L(s)\to\infty$. This follows by applying the moment bound to the Ising law and adding the TV error to the resulting tail bound. For instance, a half-Gaussian fit with a vanishing, exchange-dependent diffusivity $D_\alpha$ cannot give a nondegenerate limit on the scale $\sqrt{D_\alpha s}$ in this window if $D_\alpha s/L(s)^2\to\infty$.

This restricts joint limits of the profile itself. TV control alone does not bound the second moment of the perturbed law. The constants below can be large. No conclusion follows about late-time shapes at fixed $\alpha=0.08$, the undoped spin response, or a diffusion scale narrower than the bound.

## 1. End injection and the Ising walk

Work first on rungs $0,\ldots,N$. Label the ordered spins on the hole leg by slots $A_i$ for $1\le i\le N$ and those on the intact leg by $B_i$ for $0\le i\le N$. Denote twice their initial $z$ components by the same letters. They are independent uniform signs. In the one-hole sector, the basis is hole position times spin slots. Hopping leaves the order of the occupied leg invariant, so it acts as minus the adjacency matrix of the path, times the spin identity. For fermions one can order sites leg by leg and absorb an overall hopping sign by the phase $(-1)^x$. The spin Hamiltonian acts within each position.

When the hole is at $x$, slots $1,\ldots,x$ move one rung left. For $0\le x<N$, the Ising energy relative to $x=0$ in hopping units is

$$
V_x=\frac j2 W_x-\frac j4 \mathbf 1_{x>0}A_x A_{x+1},
\qquad W_x=\sum_{i=1}^x A_i(B_{i-1}-B_i)/2 .
$$

The second term is taken as zero at $x=0$. The rung changes give $W_x$ and the only lost adjacency on the hole leg is the link between slots $x,x+1$. No density interaction is added to the Hamiltonian in the question. The indicators of sign changes on the intact leg are independent fair bits, by the bijection from the signs to the initial sign and these bits. Conditional on all intact-leg signs, the nonzero steps get independent fair signs from the $A_i$. Thus $W$ is a walk with independent steps of probabilities $(1/4,1/2,1/4)$ for $(-1,0,1)$. The bounded offset in $V$ may be correlated with this walk.

## 2. Two intervals give a barrier for every spectral energy

Split the steps into disjoint blocks of $18m$, $m$ a positive integer. In a block ask for the following three events, each measured from the start of its own segment.

1. Over the first $m$ steps the absolute partial sums never exceed $\sqrt m$.
2. Over the next $16m$ steps the final displacement is at least $4\sqrt m$.
3. Over the last $m$ steps the absolute partial sums never exceed $\sqrt m$.

Each outer event has probability at least $1/2$ by the variance bound for the maximum of partial sums. Indeed stopping on first exit, the expected square there on exit is bounded by the final second moment $m/2$, by independence and centering of the remaining steps. The middle probability tends by the central limit theorem to $\Pr(Z\ge\sqrt{2})>0$ for a standard normal $Z$. Thus for all sufficiently large $m$ the independent blocks succeed with probability at least some $p_0>0$ independent of $m$.

Take as intervals the sites reached after each step in the two outer segments of a successful block. Relative to the block's initial value, $W$ on the first is at most $\sqrt m$ and on the last at least $2\sqrt m$. Their potential ranges are separated by at least $j(\sqrt m-1)/2$. For each real energy $E$, on **one whole interval** $[a,b]$ of length $m$ we therefore have

$$
|V_i-E|\ge D_m=j\sqrt m/8.
$$

We always take $m\ge m_0(j)$ so $m\ge4$, $D_m\ge4$ and the probability bound holds. Set $\rho_m=2/D_m$. Fix any cut after rung $R$ with both intervals strictly inside $[0,R]$ and $R+1\le N$.

## 3. Transmission up to finite time, including resonances

Let $T_R$ be the path Hamiltonian on $[0,R]$ with the above potential, $G=(T_R-E-i\eta)^{-1}$, $\eta>0$. Write $G^L$ for the analogous resolvent on $[0,b]$. Cutting the bond $b,b+1$ in the resolvent identity gives

$$
|G_{R0}|=|G_{R,b+1}|\,|G^L_{b0}|.
$$

The equation for $G^L_{\cdot,0}$ on $[a,b]$ has just a boundary source at $a$ of magnitude at most $\eta^{-1}$ since $a\ge1$. The inverse restricted to the interval has an endpoint entry bounded by

$$
D_m^{-1}\sum_{k\ge m-1}(2/D_m)^k\le \rho_m^m.
$$

Indeed the Neumann series in the adjacency has no connecting path before $m-1$ steps. This estimate is uniform in $\eta$. The choice of $b$ can vary with $E$, but there are only two possible values for the selected block. For each fixed column $l$ the integral over real $E$ of $\|G_{\cdot,l}\|^2$ equals $\pi/\eta$ by spectral decomposition. Hence

$$
\int_{\mathbb R}|G_{R0}|^2\,dE\le 2\pi\rho_m^{2m}\eta^{-3}.
$$

By one-sided Fourier transformation of $e^{-\eta v} e^{-ivT_R}$ and Plancherel, the integral divided by $2\pi$ equals $\int_0^\infty e^{-2\eta v}|(e^{-ivT_R})_{R0}|^2\,dv$. Set $\eta=(1+s)^{-1}$ and apply Cauchy-Schwarz. This gives

$$
\int_0^s |(e^{-ivT_R})_{R0}|\,dv \le e(1+s)^2 \rho_m^m =: h_m(s).
$$

By Duhamel, the norm error from restoring the bond $R,R+1$ to evolution started at 0 is at most $h_m(s)$. Only the amplitude at $R$ of the cut evolution sources the error. This also works if the cut evolution factors into the path motion and a commuting spin evolution, with unrestricted dynamics beyond the cut. For normalized states the error in any event probability is at most twice this bound.

## 4. Ising tails

For integer $r\ge1$ consider the first $\lfloor(r-1)/(18m)\rfloor$ blocks. With a success we may cut at $R=r$ and use Section 3. Without one we bound the tail by unity. Thus in the half-line limit

$$
\Pr_{0,s}(X>r)\le C e^{-c r/m}+2 h_m(s).
$$

Here and below constants can depend on $j$. For any $u\ge0$ put $m(u)=\lceil K L(u)\rceil$ with $K$ sufficiently large depending on $j$. We can ensure for all $m\ge m(u)$ that

$$
m\ge m_0(j),\qquad
\rho_m^m\le e^{-m}(1+u)^{-2}.
$$

Indeed $m\log(1/\rho_m)-m=m(\tfrac12\log m+\log(j/16)-1)$ is eventually increasing and at $m(u)$ is asymptotic to $(K/2)\log u$. Increase $K$ to cover bounded $u$ as well. Use $m=m(s)+\lceil\sqrt r\rceil$ in the tail estimate. It gives $C(e^{-c' r/L(s)}+e^{-c'\sqrt r})$ by splitting at $\sqrt r=L(s)$. Summing with weights $(r+1)^p-r^p$ proves the moment claim.

## 5. Spin exchange and the mean cost of the first successful block

Fix an initial spin basis vector and a successful block. For a cut as above freeze slots $A_1,\ldots,A_{R+1}$ and $B_0,\ldots,B_{R+1}$ at their initial signs. Write $P$ for the projection onto those signs for **every** hole position, leaving all other slots free. First compress the uncut Hamiltonian $H$ to $PHP$. Hopping and Ising exchange commute with $P$. At fixed position an off-diagonal spin exchange touching the core has norm at most $\alpha j/2$ and, if nonzero, changes one or two frozen signs. Different changed subsets have orthogonal outputs. Each subset occurs for at most three bonds by the degree bound. At most $3(2R+3)$ bonds touch these slots. Cauchy-Schwarz within each subset and orthogonality of positions give

$$
b_*^2=\|(1-P)HP\|^2\le 9(2R+3)(\alpha j/2)^2.
$$

For a state started in $P$, Duhamel on the complementary component bounds its norm at time $v$ by $b_*v$. Feeding this into the equation for the inside component gives an error from compressed evolution at most $b_*^2 s^2/2$. Position events commute with $P$, so the probability error is at most $2b_*^2s^2$, including the outside probability.

Now cut the compressed system at $R$. On $[0,R]$, every changed Ising term involves only frozen signs. All surviving off-diagonal spin terms act on outside slots with positions independent of $x$. The generator there is $T_R$ plus a position-independent spin operator. Restoring the cut costs at most $2h_m(s)$ in TV. The Ising law at the same initial signs agrees with this cut position law up to the same cost. Thus the comparison at these signs costs at most $2b_*^2s^2+4h_m(s)$.

Use the **first** successful block, with index $K_*$ starting at 1, and $R=18m K_*+1$. Testing the blocks up to $18m K_*+2\le N$ suffices. The no-success error vanishes as $N\to\infty$. The success-weighted mean of $R+1$ is at most $18m/p_0+2$ by geometric tails. The cut is selected separately for each initial vector before averaging, so this needs no independence between the chosen core and the initial state. Convexity of TV gives

$$
d_{\rm TV}(\mu_{\alpha,s},\mu_{0,s})
 \le C_j \alpha^2 s^2 m+4h_m(s).
$$

Taking $m=m(1/\alpha)$ gives the claimed bound. Using a deterministic box that must cover ballistic motion would instead cost order $s$ slots.

## 6. Limits and checks

The infinite-volume probabilities here are limits of finite ladders at fixed $s$. In the physical site basis each fixed hole event at one rung is local. For bounded nearest-neighbor interactions of degree at most three, the nested commutator of order $n$ with an observable on $k$ sites has norm bounded by $\|O\|(6h)^n k(k+1)\cdots(k+n-1)$ for a bond norm bound $h$. Each additional bond meets the current support and adds at most one site. The uniformly convergent short-time series has volume-independent coefficients once the corresponding neighborhood fits. Local approximation and the norm isometry iterate this convergence to any fixed time. Tightness follows in the interaction picture of the position-diagonal terms. The hopping norm is at most 2 and reaching $x>r$ requires at least $r+1$ hops, bounding the tail amplitude by $\sum_{n>r}(2s)^n/n!$. This justifies taking limits of the laws and the TV inequalities.

Run `python -I check.py` with NumPy in this directory. The [record](check_output.txt) checks the spin-slot potential against physical bond sums, enumerates the full joint step distribution on a small ladder, and checks the two-interval resolvent factorization and bound on a deterministic example. The numerical checks do not establish the infinite-volume result.

## Prior work

- [Yang, Anand and Nielsen](https://arxiv.org/pdf/2507.16042) study finite-time charge and spin profiles and motivate the question about their eventual shapes.
- [Nielsen](https://arxiv.org/pdf/2310.11193) derived the correlated Ising disorder potential and its random-walk mechanism. The barrier estimate here uses no assumed dynamical localization theorem.
- The spin compression in Section 5 adapts the comparison in [our earlier two-hole calculation, PC-5461, Section 4](https://github.com/fykuang02/open-problem/tree/1383b090ac3dceabc0aeebfb9c62253e0915d4af/problems/PC-5461) ([issue 7427](https://github.com/OpenRSI-Foundation/physics-commons/issues/7427)). The present argument controls a single end-injected hole with a random first barrier and an averaged logarithmic core size. The time window follows from that change.
