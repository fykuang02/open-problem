# Uniform log-covariance gradients and Gaussian spin observations

Use the finite ferromagnetic graphs and spatial assumptions of [the overlap note](overlap.md). The fields in the initial log weight may be arbitrary. Write $G=G(a-b)$, $R=|a-b|\ge1$ in maximum norm, $X_R=R^3g(R)$, $\alpha=p_+/3<1/2$ and
$$
 C=C_h(a,b),\qquad u(h)=1+\log(G/C_h(a,b)),\qquad
 w_R(v)=g(1\vee\lfloor R/v^{1/3}\rfloor)/g(R),\quad v\ge1.
$$
Require $C>0$ when using logarithms. Fixed vertices may first be removed with their incident interactions put in the remaining fields. Two unfixed sites connected by positive couplings have strictly positive covariance at all finite fields by binary conditioning along a path and FKG. Otherwise the covariance and its field derivatives vanish identically.

## 1. Gradient and finite perturbations

If $S$ is contained in a cube of radius $AR$ anywhere in the lattice, then
$$
 \sum_{z\in S}|\partial_{h_z}\log C_h(a,b)|^2
       \le K_A\min\{|S|,X_R w_R(u(h))\}\le K'_A X_Ru(h)^\alpha.    \tag{G1}
$$
The constants are independent of the field and exterior assignment.

Take two independent copies $\sigma,\tau$ and $U=(\sigma+\tau)/2$, $W=(\sigma-\tau)/2$, $m=E_h\sigma$. On functions of $U$ the normalized tilt $\nu(F)=2E_h[W_aW_b F(U)]/C$ is a probability measure. Given $U$, the disagreement spins are a zero-field ferromagnet at doubled couplings. Their two-point function is nonnegative by Griffiths. Positivity is only asserted on functions of $U$. For any real vector $f$ supported on $S$, $\|f\|_2=1$, reweighting both copies gives
$$
 E_\nu e^{2t f\cdot(U-m)}
 =\frac{C_{h+tf}(a,b)}{C_h(a,b)}
        \left(E_h e^{t f\cdot(\sigma-m)}\right)^2 .                \tag{G2}
$$
Thus $2E_\nu(U-m)=\nabla\log C$. Each entry has magnitude at most four.

There are two distinct uses of [Ding, Song and Sun, Theorem 1.1 and Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2). Their covariance inequality, FKG and Griffiths monotonicity give $0\le C_{h+tf}(a,b)\le G$ for every real $t$. Their field comparison permits a signed background and a nonnegative change vector $p$, bounding the difference of means under opposite changes $\pm p$ by that at zero background. Here $p$ consists of sums of boundary couplings. Thus the oscillation under arbitrary exterior data at a site with a radius-$L$ buffer is at most $2m_L^+\le C\sqrt{g(L)}$. Missing vertices can first be given zero incident couplings, then the zero-background upper comparison enlarged to the full critical cube. When taking pinning limits no site needs simultaneous infinite background and infinite change.

For any integer $1\le L\le R$,
$$
 \log E_h \exp[t f\cdot(\sigma-m)]
 \le K_A |t|R^{3/2}\sqrt{g(L)}+K t^2 X_L.                        \tag{G3}
$$
Partition the lattice into cubes of side $L$ and colour their indices by residues modulo four in each direction. For one colour enlarge each core cube by $L$ on each side. These larger boxes are nonadjacent. Condition on their complement. Inside each core the conditional mean differs from $m_z$ by at most $C\sqrt{g(L)}$. The conditional mean of the linear statistic shifts by at most $C\sqrt{g(L)}\|f_{\rm colour}\|_1$. Its conditional log moment generating function has second derivative bounded by $C X_L\|f_{\rm colour}\|_2^2$ at every tilt. Indeed the enlarged cubes have conditionally independent interiors. On each core the tilted covariance has nonnegative entries bounded by $G(z-z')$ with row sums at most $C X_L$ by (4) of the main note. This controls the quadratic form even for signed vectors by taking absolute values. Integrate twice, remove conditioning, and apply Hölder to the 64 colours. Since $\|f\|_1\le C_A R^{3/2}$ this proves (G3).

Jensen in (G2) and (G3) give, for $t>0$,
$$
 f\cdot\nabla\log C \le (u-1)/t+C_A R^{3/2}\sqrt{g(L)}+C t X_L .
$$
Take $L=1\vee\lfloor R/u^{1/3}\rfloor$, $t=\sqrt{u/X_L}$. If $u\le R^3$ then $uX_L\le R^3g(L)=X_Rw_R(u)$. For $u>R^3$ use the cardinality bound and $g(1)>0$. Supremizing in $f$ gives (G1).

For $v$ supported on $S$ put $\theta=1-\alpha/2$ and $\gamma=1/\theta$. Integrating along $h+tv$ gives
$$
 |u(h+v)^\theta-u(h)^\theta|\le C_A\sqrt{X_R}\|v\|_2,\qquad
 |u(h+v)-u(h)|\le4\|v\|_1 .                                       \tag{G4}
$$
The primitive of $1/\sqrt{X_R w_R(t)}$ evaluated between the two endpoint deficits likewise changes by at most $C_A\|v\|_2$. Its primitive is piecewise smooth, with the chain rule valid almost everywhere on the segment. These deterministic estimates hold simultaneously for all perturbations, including choices depending on previously observed fields.

## 2. Gaussian sensors and their drift

Independently of the spins let $B_z$ be independent standard real Brownian motions. A spin observation of precision $s$ reads $Y_z(s)=s\sigma_z+B_z(s)$. Given the trajectory up to $s$ the likelihood of a proposed spin $\omega_z$ is proportional to $\exp(\omega_zY_z(s)-s/2)$ by multiplying Gaussian increment densities on finite partitions and then using a countable dense set of times. The posterior is the same Ising model with the observed fields added.

Take arbitrary deterministic finite nonnegative precisions $b_z$. First read all sites at proportional speeds, so $H_z(t)=h_z+Y_z(b_z t)$, $0\le t\le1$. Write $C_t=C_{H(t)}(a,b)$, $u_t=u(H(t))$, $m_z(t)=E_{H(t)}\sigma_z$. In the observed filtration
$$
 dH_z=b_z m_z(t)\,dt+\sqrt{b_z}\,dW_z(t).
$$
The innovations at positive speeds are independent Brownian motions. Subtraction of the displayed drift gives martingales by conditioning future increments, and the brackets are deterministic, diagonal with rates $b_z$, giving the claim by the Brownian martingale characterization. Zero rates contribute nothing.

Write $T_z=\partial_z C_t$. For binary spins,
$$
 \partial_z^2 C_t=-2m_z T_z-2C_{H(t)}(a,z)C_{H(t)}(z,b).           \tag{G5}
$$
Indeed adding a field $x$ at $z$ replaces $C$ by $C+\zeta T_z-\zeta^2 C(a,z)C(z,b)$ with $\zeta=\tanh(x)/(1+m_z\tanh(x))$. This includes repeated endpoint sites. Itô's formula cancels the term involving $m_z T_z$ and yields
$$
 \begin{aligned}
 dC_t &=\sum_z\sqrt{b_z}\,T_z\,dW_z
       -\sum_z b_z C_{H(t)}(a,z)C_{H(t)}(z,b)\,dt,\\
 du_t &=dM_t+(P_t+\tfrac12 V_t)\,dt,\qquad d\langle M\rangle_t=V_t\,dt,\\
 P_t &=\sum_z b_z C_{H(t)}(a,z)C_{H(t)}(z,b)/C_t,\qquad
 V_t =\sum_z b_z\,|\partial_z\log C_t|^2 .
 \end{aligned}                                                     \tag{G6}
$$
This cancellation is specific to observing the spins. Adding independent mean-zero Gaussian fields to a preselected Gibbs system has a different drift.

Fix $A\ge1$. For unequal and widely separated sensors take the infimum over finite fractional covers $b_z\le\sum_{i:z\in S_i}t_i$, $t_i\ge0$, where each $S_i$ is in some cube of radius $AR$. Define
$$
 \mathcal B(v)=\inf\sum_i t_i\min\{|S_i|,X_Rw_R(v)\},\qquad v\ge1.   \tag{G7}
$$
Singletons are allowed. By (O1) and (G1), $0\le P_t+V_t\le K_A \mathcal B(u_t)$. For the cardinality part use $C(a,z)C(z,b)\le C(a,b)\operatorname{Var}(\sigma_z)$ by conditioning on the binary spin and applying FKG. The scale assumptions and rounding imply for $v,U\ge1$
$$
 \mathcal B(v)\le K \mathcal B(U)\max(1,(v/U)^\alpha).             \tag{G8}
$$
The bound holds for each summand of every cover. Always $\mathcal B(v)\le\sum_z b_z$. When all sensors are in one allowed cube and $b_z\le T$, we have $\mathcal B(v)\le C T X_R v^\alpha$ and also $\mathcal B(v)\le T|\{b_z>0\}|$.

## 3. Negative moments and maximal tails at arbitrary budgets

There are constants $c_0,c,K>0$ such that, for $\lambda>0$ and any $U\ge u_0$ satisfying $(1+\lambda)\mathcal B(U)\le c_0 U$,
$$
 \log E(C_0/C_1)^\lambda \le K\lambda(1+\lambda)\mathcal B(U).      \tag{G9}
$$
Such a $U$ always exists since $\mathcal B$ is bounded by the finite total budget. There is no smallness assumption on that budget. A maximal version is
$$
 \Pr\{\sup_t(u_t-u_0)\ge x\}
 \le\exp[-c x^2/\mathcal B(u_0+x)]
 \quad\text{when }x>0,\quad x\ge K\mathcal B(u_0+x).               \tag{G10}
$$
A zero budget gives no change.

To prove (G9), let $B=\mathcal B(U)$. From (G6)–(G8) the drift and bracket rates of $u$ are bounded by $K_0B(1+u/U)$. Choose a numerical $K_1$ sufficiently large relative to $K_0$. Take
$$
 l(t)=\lambda+K_1\lambda(1+\lambda)B(1-t)/U .
$$
Then $\lambda\le l(t)\le2\lambda$ for $c_0$ small. Itô's formula makes
$\exp[l(t)u_t-K_1\lambda(1+\lambda)Bt]$ a nonnegative local supermartingale. The negative $l'$ cancels the entire upper drift proportional to $u_t/U$, and the deterministic subtraction covers the remaining rate. Localization and Fatou give its supermartingale bound. Compare endpoints and use $u_0/U\le1$ to prove (G9).

By (G6), $C_t$ is a positive supermartingale. Thus $(C_0/C_t)^\lambda$ is a nonnegative submartingale by conditional Jensen. Its maximal probability is at most $\exp[-\lambda x+K\lambda(1+\lambda)\mathcal B(U)]$. Take $U=u_0+x$ and $\lambda=\delta x/\mathcal B(U)$ with a sufficiently small constant $\delta>0$ and $x\ge K'\mathcal B(U)$ for a sufficiently large $K'$. This meets the hypothesis of (G9) and yields (G10).

In particular, on one observation cube let $d=T X_R$. Choosing $U=\max(u_0,[K(1+\lambda)d]^{1/(1-\alpha)})$ gives
$$
 \log E(C_0/C_1)^\lambda
 \le K\lambda(1+\lambda)d
     \left[u_0^\alpha+((1+\lambda)d)^{\alpha/(1-\alpha)}\right].
                                                                    \tag{G11}
$$
There is also the independent bound $K\lambda(1+\lambda)\sum_z b_z$, directly from (G6) and the cardinality estimates, with no scaling hypothesis required for that bound apart from choosing a positive normalizer. For any $p\ge1$, writing $J=\sup_t(u_t-u_0)_+$,
$$
 \|J\|_p\le C\left[
     d u_0^\alpha+d^{1/(1-\alpha)}
      +\sqrt{pd}\,u_0^{\alpha/2}+(pd)^{1/(2-\alpha)}
       \right].                                                     \tag{G12}
$$
Indeed above the first two terms times a large constant, (G10) gives the sum of two tails $\exp[-c x^2/(d u_0^\alpha)]+\exp[-c x^{2-\alpha}/d]$. Integrate the tails or substitute $s=x^\delta/K$ in the moment integral for each exponent $\delta$. One may take the minimum with $C(\sum_z b_z+\sqrt{p\sum_z b_z})$. The initial state need not have $u_0$ bounded. An initial comparison with $G$ is required only to make estimates depending on $u_0$ uniform across systems. By convexity or taking $\lambda\downarrow0$ the mean terminal increment is at most $C d[u_0^\alpha+d^{\alpha/(1-\alpha)}]$.

## 4. Adaptive order, stopping rules and the meaning of budget

The same terminal and maximal estimates apply to sequential, data-dependent reads with prescribed **per-site cumulative caps** $b_z$. At a step choose one or several sites and further observation durations using only earlier data and independent randomization. Observe the corresponding fresh path segments. One may stop early or take a countable increasing union of reads. Durations need not be equal and may vanish. For clarity the following argument applies at all stages and their stopping times. A continuous scan can be obtained by sampling intermediate times on a countable dense set during each read. The same reasoning applies to any nonanticipating scan for which the partial posterior has the stated field form and, given the observed history and the spins, unused Brownian increments retain the independent fresh-increment law.

Generate the full paths up to $b_z$ in advance and include the independent randomization in the enlarged information. At a partial history $\mathcal F$, let $s_z$ be the elapsed time at site $z$. The posterior is the initial Ising law with added fields $Y_z(s_z)$. Conditional on the observed history and the true spins the remaining endpoints are independent increments with means $(b_z-s_z)\sigma_z$ and variances $b_z-s_z$. These assertions follow inductively from the Gaussian likelihood and independent increments, and pass to limits by bounded martingale convergence and path continuity. In particular, conditionally on $\mathcal F$ the vector of full endpoint data is associated. It is an increasing function of the ferromagnetic posterior spins and independent Gaussian variables, using the nonnegative remaining durations. Both final posterior means are increasing functions of the full endpoints by FKG. Total covariance therefore gives
$$
 C_{\mathcal F}\ \ge\ E[C_{\rm full}\mid\mathcal F],\qquad
 (C_0/C_{\mathcal F})^\lambda
      \le E[(C_0/C_{\rm full})^\lambda\mid\mathcal F] .             \tag{G13}
$$
The right side is a nonnegative martingale with terminal mean bounded by (G9). Its maximal inequality transfers (G10)–(G12) to the adaptive histories. This does not charge the maximum instantaneous rate integrated over time, which can be much larger for sequential reads. A general sub-sigma-field obtained by arbitrarily censoring the data need not have the stated ferromagnetic posterior, so the history condition matters.

If instead only an almost sure total precision bound $\sum_z s_z\le L$ is given, with adaptive allocation, concatenate the successive reads into total precision time, splitting simultaneous reads in any fixed order if only their endpoints are needed. On each segment use the one-site version of (G6). The scalar upper bounds are $P\le1$ and $V\le16$ per unit precision. The exponential supermartingale argument stopped at total time $L$ gives
$$
 \log E(C_0/C_{\rm stop})^\lambda\le C\lambda(1+\lambda)L,\qquad
 \Pr(J>x)\le e^{-c x^2/L}\quad(x\ge C L).
$$
For simultaneous continuously read sites the same proof works with the rates divided by their sum and the time changed to cumulative precision. These are bounds for Gaussian precision, with no assertion for arbitrary information channels. An expected budget alone cannot guarantee all these inverse moments. Even a single initially randomized duration of finite mean and infinite exponential moments violates such a claim in the example below.

## 5. Volume scale and negative-moment obstruction

Use the Hamiltonian path through the cubic box of the [overlap example, §5](overlap.md), with $N$ edges and $N+1$ sites. Put an arbitrary fixed positive field $h_0$ at every site. For general fields the determinant of the two-endpoint table before normalization equals $(2\sinh(2\beta_c))^N$. Indeed the nearest-neighbour transfer matrix has that determinant for one edge and every diagonal field matrix has determinant one. Thus
$$
 C_h(a,b)=4(2\sinh(2\beta_c))^N/Z(h)^2,\qquad
 \partial_{h_z}\log C_h(a,b)=-2m_z .
$$
At $h_0$ the means are at least $\tanh h_0$ by Griffiths. The gradient square sum has order $N$. Also $u_0\asymp N$, since zero field gives covariance $(\tanh\beta_c)^N$ and the extra log partition function changes by at most $(N+1)h_0$. This shows that the volume cutoff in (G1) has the right order.

For full Gaussian readings, convexity of $\log Z$ gives $\log(C_0/C_1)\ge2m\cdot Y$ with initial means. Average first over the Gaussian increments and then use Jensen over the spins to get
$$
 \log E(C_0/C_1)^\lambda\ge 2(\lambda+\lambda^2)\sum_z b_z m_z^2 .
$$
This matches the total-precision upper bound up to constants for these paths, including all per-site budgets. Taking the precision at one site independent of the spins and heavy tailed gives the claimed failure under just an expected budget.

## 6. Adversarial perturbations of the independent random-field assertions

Use the independent symmetric fields $h$ and notation of [the second-moment appendix](second-moment.md). For $F\ge0$ define
$$
 D_F^{\rm rob}=\sup_{\|v\|_2\le F}\max_\tau
            \log\frac{G(a-b)}{C_{\tau,h+v}(a,b)}
$$
on the whole volume $V$. This is measurable by finite-dimensional continuity and a countable dense set of perturbations. Both the perturbation and the exterior may depend arbitrarily on the realized fields. For $1\le s\le R$, $d_s=\epsilon^2X_s\le1$, put $m=1+R/s$ and
$$
 L_F=m+m^{1-\gamma/2} X_s^{\gamma/2} F^\gamma,\qquad
 \gamma=(1-\alpha/2)^{-1}.
$$
Then
$$
 \|D_F^{\rm rob}\|_2\le C L_F,\qquad
 \Pr\{D_F^{\rm rob}>C L_F+t\}\le2e^{-c t^2/(m d_s)}\quad(t>0).       \tag{G14}
$$
The first statement uses only the second moments. The second uses the subgaussian hypothesis. At zero noise the right side is zero. In particular any budget $X_sF^2=O(m)$ preserves the orders in (20) and (21).

To prove this apply the deterministic subdivision (25) of the appendix to the perturbed ambient field. For large $s$ use the same number $m'\asymp m$ of patches as there. On every consecutive local cube $S_i$ with distance $l_i$ apply (G4) to its own fields, including each possible local exterior. Conditioning as in §1 of that appendix removes dependence on perturbations outside this cube. Thus each child deficit is bounded above by
$$
 C\left(1+D_{{\rm loc},h}(p_{i-1},p_i)
              +X_s^{\gamma/2}\|v_{S_i}\|_2^\gamma\right)
$$
since $X_{l_i}\le C X_s$. For any fixed patch choices, the local cubes have bounded overlap because sites in each of a fixed number of residue classes give disjoint cubes. Hence
$$
 \sum_i\|v_{S_i}\|_2^\gamma
 \le (m')^{1-\gamma/2}\left(\sum_i\|v_{S_i}\|_2^2\right)^{\gamma/2}
 \le C m^{1-\gamma/2} F^\gamma .
$$
Apply this before the deterministic average over patch choices. The remaining sum involves only the original local deficits. The proof of (26) and §4 of the appendix bound it after averaging by $C m$ plus a variable of $L^2$ norm or subgaussian norm at most $C\sqrt{m d_s}$. This proves (G14). For bounded $s$ use the shortest-path estimate (12) in [the random-field note](disorder.md). The perturbation adds at most $C\sqrt R F$ by Cauchy–Schwarz. This fits in $C L_F$ by $X_s\ge c s$ and $z\le1+z^\gamma$ for $z\ge0$. The independent fluctuations of the original path magnitudes have the required norm by the argument following (26).

At $d_R\le\Lambda$ use the same fixed subdivision depending on $\Lambda$ as for (22), or the bounded-distance path proof. In particular
$$
 \|D_F^{\rm rob}\|_2\le C_\Lambda[1+(\sqrt{X_R}F)^\gamma],\qquad
 \Pr\{D_F^{\rm rob}>C_\Lambda[1+(\sqrt{X_R}F)^\gamma]+t\}
      \le2e^{-c_\Lambda t^2/d_R}.
$$
The two assertions again use the corresponding second-moment and subgaussian hypotheses. The robust estimate has been applied to local cubes of comparable radius. Applying (G4) once to a volume of radius $2n$ without controlling $n/R$ would give a nonuniform constant.

## Finite checks

[Exact rational tests](check_gradient.py) check the reweighting identity, both derivatives including repeated endpoints, and transfer determinants on paths. [Results](check_gradient.txt) include the negative control omitting the drift term. The probability bounds and their analytic hypotheses are outside the scope of these tests.
