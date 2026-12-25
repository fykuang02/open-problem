# PC-13763 | Resolving the defect into many narrow energy packets

Partial result for the periodic PXP problem. [Issue 4966](https://github.com/OpenRSI-Foundation/physics-commons/issues/4966) establishes linear persistence at positive retained weight and an aggregate test summing matrix elements across a narrow band. Here the test works **separately in disjoint spectral intervals accounting for arbitrarily nearly all the weight**, and even after adversarial removal of part of each packet. A second test compares energy participation directly to half-chain entanglement. I also allow deletion of a bounded number of *moving* energy levels, and give an exact check on a finite-size premise of the question.

## Setup and claims

Use the matrices $B$ in the question, $A=B/\sqrt3$, $N=L/2$, and $H=\sum_j P_{j-1}X_jP_{j+1}$. Work in the full spin tensor product with the blockade subspace embedded isometrically. In particular local tests are compressed to the physical subspace when measured. The trace MPS $\Phi$ is the zero eigenvector in the question. Use a fixed centered local insertion $D$ and fixed cell momentum $z=e^{2ik}$ along $z^N=1$. Consider rings where the normalized defect sum $\Xi$ exists. Let $R$ be any orthogonal projection commuting with $H$, $w=\|R\Xi\|^2\ge w_0>0$ and $\chi=R\Xi/\sqrt w$, including the choice $R=1$.

Use $\Pi_I$ for spectral projections and $p(I)=\|\Pi_I\chi\|^2$. The eigenvectors being tested are
$u_E=\Pi_{\{E\}}\chi/\sqrt{p(\{E\})}$ at occupied energies, so degeneracies cause no basis dependence. Write $\varphi=(1+\sqrt5)/2$.

**Packet theorem.** Fix any $0<\epsilon,\beta<1$ and $\gamma>0$. There are constants $C,W,a>0$ and a test $P_B$ on a fixed block of cells with constrained infinite-temperature probability $<a/4$, such that the following holds for all large compatible rings. Some shifted grid of intervals $I$ of length $C/L$ has good intervals within distance $W$ of the mean energy of $\chi$, of total $p$-weight at least $1-\epsilon$. For **each** good interval and **every** subset $F$ of its occupied energies with $p(F)\ge\beta p(I)$, the unit vector $v_F=\Pi_F\chi/\sqrt{p(F)}$ satisfies

1. $\langle v_F,P_B v_F\rangle\ge a$ at every cell translate of the block. In particular this applies throughout $|t|\le c'L$ with lower bound $a/2$ for its evolution, by decreasing $c'$ depending on $a,C$.
2. At any chosen contiguous half-chain cut,
$$
  \sum_{E\in F}\lambda_{\max}(\rho_E)\ \ge\ a e^{-\gamma L},       \tag{1}
$$
where $\rho_E$ is the reduced density matrix of $u_E$ on that half.
3. If all diagonals $\langle u_E,P_B u_E\rangle$ on $F$ are $\le a/2$ for one fixed translate, the off-diagonal compression there has operator norm at least $a/2$. In particular if each off-diagonal entry on $F$ has modulus at most $d_L$, then $(|F|-1)d_L\ge a/2$.

Here $W$ can be independent of $L$ and the test is the open MPS span on the block. The time statement follows because a packet of width $C/L$ changes in norm, modulo a scalar phase, by at most $C|t|/L$.

For example, if the weight on eigenvectors with $\lambda_{\max}(\rho_E)>e^{-sL}$ vanishes, every set of energies capturing any fixed positive fraction of the total population must contain at least $\exp[(s-o(1))L]$ distinct energies. Indeed discard that exceptional weight and apply (1) in one good interval retaining a fixed fraction, with arbitrarily small $\gamma$. This hypothesis tests the largest Schmidt value and is stronger than local ETH. Likewise a uniform exponential bound on the off-diagonals of the specified local observable, together with thermal diagonals outside negligible weight, imposes exponential participation by item 3. Conversely even a small number of energies carrying a fixed *conditional fraction in a packet* forces atypical eigenvectors or large off-diagonal entries there. The theorem does not decide which alternative the actual large rings realize.

## Normalizations and moving energies

Here is the fixed-tensor fact used below, including details of the argument in [issue 4966](https://github.com/OpenRSI-Foundation/physics-commons/issues/4966) based on the [MPS tangent gauge](https://arxiv.org/abs/1810.07006). For a fixed centered $p$-cell replacement $W$, form its unnormalized ring sum $S(W)$ with coefficients $z^j$, using ordinary $A$ elsewhere. Either it eventually vanishes identically or $\|S(W)\|^2/N$ tends to a strictly positive constant.

Indeed $\sum_s A^{s\dagger}A^s=1$. Subtract $A^{s_1}Y^{s_2\ldots s_p}$ with $Y=\sum_{s_1} A^{s_1\dagger}W^{s_1\ldots s_p}$, leaving a tensor with vanishing left contraction. The subtracted term is a shifted shorter sum. Iterate until one cell is left. There remove a scalar times $A$ to make the contraction traceless and add $A^s X-z^{-1}X A^s$ whose sum vanishes by translation. This changes the contraction by $(1-z^{-1}\mathcal E^*)X$ with $\mathcal E^*X=\sum_s A^{s\dagger}XA^s$. On traceless matrices the eigenvalues of $\mathcal E^*$ are $\pm 1/3$ by direct multiplication, so the remaining contraction can be canceled. Extend the resulting tensors by ordinary cells on the right and combine, obtaining one left-null tensor $U$. The scalar sum vanishes if $z\ne1$, and for $z=1$ its coefficient is zero by centering and exponential decay of the overlap per term of $U$ with the seed.

To see that decay and the norm claim, replace the transfer through a longest untouched arc by $X\mapsto {\rm tr}(X)1/2$, with exponentially small error since this arc has length at least $(N-2p)/2$. At unequal placements the first encountered replacement has a vanishing left contraction with an ordinary cell, including for overlapping placements. At equal placements one obtains $\frac12\sum_s {\rm tr}(U^{s\dagger}U^s)$ with multi-index $s$. Exponential error survives summation over at most $N^2$ pairs. A zero coefficient therefore means $U=0$ and exact cancellation by the gauge identities. The calculation allows intermediate tensors outside the constrained subspace.

Since $H\Phi=0$, a fixed polynomial $f(H)$ acting on the sum replaces $D$ by the local $f({\rm ad}_H)D$. This remains centered. In particular all fixed moments of $\Xi$ converge, and $\langle H^2\rangle_\chi$ is bounded by $\langle H^2\rangle_\Xi/w_0$. Also $\|f(H)\Xi\|\to0$ implies $f(H)\Xi=0$ eventually.

**Extension to moving levels.** Suppose $R$ deletes at most $d$ complete energy spaces, for fixed $d$, with energies allowed to move arbitrarily with $L$. Then on every sequence with $w>0$ there is a uniform positive lower bound eventually. Otherwise along a subsequence $w\to0$, the spectral probability measures of $\Xi$ converge weakly after extraction by tightness. The limit is supported on at most $d$ points, since $d+1$ disjoint open neighborhoods with positive limiting mass could not all meet the deleted set. All moments converge to the moments of this measure by the higher moment bounds. The polynomial vanishing on its support thus annihilates $\Xi$ **exactly** for all sufficiently large rings by the preceding fact. The populations at those finitely many points converge individually by polynomial interpolation, each to its positive limiting weight. Deleting whole spaces cannot then leave a positive remainder tending to zero. This also works for partial deletions within at most $d$ levels if the limiting measure has more than $d$ support points. In the remaining partial-deletion case the weight assumption is still needed.

## Two witnesses controlled by the same evolution

Let $P_B$ be the projector onto the span of the four open vectors of the seed on a block of $\ell$ cells. Let $S$ be the projector onto the linear span of all states obtained from $\Phi$ by an arbitrary operator on any interval of $m=\lfloor\delta L\rfloor$ cells, with $\delta>0$ small and fixed. Any vector in this span has Schmidt rank at most $4N\,16^m$ at the indicated cut. Indeed the periodic seed has rank at most four, and the local operator space at each position has dimension $16^m$, spanned by products across the cut. Choose $\delta$ small so that this rank is at most $e^{\gamma L}$.

For any desired $\nu>0$ and fixed $\ell$ we have, with $c>0$ sufficiently small,
$$
 \|(1-S)\Xi(t)\|^2+\|(1-P_B)\Xi(t)\|^2\le\nu
                     \qquad(|t|\le cL) .                         \tag{2}
$$
To prove this, evolve each local insertion in $\Xi$ by conjugation, using the zero seed energy. By [finite-range locality](https://arxiv.org/abs/0712.3318), truncating to the $m$-cell neighborhood costs $O(e^{-c_2 L})$ per term for sufficiently small $c$. The normalized total error still decays exponentially by the normalization result. Thus $\Xi(t)$ is close to the range of $S$. Moreover, take pairwise separated translates of $B$ with at least $m$ cells in each intervening gap. A single truncated insertion can touch at most one such block. Away from it the seed lies in the open span. Therefore any two failure projectors annihilate each truncated vector jointly. On the entire span of these vectors the sum of the commuting failure tests has expectation at most one for normalized vectors. There are at least $\lfloor N/(\ell+m)\rfloor$ tests. Translation of $\Xi(t)$ by cells gives all tests equal expectation. Choosing $\delta$ still smaller as needed proves (2).

A constrained thermal word of length $2\ell$ has probability bounded by $C_0\varphi^{-2\ell}$ by counting legal completions, and $P_B$ has rank at most four. Thus one may first choose a large fixed $\ell$ with arbitrarily small thermal probability. For the unfiltered state $\chi(t)$ itself, splitting its conserved overlap $\sqrt w$ with $\Xi(t)$ on $P_B$ gives $\|P_B\chi(t)\|\ge\sqrt w-\sqrt\nu$ throughout this same interval. This recovers linear persistence with the moving-level extension above.

## Joint control in sharp bins

Fix $\rho=\epsilon w_0/4$ and $\eta=\sqrt{\beta\rho}/2$. Put $a=\beta\rho/4$ and choose the block accordingly. For grid spacing $\Delta=C/L$ choose the origin uniformly on $[0,\Delta)$. For either $Q=1-S$ or $Q=1-P_B$, the exact identity
$$
 \mathbb E_{\rm shift}\sum_I \|Q\Pi_I\Xi\|^2 =
 \int_{\mathbb R}\frac{\Delta}{2\pi}
 \left(\frac{\sin(\Delta t/2)}{\Delta t/2}\right)^2
 \|Q\Xi(t)\|^2\,dt                                             \tag{3}
$$
holds because two energies share a bin with probability $(1-|E-E'|/\Delta)_+$. This is the Fourier transform of the displayed unit-mass kernel. By (2) the **sum** for the two witnesses is bounded in expectation by $\nu+O(1/(cC))$. Take $\nu$ sufficiently small and then $C$ sufficiently large so some shift gives a sum below $\eta^2\epsilon w_0/4$.

Write $q(I)=\|\Pi_I\Xi\|^2$. Discard bins with $q(I)=0$ or either failure norm above $\eta\sqrt{q(I)}$, at cost at most $\epsilon/4$ in $p$ since $wp(I)\le q(I)$. As $\Pi_I\Xi$ has cell momentum, this one local test already controls all its translates. Discard bins with $wp(I)<\rho q(I)$ at additional cost at most $\epsilon/4$. The second moment bound for $\chi$ lets us also discard all bins outside a sufficiently large fixed window at cost below $\epsilon/2$, enlarging the window by one to include boundary bins.

For every remaining bin set $u=\Pi_I\Xi/\sqrt{q(I)}$. For every allowed $F$,
$$
 |\langle v_F,u\rangle|=\sqrt{wp(F)/q(I)}\ge\sqrt{\beta\rho}.
$$
Splitting the overlap with respect to $P_B$ and $S$ separately shows $\|P_B v_F\|,\|S v_F\|\ge\sqrt a$. The unit vector $\xi=S v_F/\|S v_F\|$ has Schmidt rank $\le e^{\gamma L}$. Projection onto its left Schmidt support gives $|\langle \xi,u_E\rangle|^2\le e^{\gamma L}\lambda_{\max}(\rho_E)$. Sum this over $F$ and use Bessel's inequality in the form $\sum_{E\in F}|\langle \xi,u_E\rangle|^2\ge|\langle \xi,v_F\rangle|^2$, proving (1). Item 3 follows by subtracting the diagonal quadratic form and bounding the remaining norm by maximal absolute row sum.

## Finite check and boundaries

The defect construction is from [Lin, Chandran and Motrunich, Appendix F](https://arxiv.org/pdf/1910.07669) and appears in the context of [further exact scars, §VIII](https://arxiv.org/pdf/2503.16327). [Challenge 2970](https://github.com/OpenRSI-Foundation/physics-commons/issues/2970) documents the projection issue at $L=6$.

For $L=10$, $k=0$, $D=P_LX_1P_2$ and therefore the sum of all odd-site constrained flips, I find **$2069/3234$** of the squared norm in the zero space. This exceeds the stated 23–41 percent range for $L=10$–18 for this convention. To reproduce, divide the unnormalized trace seed by $\sqrt2$ so the entries are integers. The defect sum has squared norm 140. In the 123-dimensional full constrained basis $H$ has rank 110. For a rational matrix $K$ of nullspace columns the projected vector is $K(K^tK)^{-1}K^t$ applied to this sum. Run `python -I -B check.py` with NumPy and SymPy for the exact calculation, the shifted-grid identity and the overlap tests in [output.txt](output.txt). This finite observation supplies no thermodynamic inference.
