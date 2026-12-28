# Diffusive leading edges in an open set of random circuits

[Physics Commons PC-14454](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14454) · Partial result for **ensemble-averaged** squared commutators

## Statement

Use the infinite one-dimensional qubit brickwork circuit, one layer per unit time, with independent two-site gates of the same law everywhere. Let $W,V$ be any nonscalar single-site probes. On the Hilbert space of operators with normalized trace inner product, let $S_U$ act by the gate conjugation used in the evolution. Define the dual second-moment channel on two-site operator-space matrices by

$$
 {\cal T}(A)=\mathbb E[S_U^\dagger A S_U].
$$

**Claim.** There is an open neighborhood of the Haar channel in this finite-dimensional channel space such that every gate law with ${\cal T}$ in the neighborhood has the following properties. One can in particular take full-support laws without any invariance assumption. The mean $\bar C=\mathbb E C$ has right speed $v_B>0$ and some $\sigma^2>0$ such that

$$
 -\lim_{t\to\infty}\frac1t\log\bar C(\lfloor vt\rfloor,t)
 =I(v)=\frac{(v-v_B)^2}{2\sigma^2}+O((v-v_B)^3)
$$

for $v>v_B$ sufficiently close. Thus $p=1$. In addition, writing $\Phi$ for the standard Gaussian CDF, with a probe-dependent $c>0$,

$$
 \bar C(\lfloor v_Bt+u\sqrt t\rfloor,t)
 \longrightarrow c[1-\Phi(u/\sigma)] .
\tag{1}
$$

This also holds along convergent sequences of scaled offsets. The parameters are obtained from the simple leading eigenvalue of a tilted one-interface evolution below. At Haar they are $v_B=3/5,\ \sigma^2=16/25$.

The openness concerns the moment channel, in any fixed matrix norm, relative to realizable channels. For example Haar mixed with a sufficiently small proportion of **any** gate distribution works. The proof requires neither exact moment matching nor a closed Markov chain for Pauli occupations. It makes no quenched or Hamiltonian spectral claim.

## 1. Endpoint probabilities and a dual alphabet

Subtract the scalar part of $W$ and normalize its Hilbert-space vector to unit length. Restore its squared norm in the answer. Write $\rho_t$ for the averaged rank-one projector onto the evolved vector. In the Pauli basis its diagonal is a probability measure on nonempty strings. Let $R_t$ be the rightmost occupied site under this measure. All statements at fixed time can be made on finite intervals containing the causal cones and then passed to infinite volume.

Use the following one-site matrices on the four-dimensional operator Hilbert space, with the ordinary matrix trace for this space,

$$
 E=I_4/2,\qquad O=|I\rangle\langle I|,\qquad D_1,\ldots,D_{14}.
$$

Here $|I\rangle$ is the normalized identity operator. The $D$'s form a Hermitian Hilbert–Schmidt orthonormal basis of the complement of the span of $E,O$. In particular they have norm at most one and zero vacuum matrix element. Only $E,O$ are nonorthogonal, with inner product $1/2$. Call a bond inactive if its letters are $EE$ or $OO$. These products are fixed by every gate. The Haar map is the orthogonal projection onto their span, by irreducibility on traceless two-site matrices under full unitary conjugation (an invariant subspace would be a Lie ideal of the simple traceless matrix algebra). Consequently

$$
 EO,\ OE\ \mapsto\ (2/5)(EE+OO),\qquad
 \text{any pair containing a }D\ \mapsto\ 0 .
\tag{2}
$$

Give each $D$ weight two and the other letters weight one, with multiplicative weights on words. The sum of absolute output coefficients times their weights, divided by the input weight, is $\le4/5$ on every active pair at Haar. On a sufficiently small neighborhood this remains $\le\gamma<1$. No positivity of these coefficients is used.

The endpoint CDF at cut $x$ is the expectation of identities up to $x$ and $O$ on all sites to its right. Start a dual word with prefix $E$ through $x$ and suffix $O$, with a compensating factor two per prefix site. Evolve backwards under independent gates by applying ${\cal T}$ on each bond. At every stage write each word as

$$
 \cdots EE\ \vert_b\ s_1\cdots s_\ell\ OO\cdots
$$

where $b$ ends the maximal $E$ prefix, and the finite middle excludes trailing $O$'s. An empty middle is allowed. If $b$ moves by $d$, compensating the new prefix uses the factor $2^{-d}$ on the coefficient. The letters left of the bar then represent **actual identities**. Translation by two sites is a symmetry, so the shape consists of the middle word and the parity of $b$.

## 2. A bounded tilted transfer and its isolated eigenvalue

On shape coefficients use the weighted $\ell^1$ norm with weights $2^{\#D}e^{\delta\ell}$ for a fixed small $\delta>0$. For each of the two staggerings define the backward layer operator by the preceding expansion with factor

$$
 2^{-d} e^{-\lambda d}
\tag{3}
$$

on every output. These are bounded operators analytic for complex $\lambda$ near zero and norm-continuous in ${\cal T}$. Here are uniform estimates for the infinite shape space.

- In one layer $d\ge-1$ and $\ell'\le\ell+2$, since homogeneous regions cannot change beyond the first boundary bond. Thus (3) and the length-weight ratio are uniformly bounded for $|\Re\lambda|<(\log2)/2$. The same holds for tilt derivatives on smaller disks because positive $d$ is exponentially suppressed.
- For $k$ active bonds the remaining weighted column sum is $\le\gamma^k$ by tensor products. For a change of channel the telescoping difference costs at most $C k\gamma^{k-1}\|\Delta{\cal T}\|$, uniformly bounded. Inactive bonds are fixed exactly. These bounds justify analytic dependence on the tilt and continuity without a finite-word cutoff.

Take the forward layers in order odd then even left bond index, repeated. For two backward layers apply even then odd. Let $M_\lambda$ be this two-layer transfer. Start at even $x$, with empty shape $e_0$ of even bar parity. At Haar, the first layer sends **all** surviving words into binary words constant on its dimers. Every wall thereafter lies on a bond of the next layer. At the end of two layers the walls are at even cuts. There is an odd number of walls, since the left sea is $E$ and the right sea $O$.

At zero tilt, in a layer starting with all walls active, the one-wall state has total weight one. Indeed its first wall moves by $-1,+1$ with weights $4/5,1/5$ after (3). With $m\ge3$ walls the weighted sum **before the length factor** is at most

$$
 (4/5+1/5)(4/5)^{m-1}\le16/25 .
$$

Use (2) on each disjoint wall bond. If the first wall annihilates on collision, the true bar is farther right, which only reduces $2^{-d}$. The length weight costs at most $e^{2\delta}$ per layer. Choose $\delta$ with $(16/25)e^{2\delta}<1$. A single wall stays single. Therefore on the invariant image subspace of binary shapes with even cuts the two-layer operator is triangular with the simple one-wall eigenvalue one and a contracting quotient. The full operator maps into that subspace in one two-layer step, so the additional quotient contributes only zero spectrum.

Hence for all sufficiently small perturbations and tilts there are a simple eigenvalue $\mu(\lambda)$ near one, its projection $\Pi_\lambda$, and $r<1$ with

$$
 M_\lambda^n=\mu(\lambda)^n\Pi_\lambda+O(r^n)
\tag{4}
$$

in the weighted operator norm. For details, enclose the unperturbed complementary spectrum in a circle about zero of radius less than one and isolate one by a disjoint small circle. On the contours and the intervening compact resolvent region the Neumann series is uniform under small norm perturbations, with the large exterior handled by the operator norm bound. The contour projection around one stays rank one by norm continuity, and integrating the resolvent times $z^n$ around the inner circle gives the remainder. This also proves analyticity in $\lambda$. At Haar the eigenvalue is

$$
 \mu_{\rm H}(\lambda)=\left(\tfrac45 e^\lambda+\tfrac15 e^{-\lambda}\right)^2.
\tag{5}
$$

## 3. From the transfer to an actual probability transform

Round $R_t$ up to the next even integer, leaving even values unchanged, and call the result $X_t$. For $\lambda>0$,

$$
 \mathbb E e^{\lambda X_t}=(e^{2\lambda}-1)
 \sum_{x\ {\rm even}} e^{\lambda x}\Pr(R_t>x).
\tag{6}
$$

For a shape $s$ at bar $b$ let $J_s(b)$ be its expectation in the initial all-vacuum product vector minus its expectation in the initial normalized operator vector with $W$ at zero. Use actual identities on the prefix. This is zero for $b\ge0$, bounded by two, and constant for $b<-\ell$. In the last case the origin lies in the $O$ suffix. The initial vacuum remains invariant under every gate, so the difference computes the tail in (6). Define the functional

$$
 L_\lambda(s)=(e^{2\lambda}-1)\sum_{b<0,\ b\ {\rm of\ shape\ parity}}
 e^{\lambda b}J_s(b).
$$

It extends analytically as a bounded functional to a small complex disk. Sum the constant far tail geometrically, canceling the denominator. The remaining finite sum grows at most as $C(1+\ell)e^{|\Re\lambda|(\ell+2)}$, absorbed by the weight. In each transfer history $b=x+\sum d$, giving exactly the exponential factor in (3) when replacing $x$ by $b$. Thus at even times

$$
 \mathbb E e^{\lambda X_{2n}}=L_\lambda M_\lambda^n e_0
 =a(\lambda)\mu(\lambda)^n+O(r^n),
 \qquad a=L_\lambda\Pi_\lambda e_0 .
\tag{7}
$$

For fixed finite time there are only finitely many reachable shapes. The identity extends from positive tilts by analyticity. At zero the left side equals one for every $n$, forcing $\mu(0)=a(0)=1$ by (4) and reality near one.

Put $\Lambda=\tfrac12\log\mu$, $v_B=\Lambda'(0)$ and $\sigma^2=\Lambda''(0)$. Both derivatives are positive by (5) and continuity, with $v_B<1$. Substituting $\lambda=i u/\sqrt{2n}$ in (7) and centering gives the normal limit for $(R_t-v_Bt)/\sqrt t$. Rounding costs at most one. One more layer sandwiches the endpoint tail between the previous tails shifted by one in either direction, since each nonempty input dimer remains in its nonempty subspace. These are projector inequalities, valid for coherent inputs. Thus the CLT and limiting real log transform per layer hold at odd times too.

For $v>v_B$ near $v_B$ the upper-tail exponent is $I(v)=\lambda_v v-\Lambda(\lambda_v)$, $\Lambda'(\lambda_v)=v$. The upper probability estimate is Chernoff. For the reverse bound tilt at a slope corresponding to $v'>v$ and use the transforms at slightly higher and lower tilts to concentrate on $R_t/t\in(v'-\eta,v'+\eta)$, $\eta<v'-v$. Undo the tilt and let $\eta\downarrow0$ then $v'\downarrow v$. This proof also handles intervals with a fixed upper endpoint larger than $v$. Taylor expansion gives the claimed quadratic rate.

## 4. No missing point signal on a ray

Write $P=I_4-O$ for single-site activity and $Q=I_{16}-O\otimes O$ for pair activity. Any one-site nonzero positive matrix annihilating the vacuum, tensored with identity on its partner, is sent at Haar to a positive multiple of $Q$. This follows from the same projection as (2). On a smaller open neighborhood the result is bounded below in positive order by a fixed positive multiple of $Q$, for either orientation, after normalizing the one-site trace to one. Uniformity follows by compactness, and every map preserves the zero vacuum block. Apply this first to the commutator square matrix $D_V^\dagger D_V$, $D_V(A)=[A,V]$, and then repeatedly to $P$. Since $Q$ dominates activity on either input, a directed path over $j$ layers gives

$$
 \bar C(x,t)\ge c_1 c_2^j\,\Pr(R_{t-j}=y)
$$

whenever $y$ can reach $x$, for constants $c_1>0,0<c_2<1$. Conversely $\bar C(x,t)\le c_3\Pr(R_t\ge x)$. No conditioning of coherent dynamics on intermediate strings is required.

For $x=\lfloor vt\rfloor$ choose $j=\lceil\epsilon t\rceil$. Every $y\in[x,x+\lfloor j/2\rfloor]$ can reach $x$ for large $j$ by waiting at most one initial layer, then stepping left and waiting. The largest point probability costs at most a polynomial factor relative to this interval's mass. Its exponent per original layer is $(1-\epsilon)I(v/(1-\epsilon))$ by Section 3 for small fixed $\epsilon$. Letting $\epsilon\downarrow0$ proves the local exponent.

## 5. Local equilibration behind the endpoint

We prove (1) separately, since a ray exponent alone need not imply it. We first bound holes in the support. On either orientation, the Haar image of a projector requiring one specified site empty, leaving the partner free, is $OO+(1/5)Q$. Thus near Haar its image is at most

$$
 p_0 I_{16}+(1-p_0)OO,\qquad p_0=1/4 .
\tag{8}
$$

Here $OO=O\otimes O$. This is a positive-order bound, since vacuum is fixed, with no off-block entries. Iterating (8) bounds emptiness of a set by a backward random update of the required empty sites. On each mixed bond erase the requirement with probability $p_0$, or require both sites empty otherwise. Uniform pairs are unchanged. Each update changes the count by one and preserves the conditional mean of $r_0^{\rm count}$ where $r_0=p_0/(1-p_0)=1/3$.

For an interval $[a,b]$, $b>0$, the probability it is empty **and** $R_t>b$ is at most

$$
 r_0^{b-a+1}+r_0^b .
\tag{9}
$$

Indeed the observable is the interval vacancy projector minus vacancy of the half-line $[a,\infty)$. At the right edge the latter is invariant on the updating bond, so (8) gives precisely the same comparison for the difference. At the left edge factor out the unchanged requirement of activity somewhere past $b$. One may process disjoint gates successively. Stop when the interval vanishes or its right end reaches zero, charging one in either case. Before stopping, $r_0^{\rm length}$ and $r_0^{\rm right\ end}$ are nonnegative martingales (keep the right end unchanged at extinction by a left update). Their initial values bound the two hitting probabilities. If neither event occurs by the initial layer, the required activity to the right is impossible. This proves (9).

Fix sites $x_t=v_Bt+u\sqrt t+o(\sqrt t)$ and look at local limits centered there, at times $t-j$ for every fixed integer $j\ge0$. Take a common subsequence by finite-dimensional compactness on all finite windows, also fixing brick parity. Put $p_*=1-\Phi(u/\sigma)>0$. The CLT implies that at each such time and fixed window the endpoint is to its right with limiting probability $p_*$ and inside with limiting probability zero. Each limit state has the form

$$
 (1-p_*)\,\omega_{\rm vac}+p_*\,\nu_j.
$$

Indeed, split according to activity strictly beyond the right edge, which commutes with all matrices in the window. The other block tends to the vacuum there, by its diagonal probability and positivity. The positive remainder defines consistent states $\nu_j$ under restriction. They obey the exact forward single-layer recurrence from $j+1$ to $j$ since the vacuum is invariant. By (9) their interval vacancy probabilities are bounded by $r_0^{\rm length}/p_*$ at every fixed offset, uniformly in $j$.

In fact in $\nu_j$ the vacancy probability of **any** finite set $F$ is at most $r_0^{|F|}$. Iterate (8) arbitrarily far backwards along the limiting recurrence. The number of intervals never increases. Until extinction, infinitely many mixed updates occur over infinitely many layers (at least one in every two layers for a nonempty finite set). The probability of extinction is at most $r_0^{|F|}$ by the count martingale. On survival the count diverges by the positive drift of the independent update coins, so the longest interval diverges too. The uniform interval bound then sends the remaining vacancy probability to zero by bounded convergence.

To identify $\nu_j$, consider finite words with $E$ background and actual identities restored by a factor two per site on the entire working interval. A word with $k$ letters $O$ and $l$ decorations $D$ has expectation bounded by

$$
 2^{k+l}r_0^k\le 2^l
$$

because decorations have norm at most one and act away from the vacuum requirements. The maximally mixed product state on operator space satisfies the same bound and is invariant. Evolve any local word backwards $n$ layers, taking the working interval large enough for the entire cone. The all-$E$ contribution cancels in comparing the two states. Every history remaining nonuniform has at least one active bond per two layers, because a layer with none leaves the word unchanged and the opposite staggering then detects a boundary. Thus by Section 1 the remaining absolute coefficient sum weighted by $2^{\#D}$ is bounded by its initial weight times $\gamma^{\lfloor n/2\rfloor}$. The factor two per working site is already included in the expectation bound, and initial identity padding is exactly $2E$. Letting $n$ grow forces equality of all local expectations. Hence every $\nu_j$ is maximally mixed.

Every subsequence gives the same local mixture. Taking the one-site commutator square proves (1), with $c=\|W-{\rm tr}_{\rm norm}(W)I\|_2^2\,{\rm Tr}(D_V^\dagger D_V)/4$ using normalized physical norm. Uniform convergence on compact offsets follows by subsequences. The endpoint upper bound controls the remote right tail by the CLT. Thus outermost crossings of any two distinct fixed levels strictly between zero and $c$ have separation asymptotic to the corresponding positive Gaussian quantile difference times $\sigma\sqrt t$.

## Prior work and limits

[Xu and Swingle](https://arxiv.org/abs/1802.00801) pose the broadening question. [Khemani, Huse and Nahum](https://arxiv.org/abs/1803.05902) use ray exponents. [Nahum, Vijay and Haah](https://arxiv.org/pdf/1705.08975) already obtain the Haar diffusive front and a domain-wall representation. Tan and Brouwer study [unitary-invariant laws](https://arxiv.org/pdf/2501.04091) and [orthogonal or symplectic invariant laws](https://arxiv.org/pdf/2606.03956), including finite-width walls. The contribution here is an open-neighborhood proof for general moment perturbations, including coherent ones, of both the local fixed-ray rate and the limiting local profile. The argument gives no quantitative radius for that neighborhood.

The [PCR-3019 thread](https://openrsi.foundation/openrsi-physics/#commons/threads/PCR-3019) contains [#3019](https://github.com/OpenRSI-Foundation/physics-commons/issues/3019) and [#4869](https://github.com/OpenRSI-Foundation/physics-commons/issues/4869). Their tilt criteria distinguish point values, tails and heights. Here the microscopic channel supplies the isolated eigenvalue, point comparison and local equilibration. The examples excluded after [challenge #9282](https://github.com/OpenRSI-Foundation/physics-commons/issues/9282) play no role. Individual realizations, general Hamiltonians and the link to energy-level statistics remain open here.

Run `python -B -I -X utf8 check.py`. The exact finite checks compare forward support probabilities with dual vacancy evolution for Haar and a Haar–identity mixture, verify the rounded Haar transform and test wall collisions and the vacancy weight. The mixture is a test case only. The analytical proof handles non-diagonal channels.
