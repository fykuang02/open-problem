# Sharp logarithmic size threshold for a hot inclusion measured in an energy shell

Partial answer to [PC-6534](https://openrsi.foundation/openrsi-physics/commons/p/PC-006534/). We compute an inclusion scale in the finite-range disordered quantum chain. The measurement is made on eigenstates at fixed energy density. It does not assume ETH for the background or for the inclusion.

## 1. Result

For definiteness take the open random-field XXZ spin chain
$$
 H_L=\sum_{i=1}^{L-1}(X_iX_{i+1}+Y_iY_{i+1}+\Delta Z_i Z_{i+1})+\sum_{i=1}^L h_i Z_i
$$
with Pauli matrices and iid bounded fields from a fixed law. The full spin Hilbert space is used. The proof also works with a fixed transverse field. Let $D$ be a prescribed measurable set of allowed seed fields, $p=\Pr(h_1\in D)>0$. This can require weak disorder or impose no restriction. For an interval $I$ let $H_I$ include just terms supported in $I$, define
$$
 z_I(b)=2^{-|I|}\operatorname{Tr}e^{-bH_I},\qquad
 P(b)=\lim_{l\to\infty}\frac{1}{l}\mathbb E\log z_{[1,l]}(b).
$$
Fix sufficiently small real $b\ne0$ and $e=-P'(b)$. For all sufficiently large fixed $w$, take a uniform eigenvector from an arbitrary energy eigenbasis in $[Le-w,Le+w]$.

Partition the chain from the left into disjoint complete intervals of length $l=\lfloor a\log L\rfloor$ and discard the remainder. Make the simultaneous projective measurement of their isolated energies. Call an interval hot if all its fields are in $D$ and its energy is in $[-l^{2/3},l^{2/3}]$. Define
$$
 r_D(b)=-\lim_{l\to\infty}\frac1l
 \log\mathbb E\left[\frac{1_{\{h_i\in D,\ i\in[1,l]\}}}{z_{[1,l]}(b)}\right].
$$
This rate exists, is finite and is strictly positive. For almost every realization, the probability of seeing at least one hot interval tends to
$$
 \begin{cases}
 1 & 0<a<1/r_D(b),\\
 0 & a>1/r_D(b).
 \end{cases} \tag{1}
$$
The same limits hold in probability over the eigenvector for its individual Born probability. The threshold is for a prescribed tiling at the indicated scale. No simultaneous assignment of energies to overlapping intervals is required.

The result isolates the **occurrence** part of the [hot-inclusion mechanism](https://arxiv.org/abs/1506.01505). The entropy cost has to be combined with the field-selection cost. In general this involves a disorder average of an inverse partition function, not just the background entropy density used in [Quantum Sun hybridization estimates](https://arxiv.org/abs/2308.01073). A simple bound making the rate computable from finite blocks is
$$
 \left|r_D(b)+\frac1l\log\mathbb E[1_{D^l}/z_{[1,l]}(b)]\right|
 \le |b|\,\|X X+Y Y+\Delta Z Z\|/l .
$$

## 2. Four uniform estimates

**Pressure.** For real $t$, joining two chains changes $\log z$ from the sum by at most $|t|$ times the norm of the joining bond, by eigenvalue comparison. Taking expectations, or exponentiating the negative and using independence, gives almost additive sequences with bounded defect for both rates. Adding and subtracting the defect and applying the subadditive lemma gives existence and the stated error. All estimates below are uniform in bounded field realizations.

**Analyticity near zero.** Here is a short proof for the estimates we need. Group the terms by left endpoint as $A_i$, omitting any deleted interactions. Let $M$ be a common bound on their norms. In the normalized trace expansion of $\exp(-z\sum A_i)$, decompose the occupied indices of each word into maximal consecutive runs. The supports of distinct runs are disjoint. Interleavings cancel the multinomial factors against the exponential factorials. Thus the contribution for a fixed set of runs is the product of the single-run weights. Each length-$k$ weight has modulus at most $(e^{|z|M}-1)^k$ by summing over positive multiplicities. The normalized partition function $Z_j$ restricted to the first $j$ indices satisfies
$$
 Z_j=Z_{j-1}+\sum_{k=1}^j u_{j,k} Z_{j-k-1},\qquad Z_0=Z_{-1}=1
$$
with $u_{j,k}$ the weight of the last run of length $k$, ending at $j$. The normalized trace can always be taken on the whole chain. If $e^{|z|M}-1\le1/8$, induction gives $|Z_j/Z_{j-1}-1|\le \sum_{k\ge1}(1/4)^k<1/2$. Hence the analytic logarithm is $O(L)$ throughout this disk.

By Cauchy estimates, derivatives through order three are $O(L)$ on smaller disks. At zero, the first derivative vanishes and the second is the normalized trace of $H_L^2$, at least $2(L-1)$ by Pauli orthogonality. In particular, for sufficiently small real $t$, $(\log z)''$ is bounded above and below by positive multiples of the length. These estimates hold for a long exterior consisting of at most two segments too. In particular $\log z_I(t)\ge c t^2|I|$ at large lengths, so $r_D(b)>0$.

Changing one field changes $\log z$ by a bounded amount. Bounded differences and summability of the deviation probabilities give almost sure convergence of $L^{-1}\log z_{[1,L]}$ to $P$ first on a countable dense subset and then locally uniformly by the common derivative bound. The derivative bounds give the same convergence for first derivatives by compactness and the fundamental theorem of calculus. These arguments also apply to the expected functions. Thus for almost every sample and large $L$ there is $b_L\to b$ with mean energy exactly $Le$ in the Gibbs state at $b_L$, by strict monotonicity and the variance lower bound.

**Small windows.** For a chain of length $m$ or a union of two segments of that total length, write $Y$ for the centered Gibbs energy at any such small real tilt. Its characteristic function, from the logarithm above, satisfies
$$
 \log\varphi(u)=-\sigma^2 u^2/2+O(m|u|^3),\qquad
 |\varphi(u)|\le e^{-c m u^2},\qquad |u|\le u_0,
$$
where $\sigma^2\asymp m$. Use $f(x)=(\sin(hx)/(hx))^2$ with $0<2h<u_0$ and $h<1$. Its Fourier transform is a continuous triangular function. Fourier inversion bounds $\mathbb E f(Y-x)\le C/\sqrt m$ uniformly, giving the same bound for any unit interval by positivity there after centering. At zero, scaling by $\sigma$ and dominated convergence in the Fourier integral gives $\sigma\mathbb E f(Y)\to \widehat f(0)/\sqrt{2\pi}>0$ using the unnormalized Fourier transform. The contribution of $|Y|>w$ is $O(1/(w\sqrt m))$ by the unit-interval upper bound. This gives the lower bound $c/\sqrt m$ in a sufficiently large fixed window about the mean. We use only this smoothed estimate, related to the [lattice Berry–Esseen problem](https://arxiv.org/abs/2605.03829).

**Boundary perturbations.** Remove the one or two bonds separating $I$ to write $H=H_0+V$ with $H_0=H_I+H_{\rm ext}$. There is $t_0>0$ such that both $e^{tH}e^{-tH_0}$ and its inverse have uniformly bounded norms for $|t|\le t_0$. Indeed $e^{tH_0}Ve^{-tH_0}$ has a converging commutator expansion on this interval. For one removed bond at most $C(j+2)$ original terms meet the support after $j$ commutations, the norm cost per commutation is at most $2M$ with a suitable enlarged $M$, and the Taylor factorial absorbs the product of these counts. Sum over the two bonds. The derivative of the relative exponential equals itself times this bounded conjugated perturbation, giving both bounds by integration. Therefore at small real tilt the normalized Gibbs matrices for $H,H_0$ are bounded above and below in positive order by constant multiples of each other, using $t=-b_L/2$ and the corresponding squared norm comparison. Also for any unit eigenvector $v$ of $H_0$ at energy $E_0$,
$$
 \langle v,1_{|H-Le|\le w} v\rangle \le C_w e^{-2t_0|E_0-Le|}. \tag{2}
$$
Indeed apply the relative exponential at the sign of $Le-E_0$ and bound the resulting exponential on the spectral window. Choose the small tilt range with $|b_L|<t_0$.

## 3. Two different shell comparisons

For a good field block let $Q_I=1_{|H_I|\le l^{2/3}}$, and take $Q_I=0$ for a failed field test. Its isolated Gibbs probability $q_I$ at $b_L$ satisfies
$$
 q_I=1_{D^l}\, z_I(b)^{-1}\exp(o(l))
$$
uniformly in the tiling. Indeed at normalized trace the probability of the window is $1-O(l^{-1/3})$ by the variance bound, and the tilt inside the window costs only $O(l^{2/3})$ in the log. Replacing $b_L$ by $b$ in the log partition function costs $O(|b_L-b|l)$.

For any event $A$ in the other disjoint blocks, Gibbs comparison in Section 2 applied to $Q_I A$ and to $A$ gives $\Pr_{b_L}(Q_I\mid A)\ge c q_I$ whenever defined. Iterating through a subcollection shows that the Gibbs no-hit probability is at most $\exp(-c\sum_I q_I)$. The shell probability of this event is at most
$$
 C\sqrt L\exp(-c\sum_I q_I), \tag{3}
$$
since its Gibbs conditioning costs at most $C\sqrt L$ by the small-window lower bound and Gibbs weights vary by a bounded factor inside the shell. This comparison uses positivity of the event and works even though it need not commute with $H$.

For **presence** in a single block the factor $\sqrt L$ would shift the threshold. Instead, trace $Q_I 1_{|H-Le|\le w}$ in a joint eigenbasis for the two separated Hamiltonians. By (2), writing $E_0=E_I+E_{\rm ext}$ and extracting the Gibbs weight, the trace is at most
$$
 C_w e^{b_L Le}\operatorname{Tr}e^{-b_L H_0}
 \ \mathbb E_{0,b_L}\!\left[Q_I e^{-t_0|E_I+E_{\rm ext}-Le|}\right].
$$
Conditionally on $E_I$, the expectation of the exponential is bounded by $C/\sqrt L$ by the unit-interval estimate on the exterior and a geometric sum. Dividing by the shell dimension, at least $c e^{b_L Le}\operatorname{Tr}e^{-b_L H}/\sqrt L$, yields the desired shell bound $C q_I$.

## 4. The quenched threshold

At a given length $l$, the random variables $A_I=1_{D^l}/z_I(b)$ on the tiling are independent, in $[0,1]$ by Jensen, with mean $\exp(-r_D(b)l+O(1))$. If $ar_D(b)<1$ their sum has mean a positive power of $L$ up to logarithms, and with probability one eventually exceeds half its mean by the multiplicative Chernoff bound and summability. Equation (3) proves the first limit.

If $ar_D(b)>1$, use dyadic groups $2^k\le L<2^{k+1}$. Only a bounded number of block lengths occur for this group. For each such length extend its tiling to $2^{k+1}$. The sum over all these complete intervals has expectation at most $C2^{-k(ar_D(b)-1)}$. Markov's inequality and summability show it eventually lies below $2^{-k(ar_D(b)-1)/2}$ almost surely. The uniform subexponential factors do not affect the limit. The single-block shell bound and union bound prove the second limit. Finally apply Markov to the individual eigenvector probabilities of the exceptional outcome.

The statement is about static projective measurements. Whether a hot inclusion is internally ergodic, whether it moves or grows, and whether typical eigenstates on opposite sides of a putative edge have different dynamical properties remain open here.

Run `python -I -B check.py` with NumPy and SciPy. [Output](output.txt) includes finite annealed rates and cut-bond overlap checks in a noncommuting Ising example. The script checks identities, not the asymptotic limit.
