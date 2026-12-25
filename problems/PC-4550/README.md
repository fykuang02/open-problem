# A common marked-pair law and gap-ratio formula for two disordered quantum chains

**PC-4550 · partial result.** I give a controlled crossover family in the real symmetry class. The interaction range can change, the bulk fields have a fixed iid law, and the transverse bulk hopping can exceed the mean level spacing by an exponential factor. The two chains have the same non-Poisson limit of the unfolded process, and the same adjacent-gap ratio CDF sampled in a bulk window. The microscopic splitting of a boundary qubit is the additional comparison variable. This is a deliberately size-dependent regime, not a prediction that conventional fixed-coupling chains follow the same curve.

[Contribution #4317](https://github.com/OpenRSI-Foundation/physics-commons/issues/4317) compares finite-chain fits and studies a correlated-disorder obstruction. My approach uses the local random-energy principle of [Bovier and Kurkova](https://arxiv.org/pdf/cond-mat/0506521), proved directly below in the required marked version, followed by a two-level decoration and a bound on quantum mixing. For the physical setting see [the MBL review](https://arxiv.org/abs/2403.07111) and for comparisons using effective matrix ensembles see [arXiv:2603.23616](https://arxiv.org/abs/2603.23616) and [arXiv:2503.08825](https://arxiv.org/abs/2503.08825).

## 1. Microscopic models and prediction

Use $n$ bulk spins with Pauli matrices and one qubit at the left end. The open chains have $R=1$ or $R=2$. With independent standard normal $h_i,J_{ik}$ and a fixed large $W$ (e.g. 6), set
$$
 H_0=W\sum_i h_i Z_i+\sum_{k=1}^R\sum_{i=1}^{n-k}J_{ik}Z_i Z_{i+k},\qquad
 v_n=W^2n+\sum_{k=1}^R(n-k).
$$
Use fixed $e\in\mathbb R$ and bulk center $E_n=e\sqrt{v_n}$. Write $\varphi$ for standard normal density and put
$$
 \delta_n=\frac{\sqrt{v_n}}{2^{n+1}\varphi(e)} .
$$
On all $n+1$ spins take
$$
 H=H_0+\delta_n\sum_{s=\pm1}\frac{1+sZ_1}{2}\,B_s
       +t_n\sum_{i=1}^n X_i,\qquad t_n=\delta_n^\alpha,\quad 1/2<\alpha<1 ,
$$
where $B_+=d_+ Z_0/2$, $B_-=d_- X_0/2$ on the boundary qubit with fixed $d_+,d_->0$. These two axes ensure that the boundary mark is a genuine coupling. All matrices are real. There is no common nontrivial unitary block symmetry: commuting with all realizations forces a bulk-configuration diagonal operator by the fields. The single flips force every diagonal block to agree, and commuting with both boundary matrices then forces a scalar. The full space is used. Simplicity holds almost surely at each finite size by the discriminant test: sufficiently widely separated deterministic field energies give simple split pairs, since mixing with the other bulk configurations then changes the eigenvalues by arbitrarily little by Schur elimination.

Let $D$ be equally distributed on $d_+,d_-$. Scale energies by subtracting $E_n$ and dividing by $\delta_n$. The limiting point process consists of a Poisson process of **centers of intensity $1/2$**, independently marked with copies of $D$, each center $x$ contributing $x-D/2$ and $x+D/2$. The resulting intensity is one. Its reduced second factorial moment measure is
$$
 du+\tfrac12\mathbb E(\delta_D+\delta_{-D})(du).
$$
Indeed distinct centers give the Lebesgue part by independence and a single center contributes the two ordered differences. This has atoms for finite splittings and is different from both Poisson and the continuous orthogonal bulk correlations.

For three consecutive levels form $r=\min(U,V)/\max(U,V)$ using the two positive gaps. Define
$$
 G(t)=\exp[-(t+\mathbb E\min(t,D))/2],\qquad A(k)=\mathbb E G(kD).
$$
In any fixed physical interval $[E_n-a,E_n+a]$, $a>0$, the empirical fraction of central levels with $r\le q$ converges in probability to
$$
 F(q)=\frac{2q+A(1+1/q)-qA(1+q)}{1+q},\qquad 0<q\le1.             \tag{1}
$$
For $(d_+,d_-)=(1/2,2)$ the values at $1/4,1/2,3/4$ are respectively $0.3922239,0.6673405,0.8590425$ rounded to seven places. Thus fixed microscopic choices and the respective $v_n$ predict a common CDF without fitting gaps. In general $F(q)/q\to 2-A(1)$ at zero, distinct from the Poisson value two. Equation (1) pertains to levels in the window, so a typical **energy** lying in an unusually long gap does not bias the statistic.

## 2. Marked bulk centers

Initially omit both perturbations and count each bulk configuration $\sigma$ once. Its mark is $\sigma_1$. We prove convergence to independent Poisson processes of intensity $1/4$ for the two marks. In fact it holds jointly for any fixed number of observation centers within bounded physical distance of $E_n$ whose mutual distances in unfolded units diverge.

For fixed $k$ distinct configurations, form the $k$-vector of their energies divided by $\sqrt{v_n}$. Its Gaussian covariance is the normalized Gram matrix of the rows of field and bond signs, with field coordinates weighted by $W$. At all but an $O_k(\exp(-c_k\sqrt n))$ fraction of ordered tuples every off-diagonal covariance is $O(n^{-1/4})$. To see this, sample the rows independently and uniformly. Each overlap is a weighted sum of unbiased signs or pair products of signs of mean zero. Changing one spin affects boundedly many terms by a bounded amount. Bounded differences at threshold $n^{3/4}$ and a union bound suffice, including under a fixed mark pattern by dividing by its probability. The diagonal covariances are one. For good tuples the joint density at scaled coordinates $e+O(n^{-1/2})$ thus equals $\varphi(e)^k(1+o(1))$ uniformly. Each unfolded unit length costs $1/(2^{n+1}\varphi(e))$ in these normalized coordinates. Counting the $2^{(n-1)k}(1+o(1))$ good tuples of specified marks gives the desired products of intensity times interval lengths.

Here is control of all exceptional tuples, including singular ones. For rank $r$ take $r$ independent rows. A nonzero $r$-column minor before row normalization has determinant in modulus at least $\min(1,W)^r$ by integrality after removing the column weights. Cauchy–Binet bounds the maximum density of these $r$ normalized energies by $C_k n^{r/2}$. Thus the joint event costs at most $C_k n^{r/2}2^{-nr}$ for bounded unfolded intervals. For full rank this handles the exceptional fraction.

When $r<k$, at least one of the $2^r$ possible sign columns must be missing from the **field** part of the independent rows. Otherwise any additional row, as a linear combination, would have coefficients $b$ with $|b\cdot u|=1$ for every sign vector $u$. Averaging the square and its products with $u_i u_j$ forces $\sum b_i^2=1$ and $b_i b_j=0$ for $i\ne j$. An exact duplicate is forbidden and a negative row is impossible because global spin reversal preserves the pair coordinates. The independent rows therefore have at most $2^r(2^r-1)^n$ choices. For each such choice their row span intersects the allowed sign rows in at most $2^r$ points by projection to independent columns. The binomial choice of row indices and the remaining completions cost only a constant for fixed $k$. This is exponentially negligible even after the density bound.

These estimates give convergence of all mixed factorial moments for disjoint marked windows, including windows at the different centers. Poisson moments determine the law, and the first moments give local tightness. At $t_n=0$ the boundary term now splits each center by its mark exactly. The point-process mapping is continuous in the vague topology since these translations are fixed and bounded on each mark.

## 3. Transverse motion

The energy change of a single flip depends only on the local neighbor spins and the incident couplings. There are at most $C_R n$ different absolute changes. Each has probability $O(n^{-3})$ of lying below $n^{-3}$ by the Gaussian field term. Except on a set of probability $O(n^{-2})$ all flip denominators are therefore at least $n^{-3}$.

Write $V=t_n\sum X_i$, $B$ for the full boundary term, and $E_\sigma$ for the bulk energies. On single-flip edges put $S_{\sigma\tau}=-V_{\sigma\tau}/(E_\tau-E_\sigma)$, zero elsewhere, tensoring with identity on the boundary. Then $S$ is real skew-symmetric, $[S,H_0]=-V$ and $\|S\|\le n^4 t_n$ by the row bound. In the unitary rotation by $\exp S$, the integral of the commutator with $H_0$ cancels the constant part of the rotated $V$. In detail,
$$
 e^S(H_0+V)e^{-S}-H_0
 =\int_0^1 u\, e^{uS}[S,V]e^{-uS}\,du .
$$
The rotated $B$ differs from $B$ by at most $2\|S\|\|B\|$. The total error is bounded by $2n^4 t_n(nt_n+\|B\|)=o(\delta_n)$ since $2\alpha>1$. By eigenvalue ordering the displacement is uniformly $o(1)$ in unfolded units on this good event. This proves the same local limit for the quantum chains, including the joint statement for several windows.

## 4. Sampling levels and extracting the ratio

At a typical point of the limiting process its companion lies left or right with probability $1/2$ each, at distance $D$, and the other centers remain an independent Poisson process. This follows by conditioning on one extra center in the Poisson sum (equivalently the Poisson insertion formula). An interval of length $t$ is empty of points from the other centers with probability $G(t)$: their two forbidden translated intervals have union length $t+\min(t,D)$. Hence the survival function for the preceding and following gaps at a typical point is
$$
 \Pr(U>l,V>r)=G(l+r)[\Pr(D>l)+\Pr(D>r)]/2 .
$$
There is no mass on $U=q V$ for $q>0$. Only one of the two gaps can be fixed by a companion, and the other centers have continuous locations. Integrate the negative derivative in $l$ holding $r$ fixed and then taking $r=l/q$. The jumps in $l$ contribute $A(1+1/q)/2$. The continuous part contributes
$$
 \frac{q}{2(1+q)}[2-A(1+1/q)-A(1+q)]
$$
by integrating $-G'((1+1/q)l)$ up to $D$ and $qD$. These terms sum to $\Pr(U\le qV)$. Symmetry doubles this probability, giving (1).

For clarity, the empirical statement follows without an ergodicity hypothesis for the finite spectra. Divide the physical window into unfolded unit cells, omitting at most two partial cells. Fix a search range $K$ on each side. In each cell count central points with both neighbors within $K$ satisfying the ratio test. Use also the total count and the count missing a neighbor in range. For the decorated diagonal chain these local statistics have uniformly bounded fourth moments by Section 2. Choose $K$ avoiding the finitely many companion distances. Boundaries, ties and the ratio threshold have probability zero in the limiting process. Their means therefore converge to the corresponding typical-point probabilities times intensity by the local limit and the Poisson insertion formula. This convergence is uniform over the cells by the arbitrary-center statement. For two cells at diverging separation the covariance tends to zero by the two-window limit and uniform integrability. Thus the variance of their spatial average goes to zero: pairs at bounded separation have vanishing proportion, and the supremum covariance at separations beyond $M$ tends to zero as first $n$ then $M$ tend to infinity by the sequential criterion. Partial cells are negligible by the same count bounds. For the perturbed spectra set the statistics to zero on the bad event from Section 3. On its complement the counts are bounded by diagonal counts in enlarged cells, and joint convergence is preserved by the vanishing displacement. This gives the same conclusion in probability without any moment assumption on bad events. Finally $K\to\infty$ removes the missed-neighbor fraction by the survival function, and the total count per cell tends to one.

## Reproduction and scope

Run `python -I -B check.py` with NumPy and SciPy. The script checks small-chain rotations and samples the limiting process against the exact CDF. The sampling is a diagnostic only. The scale-dependent boundary qubit and small transverse couplings matter. This family does not determine the statistics of a conventional many-body localization crossover at fixed transverse hopping.
