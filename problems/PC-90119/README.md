# Reduction of the weak pulse to two compressed matrices under spectral isolation

**PC-90119 · conditional partial result.** Write $H=H(23/40)$ and $V=\sum_j S^z_j S^z_{j+2}$. Use precisely the card's zero-magnetization projector $P$, with its whole boundary eigenspace. Put $Q=1-P$ within the sector and define
$$
 X(t)=e^{itH}Ve^{-itH}/\sqrt N,\quad K=\int_0^1 X(t)\,dt,\quad
 M=PKP,\qquad C=PKQKP\ge0
$$
as compressed matrices where appropriate. Let $G$ be the survival Gram matrix, so $r(\psi)=\langle\psi,G\psi\rangle$.

Use any decomposition into simultaneous reducing sectors of $H,V$ (possibly just one). Assume that in each sector meeting $P$ and $Q$ the $P$ energies have width at most $\delta/2$, and the gap from their maximum to the first $Q$ energy is at least $\delta$, where $0<\delta\le1$ can depend on $N$. Sectors contained in $P$ are trivial. For example, translations and global spin reversal commute with both operators on the zero-magnetization subspace.

**Result.** Solve on $\mathrm{ran}\,P$
$$
 D'(s)=(-iM-sC)D(s),\qquad D(0)=I,\quad 0\le s\le1 .
$$
With $L_\delta=1+|\log\delta|$, an $N$- and $\delta$-independent constant $c_0$ gives
$$
 \|G-D(1)^*D(1)\|\le c_0 N^{-1/2}\delta^{-2}L_\delta^2 .           \tag{1}
$$
There is no bound required on $\|M\|$ or on rank. Thus if the right side tends to zero and $\|C-\sigma^2 I\|\to0$ for a fixed $0<\sigma^2<\infty$, the answer is yes with $c=e^{-\sigma^2}$. This follows by variation of constants between contractions, at cost $\|C-\sigma^2I\|/2$ in amplitude. If $M,C$ commute, the survival matrix is within (1) of $e^{-C}$, so in this case the covariance test is also necessary for a common interior limit. Without commutation (1) still gives a two-matrix test. For a nondegenerate symmetry line at energy $E_a$ its covariance is exactly
$$
 N^{-1}\sum_{b\in Q}|V_{ba}|^2\,\operatorname{sinc}^2((E_b-E_a)/2),
 \qquad\operatorname{sinc}x=\sin(x)/x.
$$

The [earlier result #1746, §§2–4](https://github.com/DelicateNorman/pc-90119/blob/02ee47c2a36e7d2850cf6bc7e3f852c7e5974a9c/proof.pdf) proves a uniform static reduction and gives an all-orders compressed-moment condition. We use its static reduction, **not** its moment hypothesis. Our extra spectral assumption permits proving a two-matrix approximation by a lowering operator and a contractive differential equation. This is a trade in hypotheses. Neither the isolation scale nor convergence of the covariances has been established here for the specified sequence.

## 1. Locality estimates with the filter cost

All commutator bounds can be taken in the full spin algebra before restriction. We give the details because using the global norm of $K$ in place of a local estimate would spoil the conclusion.

Call an operator of scale $a$ a sum $N^{-a}\sum_{j,r}T_{jr}$, supported termwise in radius $r$ about $j$, with $\sup_j\|T_{jr}\|\le t_r$ and size at order $m$ given by $S_m=\sum_r(1+r)^m t_r$. Intervals may saturate the ring. The operator norm is at most $N^{1-a}S_0$. A commutator of sums of scales $a,b$ has scale $a+b$. At radii $r,s$ there are at most $2(r+s)+1$ choices of the second center per first center, with output radius at most $2(r+s)+1$. Hence
$$
 S_m([A,B])\le c_m(S_{m+1}(A)S_0(B)+S_0(A)S_{m+1}(B)).           \tag{2}
$$
Sizes here are upper bounds for the constructed expansions, with the scale factored out.

We use the finite-range Lieb–Robinson estimate as in [Nachtergaele and Sims](https://arxiv.org/abs/math-ph/0506030), and the locality mechanism of [Bachmann et al.](https://arxiv.org/abs/1102.0842). Explicitly, time evolution of a radius-$r$ term can be truncated to radius $r+\lceil v|t|\rceil+l$ with error $c e^{-\mu l}$ times its norm. Indeed average over on-site unitaries outside that interval and telescope. In the pair-sum Lieb–Robinson bound the exponential summed over the initial interval and the outside is bounded by two geometric tails starting at its endpoints, uniformly in $r$ in one dimension. Choose $v$ to absorb the time exponential. Taking differences of the truncations gives
$$
 S_m(\tau_t A)\le c_m(S_m(A)+(1+|t|)^m S_0(A)).
$$
Periodicity only shortens the tails. In particular $K$ has scale $1/2$ and bounded sizes at every fixed order.

Fix a smooth real step $f(x)$ equal to zero for $x\ge-1/2$ and one for $x\le-1$. Let $\mathcal F$ multiply matrix elements in the energy basis by $f((E_a-E_b)/\delta)$. It preserves every reducing decomposition used above. We need
$$
 S_m(\mathcal F A)\le c_m L_\delta
       [S_{m+1}(A)+\delta^{-m} S_0(A)].                          \tag{3}
$$
Here is a direct justification. Fourier inversion of the compactly supported derivative of the step expresses the filter as a constant multiple of $A$ and a principal-value integral with kernel proportional to $\widehat{f'}(\delta t)/t$ against $\tau_t A$ (either matching Fourier sign convention). For $|t|\le1$ subtract $A$ and integrate the constant part in principal value. Its coefficient is uniformly bounded by smoothness near zero. The difference is the integral of $i\tau_u[H,A]$ from 0 to $t$, of size $O_m(|t| S_{m+1}(A))$ by (2) and finite range. For $|t|>1$ integrate the evolution estimate against $c_k(1+\delta|t|)^{-k}/|t|$ with $k>m+1$. This proves (3) without any extensive bandwidth factor. The constant term in Fourier inversion accounts for the possible delta mass at time zero.

## 2. Lowering and concentration

Write $Y=\mathcal F K$. In every nontrivial sector the hypothesis implies
$$
 YP=0,\qquad PY=PKQ .
$$
All subsequent identities involving $P$ apply on these sectors. The computed norm bounds use full operators. For any scale-one average $A$ preserving the magnetization sector and the chosen joint reducing decomposition (as both $T$ and $B$ below do), the same construction $Z=\mathcal F A$ gives
$$
 \|PAQ\|^2=\|PZZ^*P\|=\|P[Z,Z^*]P\|
 \le cN^{-1}S_1(Z)S_0(Z).                                      \tag{4}
$$
The analogous bound for $QAP$ follows by adjunction. This is why no summation over the low-energy rank is necessary.

Set $T=[Y,K]$. It has scale one. From (2)–(3),
$$
 S_m(Y)\le c_m L_\delta\delta^{-m},\qquad
 S_m(T)\le c_m L_\delta\delta^{-m-1}.
$$
Thus $S_m(\mathcal F T)\le c_m L_\delta^2\delta^{-m-2}$ by the crude bound (3). To obtain the stated rate we sharpen the small-time part for $T$. Since $[H,Y]=\mathcal F[H,K]$, the same sizes as for $Y$ hold for $[H,Y]$ at scale $1/2$. The Jacobi identity then gives $S_m([H,T])\le c_m L_\delta\delta^{-m-1}$. In the proof of (3) use this estimate directly in the subtracted integral. Consequently
$$
 S_m(\mathcal F T)\le c_m L_\delta^2\delta^{-m-1},\quad
 \|PTQ\|\le cN^{-1/2}L_\delta^2\delta^{-3/2},\quad
 \|[T,K]\|\le c N^{-1/2}L_\delta\delta^{-2}.                     \tag{5}
$$
The last two bounds use (4) and (2). Also $PTP=C$ exactly.

## 3. Compression of the unitary

For $A(s)=Pe^{-isK}P$,
$$
 A'=-iM A-iP[Y,e^{-isK}]P .
$$
In the commutator integral replace $e^{-iuK}T$ by $Te^{-iuK}$. The error after integration is at most $s^2\|[T,K]\|/2$. Thus
$$
 \|A'+iMA+sCA\|
 \le s\|PTQ\|+s^2\|[T,K]\|/2.
$$
The homogeneous propagator contracts since $C\ge0$. Integrating this residual proves the desired order for $\|A(1)-D(1)\|$, even when the phase generator is large.

It remains to relate the static compression to the actual pulse. In the interaction picture, the [static reduction of #1746](https://github.com/OpenRSI-Foundation/physics-commons/issues/1746) approximates the propagator by $\exp(-iK+B)$ to $O(N^{-1/2})$, with
$$
 B=-\tfrac12\int_0^1dt\int_0^t du\,[X(t),X(u)].
$$
Equivalently the estimate on compressed Grams in that work suffices. The free evolution preserves $P$. Here $B$ is anti-Hermitian of scale one with bounded sizes and $\|[B,K]\|=O(N^{-1/2})$ by (2). Splitting into $e^B e^{-iK}$ costs at most half this commutator norm by the unitary product formula. By (3)–(4) the off-diagonal block $PBQ$ has norm $O(N^{-1/2}L_\delta\delta^{-1/2})$. Dropping the two off-diagonal blocks inside $e^B$ costs at most that order by Duhamel. What remains on the left of $A(1)$ is unitary on $P$, so disappears in the Gram matrix. Passing from contractive amplitudes to Grams costs at most a factor two. This proves (1). On sectors contained in $P$, $C=0$ and both Grams equal the identity.

Run `python -I -B check.py` with NumPy and SciPy. The test uses the full zero-magnetization space at small sizes, checks the exact time-integrated covariance, and exercises the noncommuting matrix ODE separately. It does not extrapolate isolation or survival.
