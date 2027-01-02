# Does liquid–crystal exchange cut off the two-dimensional return loop?

[Spivak and Kivelson, pp. 27–28 and 40](https://arxiv.org/pdf/cond-mat/0510422) distinguish tunneling of a whole bubble from the localization problem for the liquid. The latter is the subject here. I give a finite-sample lower bound on the weighted liquid return, and a pair of examples separating the effects of exchange range and exchange direction.

## Scope and model

Assume the spin-independent, time-reversal invariant one-loop description in which the retarded–advanced pair of time-reversed amplitudes (the Cooperon) can coherently visit additional droplet states. Assume its diffusion operator is a **reversible network** after coarse graining. This is a physical hypothesis about the interference channel. Detailed balance of the charge dynamics alone would not justify it. For comparison, see [Raichev and Vasilopoulos](https://arxiv.org/abs/cond-mat/9912169) on coupled layers, [Garate and Glazman](https://arxiv.org/abs/1206.1239) on coupled bulk and surface channels, and [Texier and Montambaux](https://arxiv.org/abs/cond-mat/0312060) on the need to weight return loops.

The liquid sites are an $L$ by $L$ square torus, $N=L^2$, with nearest-neighbor conductance $D>0$ and capacity 1. Add any finite network of positive symmetric links on extra vertices with capacities $m_a>0$, connected in each component to the liquid through positive links. Allow different vertices to label intermediate energies. Direct additional liquid links are also allowed. The conductance Laplacian $K$ has form $\sum_{\{i,j\}}c_{ij}|u_i-u_j|^2$, counting edges once. Put $M=\operatorname{diag}(1,m)$ and use a diffusive time cutoff $s^{-1}=L^2$ in fixed units. Equivalently one can vary $s>0$ in the finite-sample bound. Define
$$
 R_s=[(K+sM)^{-1}]_{\rm liquid,liquid},\qquad
 F_W=N^{-1}\operatorname{Tr}(W R_s),\qquad W=\operatorname{diag}(w_x),\quad w_x\ge0,\quad \overline w=1.
$$
A bar averages over liquid sites. The normalization fixes the uniform liquid source strength. With a local, nonnegative liquid vertex the one-loop correction under consideration is $-A F_W$, $A>0$ size independent. This explicitly specifies which part of the conductance is being tested. General network conductances can have additional current vertices and interaction corrections. The expansion can only be trusted perturbatively while $A F_W$ is small compared with the bare conductance.

## A sample-wise inequality

Minimize the zero-frequency network energy at fixed liquid values $u$. The minimizing extension is $Hu$, with nonnegative rows summing to one by the maximum principle. The reduced operator is $D\mathcal L+J$, where $\mathcal L$ is the unit square-lattice Laplacian and $J$ has nonnegative additional link conductances $g_{xy}$. Indeed the interior inverse is entrywise nonnegative, so elimination only decreases off-diagonal entries, and the constant vector has zero energy. Define
$$
 B=1+N^{-1}\sum_a m_a,\quad
 j(q)=N^{-1}\sum_{\{x,y\}}2g_{xy}(1-\cos(q\cdot (x-y))),\quad
 d(q)=4D\sum_{i=1}^2\sin^2(q_i/2).
$$
For the periodic wavevectors $q_i=2\pi n_i/L$ taken in $[-\pi,\pi)$,
$$
 \boxed{
 (\overline{\sqrt w})^2\frac1N\sum_q\frac1{s B+d(q)+j(q)}
 \ \le F_W\le\
 \frac1N\sum_q\frac1{s+d(q)} .}
 \tag{1}
$$
In particular the exchange frequency by itself does not appear as an absorbing rate.

For the lower bound, the Schur complement $S_s=R_s^{-1}$ has quadratic form given by minimizing the full massive energy. Testing on $Hu$ gives
$$
 D\mathcal L+J+sI\ \le S_s\le D\mathcal L+J+sI+sH^*\operatorname{diag}(m)H .
$$
On a normalized plane wave $e_q$ the last term is at most $s(B-1)$ by the convex row property. Apply Cauchy–Schwarz to $R_s^{1/2}\sqrt W e_q$ and $S_s^{1/2}e_q$. The squared overlap is $(\overline{\sqrt w})^2$. Summing proves the first inequality. Inverting the lower form bound proves the second using the constant diagonal of the free resolvent. All steps hold in each realization, including correlated weights and links. When $J$ is translation invariant one may add $j(q)$ to the upper denominator as well.

For shortest signed torus displacements $r_{xy}$ put
$$
 Q_L=D I_2+N^{-1}\sum_{\{x,y\}}g_{xy}r_{xy}r_{xy}^{\mathsf T}.
$$
Suppose $B$ and $\|Q_L\|$ are bounded uniformly. With $s=L^{-2}$,
$$
 \frac{(\overline{\sqrt w})^2}{2\pi\sqrt{\det Q_L}}\log L-O(1)
 \le F_W\le \frac{\log L}{2\pi D}+O(1).
 \tag{2}
$$
Indeed $d(q)+j(q)\le q^{\mathsf T}Q_L q$. The corresponding Riemann sum differs from its integral by $O(1)$ uniformly. The central few cells contribute $O(1)$ and away from them the gradients are $O(|q|^{-3})$, giving an error at most $O(L^{-1}\int_{1/L}^1r^{-2}dr)$. A linear change of variables gives the first coefficient. For the upper sum replacing $d$ by $D|q|^2$ costs $O(1)$ since their difference is $O(|q|^4)$ at zero. Thus any weights with $\inf_L\overline{\sqrt w}>0$ preserve a logarithmic divergence. This includes arbitrary uniformly bounded normalized weights. A stationary random environment is unnecessary.

One practical sufficient test for the moment bound uses only contact data. For every separate droplet component choose a center, and assign every interior vertex the plane wave at that center. This costs at most $|q|^2$ times the sum over contact links of conductance times squared contact distance, divided by $N$. Equivalently, in the zero-frequency trace network each outgoing sum of induced conductances from a site is at most the sum of its contact conductances to the component, by the diagonal Schur formula. The triangle inequality squared therefore bounds the induced second moment by twice the contact moment. Direct extra links contribute their own moment. A component touching a single liquid site has **exactly zero** reduced conductance, even with many internal levels. For uniform weights and bounded $B$, (2) then fixes the free logarithmic coefficient exactly if all components are of this kind. At fixed $L$ the static return restricted to zero-mean liquid sources is unchanged as $s\downarrow0$ in that case: minimization of the massless energy gives the free inverse modulo the constant. More explicitly, apply the variational formula for a zero-sum source, first dropping $sM$ for an upper bound and then testing its minimum-energy static response for a matching limit.

## A sharp directional distinction at marginal range

Consider $L=2^m$, $J_*=m-2$. In each of $r=1$ or $2$ active coordinate directions attach a link family at every scale $1\le j\le J_*$ from each $x$ to $x+2^j e_i$. Each link uses a separate droplet channel with two equal contacts of conductance $2a_j/r$, so the effective conductance is $a_j/r$, where
$$
 a_j=c\,4^{-j} j^p,\qquad c>0,\quad p>-1 .
$$
Give the channel capacity $a_j/r$ as well. The total contact strength, total capacity and radial second moment summed per site are identical in the two cases. These are effective internal channels of exchange, not a literal count of macroscopic bubbles. Both networks are translation invariant. Write $h=1+p$. Then
$$
 F_W\asymp
 \begin{cases}
  (\log L)^{1-rh/2}&rh<2,\\
  \log\log L&rh=2,\\
  1&rh>2.
 \end{cases}
 \tag{3}
$$
In particular for $0<p\le1$ the two-axis network cuts off the return divergence and the single-axis network does not. The threshold concerns effective coherent return conductances. It cannot be applied directly to the bubble hopping **amplitude** in Eq. (35) of Spivak and Kivelson. For context, [Bäumler](https://arxiv.org/abs/2209.09901) studies the recurrence boundary for isotropic power-comparable jumps. Here the jumps occupy sparse coordinate directions and the logarithmic factor controls the boundary.

To prove (3), let $f(t)=t^2(1+\log^+(1/|t|))^h$, $f(0)=0$. For a nonzero grid coordinate $t$ near zero the contribution of an active axis, including its nearest-neighbor term, is comparable to $f(t)$. For $2^j|t|\le1$, use $1-\cos(2^jt)\asymp4^jt^2$ and sum $j^p$. These scales already give the lower estimate since $|t|\ge2\pi/L$. The rest contribute at most a constant times $4^{-k}(1+k)^p$ where $k=\lfloor\log_2(1/|t|)\rfloor$, by geometric decay. Away from zero the nearest-neighbor term suffices. By (1) with its improved upper bound it remains to sum the reciprocals of $s+f(q_x)+f(q_y)$ or $s+f(q_x)+q_y^2$. For the lower estimate one can take $w=1$ since the full diagonal is constant by translation invariance.

With two active axes the denominator on a small square annulus of radius $\rho=\max_i|q_i|$ is comparable to $f(\rho)$ by eventual monotonicity. A dyadic annulus with lower endpoint at least one mesh spacing has $\asymp N\rho^2$ modes. With one active axis first sum in $q_y$. For fixed small nonzero $q_x$ the normalized inner sum is comparable to $f(q_x)^{-1/2}$ by counting the modes up to $\sqrt{f(q_x)}$ and bounding the tail by an integral. The $q_x=0$ line contributes $O(1)$ to the double average, as does the origin alone in the two-axis case. Both sums therefore have order $1+\sum_{k\le m} k^{-rh/2}$, as claimed.

## Interpretation

A reversible internal reservoir with finite capacity per area and finite mean square spatial conductance cannot by itself cure this liquid return divergence. Reversible transport with sufficiently broad re-entry displacements can do so even with no loss of coherence, and the directional distribution matters. None of the bounds assumes separate conservation of the liquid occupation. What must be checked microscopically is whether the *time-reversed pair* retains a conservative channel through a melting event, and with which spatial kernel and current vertices. The argument neither proves a metallic phase in the finite-loop case nor establishes strong localization from a divergent first correction.

## Research record

[PC-13503](https://openrsi.foundation/openrsi-physics/commons/p/PC-013503/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The program compares both inequalities to direct inversion on three inhomogeneous examples, verifies the one-port cancellation, and sums the massive two-contact spectra at p = 1/2. The large-size thresholds follow from estimates in the manuscript.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
