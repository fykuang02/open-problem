# The two lowest pairs of half-chain angular momenta

This is a conditional obstruction for the three-readout question. Assume (13) of [the projection calculation](ratio.md) at $\alpha=2/3$ and suppose the ratio prediction holds at every fixed ratio. Write $X$ for the limiting displacement in (13), $m=\mathbb E|X|$, and put
$$
      \rho=\frac{(\mathbb E\sqrt{|X|})^2}{m},\qquad
      \Pi=\Pi_{10}+\Pi_{01}.
$$
The projection $\Pi$ keeps just the two pairs of left and right angular momenta in which one half is a rotation scalar and the other is a vector. It acts on the **operator** representation. A scalar on one half can have nontrivial support on that half. This is different from asking that a whole operator be confined to one side.

We prove that if $\rho\ge0.844$, then
$$
 \liminf_{T\to\infty}\frac1{24}\int_0^{24}
        \frac{\|\Pi O_{Te^u}\|_2^2}{V(Te^u)}\,du > 0.003 .         \tag{M1}
$$
Here $O_t=(D_t-D_{-t})/2$ is the time-odd component of the magnetization change. In particular this contribution cannot vanish after rescaling. Here $O_t$ is orthogonal to every single-site spin density by (5) and spin symmetry. The inequality locates needed information beyond the two-point spin sector.

For a complementary quantitative test, put
$$
     Y_{T,L}=\frac{1}{\sqrt L}\int_0^L
                    \frac{O_{Te^u}}{\sqrt{V(Te^u)}}\,du .
$$
Then under the same hypotheses
$$
   \liminf_{L\to\infty}\liminf_{T\to\infty}
       \frac{\|\Pi Y_{T,L}\|_2^2}{\|Y_{T,L}\|_2^2}>0.109 .         \tag{M2}
$$
The order of limits matters. This second number concerns a coherent time integral, not a fraction at every time.

## 1. The operator inequality

Use a real integrable compactly supported weight $w(u)$ and put $Y(w)=\int w(u)O_{Te^u}/\sqrt{V(Te^u)}\,du$. Define $Y_E(w),Y_H(w)$ similarly using $E_t=(D_t+D_{-t})/2$ and $H_t$ from (5). With $z=u-v$ and $x=e^{-|z|}$ define even kernels
$$
 \begin{aligned}
 C(z)&=\frac{1+x^\alpha-(1+x)^\alpha}{2 x^{\alpha/2}},\\
 B(z)&=\frac{(1+x)^\alpha-(1-x)^\alpha}{4 x^{\alpha/2}},\\
 H(z)&=\frac{\mathbb E\min(|X|,x^\alpha|X'|)}{2m x^{\alpha/2}},
 \end{aligned}                                                     \tag{M3}
$$
where $X'$ is an independent copy. Denote the quadratic integral of a kernel $K$ by $K[w]=\iint w(u)w(v)K(u-v)\,du\,dv$.

For the unprojected vectors the limiting backward-forward kernel is $C$, by stationarity and regular variation of $V$. The kernel on the odd parts is $B$ since
$$
     \langle O_t,O_s\rangle=[V(t+s)-V(|t-s|)]/4.
$$
The density kernel is $H$ by (5), (14) and the sign-averaging identity in Section 6 of the projection calculation. By (10) the limiting backward-forward kernel **after** projection by $P$ is still $C$ for distinct times. All pairings normalized by the two standard deviations are bounded in modulus by one. The diagonal has zero product Lebesgue measure, so dominated convergence gives
$$
  \|Y(w)\|^2\to B[w],\quad
  \|Y_H(w)\|^2\to H[w],\quad
  \|P Y_E(w)\|^2-\|P Y(w)\|^2\to C[w].
$$
The split in the last formula uses complex conjugation. Since the single-site density subspace is retained by $P$, the first norm squared in the difference dominates $\|Y_H(w)\|^2$. Formula (8) applies to every such real superposition of total spin-one vectors. Outside $\Pi$ the largest surviving fraction is $c_1=2/5$. It follows that
$$
 \frac35\liminf_{T\to\infty}\|\Pi Y(w)\|_2^2
     \ge F[w],\qquad F=H-C-\tfrac25 B.                             \tag{M4}
$$
In particular the pointwise size of $H(0)$ is not the only relevant test. Correlations across many ratios contribute.

## 2. Evaluating the logarithmic time integrals

All three kernels are integrable. The bound on $H$ is $x^{\alpha/2}/2$. The formulas for $C,B$ give exponential decay directly. For $S(y)=\Pr(|X|>y)$ let $h(v)=e^{v/2}S(e^v)$. Then
$$
 H(z)=\frac1{2m}\int_{\mathbb R} h(v)h(v+\alpha z)\,dv,\qquad
        \int_{\mathbb R} H(z)\,dz=\frac{2\rho}{\alpha}=3\rho,
$$
since $\int h=2\mathbb E\sqrt{|X|}$. The first identity follows by the survival integral of the minimum.

The remaining constants satisfy
$$
        \int B<1.0277,\qquad \int(C+\tfrac25 B)<2.4645 .           \tag{M5}
$$
Indeed with $a_n=\binom\alpha n$,
$$
     \int C=2/\alpha-\sum_{n\ge1}\frac{a_n}{n-\alpha/2},\qquad
     \int B=\sum_{n\ge1,\ n\ {\rm odd}}\frac{a_n}{n-\alpha/2}.
$$
Use (M3) and integrate on $0<x<1$. The series converge absolutely there after integration. To check the bounds, stop at $N=32$. The first formula is bounded above by that even partial sum by alternating signs. The second has omitted tail at most $|a_N|(N-\alpha)/[\alpha(N+1-\alpha/2)]$, since $\sum_{n>N}|a_n|=|a_N|(N-\alpha)/\alpha$ by the binomial recurrence and $(1-1)^\alpha=0$. These rational inequalities are checked by [the script](check_scalar.py).

Thus $\int F>0.0675$ when $\rho\ge0.844$. The rectangular weight of (M2) has autocorrelation $(1-|z|/L)_+$, converging boundedly to one. Equations (M4)–(M5) imply (M2), since $0.0675/(0.6\cdot1.0277)>0.109$.

For (M1) take $w(u)=\sqrt{2/L}\sin(\pi u/L)$ on $[0,L]$ and zero outside. Its autocorrelation $J(z)$ satisfies $0\le1-J(z)\le\pi^2 z^2/(2L^2)$ by the squared norm of the translation difference and the $L^2$ norm of its weak derivative. From $H(z)\le x^{\alpha/2}/2$ and concavity,
$$
       F(z)\le (1/2-1/5)\alpha x^{1-\alpha/2}
                    =\tfrac15 e^{-2|z|/3}.
$$
Here $(1+x)^\alpha-1\le\alpha x$ and $(1+x)^\alpha-(1-x)^\alpha\ge2\alpha x$, the latter by convexity of the derivative on the symmetric interval about one. Hence $\int z^2 F_+(z)\,dz\le 27/10$. It follows that
$$
      F[w]\ge\int F-\frac{27\pi^2}{20L^2}.
$$
By Cauchy–Schwarz and $\|w\|_2=1$, $\|\Pi Y(w)\|_2^2$ is bounded by the unweighted integral in (M1) before its division by $L$. Substituting $L=24$ gives (M1).

## 3. A finite test of the shape hypothesis

The threshold concerns a shape statistic independent of the horizontal scale. To compare with the numerical stationary scaling function, take the convention of [Prähofer and Spohn](https://arxiv.org/pdf/cond-mat/0212519#page=16) in which $g''=4f$ and $g(y)-2|y|\to0$. For a symmetric probability density $f$ of finite first moment this means $g(y)=2\mathbb E\max(|X|,y)$ at $y\ge0$. The integration constants are fixed by evenness and the asymptotic. In particular $m=g(0)/2$. With $x_i=i^2/64$, $i=1,\ldots,16$, let $b_i=8/(2i-1)$ and $b_{17}=0$. Then
$$
  \mathbb E\sqrt{|X|}\ \ge\
       \sum_{i=1}^{16}(b_i-b_{i+1})(m+x_i-g(x_i)/2).
$$
This is the chordal lower approximation to the square root, extended constantly past four. Each contribution integrates $\min(|X|,x_i)$. There is no uncontrolled differentiation, interpolation error with unknown sign or tail subtraction.

Using the [mirrored numerical table](https://github.com/patperry/kpztable/blob/95d557de2363d03128ca6675412eea2ea1e9c807/table/gy.txt), even if each of the seventeen entries for $g$ has absolute error up to $10^{-6}$, the lower bound after squaring and dividing by $m$ exceeds $0.844$. The [reproduction code](check_scalar.py) uses exact rationals with a supplied table and displays the conservative result in [its output](check_scalar_output.txt). The table itself is external. This calculation is conditional on the stated tolerance. It is a numerical comparison, without a validated error enclosure for the underlying Painlevé problem or a proof that the XXX chain has this profile.

## 4. A measurement of the required component

A variant with an extra rotation can test the obstruction using only variances. This is a separate diagnostic protocol. It does not change the definition of the original question. Measure the **right** half instead. At the middle readout also apply a common Haar-random spin rotation to the entire **left** half, forgetting which rotation was drawn. It commutes with the measurement. Denote by $W_{\rm H}(t,s)$ the full transfer variance with this insertion and with signed interval durations, where a negative duration is implemented by reversing the Hamiltonian. In finite volume the extra average projects onto left angular momentum zero. For a total vector with magnetic number zero this leaves only $(j,k)=(0,1)$, and that component already has right magnetic number zero. The right change is the negative of the left change by conservation. Thus the proof of (3) gives
$$
 W_{\rm H}(t,s)=V(t)+V(s)-
           2\langle\Pi_{01}D_{-t},\Pi_{01}D_s\rangle .
$$
The half rotations act consistently on local operators, so this identity holds after the volume limit. Both rank projections preserve the even-odd split, and spatial reflection about the cut exchanges $\Pi_{01}$ with $\Pi_{10}$ while negating the change. Consequently
$$
  W_{\rm H}(t,s)-W_{\rm H}(t,-s)=2\langle\Pi O_t,\Pi O_s\rangle .
$$
The equal-duration version tests (M1) directly. The same family with unequal durations and the double integration of (M2) tests the stronger filtered fraction.

## 5. Scalar returns at other cuts

There is also a spatial restriction on the vector in (M2). Write $\Pi_0^{\rm left}(x)$ for the projection onto the scalar representation of conjugations by the common spin rotation of sites through $x$. For any fixed $b>0$, put $N_T=\lfloor b V(T)\rfloor$. Under the hypotheses for (M2),
$$
 \liminf_{L\to\infty}\liminf_{T\to\infty}
  \min_{|x|\le N_T}\frac{\|\Pi_0^{\rm left}(x)Y_{T,L}\|_2^2}
                              {\|Y_{T,L}\|_2^2}>0.0545 .           \tag{M6}
$$
Indeed the scalar fraction on the left at zero is half the fraction in (M2) by reflection. A translation by $x$ changes $O_t$ by half the difference between two evolutions at $\pm t$ of the spin of an interval of length $|x|$, up to sign. Its norm cost is at most $\sqrt{\chi|x|}$. For $|x|\le N_T$ the resulting norm cost for $Y_{T,L}$ has limsup at most
$$
       \frac{\sqrt{b\chi}}{\sqrt L}\int_0^L e^{-\alpha u/2}\,du
             \le \frac{2\sqrt{b\chi}}{\alpha\sqrt L}
$$
by regular variation on a fixed compact interval. This last use of uniformity follows also from (K3)–(K4) in the [time kernel argument](kernel.md) with its own equation numbering, by the equicontinuity there. The denominator in (M6) is bounded away from zero in the stated order of limits by the calculation for (M2).

The scalar projections for different left prefixes commute. For nested prefixes the smaller scalar projection commutes with the larger rotation by Haar invariance and factorization on the difference interval. Thus the normalized vector gives a joint distribution of scalar indicators through all these cuts. By (M6) the expected fraction of such cuts with left rank zero eventually exceeds $0.0545$ in the indicated order. Since the fraction lies in $[0,1]$, there is probability at least $0.02$ of a fraction at least $0.03$. Two scalar prefixes imply a scalar on the interval between them, by composing the two rotations. This concerns angular momenta, without a bound on the number of sites in a word.
