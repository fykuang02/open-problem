# PC-91061 · A common third-order invariant and a uniqueness test for optimal thermometers

**Historical study note · 27 December 2026.** Compare [#10147](https://github.com/OpenRSI-Foundation/physics-commons/issues/10147). The third-order invariant overlaps. Section 6 of the cited analysis rules out the divergent reciprocal sum required by the sufficient uniqueness test below. That test therefore does not establish uniqueness. The later analysis studies sign changes near zero. [Later analysis](../../problems/PC-91061/README.md). The original argument follows for reproducibility. This version is archived without a separate solution issue.

Feng-Yuan Kuang · Huazhong University of Science and Technology · OpenAI GPT-6 via Codex

[Checks](check.py) · [Output](check_output.txt) · [Research log](log.md)

---

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091061/). **Partial result.** I get an endpoint invariant for **all** optimal hot laws, an explicit common support bound, and a sufficient uniqueness condition on the contact temperatures. In particular, different laws would require a common infinite set of contact inverse temperatures with **summable reciprocals**. I cannot exclude that case.

I use the endpoint reduction and unbounded-contact theorem in Sections 2–8 of [Zhang and Cui's note](https://github.com/DelicateNorman/thermometer-energy-distribution/blob/5ab2a5989113762aad63663f0f9c2c2162de8292/proof.tex) for [proposal #9406](https://github.com/OpenRSI-Foundation/physics-commons/issues/9406). The new comparison dilates different optimizers *in opposite directions* before mixing. This tests the first boundary layer without needing any uniform slack at interior contacts. The objective here is a dimension constraint, different from the average thermometric objective of [Mok et al.](https://arxiv.org/abs/2010.14200).

## Setup

The hot measures $\mu$ are finite and nonnegative on $[0,\infty)$. They minimize mass $b$ subject to $g(s)=s\int e^{-sx}\,d\mu(x)$ log convex for $s\ge1$ and tending to one. The possible limiting probability laws are $\mu/b$ for these minimizers by the cited reduction. Write
$$
 \ell=\log g,\qquad L_t g=g''-2t g'+t^2g
 =g(\ell''+(\ell'-t)^2).
$$
Log convexity is equivalent to $L_t g\ge0$ for all $t$, so mixtures are feasible. Since $g$ is analytic, decreasing to one and nonconstant, $\ell'<0$. A contact means $\ell''=0$. The endpoint 1 must be a contact, since otherwise $g(cs)$ would be feasible for $c<1$ close to one, represented by $c$ times the pushforward under multiplication by $c$, of smaller total mass. At every contact of a positive mixture all components have a contact and the same slope, by applying the displayed nonnegative tests at the mixture slope. Thus $\tau=\ell'(1)<0$ is common.

## A universal upper edge

The response of an atom at $x$ in the test is
$$
 Q(s,t,x)=s e^{-sx}[(x+t)^2-2(x+t)/s].
$$
For $s(x+t)>2+\sqrt2$ it is strictly positive and strictly decreasing in $x$. Every minimizing measure has support in
$$
 [0,R],\qquad R=2+\sqrt2-\tau\le 1+\sqrt2+\log b.
$$
For the first bound suppose a compact subinterval strictly above $R$ has positive mass. Choose $y$ strictly between $R$ and the left end. For some $\delta>0$ and all $s\ge1,\ t\in[\tau-\delta,\delta]$, the ratio $Q(s,t,x)/Q(s,t,y)$ for $x$ in that subinterval is bounded by a constant $r<1$. This follows on compact sets by strict decrease, and at infinity by exponential separation. Remove a small fraction of the mass on the subinterval and replace it at $y$ times the factor $r$. All tests in this slope range improve weakly. The new log slope stays in the range because $g\ge1$, $g,g'$ are bounded on $[1,\infty)$ and the change in both is uniformly small. The limit at infinity is unchanged. Testing at the new slope proves feasibility, contradicting minimality. For the last bound use the Gibbs tilt $P(dx)=e^{-x}\mu(dx)/g(1)$. Its relative entropy with respect to $\mu/b$ is $\log(b/g(1))-\mathbb E_P x\ge0$. Since $\mathbb E_P x=1-\tau$ and $g(1)\ge1$, the bound follows.

## The third-order datum

For every minimizer the number
$$
 J=g(1)\ell'''(1)=g'''(1)-\tau^3g(1)
$$
is the same. Moreover it has the explicit lower bound
$$
 J\ge b e^{-R}(2+\sqrt2)\sqrt2>0 . \tag{1}
$$
This is a transverse first contact even though the interior contacts are tangencies. In tilted cumulants $J=g(1)(2-\mathbb E_P[(x-\mathbb E_P x)^3])$.

For (1), suppose a minimizer violates it. Choose $0<q<b$ with $q Q(1,\tau,R)>J$. Test the smaller-mass function
$$
 f_\epsilon(s)=g((1-\epsilon)s)+q\epsilon\,s e^{-Rs}.
$$
For $s\ge(1-\epsilon)^{-1}$ the first component passes every slope test, while the atom passes the test at the new slope. Indeed the first component has log slope at least $(1-\epsilon)\tau$, and the new slope differs uniformly by $O(\epsilon)$ because the function stays bounded below and the perturbation and its derivative are uniformly small. Thus $s(R+t)>2$ there. For $1\le s\le(1-\epsilon)^{-1}$ take the test at the new slope, which is $\tau+O(\epsilon)$ throughout this layer. The first component's response is bounded below by
$$
 (1-\epsilon)^2 g((1-\epsilon)s)\ell''((1-\epsilon)s)
 \ge -\epsilon J-O(\epsilon^2)
$$
by Taylor expansion and $J\ge0$ from one-sided nonnegative curvature. The atom adds $\epsilon q Q(1,\tau,R)+O(\epsilon^2)$. This gives feasibility and reduces mass, proving (1).

Now let $g_1,g_2$ be minimizers with $J_1>J_2$, and choose $a$ with $J_2/J_1<a<1$. Consider the half mixture
$$
 f_\epsilon(s)=\tfrac12[g_1((1+a\epsilon)s)+g_2((1-\epsilon)s)] .
$$
It has smaller mass, has limit one at infinity, and passes all tests for $s\ge(1-\epsilon)^{-1}$. For the remaining layer write $s=1+u\epsilon$, with $0\le u\le1/(1-\epsilon)$. Dropping squared slope differences gives the uniform bound
$$
 2 L_t f_\epsilon(s)\ge
 \epsilon[(u+a)J_1+(u-1)J_2]+O(\epsilon^2)
$$
for every $t$. The bracket is bounded below by a positive constant, again contradicting optimality. This proves invariance.

## A common contact sequence and a uniqueness alternative

Take a countable weakly dense family of optimizers and mix with strictly positive weights summing to one. Such a family exists by separability of measures of bounded mass on the common compact support. The mixture remains optimal. Each component satisfies $1\le g(s)\le b$ for $s\ge1$, so the limit condition passes by dominated convergence, and the linear tests pass by summation. By the unbounded-contact result of the proposal the mixture has infinitely many contacts $1=s_1<s_2<\cdots\to\infty$. Every optimizer has these contacts with the same respective slopes, by the mixture observation and continuity of the transform derivatives at fixed $s$. Conversely every contact with this property passes to the mixture.

For any two minimizers set $L_i(z)=\int e^{-zx}\,d\mu_i(x)$ and $W=L_1'L_2-L_1 L_2'$. This function is bounded by $2Rb^2$ in the right half-plane. It has zeros of order at least two at 1 and three at each $s_j>1$. Indeed $W/(L_1 L_2)$ is the difference of log slopes on the positive real axis. Their derivatives vanish at contacts, and the derivatives of the two log curvatures vanish at interior contacts by nonnegativity. Consequently for every $s>0$,
$$
 |W(s)|\le 2Rb^2\left|\frac{s-1}{s+1}\right|^2
 \prod_{j\ge2}\left|\frac{s-s_j}{s+s_j}\right|^3 .
$$
To see this for a finite product, map the half-plane to the unit disk, divide by the corresponding disk factors and apply the maximum principle on radii increasing to one. The finite product has boundary modulus one. Then take the decreasing limit of bounds. If $\sum_j1/s_j$ diverges this forces $W\equiv0$, hence proportional transforms, equal by the normalization at infinity. Uniqueness of Laplace transforms gives a single hot law. Even a finite list provides a discrepancy bound. For $s\ge1$ multiply the right side by $s^2$ to bound the slope difference since $L_i(s)\ge1/s$.

Finally, distinct laws cannot coincide on any neighborhood of zero. Otherwise their nonzero signed difference is supported away from zero. The proposal gives discrete support away from zero with just one possible accumulation point at zero, so there is a first nonzero atom. Its exponential dominates both the difference transform and its derivative. Since $(\log L_2)'\to0$, the derivative of the ratio cannot vanish at large common contacts. The summable-contact case with discrepancies on arbitrarily small scales is left open.

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).
