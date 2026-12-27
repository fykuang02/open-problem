# PC-91061 · Cancellation at low energies and crossings at every integration order

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091061/). **Partial result.** If there are two different optimal limiting energy distributions, their cumulative distribution functions must cross in both directions arbitrarily close to zero. The same holds after any positive number of further integrations, including fractional orders. I prove a stronger cancellation statement for continuous tests on shrinking scales. I do not prove uniqueness.

I use the limiting characterization in Sections 2–8 of [Zhang and Cui's analysis](https://github.com/DelicateNorman/thermometer-energy-distribution/blob/5ab2a5989113762aad63663f0f9c2c2162de8292/proof.tex) for [proposal #9406](https://github.com/OpenRSI-Foundation/physics-commons/issues/9406). A key input for the crossing theorem is the common dual certificate and scaling law in Sections 2–4 of [Soga's proof](https://github.com/gawakkyu0603-bit/physics/blob/a7160f2e1a41cf44d7300305f1c13fa623fc3cd5/OpenRSI-Physics/physics-commons-pc91061/solution.md) for [#10147](https://github.com/OpenRSI-Foundation/physics-commons/issues/10147). I state exactly what I use below. Both the input and this extension await review. In particular, Soga already has the common third-order endpoint value and shows that the reciprocal contact sum always converges. The last sections below give a separate elementary argument for that endpoint value with explicit inequalities. For a different, average thermometric objective see [Mok et al.](https://arxiv.org/abs/2010.14200).

## 1. The statement

By the cited reduction, possible limits are $\mu/b$ where $\mu$ minimizes the mass $b$ of a nonnegative finite measure on $[0,\infty)$ subject to
$$
 Z(s)=\int e^{-sx}\,d\mu(x),\qquad
 g(s)=s Z(s),\qquad \ell=\log g,\quad \ell''(s)\ge0\quad(s\ge1),\quad g(\infty)=1 .
$$
The zero energy edge $x=0$ is on the scale of energy divided by the hottest temperature. Let $\Delta=\mu_1-\mu_2\ne0$ for two such minimizers. Define the signed measure $\Theta_0=\Delta$, and for real $\alpha>0$ define the locally integrable primitive
$$
 d\Theta_\alpha(x)=F_\alpha(x)\,dx,\qquad
 F_\alpha(x)=\int_{[0,x)}\frac{(x-t)^{\alpha-1}}{\Gamma(\alpha)}\,d\Delta(t).
$$
In particular $F_1$ is the cumulative mass difference almost everywhere. Set $M_k(S)=\int e^{-Sx}\,d|\Theta_k|(x)$. My conclusions are the following.

1. For every **nonnegative integer** $k$ and every $\phi\in C_c([0,\infty))$,
$$
 \lim_{S\to\infty}\frac{\int\phi(Sx)\,d\Theta_k(x)}{M_k(S)}=0. \tag{1}
$$
The denominator uses the variation of the difference itself. The statement makes no assumption on how fast the two laws approach one another.
2. For **every real** $\alpha\ge0$, both Jordan parts of $\Theta_\alpha$ have positive mass in every interval $(0,d)$, $d>0$. Thus eventual dominance at even one order rules out distinct laws. This applies also to ordinary cumulative distributions with either endpoint convention.

## 2. Shared data

Write $Z_i$ for the two transforms. Here are the inputs from Soga, in the normalization of that note. There is an unbounded set $T$ of common contacts with common tilted mean
$$
 m_s=-Z_i'(s)/Z_i(s),\qquad a_s=s m_s\to1,\qquad
 K_s(x)=e^{-sx}[(x-m_s)^2-s^{-2}].
$$
We have $\int K_s\,d\mu_i=0$ by contact, and a nonnegative measure $\lambda$ on $T\subset[1,\infty)$ satisfies
$$
 P(x)=\int K_s(x)\,d\lambda(s)=1
 \quad\text{on both positive supports},\qquad
 \lambda_S(du)=S^{-3}\lambda(S\,du)\ \longrightarrow\ b u^2\,du
 \tag{2}
$$
vaguely on $(0,\infty)$. Also $\lambda_S([u,2u])\le C u^3$ uniformly. These are the support equality in Soga's (2), the scaling limit (1) and the dyadic estimate (5) there. In particular $a_s$ is bounded and the rescaled contacts approach every fixed $u>0$ as $S$ grows. The positive supports of each optimizer are bounded and locally finite away from zero by the proposal, and neither law has an atom at zero by $g(\infty)=1$.

The support of $|\Delta|$ reaches zero. Otherwise there is a first nonzero atom at some $x_*>0$. The log derivative of $|Z_1-Z_2|$ tends to $-x_*$ by exponential dominance, but at all large common contacts it equals $-m_s\to0$. For integer $k$ the distributional identity $\partial^k\Theta_k=\Delta$ on the line, extending by zero on the negative half, now implies $|\Theta_k|((0,d))>0$ for every $d>0$. This ensures that $M_k(S)>0$ decays more slowly than every fixed exponential.

## 3. Only one candidate local profile

Fix integer $k\ge0$ and use the rescaled signed measures
$$
 \nu_S(dy)=\Theta_k(dy/S)/M_k(S),\qquad \int e^{-y}\,d|\nu_S|(y)=1 .
$$
Every sequence $S\to\infty$ has a vaguely convergent subsequence on $[0,\infty)$, by the variation bound on each compact set. Write $\nu$ for the limit. For $v>1$ the transforms
$$
 A_S(v)=\frac{(Z_1-Z_2)(Sv)}{S^k M_k(S)}
       =v^k\int e^{-v y}\,d\nu_S(y)
$$
converge together with their first derivatives locally uniformly to $A(v)=v^k\int e^{-vy}\,d\nu(y)$. Indeed the tails have a uniform exponential majorant after extracting $e^{-y}$, and the same argument bounds the next derivative. For any $v>1$ choose contacts $s$ with $s/S\to v$ by (2). Their exact equations $A_S'(s/S)+S m_s A_S(s/S)=0$ give
$$
 A'(v)+A(v)/v=0 .
$$
This uses no division by a possibly vanishing difference. Thus $A(v)=c/v$ for some real $c$, and
$$
 d\nu(y)=c\,y^k\,dy/k!.
$$
For uniqueness of this Laplace transform, weight both measures by $e^{-2y}$ and use polynomial density in $e^{-y}$ on the compactified half-line.

## 4. The dual identity forces the coefficient to vanish

Take a smooth nondecreasing $G$ equal to zero up to 1 and one from 2 onwards. Use (2) in the exact identity
$$
 \int G(Sx)\,d\Delta(x)=
 \int\!\int G(Sx)K_s(x)\,d\Delta(x)\,d\lambda(s). \tag{3}
$$
For fixed $S$ the integration is away from $x=0$ and absolutely convergent by the dyadic bound. Divide by $S^{k+1}M_k(S)$. The left side tends to zero. Indeed, subtract one from $G$ since $\Delta$ has mass zero, and shift $k$ derivatives to this cutoff to get
$$
 \frac{(-1)^k}{S}\int (G-1)^{(k)}(y)\,d\nu_S(y)=O(S^{-1}).
$$
Here and below, compactly supported tests on the half-line can be smoothly extended across zero.

On the right put $u=s/S$ and
$$
 B_{u,a}(y)=e^{-uy}[(y-a/u)^2-u^{-2}],\qquad
 G_u=G-1\ \ (u\le2),\quad G_u=G\ \ (u>2).
$$
We may subtract one separately at each contact by $\int K_s\,d\Delta=0$. Since $K_s(y/S)=S^{-2}B_{u,a_s}(y)$, the normalized right side becomes
$$
 \int (-1)^k\!\int \partial_y^k(G_u B_{u,a_s})(y)\,d\nu_S(y)\,d\lambda_S(u).
$$
Integration by parts at infinity is justified by exponential decay and polynomial growth of the primitives. For $0<u\le2$, the inner expression is bounded in absolute value by $C_k u^{-2}$ because the test is supported in $[0,2]$. For $u>2$ the support lies in $[1,\infty)$, and after extracting $e^{-y}$ a bound is $C_k(1+u)^k e^{-(u-1)}$, by the product rule. Both tails are therefore uniformly negligible by the dyadic bound in (2). On compact $u$ intervals bounded away from zero the tests converge uniformly in the weighted supremum norm on either side of 2 as $a_s\to1$, and the limiting families on those two intervals are compact in that norm. This gives uniform convergence of the inner integrals there by vague convergence and exponential tail control. The possible cut at 2 has zero limiting mass.

Substitution of the candidate $\nu$ and $k$ integrations by parts thus give the limit
$$
 bc\int_0^\infty u^2\int_0^\infty G(y)e^{-uy}(y^2-2y/u)\,dy\,du=bc .
$$
Indeed the full inner kernel without $G$ has integral zero, allowing $G$ on both sides of the cut. For each fixed $u$ the inner integral is $\int_1^2 G'(t)t^2 e^{-ut}\,dt/u$ by taking the tail integral. Now use positivity and $\int_0^\infty u t^2 e^{-ut}\,du=1$. Comparing with the left side proves $c=0$. Every vague limit is zero, which proves (1).

## 5. Consequences for ordering

If $\Theta_k$ has one sign in $(0,d)$, change its sign if necessary to make it positive there. Take $S\to\infty$ through common contacts. The signed integrals with weights $(1+y)e^{-y}$ on $y\ge Sd$ are negligible even in total variation, since $M_k(S)$ dominates every exponential and the unscaled measure has at most polynomial growth. Hence $\int e^{-y}d\nu_S\to1$. The contact equation at $S$ is
$$
 \int y e^{-y}\,d\nu_S=(k+a_S)\int e^{-y}\,d\nu_S,
$$
obtained by differentiating $A_S$ at 1 for each fixed $S$. Consequently the probability measures $e^{-y}d|\nu_S|$ have bounded first moments along this sequence. A fixed compact interval carries at least half their mass. Testing with $e^{-y}$ times a continuous compact cutoff equal to one on that interval contradicts (1), since the sign is fixed throughout its support for large $S$.

For real $\alpha>0$ pick an integer $k>\alpha$. A one-sided sign near zero would pass to $\Theta_k$ by convolution with the positive kernel $x^{k-\alpha-1}/\Gamma(k-\alpha)$ on the positive half-line. The identity follows by the beta integral and local absolute integrability. This proves the second assertion. Oscillations of unrestricted sign at all orders have not been excluded.

## 6. Independent quantitative endpoint bounds

For completeness, the following estimates use only the limiting characterization. Write
$$
 \ell=\log g,\qquad L_t g=g''-2t g'+t^2g
 =g(\ell''+(\ell'-t)^2).
$$
Log convexity is equivalent to $L_t g\ge0$ for all $t$, so mixtures are feasible. Since $g$ is analytic, decreasing to one and nonconstant, $\ell'<0$. A contact means $\ell''=0$. The endpoint 1 must be a contact, since otherwise $g(cs)$ would be feasible for $c<1$ close to one, represented by $c$ times the pushforward under multiplication by $c$, of smaller total mass. At every contact of a positive mixture all components have a contact and the same slope, by applying the displayed nonnegative tests at the mixture slope. Thus $\tau=\ell'(1)<0$ is common.

### A universal upper edge

The response of an atom at $x$ in the test is
$$
 Q(s,t,x)=s e^{-sx}[(x+t)^2-2(x+t)/s].
$$
For $s(x+t)>2+\sqrt2$ it is strictly positive and strictly decreasing in $x$. Every minimizing measure has support in
$$
 [0,R],\qquad R=2+\sqrt2-\tau\le 1+\sqrt2+\log b.
$$
For the first bound suppose a compact subinterval strictly above $R$ has positive mass. Choose $y$ strictly between $R$ and the left end. For some $\delta>0$ and all $s\ge1,\ t\in[\tau-\delta,\delta]$, the ratio $Q(s,t,x)/Q(s,t,y)$ for $x$ in that subinterval is bounded by a constant $r<1$. This follows on compact sets by strict decrease, and at infinity by exponential separation. Remove a small fraction of the mass on the subinterval and replace it at $y$ times the factor $r$. All tests in this slope range improve weakly. The new log slope stays in the range because $g\ge1$, $g,g'$ are bounded on $[1,\infty)$ and the change in both is uniformly small. The limit at infinity is unchanged. Testing at the new slope proves feasibility, contradicting minimality. For the last bound use the Gibbs tilt $P(dx)=e^{-x}\mu(dx)/g(1)$. Its relative entropy with respect to $\mu/b$ is $\log(b/g(1))-\mathbb E_P x\ge0$. Since $\mathbb E_P x=1-\tau$ and $g(1)\ge1$, the bound follows.

### The third-order datum

For every minimizer the number
$$
 J=g(1)\ell'''(1)=g'''(1)-\tau^3g(1)
$$
is the same. Moreover it has the explicit lower bound
$$
 J\ge b e^{-R}(2+\sqrt2)\sqrt2>0 . \tag{4}
$$
This is a transverse first contact even though the interior contacts are tangencies. In tilted cumulants $J=g(1)(2-\mathbb E_P[(x-\mathbb E_P x)^3])$.

For (4), suppose a minimizer violates it. Choose $0<q<b$ with $q Q(1,\tau,R)>J$. Test the smaller-mass function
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

See the [checks](check.py), [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
