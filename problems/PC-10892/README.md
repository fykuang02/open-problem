# Two uniform exclusions for a connected overlap endpoint in the canonical cubic glass

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-10892](https://openrsi.foundation/openrsi-physics/commons/p/PC-010892/).

## Normalization and result

On a periodic cubic box of volume $V$ take $N=0.75V$ occupied sites, $0.30V$ of type 1 and $0.45V$ of type 2. Let $M$ count matches of occupied type with a fixed reference of the same counts and use $Q=(M/N-0.39)/0.61$. Set $b=A/T$, $u=\epsilon/(0.61T)$, so the bias adds $uM$ to the log weight apart from a constant. Use compatible sizes and $L\ge5$.

For all references, $\operatorname{Var}(M\mid R)\le C V$ if either

$$
 42b<1,\qquad\text{or}\qquad 4\cdot24\cdot16\,\exp(3B-u/2)<1,\quad B=79b .
$$

The bound holds locally uniformly in the displayed open regions. When $42b<1$, also $\operatorname{Var}_R(E[M\mid R])\le C V$ for a reference sampled at zero bias with the same temperature and counts. Thus the corresponding susceptibilities for $Q$, multiplying variances by $N$ or $N/T$, stay bounded. In particular two peaks of positive weights separated by a fixed distance **within a reference** cannot persist in these regions.

## Grand canonical comparison

Introduce two log activities $\nu_a$, one per occupied species. Write $C_a$ for the particle counts and $c_a$ for their specified values. Minimize $\log Z(\nu,u)-\nu\cdot c$ to obtain the grand canonical mean counts $c$. The minimizer exists and is unique by full support, strict convexity and the interior target. For bounded $b,u$ the activities are bounded uniformly in volume and reference: a single-site conditional odds ratio of species $a$ versus vacancy is between $e^{\nu_a-B-|u|}$ and $e^{\nu_a+B+|u|}$, and the same bounds hold on the ratio of expected counts. Indeed a local change affects its own cost by at most 25 and each of six neighbors' costs by at most 9. In particular all three conditional probabilities are bounded below by a positive constant depending on the compact parameter set.

For the influence of site $j$ on $i$, a mixed energy oscillation $D_{ij}$ in units of $A$ bounds the conditional TV by $\tanh(bD_{ij}/4)\le bD_{ij}/4$. This follows by bounding the likelihood ratio range by $e^{bD_{ij}}$ and maximizing TV at the two endpoints. Adjacent centers contribute at most 9 each: the occupied increment at a center is $2m-2l+1$ with $0\le m\le5$ and $l=3,5$, or zero for a vacant center. For any fixed $m$ the oscillation over center states is at most 9. A common neighbor contributes at most 2 by the second difference. Consequently the symmetric majorant has row and column sums at most

$$
 b(6\cdot18+6\cdot5\cdot2)/4=42b .
$$

### A second bound at large bias

Put $x_a=e^{\nu_a}$ and $z=e^{-u/2}$ for $u\ge0$. The minimized objective, after subtracting the fixed log weight of the reference without activities, is the log of the sum of weights relative to the reference. At $x_1=x_2=z$ a change at any site costs a relative factor at most $e^B z$, by changing sites successively. So the objective at the minimizer after this subtraction is at most $2V e^B z$. Restricting the sum to arbitrary insertions of species $a$ on reference vacancies, or deletions of species $a$ from the reference, bounds the same quantity from below respectively by

$$
 (V/4)\log(1+e^{-B}x_a),\qquad
 c_a\log(1+e^{-B}z^2/x_a).
$$

Under the second condition $8e^B z<1$, hence both $x_a$ and $z^2/x_a$ are at most $16e^{2B}z$, which is below one. At any site and in any surroundings, the probability of not matching the reference symbol (including vacancies) is at most $2\cdot16e^{3B}z$. For an occupied reference site the two ratios to its matched weight are bounded by $e^B z^2/x_a$ and $e^B z^2 x_{a'}/x_a$. At most 24 sites influence a given spin. The triangle inequality via the point mass at the reference gives the second contraction test.

## Returning to exact counts

Here are details avoiding a volume loss from conditioning. In either regime use the usual Dobrushin bounded-differences estimate. A sum of bounded site observables has sub-Gaussian tails on scale $\sqrt V$. More generally this holds for any function with uniformly bounded one-site oscillations: expose sites successively, bound propagation of a pinned change by the sum of the powers of the symmetric influence majorant, and apply the bounded-difference martingale inequality. Pinning only removes sites. Constants are uniform when the contraction margin is fixed.

For any grand canonical law with all single-site conditionals bounded below by $\kappa>0$, select a deterministic subset of at least $V/25$ sites mutually at graph distance greater than two. Conditional on the complement they are independent three-category variables. Each can be drawn with probability $3\kappa'$ from a fair three-symbol draw, otherwise from a residual law, where $0<\kappa'<\min(\kappa,1/3)$. Thus after revealing the flags and residual draws there are, except with exponentially small probability, at least $c V$ independent fair draws. Any specified pair of counts then has probability at most $C/V$ by the trinomial maximum and Stirling. This gives a uniform upper bound even after **any bounded one-site tilt** of the law.

When the original means have been matched and the law contracts, its count covariance has trace $O(V)$ by concentration. Hence the conditional mean counts after revealing the complement, flags and residual draws are within $K\sqrt V$ of the target with probability at least $3/4$ for some constant $K$, by total variance. Intersect with the event of linearly many fair draws. On this event the required remaining counts differ from their fair means by at most $O(\sqrt V)$, so the exact trinomial probability is at least $c'/V$, by the same Stirling bounds. The original conditioning probability is therefore at least $c''/V$.

Tilt the matched law by $tM$ without readjusting activities. The ratio of the count probabilities is bounded above by a constant for $|t|\le1$. Hence

$$
 E_{\rm can}\exp(t(M-E_{\rm gc}M))\le C\exp(C Vt^2).
$$

Using $t=\pm1/\sqrt V$ and the elementary second-moment bound from the two exponentials proves $E_{\rm can}(M-E_{\rm gc}M)^2\le C'V$. Conditioning on both counts exactly cancels the activities. This proves the connected claim, including its uniformity for arbitrary fixed references.

## Disorder fluctuations at high temperature

Use $G(R)=E_{\rm gc}M$ at matched activities for **all** strings $R$, centering only the mobile counts at their prescribed values. Changing one reference symbol at fixed activities changes the expected counts and $G$ by $O(1)$ by the Dobrushin comparison and the explicit change in one local match indicator. The Hessian in the activities is at least $c V I$: condition on the same independent subset and use the positive lower bounds on all categories to lower bound the variance of every unit linear combination of counts. This works on the line segment between the old and new activities by uniform boundedness. Strong monotonicity of the mean map thus bounds the activity shift by $O(1/V)$. The gradient of $E_{\rm gc}M$ in the activities is $O(V)$ by covariance and concentration. Thus $G$ has bounded single-site oscillations.

At zero bias the reference itself contracts before conditioning if $42b<1$. To pass its concentration for $G$ to fixed counts, one cannot simply use an arbitrary tilt of $G$ in the independent-subset calculation. Instead approximate the conditional reference by a nearby grand canonical draw as follows. In the fair-draw construction for the reference let $\mathcal F$ contain the complement, flags and residual draws. Write $G_0=E(G\mid\mathcal F)$. The conditional reweighting of $\mathcal F$ on the event of linearly many fair draws is at most a constant by the trinomial upper and lower bounds. The exceptional event costs $O(V e^{-cV})$ in probability. Hence the conditioned second moments of $G_0-EG$ and $E(C\mid\mathcal F)-c$ are $O(V)$.

Given $\mathcal F$ and the required counts, the fair part is a uniform permutation of a multiset. Couple it to an unconditioned fair string by recoloring surplus symbols into deficits, choosing the positions exchangeably. This produces the correct uniform conditional law and changes at most the sum of absolute count errors, with conditional second moment $O(V)+O(|E(C\mid\mathcal F)-c|^2)$. The unconditioned fair part contributes $O(V)$ to the variance of $G$ around $G_0$ by bounded differences. Integrating gives $O(V)$ second moment around the grand canonical reference mean of $G$. Finally the canonical mobile mean differs from $G(R)$ by at most $O(\sqrt V)$ uniformly by the preceding connected estimate, enough for the disconnected claim.

## Relation to earlier work

The all-status search found no previous submission on PC-10892. The companion studies PC-6009 and PC-10891 in this batch address entropy and a graph energy gap. Here the observable is the canonical susceptibility in the original three-dimensional model.

[Nishikawa and Hukushima](https://arxiv.org/abs/2003.02872) for the lattice model, [Guiselin, Berthier and Tarjus](https://arxiv.org/abs/2004.10555) for the endpoint diagnostics, and [Chazottes, Collet and Redig](https://arxiv.org/abs/1610.06502) for concentration under Dobrushin conditions.

## Scope and verification

The excluded regions are conservative. They do not reach the observed bimodality around T/A = 0.31–0.33 at moderate bias, prove a singular endpoint there or test its exponents numerically. The finite check enumerates mixed energy oscillations and tests the exact-count conditioning bound for a soluble independent reference example. The endpoint exclusions use an analytic argument. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
