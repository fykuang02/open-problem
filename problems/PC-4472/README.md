# PC-4472 · When disorder fluctuations put both latent-heat endpoints in a periodic metastate

**Partial result.** Under a two-energy hypothesis, the original secant condition (1) just reformulates positivity of the two weights. The new sufficient input in Section 2A is a finite-volume test of phase selection and of correlations across separated seams in a two-sheet system. I derive square-root rounding from these tests, strong interaction decay and the independent Gaussian law. This gives conditions on finite Gibbs systems that force the limiting mean energy into the interior. I have not verified them for a particular surviving transition.

The distinction is important in [Newman, Read and Stein, Theorem 1 and discussion (b)–(d)](https://arxiv.org/pdf/2207.10208). Their single-replica result separates distinct invariant energies *within* a Gibbs state drawn from the metastate. It does not determine which energies occur with positive weight *across* the metastate.

## 1. Model and notation

For definiteness take independent Gaussian couplings $J_{x,A}\sim N(\mu_A,\sigma_A^2)$, one for each translate $x+A$ of an allowed finite nonempty shape $A$, with $\sigma_A>0$. Anchor a representative of each translation class at its lexicographic minimum. Allow either all shapes or all even shapes. Assume
$$
 \sum_A |A|(1+\operatorname{diam} A)(|\mu_A|+\sigma_A)<\infty .
$$
Use periodic cubes of volume $V=L^d$, retaining shapes of diameter below $L/3$ in sup norm. Each retained shape has $V$ independent translates. The Hamiltonian is $-V U_L$, where
$$
 U_L(\sigma,J)=V^{-1}\sum_{x,A}J_{x,A}\prod_{i\in x+A}\sigma_i.
$$
Write $p_L(\beta)=V^{-1}\mathbb E\log Z_L(\beta)$ and $p$ for its thermodynamic limit. The sign convention means that the left and right derivatives at $\beta_c>0$ are $u_-=-e_{\rm high}$ and $u_+=-e_{\rm low}$ with $\Delta=u_+-u_->0$.

Use any periodic subsequential joint limit of disorder and finite Gibbs law at $\beta_c$. Its conditional law of the Gibbs state is $\kappa_J$. Write $U$ for the spatial average of the local **expected** negative energy in that state. The ergodic theorem gives existence almost surely in the joint law. The preceding single-replica theorem applies if one wishes to interpret the resulting energy also on pure components. All events in the arguments below use the state average itself.

Put $w_\pm=\kappa_J\{U=u_\pm\}$. These are deterministic almost surely. Indeed the disintegration is translation covariant almost surely, hence each weight is translation invariant in the ergodic product environment.

## 2. First criterion · A finite-width rounding test

Suppose that only the two endpoint energies are possible for the periodic metastate. One sufficient phase hypothesis is that every translation-ergodic joint disorder and Gibbs-sample law at $\beta_c$ with the specified disorder marginal has one of the two energies, together with single-replica equivalence for the periodic metastate. In fact, the ergodic decomposition of the joint sample law preserves the ergodic disorder marginal. Its components still satisfy the DLR equations, by conditioning on invariant events represented modulo null sets by tail events (spatial averages of local functions). The sampled spatial energy is a spin-tail variable and is constant in a pure state. Single-replica equivalence then gives the same energy for the entire sampled Gibbs state. This two-energy hypothesis alone does not exclude a metastate supported on just one endpoint.

For $h>0$ form the two disorder-averaged secants
$$
 S^+_L(h)=\frac{\sqrt V}{h}\big[p_L(\beta_c+h/\sqrt V)-p_L(\beta_c)\big],
 \quad
 S^-_L(h)=\frac{\sqrt V}{h}\big[p_L(\beta_c)-p_L(\beta_c-h/\sqrt V)\big].
$$
If, along the sequence, for some **fixed finite** $h$ and some $\epsilon>0$,
$$
 \liminf_L S^+_L(h)\ge u_-+\epsilon,\qquad
 \limsup_L S^-_L(h)\le u_+-\epsilon , \tag{1}
$$
then both weights are positive by Section 4. Conversely the exact identity is
$$
 w_+=\frac{\lim_L p'_L(\beta_c)-u_-}{\Delta},\qquad w_-=1-w_+.
$$
Here and below the limit is along the metastate subsequence. It follows by averaging the local energy against the joint limit, as in Section 3. Since $S_L^-(h)\le p'_L(\beta_c)\le S_L^+(h)$, positivity implies (1) for every fixed $h>0$ and sufficiently small $\epsilon$. Thus (1) is equivalent to positivity in this setting, as stressed in the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8779#issuecomment-8098064360). The implication from (1) to positivity uses disorder tilting, not just the secant sandwich.

The additional content is to force the limiting derivative into the interior from a pressure error bound. In particular (1) holds if for some constant $C$ independent of $h$ the limsup of $\sqrt V\,|p_L(\beta)-p(\beta)|$ at $\beta=\beta_c,\beta_c\pm h/\sqrt V$ is at most $C$ for arbitrarily large fixed $h$. The limiting secants of $p$ are $u_\pm$, and the error is at most $2C/h$. A surface-to-volume $O(L^{-1})$ pressure estimate by itself would not suffice in dimensions above two.

For any finite nonempty family of shapes $F$ let
$$
 r_F=\sum_{A\notin F}\mathbb E|J_{0,A}|,\quad
 I_F=\sum_{A\in F}(2+\mu_A^2/\sigma_A^2),\qquad
 a=h\sqrt{I_F}/\beta_c .
$$
Choose $2r_F<\epsilon$. With $\Phi$ the standard normal cdf a quantitative conclusion is
$$
 w_\pm\ \ge\
 \Phi\left(\Phi^{-1}\left((\epsilon-2r_F)/\Delta\right)-a\right).
 \tag{2}
$$
If needed decrease $\epsilon$ so it is strictly below $\Delta$. Without the two-energy hypothesis, the same lower bounds hold for the mean fractions $\mathbb E[(U-u_-)/\Delta]$ and $\mathbb E[(u_+-U)/\Delta]$. A mean fraction is not an endpoint probability.

## 2A. A sufficient finite-volume criterion for the square-root pressure error

Here is a derivation from constrained correlation and probability tests. It avoids equality in (4), which would in particular make endpoint selection insensitive in the joint limit to the independent scale scores outside $F$. All tests concern finite systems. They are sufficient conditions, with no claim that every surviving transition obeys them.

Fix a compact temperature-parameter interval about $\beta_c$, and assume the following bounds uniformly there and at all sufficiently large dyadic multiples of the sizes of interest. Require the extra tail estimate
$$
 \sum_{\operatorname{diam}A\ge l/100} (|\mu_A|+\sigma_A)=O(l^{-d/2}).
$$
In dimension $d>2$ this is stronger than a surface-moment bound. Use rectangular tori with lengths $l$ and $2l$ and a common cutoff $\operatorname{diam}A<l/100$. Denote the expected pressure by $p_B$ on a rectangle $B$ with $V_B$ sites. The change in expected pressure from any of the larger cutoffs needed at this step is $O(l^{-d/2})$ by the preceding tail and log-sum-exp.

Double one of the remaining short directions of $B$, obtaining $B'$. View two copies of $B$ as sheets numbered 0 and 1. Mark seams at that coordinate's origin and at $\lfloor l/2\rfloor$. On crossing an active seam a spin interaction continues on the opposite sheet. Thus no seams gives two copies and exactly one gives $B'$. Use two independent sheet arrays of disorder, each coupling attached to the sheet of its anchor. A support is lifted using signed offsets from the anchor. No support encounters both seams.

Use a fixed finite list of nonempty spin restrictions $E_i$ on the two sheets, independent of the disorder and invariant under swapping the sheets throughout one of the two slabs between the seams. For example, one may choose the same interval of a spin statistic separately on all four half-sheets, counting only bonds internal to each half-sheet. Different intervals can represent different phases. The restrictions may depend on the size and doubling direction. For the comparison one uses precisely the same restrictions for all seam choices. Test the following.

* **Selection.** For both zero and one active seam, with disorder probability at least $a>0$, some $E_i$ has Gibbs probability at least $a$. The index can depend on the sample. The list length is uniformly bounded. No requirement is made that both phases occur.
* **Constrained clustering.** Interpolate each seam independently by replacing the spin product of each crossing interaction with $(1-s)$ times the ordinary product plus $s$ times the switched product, and similarly with parameter $t$ at the second seam. Write $X_b$ for switched minus ordinary product on a crossing bond or shape $b$. In the Gibbs law restricted to each $E_i$, suppose the disorder root mean square of the thermal connected covariance of $X_b,X_{b'}$ at opposite seams is at most $C l^{-\xi}$ with $\xi\ge\max(0,3d/2-2)$, uniformly in $s,t\in[0,1]$ and all crossing supports. Exponential decay suffices. One can relax this to the corresponding bond-weighted sum bound in the argument below.

**Claim.** These assumptions imply the uniform $O(L^{-d/2})$ pressure error on the cubes of interest, hence (1) and (2) at a surviving transition.

**Proof.** Let $A_i(s,t)$ be the expected log partition function with restriction $E_i$, without dividing by volume. Its mixed derivative is the sum over opposite seams of
$$
 \beta^2\mathbb E[J_bJ_{b'}\operatorname{Cov}_{E_i,s,t}(X_b,X_{b'})].
$$
This follows by differentiation since the two groups are disjoint. All finite Gaussian moments exist. Each shape's number of crossing anchors is bounded by $C l^{d-1}\operatorname{diam}A$. By Cauchy–Schwarz, the Gaussian fourth moment bound and the first-moment summability in Section 1,
$$
 \sup_{s,t}|\partial_s\partial_t A_i|
 \le C l^{2d-2-\xi}\left(\sum_A\operatorname{diam}A (|\mu_A|+\sigma_A)\right)^2
 \le C l^{d/2}.
$$
One may instead test the integral over the interpolation square of the sum of absolute expected weighted covariances against $C l^{d/2}$. Swapping sheets in one slab reverses both seam choices at the corners. It permutes the independent identically distributed couplings for each shape according to their anchors. The restrictions are unchanged. Thus $A_i(0,0)=A_i(1,1)$ and $A_i(1,0)=A_i(0,1)$. Integrating the mixed derivative proves $|A_i(0,0)-A_i(1,0)|\le C l^{d/2}$.

At either corner let $Y$ be the sample log partition function and $Y_i$ its restricted counterpart. The Gaussian variance bound gives $\operatorname{Var}(Y),\operatorname{Var}(Y_i)\le C V_B$, since each derivative in a standardized coupling is bounded by $|\beta|\sigma_A$. With probability at least $1-a/2$, all the variables are within $C_a\sqrt{V_B}$ of their means by Chebyshev and the bounded list size. Intersect with the selection event. On that nonempty intersection $Y\le\max_iY_i+\log(1/a)$, hence
$$
 0\le\mathbb E Y-\max_i\mathbb E Y_i\le 2 C_a\sqrt{V_B}+\log(1/a).
$$
The unrestricted expected logs are $2 V_B p_B$ and $2 V_B p_{B'}$. The last two comparisons give $|p_B-p_{B'}|=O(l^{-d/2})$. Perform the $d$ doublings, change cutoff at the resulting cube, and sum the geometric errors at $l=L,2L,\ldots$. The thermodynamic pressure limit then gives the claimed uniform estimate. This argument allows a different dominant phase in different samples and never requires an estimate of their relative weights.

A restriction forcing a particular interface at a seam may have tiny probability, and conditioning on a phase may leave correlations which fail the clustering test. Both hypotheses must therefore be checked. The criterion replaces an assumption on the unknown infinite-volume pressure error by tests on finite partial sums and correlations, without proving existence of a transition.

## 3. A finite set of disorder coordinates suffices

On the chosen shapes define the normalized scale score
$$
 Z_L^F=\frac1{\sqrt{V I_F}}\sum_{x,A\in F}
 \left(\frac{J_{x,A}(J_{x,A}-\mu_A)}{\sigma_A^2}-1\right).
$$
Here the sum is over sites $x$ and shapes in $F$. One summand is $G^2-1+(\mu_A/\sigma_A)G$ for a standard normal $G$, explaining $I_F$. The central limit theorem gives a standard normal marginal. Pass to a further joint limit with the score $Z$. It is translation invariant as an extra scalar mark, so no change to the original metastate occurs. It can correlate with the limiting state though it is independent of every fixed finite family of the couplings in the limit, by deleting those summands.

Write $U_{F,L}$ for the part of $U_L$ in $F$, and $U_F$ for the corresponding infinite-volume spatial state average. For any fixed $s$ let $J^{(s)}$ multiply all couplings of types $F$ by $1+s/\sqrt{V I_F}$ and leave all others unchanged. Then
$$
 \lim_L\mathbb E\langle U_{F,L}(\sigma,J^{(s)})\rangle_{\beta_c,J^{(s)}}
 =\mathbb E[e^{sZ-s^2/2}U_F]. \tag{3}
$$
The same holds for the full $U_L,U$. To prove it, the single-variable log density ratio for scale factor $b$ evaluated at $j$ is
$$
 -\log b+\frac{(j-\mu)^2-(j/b-\mu)^2}{2\sigma^2}.
$$
Taylor expansion at one gives the score and a second derivative with expectation $-(2+\mu^2/\sigma^2)$. The third derivative near one is bounded by a constant times $1+j^2$. Summing gives $sZ_L^F-s^2/2+o_{\mathbb P}(1)$. Every fixed positive moment of the likelihood ratios is uniformly bounded for all sufficiently large $L$ by Gaussian integration, since each log moment is $O((b-1)^2)$ near one. Local energy observables have all finite moments by the assumed summability.

Use the change of law first. The likelihood ratio is translation invariant. Hence the expectation with the finite spatial average equals the expectation with the energy anchored at the origin. Joint convergence now applies to finite local terms by uniform integrability. Translation invariance of the marked limit replaces this anchored value by its spatial average in the integral against the mark. The infinite shape tail follows by truncation. This passage concerns expectations against the score. It does not identify the law of the finite total energy with that of the limiting state average. Also $|U-U_F|\le r_F$ almost surely by the product ergodic theorem.

For completeness, $u_-\le U\le u_+$ almost surely. For the two ergodic energy hypotheses this is automatic. More generally, use the DLR law on a growing cube. Its conditional expected internal negative energy per site lies between the two finite-volume secants of the conditional log partition function at $\beta_c\pm\delta$, up to the total absolute crossing interaction per site if outside terms are included. The latter goes to zero in mean by summability. The log partition functions with such boundaries differ from free ones by at most $|\beta|$ times this cost. The free pressures converge in mean to $p$: the expected boundary errors vanish and the variance of the log partition function is $O(V)$ by independent Gaussian concentration or the independent-coordinate variance bound. Internal energy averages differ from anchored spatial averages by a vanishing boundary error as well. Take the cube limit and then $\delta\downarrow0$. This proves the asserted interval without an assumption that a third energy is absent.

## 4. Proof of (2)

Consider the convex functions
$$
 G_L(t)=\frac1{\sqrt V}\mathbb E\left[
 \log Z_L(\beta_c,J^{(t\sqrt{I_F}/\beta_c)})-
 \log Z_L(\beta_c,J)\right].
$$
Compared with actually changing $\beta_c$ to $\beta_c+t/\sqrt V$, the omitted terms change the scaled pressure by at most $|t|r_F$ by the log-sum-exp Lipschitz bound. Convexity gives
$$
 G_L'(h)\ge S_L^+(h)-r_F,\qquad
 G_L'(-h)\le S_L^-(h)+r_F.
$$
The derivatives equal the tilted expectations of $U_{F,L}$ divided by $1\pm h/(\beta_c\sqrt V)$. Apply (3), then $|U-U_F|\le r_F$. For $X=(U-u_-)/\Delta$ this yields
$$
 \mathbb E[e^{aZ-a^2/2}X]\ge(\epsilon-2r_F)/\Delta,\qquad
 \mathbb E[e^{-aZ-a^2/2}(1-X)]\ge(\epsilon-2r_F)/\Delta.
$$
Among $0\le X\le1$ of mean $w$, the first expression is maximized by the upper normal tail of mass $w$. Subtract that indicator and multiply by the likelihood minus its value at the cutoff to see this directly. The maximum is $\Phi(\Phi^{-1}(w)+a)$. Reflect $Z$ for the other inequality. This proves (2) with means, and with probabilities under the two-energy hypothesis. In particular the argument never scales infinitely many independent shapes simultaneously.

## 5. Second criterion · A sharp response test allowing extra phases

The following uses just the first derivative of a finite-disorder perturbation at the transition. Fix $F$. Suppose along a sequence
$$
 p_L'(\beta_c)\to u_-+w\Delta,\qquad 0<w<1,
 \quad
 R_L=\frac{\mathbb E[Z_L^F\langle U_L\rangle_{\beta_c,J}]}{\Delta}
 \to R .
$$
$R_L$ equals the normalized derivative at $s=0$ of the disorder expectation of the full energy with $J^{(s)}$ used both in the observable and the Gibbs law, by the finite-volume score identity. With $\varphi$ the standard normal density one always has
$$
 |R|\le \varphi(\Phi^{-1}(w)). \tag{4}
$$
**Equality implies** that every corresponding periodic metastate puts exactly weights $w,1-w$ on the two endpoint energies, even without a two-energy hypothesis.

Indeed the same marked-limit argument gives $w=\mathbb E X$ and $R=\mathbb E[Z X]$. For the upper sign put $z_0=\Phi^{-1}(1-w)$ and $Y=1_{\{Z>z_0\}}$. Then
$$
 \varphi(z_0)-R
 =\mathbb E[|Z-z_0|\,|Y-X|].
$$
Reflect the score for the lower sign. Equality forces $X=Y$ almost surely since $Z$ has no atoms. In particular $U$ can take no interior value. This also gives a stability check: for deficit $\delta=\varphi(z_0)-|R|$ and the matching choice of sign,
$$
 \mathbb E|X-Y|\le\sqrt{2/\pi}\,s+\delta/s\quad(s>0).
$$
Near equality alone puts weight near the endpoints, without guaranteeing atoms exactly there. The score criterion is sufficient and restrictive. Contributions from many independent forms of disorder can make it far from saturated even when both weights are present.

## Scope and checks

These are implications for the original periodic construction. No external random boundary or temperature averaging is substituted for it. A general rounding theorem at the square-root scale, or a concrete surviving transition with vanishing weight, is still missing.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. It checks the scale score on a fully enumerated interacting ring, the exact Gaussian tail transfer, and the response deficit identity with and without intermediate energies. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
