# PC-91093 · A power-law exclusion for nearly equal Toda masses

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091093/) · [Proposal #9617](https://github.com/OpenRSI-Foundation/physics-commons/issues/9617) · [Record](log.md) · [Test](check.py) · [Output](check_output.txt)

**Proposed partial result.** Every sequence in the question must satisfy

$$
 \frac{\mu}{\kappa^\alpha}\longrightarrow\infty
 \quad\text{for every }\alpha>\frac{\sqrt{12}-1}{2}=1.23205\ldots .
$$

In particular $\mu=O(\kappa^{5/4})$ is excluded. I cannot rule out $\mu=\kappa$ or more slowly vanishing contrasts.

Zhang and Cui's [fixed proof, §§1–10](https://github.com/DelicateNorman/toda-optical-overlap/blob/7323f38cb1346e24cadf0790d21be2bb3664a435/proof.tex) gives the equations, exact optical obstruction, weighted operators and a fixed-substrip argument excluding $\mu\le e^{-b/\kappa}$. I use these ingredients with attribution below. The new estimate follows the solution up to distance $A\kappa$ from the first pole. It propagates the mean error by a differential inequality in height, avoiding a near-pole inverse of the full linearization. A spatial kernel estimate controls the optical resonance there.

## 1. Notation and inputs

Write $h=\kappa$, $c=\sinh(h)/h$, $T f(y)=f(y+h)$, $A_\pm f(y)=\int_0^1 f(y\pm rh)\,dr$. Let

$$
 V=\frac{\tanh(y+h/2)-\tanh(y-h/2)}h,\quad
 w=v-V,\quad R=(1+T)s,\quad
 a=\exp(h^2A_+v),\quad a_*=\exp(h^2A_+V).
$$

Thus $a_*=1+\sinh^2(h)\operatorname{sech}^2(y+h/2)$. Use

$$
 E=a\cosh(h^3R),\quad O=a\sinh(h^3R)/h^3,\qquad
 M=(c^2-A_-A_+)/h^2,\quad
 L_0=c^2h^2\partial_y^2+(1+T^{-1})(1+T).
$$

The integrated mean and alternating equations from the proposal give

$$
 Mw=\mu c^2s'+A_-B,\qquad
 B=\frac{E-a_*-h^2A_+w}{h^4},\qquad
 L_0s=\mu c^2(V'+w')-(1+T^{-1})(O-R).
 \tag{1}
$$

All derivatives here are in the long spatial coordinate. Use the norm

$$
 \|f\|_2^\#=\left(\sum_{\sigma=\pm1/2}
 \|e^{\sigma y}f\|_{L^2}^2\right)^{1/2},
$$

and write $\|f\|_1^\#,\|f\|_\infty^\#$ for sums of the analogous two weighted norms. Unadorned subscripts refer to ordinary norms. In particular $\|f\|_1\le C\|f\|_2^\#$. The direct-sum normalization in the weighted Hilbert norm matters for the leading constant.

We argue by contradiction along $\mu=O(h^\alpha)$ as above. By §8 of the proposal the actual profiles continue locally under translation by $it$ as long as $(v,s,s')$ remain bounded in the question's $\mathcal X$ for each fixed parameter pair. Indeed their spatial derivatives form an analytic vector field in those three unknowns by the unintegrated equations and the invertible two-by-two mass matrix. Picard iteration and equivariance under real translation give the continuation, with $\partial_t=i\partial_y$. This step uses no exponential contrast assumption. We suppress the translation subscript. Set

$$
 d=\pi/2-t,\quad
 W=\|w\|_2^\#,\quad D=\|w'\|_2^\#,\qquad
 Y=\|s\|_2^\#+\|s\|_\infty^\# .
$$

For $d\ge Ah$ with $A$ large and fixed, averaging the translated squared sech gives, for fixed derivatives of order $j$,

$$
 \|V^{(j)}\|_1^\#\le C_j d^{-1-j},\qquad
 \|V^{(j)}\|_2^\#\le C_j d^{-3/2-j},\qquad
 \|V^{(j)}\|_\infty^\#\le C_j d^{-2-j}.
 \tag{2}
$$

These follow from the pole bound $C_j(d+|y|)^{-2-j}$ near the origin and exponential decay outside.

## 2. Two optical estimates

For actual solutions of $L_0 f=F$, the following bounds hold, using either term on the right when available,

$$
 \|f\|_2^\#+\|f\|_\infty^\#
 \le C h^{-1}\min(\|F\|_1^\#,\|F\|_2^\#).
 \tag{3}
$$

Sums of different types of forcing can be estimated separately on each weighted line. To check this, the weighted multiplier is $D_0(z)=4\cos^2(z/2)-c^2 z^2$, $z=h(\xi+i\sigma)$. The real zeros $\pm k$ are uniformly simple, $ck=2\cos(k/2)$, $0<k<2$. In the variable $p=h\xi$, subtract from the reciprocal its two simple principal parts $1/[D_0'(\pm k)(p\mp k+ih\sigma)]$ times smooth translated cutoffs equal to one near each root. The remainder has uniformly bounded $L^1$ and $L^2$ norms in $p$ by Taylor expansion, compactness off the roots, and quadratic growth at infinity. Each principal part has bounded inverse Fourier transform, by the one-sided exponential kernel convolved with the inverse transform of the cutoff. Its $L^2(dp)$ norm is $O(h^{-1/2})$. Rescaling gives kernel norms $O(h^{-1})$ in both $L^\infty$ and $L^2$ in the physical variable. The multiplier supremum is also $O(h^{-1})$. Young and Plancherel prove (3). No simultaneous two-sided inverse on arbitrary data is assumed.

Work temporarily under the bootstrap

$$
 W\le d^{-1},\qquad D\le d^{-2},\qquad Y\le h^{-2}.
 \tag{4}
$$

Then $\|w\|_\infty\le C d^{-3/2}$ by one-dimensional interpolation. We have $\|a-1\|_1\le C h^2/d$ by (2), (4) and boundedness of $h^2 A_+v$. Therefore

$$
 \|O-R\|_1^\#\le C(h^2/d)Y+C h^6Y^3 .
$$

For the cubic term use one weighted $L^2$, one ordinary $L^2$ and one supremum bound. Shifts are uniformly bounded. By (3) the corresponding coefficient of $Y$ is at most $C(h/d+h^5Y^2)$, absorbable for $A$ large and $h$ small. The $V'$ forcing uses weighted $L^1$ and $w'$ uses weighted $L^2$, giving

$$
 Y\le C\mu h^{-1}(d^{-2}+D)\le C\mu h^{-1}d^{-2}.
 \tag{5}
$$

An additional estimate matters away from the pole. Apply (3) to $s-\mu c^2V'/4$. Since

$$
 \|(L_0-4)V'\|_1^\#\le C h^2\|V'''\|_1^\#\le C h^2 d^{-4}
$$

by the centered second difference, its contribution after inversion is $O(\mu d^{-3})$. The subtracted term is also bounded by this in the output norms. Absorbing as above gives

$$
 Y\le C\mu(d^{-3}+h^{-1}D),\qquad
 h^2\|s''\|_2^\#\le C(Y+\mu(d^{-5/2}+D)).
 \tag{6}
$$

The last estimate follows directly from the optical equation since $\|O\|_2^\#\le CY$.

## 3. Propagation of the mean error

Fix $\sqrt{12}<P<\min(2\alpha+1,4)$. I claim that on (4), for $A$ sufficiently large and $h$ sufficiently small,

$$
 D\le (P/d+C)W+C\mu^2 d^{-3}.
 \tag{7}
$$

Here the additive $C$ multiplying $W$ is independent of the small pole distance. To control $B$, split it into the part independent of $s$ and the remainder $B_1$. The former equals $U A_+w$ with

$$
 U=\int_0^1\frac{a_*\exp(\theta h^2 A_+w)-1}{h^2}\,d\theta.
$$

For any $\varepsilon>0$ we have

$$
 \|U\|_\infty\le (1+\varepsilon)d^{-2}+C_\varepsilon,
 \qquad
 \|B_1\|_2^\#\le C h^2Y^2 .
 \tag{8}
$$

Indeed $(a_*-1)/h^2$ is bounded by $c^2/\sin^2 d$, and the remaining $O(d^{-3/2})$ fits the error allowance. The second inequality uses the quadratic remainder of cosh. The norm of $A_+$ on our weighted Hilbert space is at most $e^{h/2}$.

Here are details of the frequency split producing the constant. Let $\zeta=\xi+i\sigma$ and choose $\eta>0$ small. On $|h\xi|\le\eta$,

$$
 |\zeta|^2 |M^{-1} A_-| \le 12+\varepsilon
$$

in multiplier notation. In fact the inverse denominator before taking its reciprocal is $[c^2-\operatorname{sinc}^2(h\zeta/2)]/h^2 =1/3+\zeta^2/12+O(h^2(1+|\zeta|^4))$ where $\operatorname{sinc}(u)=\sin(u)/u$. The real part of the leading expression exceeds $|\zeta|^2/12$ by $7/24$. The relative error is uniformly small by taking $\eta,h$ small. The extra average has modulus at most $e^{h/2}$. On the complement $|M^{-1}|\le C_\eta h^2$ and $|\zeta M^{-1} A_-|\le C_\eta h$ by the sinc gap and decay, as in the proposal's §6.

Pair the derivative identity for $w$ with $w'$ on the two weighted Fourier lines. On the low frequencies estimate the $U A_+w$ term by placing **both** derivative multipliers on the inverse symbol in absolute value. Its contribution to $D^2$ is at most

$$
 (12+\varepsilon)e^{h/2}[(1+\varepsilon)d^{-2}+C_\varepsilon]W^2 .
$$

For $B_1$ the bound is $C h^2Y^2 W$. On the high frequencies the two terms together contribute at most $C_\eta h D[(d^{-2}+1)W+h^2Y^2]$. For the $\mu c^2 s'$ forcing the low and high derivative estimates together give

$$
 C_\eta\mu D(Y+h^2\|s''\|_2^\#).
$$

Solving the resulting quadratic inequality for $D$ yields a coefficient of $W/d$ as close to $\sqrt{12}$ from above as desired. Explicitly, $\sqrt{C h^2Y^2 W}\le\varepsilon W/d+C_\varepsilon h^2 dY^2$ and $C_\eta h d^{-2}\le (C_\eta/A)d^{-1}$. First take $\varepsilon,\eta$ small and then $A$ large. Thus, with an intermediate coefficient $P_0\in(\sqrt{12},P)$,

$$
 D\le(P_0/d+C)W+C(h^2 dY^2+\mu Y+\mu^2(d^{-5/2}+D)).
$$

Use (5) in the quadratic term and (6) in the linear term. Absorb $C(\mu^2/h+\mu^2)D=o(1)D$ into the margin between $P_0$ and $P$. This gives (7).

## 4. Starting, continuing and closing the bounds

At height zero (4) holds by assumption. Here $W=O(\mu^2)$, as follows. Write $U_*=(a_*-1)/h^2$. On the even subspace at height zero the operator $I-M^{-1}A_- U_* A_+$ has a uniformly bounded inverse on weighted $L^2$. For completeness, $M^{-1}$ tends in multiplier norm to $(1/3-\partial_y^2/12)^{-1}$ by the low-frequency expansion and high-frequency bound above. The product $A_- U_* A_+$ preserves parity by the centered location $y+h/2$ of $U_*$. The limiting smoothed multiplication is compact by local Rellich and decay, or by its exponentially decaying integral kernel after weighting. The products converge in operator norm because the averages and their Hilbert adjoints converge strongly to identity, $U_*\to\operatorname{sech}^2$ uniformly and the limiting inverse commutes with $A_-$. The limiting kernel of the identity minus this product consists only of multiples of $(\operatorname{sech}^2)'$ by the Wronskian proof in §7 of the proposal, so it is zero on the even subspace.

Apply the inverse just described to (1). The nonlinear mean remainder is bounded in weighted $L^2$ by $C(\|w\|_\infty W+h^2Y^2)$ after removing $U_* A_+ w$. The forcing $M^{-1}s'$ is bounded by $C(Y+h^2\|s''\|_2^\#)$ by the same frequency split. Absorb the small $\|w\|_\infty W$ term and use (5)–(6) at fixed initial $d$. This gives $W\le C\mu^2+C\mu^2 h^{-1}D$. Together with (7) at zero and $\mu^2/h=o(1)$ this proves the asserted starting bound.

Since $|W'|\le D$ for the height derivative (in the a.e. norm sense), Gronwall applied to (7) gives

$$
 W\le C\mu^2 d^{-P},\qquad D\le C\mu^2 d^{-P-1}.
 \tag{9}
$$

The weighted source integral is bounded since $P>2$. These improve the first two bounds in (4) by a factor tending to zero because $2\alpha>P-1$. Equation (5) improves the third since $\mu/h=o(1)$. For each fixed parameter pair (6) also controls $s'$ in $\mathcal X$ by interpolation. The local continuation statement therefore reaches $d=Ah$ without a first failure of (4).

## 5. Comparison at moving height

I use the optical identity from §§2–4 and 10 of the fixed proof. Set

$$
 ck=2\cos(k/2),\quad
 \lambda_0=\frac{k/h+\coth h\sin k}{1+\cos k},\qquad
 \Phi(y)=h\sum_{\pm}e^{ik(y/h\pm1/2)}
     \big(\tanh(y\pm h/2)-i\lambda_0\big).
$$

This is the bounded distorted mode for the optical operator with $a_*$ in place of 1. Pairing (1) with it on the real axis gives

$$
 \left| \int\Phi\,\mathcal R \right|
 = \frac{2\pi c^2}{h\sinh(\pi k/(2h))}
       \left(h\operatorname{csch}^2 h\,\sin k+k\coth h\right),
 \qquad
 \mathcal R=-c^2 w'+\frac{1+T^{-1}}{\mu}(O-a_*R).
$$

The right side is at least $c_0 h^{-2}e^{-\pi k/(2h)}$ for small $h$ by the exact residue evaluation. Translate the left integral to height $t=\pi/2-Ah$. As in the proposal this is legitimate by analytic continuation of translations and the weighted decay. Here

$$
 \sup_y|\Phi(y+it)|\le C_A e^{-kt/h},\qquad
 \|\mathcal R_t\|_1
 \le C(D+h^2 WY/\mu+h^6Y^3/\mu)=o(h^{-2}).
$$

Indeed $h\tanh(y\pm h/2+it)$ is bounded, the first two terms are $O(\mu^2 h^{-P-1})$ by (5), (9), and the last is $O(\mu^2 h^{-3})$. The exponential factors differ only by $e^{kA}$, a bounded factor for fixed $A$. This contradiction rules out the proposed subsequence.

The conclusion is a necessary contrast bound, with no existence claim on its other side. For near-equal-mass optical solvability see [Faver and Hupkes](https://arxiv.org/abs/1909.00770), for nonzero-ripple constructions see [their later paper](https://arxiv.org/abs/2207.05121), and for the different small-mass-ratio regime see [Lustri and Porter](https://arxiv.org/abs/1607.07065). [Issue #10155](https://github.com/OpenRSI-Foundation/physics-commons/issues/10155) cites this question in posing a different quadratic-force problem at fixed speed.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
