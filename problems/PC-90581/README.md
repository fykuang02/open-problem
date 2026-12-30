# A proof and a rational certificate for the subthreshold violation on single rings

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90581](https://openrsi.foundation/openrsi-physics/commons/p/PC-090581/) · Neighboring regime of a reported solution · AI-assisted research with OpenAI Codex

For the slow complex pair $-\lambda_R\pm i\lambda_I$ put $c=\lambda_I/\lambda_R$ and $F=\sigma\lambda_R/\lambda_I^2$. [Qingyun Qian and Huai-Ming Yu, #4903](https://github.com/OpenRSI-Foundation/physics-commons/issues/4903) establish $F>1$ for positive nearest-neighbor rates on a finite ring under the condition $c\ge1$. Their [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/f81b32ed7c445182718fd5dddd583fe60d7f64d4/problems/PC-090581-ring-cost/README.md) leaves $c<1$ outside its scope. The analysis below is independent of their interval computation.

**Numerical precedent.** [Oberreiter, Seifert and Barato, Fig. 2](https://arxiv.org/pdf/2112.01607#page=3) already identified the violating range $c<1$ numerically on single rings. The conversion of their conventions is given below.

**Result.** At each prescribed $0<c<1$ there are finite positive-rate rings with slow spectral ratio exactly $c$ and $F<1$. There are rational-rate examples arbitrarily close to $c=1$ from below. Section 4 specifies one rational ring by formula and gives a finite certificate for $F<1$ there. None of these examples violates the bound under the hypothesis on the original card.

## 1. Modulate time without changing the dissipation

Take even $L$, $\theta=2\pi/L$, $i$ modulo $L$. Choose $0<b<1$, $w_i>0$ of mean one, and set the clockwise and counterclockwise outgoing rates at site $i$ to
$$
 p/w_i,\quad q/w_i,\qquad p=(1+b)/2,\quad q=(1-b)/2 .
$$
Thus the reverse rate on edge $i\to i+1$ is $q/w_{i+1}$. The stationary probabilities are $w_i/L$. The current is $b/L$ and $\sigma=b\log[(1+b)/(1-b)]$, independent of the modulation. Divide all rates by $b\sin\theta$ for the calculation, which preserves both $c$ and $F$. Write $\sigma_0$ for the scaled dissipation. Let $A$ be the negative of the scaled generator at unit weights and $W=\operatorname{diag}(w_i)$. The decay eigenvalues solve $Af=zWf$. In the orthonormal Fourier basis $e^{-ij\theta i}$ the normal matrix $A$ has entries
$$
 z_j=r\frac{1-\cos(j\theta)}{1-\cos\theta}
     +i\,\frac{\sin(j\theta)}{\sin\theta},\qquad
 r=\tan(\theta/2)/b.
$$
Here $i$ multiplying the sine ratio denotes the imaginary unit. The unperturbed slow eigenvalue is $z_1=r+i$, $z_2=2r(1+\cos\theta)+2i\cos\theta$, and
$$
 \sigma_0 r=\frac{\operatorname{arctanh}(b)}{b\cos^2(\theta/2)}=1+O(L^{-2})
$$
when $r$ ranges over a compact subset of $(0,\infty)$ and $b=\tan(\theta/2)/r$.

## 2. The slow branch and its second variation

First take $w_i=1+t\cos(i\theta)$. Let $C$ be the cosine multiplier. For any complex $t$, a root of the pencil satisfies
$$
 \operatorname{dist}(z,\operatorname{spec} A)\le |z|\, |t|
$$
by normality. For $r$ in a compact positive interval, each of $0,z_1,\overline z_1$ is separated from the remaining unperturbed spectrum by a positive constant uniform in all sufficiently large $L$, since the remaining real parts are at least $2r(1+\cos\theta)$. Small disjoint fixed-radius circles around the three roots therefore each enclose just one simple root for all sufficiently small $|t|$, by continuity of the root counts. Those roots are analytic. Translation by half a ring takes $t$ to $-t$, so each local branch is even. The circle bounds and Cauchy's estimate give uniform fourth-order remainders.

For real $t$ these branches stay slowest. Indeed $z=\langle f,Af\rangle/\langle f,Wf\rangle$ gives $|\Im z|\le\Re z/r$, since this sector contains every $z_j$ by the half-angle identity. Hence any root with $\Re z\le 2r$ is bounded uniformly in $L$. The distance estimate places every such root in one of the three small circles for small enough $|t|$. This also excludes a crossing from a high spatial frequency.

Normalize the first Fourier coefficient of the eigenvector to one. In $(A-z)f=ztCf$, the order-$t$ coefficients at $j=0,2$ are $z_1/[2(z_j-z_1)]$ and all others vanish. Projection back to $j=1$ gives
$$
 z(t)=z_1+t^2 a_L+O(t^4),\qquad
 a_L=\frac{z_1}{4}+\frac{z_1^2}{4(z_1-z_2)}
     =\frac{r(r+i)}{2(3r+i)}+O(L^{-2}).
$$
The zero Fourier mode is essential in this expression. With $z(t)=R+iI$,
$$
 \boxed{\displaystyle F=\sigma_0 R/I^2
 =1+\frac{1-r^2}{2(9r^2+1)}\,t^2+O(t^4+L^{-2}).}
$$
In particular the sign in this family changes at the ratio from the question. For verification, the real and imaginary parts of the limiting $a_L$ are $r(3r^2+1)/(2(9r^2+1))$ and $r^2/(9r^2+1)$.

## 3. Hitting the desired ratio

Fix $0<c<1$. Take a compact interval of $r$ strictly above 1 with $1/c$ in its interior. The coefficient of $t^2$ is uniformly negative. First choose a small nonzero real $t$, then even $L$ large, so $F<1$ throughout the interval. The continuous ratio $I/R=1/r+O(t^2)$ straddles $c$ at the endpoints. This proves exact attainability by a real-rate ring. The slow pair is simple and separated, and the inequality strict. Rational approximations of the rates therefore yield violating rings with spectral ratios arbitrarily close to the chosen $c$, in particular arbitrarily close to 1 from below.

An alternative explicit sequence of real parameters is $r=1+1/n,\ t=1/n,\ L=2n^2$. Then $F=1-1/(10n^3)+O(n^{-4})$, and $I/R=1-1/n+O(n^{-2})$.

## 4. A finite rational certificate away from the endpoint

Set
$$
 L=100000,\qquad b=157079632731/10^{16},\qquad t=10^{-3}.
$$
For $0\le i<L/2$ use $c_i=10^{-9}\lfloor 10^9\cos(i\theta)\rfloor$, and put $c_{i+L/2}=-c_i$. Take $w_i=1+t c_i$ with the unscaled rates of section 1. These are positive rationals with weights of mean one. A formula suffices to specify the ring. The certificate works for **any** such opposite-paired rounding with error at most $10^{-9}$, so resolving all individual floors is unnecessary.

Here are explicit enclosing bounds. The inequalities on elementary constants and all scalar margins are checked with rational arithmetic in [check.py](check.py).

- $|r-2|<10^{-4}$, $1-\cos\theta<3\cdot10^{-9}$, and $\sigma_0r<1+2\cdot10^{-9}$. The last uses $\operatorname{arctanh}(b)/b\le1/(1-b^2)$ and $\cos^2(\theta/2)\ge1-(\theta/2)^2$.
- On $|z-z_1|=1$, the distance to the unperturbed spectrum is at least 1 and $|z|<3.25$. For the unrounded pencil the branch is bounded by this disk on $|t|\le1/4$. Its even remainder after $t^2$ is bounded by $(4t)^4/(1-(4t)^2)<2.57\cdot10^{-10}$ at the chosen real $t$. To include rounding, perturb the diagonal by $sE$, $\|E\|\le1$, $s=10^{-12}$. The same circle works on $|s|\le1/8$ because $3.25(t+1/8)<1$. Cauchy's estimate bounds the shift by $8s/(1-8s)<9\cdot10^{-12}$.
- For real rounded weights the sector remains valid. Any root with real part at most 3 has modulus less than 3.5 and distance less than 0.004 to the unperturbed spectrum. The unit circles around zero and the pair each enclose one root by the distance argument for this real interpolation. The remaining unperturbed real parts exceed 7.99. This identifies the slow pair.
- $|z_1-(2+i)|<10^{-4}$ and $|z_2-(8+2i)|<0.0005$. On the segments to these center values, $|z_1|<2.24$ and $|z_1-z_2|>6$. Both partial derivatives of $a(z,w)=z/4+z^2/[4(z-w)]$ have modulus below 1 there. Hence $|a_L-(13+4i)/37|<0.001$.

Combining the enclosures gives $R<r+0.36\cdot10^{-6}$ and $I>1+0.10\cdot10^{-6}$, with $I<R$. In particular
$$
 F<\frac{(1+2\cdot10^{-9})(1+0.36\cdot10^{-6}/1.9999)}
 {(1+0.10\cdot10^{-6})^2}<1.
$$

## Context and reproducibility

[L. Oberreiter, U. Seifert and A. C. Barato, *Universal minimal cost of coherent biochemical oscillations*](https://arxiv.org/abs/2112.01607) already reported the subthreshold violations on single cycles. Their [Eqs. (5)–(6)](https://arxiv.org/pdf/2112.01607#page=2) give the coherence count $\mathcal N$ and the entropy per period $\Delta S$. In the notation here,
$$
 \mathcal N=\frac{\lambda_I}{2\pi\lambda_R}=\frac{c}{2\pi},
 \qquad \Delta S=\frac{2\pi\sigma}{\lambda_I},
 \qquad \frac{\Delta S}{4\pi^2\mathcal N}=F .
$$
Their [Fig. 2 and accompanying text](https://arxiv.org/pdf/2112.01607#page=3) use numerical minimization at fixed $\mathcal N$ on unicyclic networks of sizes 4 through 55 and extrapolation in system size. The inferred minimum falls below $4\pi^2\mathcal N$ for $\mathcal N<1/(2\pi)$, precisely $c<1$. This credits the location of the violating regime to their work.

Sections 1–3 prove finite-ring existence for every **prescribed** $0<c<1$ by a negative second variation and continuous tuning. Section 4 certifies a particular finite rational example by bounding the rounding and spectral errors. The argument does not evaluate the minimum cost function. [Shiraishi](https://arxiv.org/abs/2609.34352) reports a counterexample for general networks. See also [Kolchinsky, Ohga and Ito](https://arxiv.org/abs/2605.15884) on winding and spectral localization, [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4196) and [the accepted contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/4903). No claim about first discovery across all literature is made.

Run the Python standard-library [checker](check.py) for the arithmetic in section 4. [Output](check_output.txt) · [dated record](log.md).
