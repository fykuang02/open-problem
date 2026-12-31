# A relative entropy integral and a certified interval for the fifth-order tuning gain

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI Codex assisted with research, derivation, writing and checks.

[PC-91034](https://openrsi.foundation/openrsi-physics/commons/p/PC-091034/) · [Work summary](log.md) · [Python check](check.py) · [Recorded output](check_output.txt)

**Additional evaluation.** For the thermoelectric dot chain, assuming the transfer theorem of [#12491](https://github.com/OpenRSI-Foundation/physics-commons/issues/12491) and the reported interval for the edge constant $m$ from [#9216](https://github.com/OpenRSI-Foundation/physics-commons/issues/9216), I find
$$
 0.00039488263<C_*=\lim_n n^5(L_n^{\rm a}-L_n^{\rm f})<0.00039488383.
$$
The existence and positivity of this limit were already proved in #12491. [Qian #10035](https://github.com/OpenRSI-Foundation/physics-commons/issues/10035) previously reported a numerical estimate of about 0.000394883672 in a conditional argument. See also [#10046](https://github.com/OpenRSI-Foundation/physics-commons/issues/10046) for strict improvement at finite length. The result here removes outer factors from the evaluation. It also gives a stability inequality for the functional. This calculation concerns unrestricted contact rates, distinct from [#15813](https://github.com/OpenRSI-Foundation/physics-commons/issues/15813).

## Identity

Write $w=(1-x^2)v$, $e(x)=(v(x)+v(-x))/2$, $a(x)=v(x)/e(x)-1$ and $\alpha=a(1)$. Write $\langle\cdot\rangle$ for normalized circle average with $z=e^{i\theta}$, $x=\cos\theta$. For $|b|,|c|<1$ put
$$
 K(b,c)=\tfrac12\sum_{\pm}(1\pm b)\log\frac{1\pm b}{1\pm c}.
$$
Then
$$
 \boxed{C_*=4m e(1)\left\langle\frac{K(\alpha x,a(x))}{1-x^2}\right\rangle.} \tag{1}
$$
In particular the defect controls $2m e(1)\langle (a(x)-\alpha x)^2/(1-x^2)\rangle$ from below since the second derivative of $K$ in its first variable is $1/(1-b^2)\ge1$. For any positive analytic weight the same identity applies to the outer-factor functional, without asserting the chain asymptotics for that weight.

To see this, use [the fixed proof, equation (1)](https://github.com/yuema137/physics-commons-tasks/blob/67e16f7a350632bd3bd6a3af7a756e0409c9c7ed/results/pc-091034-edge-transfer/transfer.tex). Let $D=d_v/d_e$ be the ratio of its outer factors, so $|D|^2=1+a(x)$. Let $p=A+Bz$ interpolate $r_\pm=D(\pm1)=\sqrt{1\pm\alpha}$. Then $A>|B|$ and $|p|^2=1+\alpha x$. Put $R=(D-p)/(1-z^2)$, analytic past the closed disk. Substituting in the transfer formula gives $C_*=16m e(1)\langle |R|^2\rangle$.

Expand $|D|^2-|p|^2$, divide by $|1-z^2|^2$ and average. The left side vanishes by oddness in $x$. Hence
$$
 \langle |R|^2\rangle
 =-2\left\langle \Re\frac{-R(z)(Az^2+Bz)}{1-z^2}\right\rangle
 =-\tfrac12(r_+R(1)+r_-R(-1)).
$$
For the last equality subtract the simple pole terms with coefficients $-r_\pm R(\pm1)/2$ multiplying $1/(1\mp z)$. Each has real-part boundary average half its value at zero. The regular remainder obeys the mean-value property, and the original fraction is zero at zero.

Finally set $F=\log(D/p)$ with the real branch on the diameter. We have $F(\pm1)=0$. The Poisson formula, divided by $1-r$ on taking $r\uparrow1$ at the two ends, gives
$$
 \mp F'(\pm1)=\frac12\left\langle
 \frac{\log[(1+a(x))/(1+\alpha x)]}{1\mp x}
 \right\rangle .
$$
Dominated convergence holds since the log vanishes linearly or faster in $1\mp x$. Substitution of $R(\pm1)=\mp r_\pm F'(\pm1)/2$ and averaging the two signs of $x$ now gives (1).

## Certification

With $u=(3+x)/2$, $y=(1+x)/2$ the analytic weight is
$$
 v(x)=\frac{e^u}{8(1+e^u)(1+e^{2+x})}\int_0^1 e^{sy}\,ds.
$$
Use the midpoint circle rule with 1024 nodes. For $|\Im\theta|\le0.04$ the complex cosine lies within 0.042 of $\cos(\Re\theta)$. On each joining segment $|(\log v)'|<2.1$. Indeed the logarithmic derivatives of the first logistic factor and the second inverse factor have moduli at most 0.5 and 1, and the integral contributes at most $0.5/\cos(0.021)$. Thus both reflected weights and their mean vary by less than 10 percent relative to the real values. On the real interval $1/300<v<1$ directly, and the script checks $|\alpha|<1/2$. Consequently the logarithms in (1) continue analytically with modulus below 12 by taking separate logs of the positive-real-part factors. The quotient is regular at the removable endpoint zeros. On either strip boundary $|\sin\theta|\ge0.04$, giving the generous bound 50000 on the quotient. Shifting the Fourier contour gives a midpoint error at most $10^5/(e^{40.96}-1)<10^{-12}$.

The script generates the 512 distinct cosine values by half-angle radicals, uses integer interval arithmetic with unit $10^{-45}$, and encloses the exponential quotient through degree 60 and logarithms by the atanh series. The omitted positive exponential-quotient tail is at most $2\cdot 3^{61}/62!$, and the two-sided log error is below one unit for the checked arguments. It then uses $[33.3043,33.3044]$ from [Zhang and Cui, equation (2)](https://github.com/DelicateNorman/aligned-dot-thermoelectric/blob/316a523bb9822cc161f0112658dea8905b44fd32/proof.tex). This last enclosure is an input, not recomputed here.
