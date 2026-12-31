# Flux-dependent first leakage and a loss-tuned reversal of the edge-pair centroid

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-7214](https://openrsi.foundation/openrsi-physics/commons/p/PC-007214/) · [Work log](log.md) · [Check](check.py) · [Output](check_output.txt)

Research note for expert review. OpenAI Codex assisted with the comparison, derivation, writing and checks.

Use the local two-photon input and ideal time-bin interaction of Yixiong Chen #7406 in the [Lin–Yi–Xue magnetic walk](https://arxiv.org/abs/2212.00387). For any flux the first possible departure from the strip $|x|\le2$ occurs at step three. I obtain its exact dependence on collision phase. It can be **enhanced or suppressed**, depending on flux. At flux magnitude $1/3$, a phase $\pi/2$ reverses the sign of the step-three mean position along the wall among surviving edge pairs for sufficiently small positive longitudinal loss, relative to the same input with zero phase. The effect is a finite-time centroid, with no inference of a reversed asymptotic group velocity.

## Protocol

Use the infinite lattice or a box containing the causal cone, without wrapping. A photon starts in the origin bin with coin $(1,i)/\sqrt2$. Put two photons in that same orbital. Work in symmetric ordered coordinates, so that summing over both orders gives the correct bosonic probability. At the start of every step multiply the amplitude by $e^{i\theta}$ if both position **and coin** agree. Next apply a Hadamard coin, an $x$ shift by $2a-1$ for coin $a$, another Hadamard, a magnetic phase $e^{i(2m-1)\phi |x'|}$ for the new coin $m$ at the updated coordinate $x'$, and a $y$ shift by $2m-1$. Here $\phi=2\pi\alpha_0$ for flux $+\alpha_0$ on the left and $-\alpha_0$ on the right. Passive amplitude factors after each shift are $1,e^{-2\gamma_j}$ for coin zero and one, with $\gamma_j\ge0$. All pair statements with loss condition on both photons surviving.

## A loss identity at every step

Write $X=x_1+x_2,\ Y=y_1+y_2$ and $E$ for both photons ending in the edge strip. Relative to the lossless terminal probability, the unnormalized surviving probability at step $t$ is multiplied by
$$
 \exp[-4t(\gamma_x+\gamma_y)-2\gamma_x X-2\gamma_y Y].
$$
Each path has exactly $(2t+Y)/2$ positive $y$ shifts and likewise for $x$, so all interfering paths have the same loss factor. The argument extends to any photon number with $2t$ replaced by $Nt$ in counting shifts and any occupation-diagonal phase. In particular
$$
 \partial_{\gamma_y}\langle Y\rangle_E=-2\,\operatorname{Var}_E(Y)
$$
at fixed transverse loss. Any positive initial bias crosses zero exactly once if negative $Y$ has nonzero weight.

The lossless mirror behavior reported in #7406 follows from complex conjugation, $y$ reflection and coin exchange on both photons. This antiunitary preserves the initial ray and sends $\theta$ to $-\theta$. Coin exchange intertwines the $y$ translation after reflection and cancels the conjugation of the magnetic phase. Through the two Hadamards flanking the $x$ shift it becomes a diagonal sign commuting with that shift. Thus at $\theta=0,\pi$ the lossless $Y$ distribution restricted to $E$ is symmetric even after weighting by transverse loss alone. Consequently the conditional mean is nonpositive for every positive $\gamma_y$, strictly negative whenever nonzero $Y$ occurs. The sign rule also holds for a pooled equal mixture of $\pm\theta$ shots before postselection.

## Exact third step

Without loss, let $\ell$ denote the probability that a uniformly chosen photon is outside the strip. Put $c=\cos\theta$. At step three,
$$
 \ell=\frac14+\frac{\cos(2\phi)}{64}(4+3c+\cos(2\theta)),\qquad
 \ell(\theta)-\ell(0)=\frac{\cos(2\phi)}{64}(c-1)(2c+5).
$$
The excess has opposite signs at flux magnitudes $1/3$ and $1/12$ for all nontrivial phases. At the latter flux this is a statement about the geometric strip, without assuming an isolated topological edge band there. The total mean $Y$ vanishes at this step, but
$$
 \mathbb E[Y\,{\bf1}_E]=-
 \frac{7\sin\theta\sin(2\phi)+(\sin\theta+\sin(2\theta))\sin(4\phi)}{64}.
$$
At $\phi=2\pi/3,\ \theta=\pi/2$ this is positive. More precisely, in order $Y=-6,-4,\ldots,6$ the lossless probabilities on $E$ multiplied by $16384$ are
$$
 (160+32\sqrt3,\ 704,\ 2576-288\sqrt3,\ 3040,\
 2576+288\sqrt3,\ 704,\ 160-32\sqrt3).
$$
For $\gamma_x=0$ let these weights be $w_y$. The unique reversal solves $\sum_y y w_y e^{-2\gamma_y y}=0$, numerically $\gamma_y\simeq0.0121074744$. Below this value and above zero, the interacting centroid on $E$ is positive. The noninteracting centroid is negative. Indeed nonzero $Y$ occurs already for the noninteracting product, as can be seen from the path sum below. Above the reversal both are negative. The pair centroid is $Y/2$.

### Finite algebra verifying the formulas

For an explicit derivation keep the coefficients in $u=e^{i\theta},v=e^{i\phi}$. Start with the four coin coefficients $i^{c+d}$ at the origin, omitting the factor $1/2$. For each ordered input $(x,y,c),(X',Y',d)$, choose intermediate coins $a,b$ and terminal coins $m,n$. Add its coefficient at the shifted output with multiplier
$$
 (-1)^{a(c+m)+b(d+n)}u^{\mathbf1_{\rm identical}}
 v^{(2m-1)|x+2a-1|+(2n-1)|X'+2b-1|}.
$$
The omitted denominator after $t$ steps is $2\cdot4^t$. For each terminal pair form the autocorrelation of its coefficient array (differences of the two powers), multiplying by the desired weight before summation. At $t=3$ the leakage coefficients are $4096$ at $(0,0)$, $512$ at $(0,\pm2)$, $192$ at $(\pm1,\pm2)$ and $64$ at $(\pm2,\pm2)$. The edge moment coefficients at $(\pm1,\pm2),(\pm1,\pm4),(\pm2,\pm4)$ are $448,64,64$ times the product of the signs. All other coefficients vanish. Dividing by $16384$ and pairing conjugates yields the displayed formulas. The attached finite check implements these sums with Gaussian integers exactly representable at this size, and uses floating point for the final root only.

## Sources and reproduction

[#7406](https://github.com/OpenRSI-Foundation/physics-commons/issues/7406) ([Schuture, fixed text](https://github.com/Schuture/physics-commons-solutions/blob/6739b419ff5f55622e3a6abffca92644d5c782a7/swarm/PC-007214/solution.md))

Run `python -B -X utf8 check.py` here with assertions enabled. Only the Python standard library is needed.
