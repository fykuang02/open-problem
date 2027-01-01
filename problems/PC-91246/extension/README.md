# PC-91246 · A single transport peak in three parameter regions

**Partial result for external review.** Consider the [equal-rate flashing sawtooth](https://github.com/OpenRSI-Foundation/physics-commons/issues/11147) on a unit period with bare diffusivity one and zero load. When ON, the potential rises linearly from zero to height $H>0$ over width $0<a<1/2$ and returns linearly to zero over width $b=1-a$. When OFF it is flat. Let $f>0$ be the transition rate in each direction and $J$ the stationary signed velocity in the positive coordinate direction.

## Main theorem

There exist constants $0<H_{\rm w}<H_{\rm d}<\infty$ and $0<a_{\rm n}<1/2$ such that **any one** of the following conditions suffices.

| Region | Parameter that may vary freely | Proof |
|---|---|---|
| $0<H<H_{\rm w}$ | Every shape $0<a<1/2$ | [Weak heights](weak.md) |
| $H>H_{\rm d}$ | Every shape $0<a<1/2$ | [Deep wells](deep/README.md), [vanishing width](deep/shrinking.md), [near symmetry](deep/symmetric.md) |
| $0<a<a_{\rm n}$ | Every height $H>0$ | [Bounded heights](shape/README.md) combined with the deep-well result |

In these regions the current is strictly positive, has one critical point $f_*$, and satisfies
$$
 J'(f)>0\quad(0<f<f_*),\qquad J''(f_*)<0,\qquad J'(f)<0\quad(f>f_*).
$$
The derivatives here are in switching rate. The constants are existential. The remaining question concerns intermediate heights and widths bounded away from zero, including shapes arbitrarily close to symmetry. At exact symmetry the current is identically zero, outside the question.

**How the uniform statements fit together.** First the narrow-branch proof works uniformly for $0<H\le M$ for each finite $M$. For $M=1$ this resolves the singular endpoint needed in the weak-height proof. Independently, the deep-well estimates treat every sequence $H\to\infty$ by taking a subsequence with $a$ converging to zero, an interior point or $1/2$. Excluding failures along each type of sequence gives a single finite $H_{\rm d}$. Now take $M=H_{\rm d}$ in the narrow-branch result. Its width threshold works for the entire height axis because larger heights are covered already. These arguments require no interchange of fixed-shape limits.

## Where the peak occurs

For $a\downarrow0$ with $0<H\le M$, the [two-term expansion](correction.md) gives
$$
 a f_* = \frac{5H}{8(\coth(H/2)-2/H)} + C_1(H)\sqrt a + O_M(a).
$$
The first coefficient approaches $15/4$ at weak height. At $H=4$ its value is approximately $4.65276663$, and $C_1(4)\simeq 5.457215$. The short side and the long side of the sawtooth compete on this scale. The first correction can be computed from the pure second derivatives at the two limiting boundaries because the mixed product stays fixed when frequency varies.

The [large-height crossover](deep/shrinking.md) uses a different limit. When $a\to0$ and $H\to\infty$ together, $a f_*/H\to5/8$ if $aH\to0$, whereas $a^2 f_*\to4$ if $aH\to\infty$. At finite positive limiting $aH$, the minimum of the strictly convex series in Section 4 of that proof determines the peak. The bounded-height error term above is not used for unbounded $H$.

## Comparison and dependencies

- [Yue Ma, #12477](https://github.com/OpenRSI-Foundation/physics-commons/issues/12477) proves all-frequency strict unimodality at high barriers uniformly on compact shape intervals inside $(0,1/2)$. [Zequn Xie, #16311](https://github.com/OpenRSI-Foundation/physics-commons/issues/16311) proves a shape-independent weak-barrier theorem and the leading bounded-height small-width peak law in a local frequency window. We do not claim these results as new. We cover both shape endpoints uniformly at high barriers, exclude all competing peaks at sufficiently small width for every height, and give the explicit next term and the joint deep-well crossover. See the fixed versions · [Ma, proof](https://github.com/yuema137/physics-commons-tasks/blob/c96a01b1e476875b81dc6fdf3154efb9585ce51a/results/pc-091246-deep-sawtooth/PC-91246-r1-v1.md) · [Xie, proof](https://github.com/zqxie77/physics-commons/blob/0588ebe65415b85f4a399a3c462776bc0eeec4c5/solutions/zqxie77/PC-91246/submission/proof.md).
- [Zhang and Cui, proposal and analysis](https://github.com/DelicateNorman/flashing-ratchet-resonance/blob/b745916a45cb8220228d1ee2c61c942a67aa082b/proof.md) established endpoint slopes and eventual uniqueness of the global maximum in two deep-well limits. We use their stationary model, fast-switching identity and spatial modes. The new estimates control the derivative even at escaping frequencies, thereby excluding smaller secondary extrema.
- [Sun, #12148](https://github.com/OpenRSI-Foundation/physics-commons/issues/12148) and the [linked proof](https://github.com/DavetheSlayer/physics-commons-solutions/blob/123046c267e7a3658c467d0ee8b4b88203839c75/pc-91246/proof.md) give weak-height single-peakedness with a shape-dependent threshold and $15/4$ for the limiting weak-height profile. We do not claim either as new. Our [earlier fixed-shape note](https://github.com/fykuang02/open-problem/blob/307224be32682a7b0a8bcf2786796c469beb978c/problems/PC-91246/README.md) supplies the moment proof for the cubic profile used in [the uniform extension](weak.md).
- Each proof defines its local variables. In particular the narrow-branch proof uses $t=\sqrt{2f}$, whereas the deep-well proofs use $w=\sqrt f$ and $t=H/w$. The two notations are local to those files.

## Reproducibility

With Python 3.14.0 and mpmath 1.3.0, run the following from this directory.

~~~text
python -I -B -X utf8 check.py
python -I -B -X utf8 deep/check.py
python -I -B -X utf8 deep/check_limits.py
~~~

1. [Rate derivative and peak test](check.py) · [output](check_output.txt). A seven-variable matching calculation compares five heights and three shrinking widths per height against both peak terms. It also checks the reflected current and compares derivatives with centered differences. The rate grid is a diagnostic.
2. [Deep-well matching and independent propagation](deep/check.py) · [output](deep/check_output.txt). This compares the spatial modes to direct matrix propagation and tests fast cancellation.
3. [Crossover and symmetry tests](deep/check_limits.py) · [output](deep/limits_output.txt). These include small $aH$ and asymmetry as small as $10^{-30}$.

The calculations test formulas at finitely many points. The derivative bounds and limiting arguments carry the theorem. See the [research record](log.md) for scope and attribution.
