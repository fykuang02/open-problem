# A necessary numerical bound for the whole-plane limit

Set the distance between neighboring hexagon centers to one. For a compact planar loop $L$ let $D(L)$ be the larger of its two Cartesian spans, with a fixed choice of orthonormal axes. This is the diameter for the max norm. Fix a face center $o$ and define
$$
 N_r=\#\{L:\ L\text{ is a finite contour surrounding }o,\quad
                                      r\le D(L)<2r\}.
$$
Write $\mathbb E_{\rm pl}$ for the symmetric infinite-plane law in the question.

**Necessary condition.** If the proposed nested whole-plane $\mathrm{CLE}_4$ convergence holds, then
$$
 \boxed{\displaystyle
     \liminf_{r\to\infty}\frac{\mathbb E_{\rm pl}N_r}{\log 2}
                  \ \ge\ \frac1{\pi^2}=0.101321\ldots .}        \tag{I1}
$$
This test involves only counts of finite loops in bounded windows. In particular it does not require a scaling law for lattice perimeter. Under convergence with uniform integrability of these counts the limit exists with equality. The corresponding continuum intensity based on surrounding loops of $\mathrm{CLE}_6$ is $1/(2\pi\sqrt3)=0.091888\ldots$. We will use it as a comparison value only.

Here the convergence hypothesis means that at each macroscopic cutoff, in arbitrarily large bounded windows, the curves are matched with multiplicities up to uniform reparametrization error tending to zero, in law. We use cutoffs that almost surely have no limiting loop at the threshold. For the lower bound it suffices that every finite collection of interior limiting curves above the cutoff has distinct approximants. We can center the rescaling at $o$.

## 1. The continuum intensity

Consider a full-plane nested $\mathrm{CLE}_\kappa$ with $\kappa=4$ or $6$. Use the surrounding-loop sequence at zero in the sense of [Miller, Watson and Wilson, The CLE nesting field, Section 2 and Appendix A](https://arxiv.org/pdf/1401.0218#page=7), abbreviated MWW. For each of these loops put $c(L)=\log\operatorname{CR}(0,L)$, based on the component containing zero. The point process in the log conformal radius coordinate has intensity $1/\mathbb E T_\kappa$, where $T_\kappa$ is one logarithmic conformal radius decrement in the domain nesting process. We recall the justification to distinguish an ordinary gap law from the gap containing a prescribed scale.

In a disk of radius $R$ the negative log radii start from $-\log R$ and proceed by independent positive increments with the law of $T_\kappa$. The starting value is a domain boundary and is excluded from the count. The [coupling in MWW, Theorem A.1 and its proof on pp. 34–35](https://arxiv.org/pdf/1401.0218#page=34) makes the negative log radii coincide on any fixed bounded interval, with probability tending to one as $R\to\infty$, with those of the stationary renewal process for these increments. This process has intensity $1/\mathbb E T_\kappa$. For instance its stationary construction takes a gap of length-biased law across zero and places zero uniformly within it, continuing independently by ordinary gaps on the two sides. Equivalently take the ordinary two-sided process with a point at zero, integrate translations by a displacement from zero to the next point, and normalize by the mean gap. Translating any test interval and summing over the successive gaps tiles the line in expectation by the index-shift invariance of the ordinary process, giving the stated intensity.

To pass to full-plane CLE, use the same appendix's coupling of the disk and full-plane samples in the restriction at a fixed ball about zero. Choose the ball radius larger than the largest conformal radius of interest, with a fixed margin. A surrounding loop with smaller conformal radius cannot contain that ball in its zero component by domain monotonicity. It therefore lies inside the restriction just within the innermost surrounding loop enclosing the ball. The conformal identification fixes zero and multiplies these conformal radii by the same factor tending to one in probability. Couple both comparisons through the disk sample. The counts are then sandwiched between renewal counts in slightly contracted and expanded intervals, with failure probability tending to zero. The stationary process has no atoms at deterministic endpoints. This identifies the law of the full-plane counts for the interval. In particular this argument transfers a distribution, without assuming uniform integrability of the counts in the approximating disks.

By [Schramm, Sheffield and Wilson, Theorem 1 and (3)](https://arxiv.org/pdf/math/0611687#page=2), near $t=0$,
$$
 \mathbb E e^{t T_\kappa}
  =\frac{-\cos(4\pi/\kappa)}
   {\cos\big(\pi\sqrt{(1-4/\kappa)^2+8t/\kappa}\big)} .
$$
Differentiation gives $\mathbb E T_4=\pi^2$ and $\mathbb E T_6=2\pi\sqrt3$.

Replace $c(L)$ by $d(L)=\log D(L)$. Both coordinates shift by exactly the same amount under dilation. For $I=[0,b)$ with $b>0$, stationarity under dilation and nonnegativity give
$$
 \begin{aligned}
 \mathbb E\#\{d\in I\}
  &=\sum_{j\in\mathbb Z}\mathbb E\#\{d\in I,\ c\in I+jb\}\\
  &=\sum_{j\in\mathbb Z}\mathbb E\#\{d\in I-jb,\ c\in I\}
    =\mathbb E\#\{c\in I\}=\frac b{\mathbb E T_\kappa}.
 \end{aligned}                                                  \tag{I2}
$$
This argument needs no independence of the gap from the shape and no moment estimate for the ratio of diameters to conformal radii. It also applies to any positive finite measurable size homogeneous of degree one. In particular no deterministic value of $D$ has positive mass among surrounding loops.

## 2. Passage from curves to the test

Use $\kappa=4$. All the surrounding curves with $1<D<2$ lie in a fixed square about zero, and there are finitely many almost surely by (I2). They are simple, avoid zero and have nonzero winding there. Each such winding persists under uniform perturbations of the curve by less than its distance from zero, by the straight homotopy. The span varies continuously under this perturbation. Thus for any fixed integer $k$ the presence of at least $k$ such distinct curves forces the presence of at least $k$ approximating surrounding curves, in the lower semicontinuity sense. The window and diameter cutoff in the hypothesis can be taken strictly larger and strictly smaller, respectively, than needed for these curves.

Apply the lower probability bound under weak convergence to these events and sum over $k$ using Fatou. Taking $b=\log 2$ in (I2) gives (I1). For the equality statement use full matching of the macroscopic curves. There are almost surely no loops through zero or at either threshold relevant to this test. A lattice curve contributing to the count cannot escape the observation square. Hence the counts converge in distribution, so uniform integrability suffices. The argument for (I1) only uses simple limiting curves, and makes no claim about continuity of hulls at nonsimple curves.

The same hypothesis also implies absence of a bi-infinite path. If a specified honeycomb vertex lies on one, no finite contour surrounds that vertex. For any $\varepsilon>0$ choose a finite log-scale window so a surrounding $\mathrm{CLE}_4$ curve occurs with probability at least $1-\varepsilon$ by full-plane nesting. The preceding approximation forces a surrounding lattice loop with limiting lower probability at least $1-\varepsilon$, also for the specified vertex whose rescaled distance from the origin tends to zero. Let $\varepsilon$ tend to zero and take a countable union over vertices.
