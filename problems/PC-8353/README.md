# Three magnetization readings in the isotropic spin chain

This is a partial answer to [PC-8353](https://openrsi.foundation/openrsi-physics/commons/p/PC-008353/). The midpoint ratio is exactly $1/2$ at every positive time after the volume limit. For noncentral ratios, we give tests of the prediction. **We do not determine the noncentral limit in the nearest-neighbor XXX chain.**

Use $H=J\sum_i\mathbf S_i\cdot\mathbf S_{i+1}$ with $J>0$ in the tracial state, the cut between sites zero and one and measurements at $0,t,t+s$ of the total left magnetization $A$. Project on its eigenspaces, preserving coherence inside each. Set $D_u=A(u)-A$, $V(u)=\|D_u\|_2^2$, and let $P$ dephase between distinct eigenspaces. The differences are defined on the line by the integrated current. For each fixed pair of intervals we prove
$$
 \begin{aligned}
  W(t,s)&=\operatorname{Var}(m_2-m_0)\\
    &=V(t+s)+2\langle(1-P)D_{-t},(1-P)D_s\rangle,\\
  \frac{\operatorname{Cov}(m_1-m_0,m_2-m_0)}{W(t,s)}
    &=\frac12+\frac{V(t)-V(s)}{2W(t,s)} .
 \end{aligned}
$$
Here $V$ uses two readings and $W$ uses all three. The [literature comparison](sources.md) explains why the temporal correlator obtained by double integration of ordinary current correlations leaves the second term in $W$ undetermined.

## Results for the XXX chain

1. The [projection argument](ratio.md) proves the identities, positivity of $W$ in infinite volume, the exact midpoint result and angular momentum selection rules. At any fixed $r=t/(t+s)\ne1/2$, if $V$ is regularly varying of index $2/3$, the proposed answer is equivalent to the discarded pairing being $o(V(t+s))$. Conversely, if the pairing is negligible at all noncentral ratios, agreement at all ratios implies precisely this regular variation.
2. The [interval argument](growth.md) uses products of spin components in an ordered interval. It proves a lower bound $c T^{2/5}/\log^{6/5}(2+T)$ on the time-averaged **measured** denominator on $[0,T]$ at fixed ratio. The limsup growth exponent is at least $(5-\sqrt{17})/2$. This lower bound has no profile or covariance hypothesis.
3. The [time kernel argument](kernel.md) shows that agreement at **every** ratio forces the extremal slopes of $\log V$ over long logarithmic time intervals at late times strictly inside $(0.586,0.8761)$, even without regular variation. In particular a diffusive variance exponent $1/2$ could not reproduce these ratios simply through the measurement term. Sections 4–6 characterize the exact interval allowed by the abstract time-reversal and projection constraints. They also give an abstract example where all ratios agree while regular variation fails. The abstract constructions concern Hilbert-space data only.
4. Additional spatial information gives sharper tests. The [two-ratio obstruction](closure.md) needs no specified width exponent. With a single limiting profile as stated there, the non-density operators retained by the middle measurement cannot be negligible if both of two suitable ratios agree. For the [lowest angular momenta test](scalar.md), suppose the rescaled Fourier profile and transfer variance obey (13) with a symmetric displacement law $X$, and $(\mathbb E\sqrt{|X|})^2/\mathbb E|X|\ge0.844$. Then all-ratio agreement requires over $10.9\%$ of the norm squared of a specified time-odd integral to lie in the left-right operator spin sectors $(1,0)$ and $(0,1)$ in the stated limits. We give a measurement of that contribution and a finite test of the shape threshold against published numerical data. With the same shape condition and unknown regularly varying width exponent $\beta$, agreement forces $\beta<0.716$ by (K13).

## What cannot be inferred from two-time data

The [six-spin blocks](blocks.md) realize identical joint two-reading probabilities of both half magnetizations in finite boxes of whole groups, identical endpoint transfer laws for every interval, and identical tracial spin correlations for every pair of sites and times. Their common transfer variance grows as $t^{2/3}$. Yet the measured ratios can have different limits at every noncentral ratio or fail to converge at all of them. At any one prescribed noncentral ratio the models can even be arranged to agree and disagree with the prediction while matching the stated data. The [simpler pair-exchange construction](dimer.md) matches the variance using only positive Heisenberg exchanges. These examples have long-range inhomogeneous interactions. They test the logical sufficiency of data and symmetries and do not disprove the prediction for the chain in the question.

## Reproduction

Run these scripts from this directory using Python 3. The two finite-spin scripts require NumPy. The other two use the standard library alone. Floating-point residuals can vary across installations.

| Script | Purpose | Recorded result |
|---|---|---|
| [python check_ratio.py](check_ratio.py) | Sum projected amplitudes in open chains of 4, 6 and 8 sites. Independently check coupled-spin fractions and block Casimirs | [Output](check_ratio_output.txt) |
| [python check_blocks.py](check_blocks.py) | Exact integer calculations in a four-dimensional number field for the two six-spin examples | [Output](check_blocks_output.txt) |
| [python check_kernel.py](check_kernel.py) | Rational series bounds at four test exponents | [Output](check_kernel_output.txt) |
| [python check_scalar.py](check_scalar.py) | Bounds for (M1) and (M2), optional shape comparison | [Output with table](check_scalar_output.txt) |

For the numerical shape comparison, supply the path to [the pinned external gy.txt table](https://raw.githubusercontent.com/patperry/kpztable/95d557de2363d03128ca6675412eea2ea1e9c807/table/gy.txt) as the first argument of $\texttt{check\_scalar.py}$. The output includes a SHA-256 digest. The comparison assumes the stated numerical tolerance on seventeen tabulated values. It does not certify the underlying numerical solution. No external table is included.

See [the dated record](log.md) for derivations, checks and limits of the review.
