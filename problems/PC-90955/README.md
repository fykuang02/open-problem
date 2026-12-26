# PC-90955 · An orbit deficit for periodic molecular tubes with a single prime resonance

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090955/) · [Zhang and Cui, pinned note, (4), (8) and Section 9](https://github.com/DelicateNorman/patterned-knudsen-tubes/blob/1a7001cdac3b5fd48234163cc23971e0eb732d82/proof.pdf)

**Partial result.** At any fixed positive pitch, the limiting coefficient is strictly below $4/3$ if at most one denominator above one has nonzero gap sum. This allows any prime, any number of bands and unequal real endpoints. More generally the inequality below charges an explicit cost to *each* denominator separately, without any assumption on the others. It does not add the costs across different denominators.

Write $A$ for the open mirror set in one unit phase circle, of measure $a=1/2$. For each integer $p\ge2$ put
$$
 B=\bigcap_{j=0}^{p-1}(A+j/p),\quad m=|B|,\quad \delta=a-m.
$$
Thus $\Phi_1$ is the sum of squares of the component lengths of $A$ and $\Phi_p$ that of $B$. Take the bands as in the pinned formula, with isolated endpoint conventions immaterial. We prove
$$
 \Phi_1+(p-1)\Phi_p
 \le \frac14-\frac{m\delta}{(1-m)^2}
 \left[m^2-\frac32m+1-\frac{(1-m)(2-m)}p\right].
 \tag{1}
$$
The bracket is at least $m^2/2$ by $p\ge2$. Equality with $1/4$ requires either one mirror interval or exactly $p$ equally spaced identical mirror intervals, ignoring null changes to the band specifications.

## Geometry of a full orbit

The periodic mask $B$ has mass $m/p$ in any arc of length $1/p$. In an interval $I$ of length $w$, peel off full periods. The remaining piece of length $r<1/p$ has mass at most $\min(r,m/p)$, so
$$
 |B\cap I|-mw\le\min(r,m/p)-mr\le m(1-m)/p .
$$
For each mirror component $I_i$ write $w_i=|I_i|$ and $e_i=|I_i\setminus B|$. Hence
$$
 w_i\le m/p+e_i/(1-m)\le v:=m/p+\delta/(1-m).
$$
Multiplying the first bound by $w_i$ and summing gives
$\Phi_1\le am/p+v\delta/(1-m)$.
A component of $B$ has length at most $m/p$ because $m<1$ and the component translates into $p$ distinct components. Thus $\Phi_p\le m^2/p$. Substitution and expansion give (1). For $0<m<a$ the deduction gives strict loss. At $m=0$ use equality for the sum of squares with fixed sum. At $m=a$ saturation requires every component of $B$ to have length $m/p$ and $A=B$ up to null sets. These patterns do saturate the geometric bound.

## Consequence at every fixed pitch

Suppose the only possible denominators are $1,p$. A nonempty open orbit mask for a composite denominator gives such a mask at each divisor, so the nontrivial denominator must be prime. Since $B\subset A$, splitting or shortening components gives $\Phi_p\le\Phi_1$. In the notation of Zhang and Cui the coprime sum at prime $p$ subtracts just the multiples of $p$. By their fixed-pattern formula (8) the coefficient at pitch $P$ is
$$
 2(\Phi_1-\Phi_p)R(P)+2p\Phi_p R(P/p),\qquad
 R(h)=h\sum_{k\ge1}g(kh).
$$
Their (4) gives $0<R(h)<8/3$, with limit $8/3$ at zero. Therefore the coefficient is strictly below $(16/3)(\Phi_1+(p-1)\Phi_p)$, with (1) giving a pitch-independent margin whenever $0<m<1/2$. With only denominator one the same argument just uses $\Phi_1$. For example a single diffuse interval of length at least $1/3$ precludes every denominator $q\ge3$, even with arbitrarily complicated patterns on the rest of the circle.

The conclusion goes beyond the finite equal-cell test in the proposal. For any odd prime $p$, start with $p$ equal intervals of width $1/(2p)$ centered on the grid. Change the centers and widths by moving boundaries of paired mirror and diffuse intervals so the pattern remains complementary under the half-turn. This preserves measure and excludes every even orbit. Concretely shift one right endpoint and its antipodal left endpoint by the same sufficiently small positive irrational amount. For $p$ odd these endpoints were antipodal before the shift, and the $p$-mask retains a positive interval by continuity. The image under multiplication by $p$ stays inside an arc shorter than $2/3$, excluding odd $q\nmid p$. This gives genuinely unequal examples for arbitrarily large primes.

The result uses the proposers' long-tube limit as input. Neither combinations of several nontrivial denominators nor general designs varying with length are settled here.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
