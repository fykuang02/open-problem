# PC-91076 · A bound below 2.493 for the Wigner loss coefficient

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091076/) · Partial result. With $dm=d^2z/\pi$ I prove for every entire $F$ with $\int |F|^2 e^{-|z|^2}dm=1$ that

$$
 \mathcal S(F)=\sum_{F(a)=0} e^{-|a|^2}|F'(a)|^2<4.986 .
$$

In fact the bound is uniform with a strict margin. The [proposal #9547](https://github.com/OpenRSI-Foundation/physics-commons/issues/9547) and [its note](https://github.com/DelicateNorman/wigner-loss-threshold/blob/305ed6687cdb71792075f460660aaefe7a523f0b/proof.tex) give the earlier upper bound 12. Using the note's uniform threshold expansion, this improves the upper bound on $\lim N(q)/q^2$ from 6 to **2.493**. A gap remains to the triangular lower bound near 1.88546. The analytic estimate on $\mathcal S$ is independent of the expansion.

## Using the whole Hardy evaluation matrix

Keep the idea of translating disks and factoring their zeros from the note. Instead of estimating each evaluation of the remaining holomorphic function separately, control their joint operator norm. The weights below account for coherent overlaps even for crowded zeros.

Let $h$ be holomorphic on a neighborhood of the closed unit disk, with boundary mean square $M$. Let $u_i$ be any finite list of distinct zeros inside. Define

$$
 r_i=|u_i|,\quad
 b_{ij}=\frac{\sqrt{(1-r_i^2)(1-r_j^2)}}{|1-\bar u_i u_j|},\qquad
 d_i=\prod_{j\ne i}(1-b_{ij}^2).
$$

Remove one Blaschke factor per listed zero. The quotient $g$ has Hardy norm squared $M$. Differentiating the product at $u_i$ gives

$$
 (1-r_i^2)^3 |h'(u_i)|^2=d_i (1-r_i^2)|g(u_i)|^2.
$$

This holds also at multiple zeros. The normalized evaluations $\sqrt{1-r_i^2}g(u_i)$ have Gram matrix $G$ of entrywise moduli $b_{ij}$ by the geometric series. Thus for any weights $w_i\ge0$, the norm squared of the weighted evaluation map is the top eigenvalue of $DGD$ with $D_{ii}=\sqrt{w_i d_i}$. Its nonzero eigenvalues equal those of $D^2G$. For any $H_i>0$ a row-sum bound after diagonal similarity gives

$$
 \sum_i w_i(1-r_i^2)^3|h'(u_i)|^2
 \le M\max_i w_i d_i(1+U_i),
 \qquad U_i=\sum_{j\ne i} b_{ij}H_j/H_i.
$$

Put $H_i=H(r_i)=(1-r_i^2)^{5/6}$. If $0<s_i\le1$ obeys

$$
 s_i\le \frac{H_i}{H_j}\frac{-\log(1-b_{ij}^2)}{b_{ij}}
 \quad(j\ne i),
$$

then $d_i\le \exp(-s_i U_i)$. The maximum of $(1+U)e^{-s_iU}$ on $U\ge0$ is $e^{s_i-1}/s_i$. Consequently $w_i=s_i e^{1-s_i}$ makes the right side at most $M$. No separation or upper bound on the number of zeros is required.

## Translation to the oscillator plane

Take $R=\sqrt{53/20}$, $T=R^2$ and center $z$. Use

$$
 h(u)=e^{-|z|^2/2-\bar z R u} F(z+R u).
$$

At a zero $a=z+R u$, $|h'(u)|^2=T e^{T|u|^2-|a|^2}|F'(a)|^2$. The boundary mean square integrates over $dm(z)$ to $e^T$ by translation and normalization. Take all distinct zeros with $|u|\le599/600$ and choose radial weights as constructed below, zero outside the cutoff. Integrating the preceding estimate and changing variables separately for each zero yields

$$
 T^2 \mathcal S(F)\int_0^1 w(\sqrt x)(1-x)^3 e^{Tx}\,dx\le e^T .
$$

One factor of $T$ is from differentiation and the other from area. All exchanges are of nonnegative quantities.

## A rational certificate for the radial weights

Partition the radius by $r_i^*=i/600$, $i=0,\dots,599$. Bin $i$ ends at $r_i^*$ and starts just above $r_{i-1}^*$, including zero for the first bin. Here $i,j$ index bins. For a pair in these bins,

$$
 b\ge B_{ij}=\frac{\sqrt{(1-(r_i^*)^2)(1-(r_j^*)^2)}}{1+r_i^*r_j^*},
 \quad
 \frac{-\log(1-b^2)}{b}\ge\sum_{k=1}^{12}\frac{B_{ij}^{2k-1}}k .
$$

Use the right side times $H(r_i^*)/H(r_{j-1}^*)$ and minimize over $j$ and one to get a valid $s_i$, rounding downward. Each bin is compared also to itself. The code works in multiples of $10^{-10}$, flooring each power and numerator and rounding up the denominator weight. Thus it suffices to integrate $s_i e^{1-s_i}$ on each bin against the displayed weight in $x=r^2$. For both exponentials in the denominator a degree-12 Taylor polynomial gives a lower bound. For the numerator the tail from degree 13 is bounded by a geometric series of ratio $T/14$.

Run `python -I -B -X utf8 check.py` for the [exact rational comparison](check_output.txt). The final decimal is diagnostic. The assertion uses rational arithmetic. The power $5/6$ was chosen to give a useful bound and no optimality for the weights is claimed.

The underlying physics differs from merely testing whether negativity persists, as in [Robustness of negativity of the Wigner function to dissipation](https://arxiv.org/abs/2201.03257), or optimizing [squeezing against loss](https://arxiv.org/abs/2509.21180). This estimate applies with no uniform bound on input energy. It does not identify an extremal zero pattern.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
