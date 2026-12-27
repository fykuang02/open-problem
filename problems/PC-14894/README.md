# PC-14894 · An exact certificate of a Coulomb concavity defect at twelve points

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014894/) · [Nerattini, Brauchart and Kiessling](https://arxiv.org/pdf/1307.2834#page=10)

**Partial result.** For the average over distinct unordered pairs on the unit sphere I prove
$$
 e_{11}(1)+e_{13}(1)-2e_{12}(1)>59\cdot10^{-6}.
 \tag{1}
$$
The sign also holds for every Riesz exponent $|s-1|\le 5\cdot 10^{-6}$. The certificate uses a row count that applies for every size and every configuration. At every point the number of other points having inner product at least $4/25$ with it is either at most four or at least five. Keeping this integer split in a degree-ten harmonic bound suffices. Dropping integrality permits fractional distance distributions through the same degree whose second difference relative to the icosahedron has the opposite sign.

The icosahedron enters only as a trial configuration at twelve points. The proof does not relate the defect to a number-theoretic property of twelve or to restrictions on triangular arrangements. Recent preprints on [eleven charges](https://arxiv.org/abs/2612.10505) and [thirteen charges](https://hexagonmath.org/pdf/2612.01219v3) report optima that already imply the Coulomb sign using the icosahedron as a trial configuration. The contribution here is an independent, exact certificate, an explicit comparison with fractional rows and an interval of exponents. Neither reported optimum is used.

## 1. A bound that retains row integrality

Let $n=11$ or $13$, $t_{ij}=x_i\cdot x_j$, $F(t)=(2-2t)^{-1/2}$. The energy is the mean over rows of $\sum_{j\ne i} F(t_{ij})/(n-1)$. Coincidences have infinite energy and can be omitted. For the Legendre polynomials $P_l(1)=1$ set
$$
 R_{il}=1+\sum_{j\ne i}P_l(t_{ij}).
$$
By the spherical harmonic addition formula, $P_l(t_{ij})$ is the inner product of real unit vectors $\phi_l(x_i),\phi_l(x_j)$ of normalized harmonic evaluations. Taking the inner product of each such vector with their sum shows
$$
 \sum_i R_{il}=\left\|\sum_i\phi_l(x_i)\right\|^2
 \ge \frac1n\sum_i R_{il}^2.
 \tag{2}
$$
This distributes a **global** nonnegative harmonic contribution back to the rows.

Choose nonnegative common coefficients $a_l$ for $1\le l\le10$. For each of two types of rows choose separate $y_l,v,w$, with $y_l=0$ whenever $a_l=0$. Denote the count of $t_{ij}\ge4/25$ in row $i$, excluding $j=i$, by $k_i$. Use the first type for $0\le k_i\le4$ and the second for $5\le k_i\le n-1$. Require for each type
$$
 F(t)\ge c+\sum_{l=1}^{10}(a_l-y_l)P_l(t),\quad
 c=\begin{cases}v&-1\le t\le4/25,\\ w&4/25\le t<1.\end{cases}
 \tag{3}
$$
Both inequalities are checked at the common endpoint.

Sum (3) over each row and then over all rows. The common $a_l$ allow (2) to be applied once per degree. Use
$a_l R_{il}^2/n-y_l R_{il}\ge -n y_l^2/(4a_l)$
for the row-specific $y_l$, interpreting $0/0$ as zero here. The row scores are therefore
$$
 B_n(k)=\frac{(n-1-k)v+kw-\sum_l a_l+\sum_l y_l
             -\frac n4\sum_{l:a_l>0} y_l^2/a_l}{n-1}.
 \tag{4}
$$
The energy is at least the **mean** of the scores over the rows, hence at least their minimum over the allowed integer counts. Individual energy rows need not dominate their scores. No assumption of symmetry, stationarity, or a local minimum is used.

## 2. Exact certificate

Here are the data, **all divided by** $10^8$. Each group starts with the common $a$ vector in increasing degree order. The next lines contain the two $y$ vectors and the associated offsets.

```text
n=11
a    51742973 27712640 11656868 2928550 0 0 311089 176938 0 0
y<=4 -970181 -187060 407990 265798 0 0 43745 3848 0 0
v,w  83493533 82680401
y>=5 493552 100584 -218566 -146427 0 0 -21776 -1725 0 0
v,w  82591724 83591346

n=13
a    56488740 33353797 16757922 6533960 1535691 0 0 193304 163665 47752
y<=4 -345306 -190843 12568 77752 17481 0 0 4784 -5728 -251
v,w  84997804 84897059
y>=5 -42367 -25015 -12568 -4900 -1152 0 0 -145 -123 -8
v,w  84843047 85062199
```

For each polynomial $p$ on the right of (3) the [verifier](check.py) checks strict positivity of $1-(2-2t)p(t)^2$ on the prescribed closed interval. This suffices even for negative $p$. To see the exact procedure, change variables affinely to $[0,1]$ and write the polynomial as $\sum_j q_j u^j$ of degree at most $D=21$. Its Bernstein coefficients are
$$
 b_i=\sum_{j\le i}q_j\binom{i}{j}/\binom{D}{j}.
$$
Strictly positive coefficients suffice since the basis is a nonnegative partition of unity. Otherwise subdivide at the midpoint by successive adjacent averages, using the two outer diagonals as the new coefficient lists. All eight checks terminate, with $5,6,5,6$ terminal intervals for each $n$.

Evaluation of (4) in rational arithmetic gives
$$
 \min B_{11}>0.736541,\qquad \min B_{13}>0.753375
$$
attained in the score tables at counts four and five respectively. A regular icosahedron gives
$$
 e_{12}(1)\le I=\frac{1/2+5F(1/\sqrt5)+5F(-1/\sqrt5)}{11},
 \qquad 0.7449280<I<0.7449281 .
$$
These comparisons prove (1). The square roots are bounded in the script by scaled integer square roots.

## 3. Why fractional counts matter

Consider the relaxation in which the common row distribution is any probability measure $\nu$ on $[-1,1)$ satisfying $1+(n-1)\int P_l\,d\nu\ge0$ for $1\le l\le10$. This includes the aggregate off-diagonal distribution of every configuration. If repeated as identical rows, these fractional rows also satisfy (2), because each row moment including the diagonal is between $0$ and $n$. The two rational atomic measures in the verifier, in the table named RELAXED, satisfy all these constraints and
$$
 \int F\,d\nu_{11}+\int F\,d\nu_{13}<1.48974<2I .
$$
Each gives a noninteger value of $(n-1)\nu_n([4/25,1))$. Thus even imposing the row square inequality on identical fractional rows would leave this obstruction. The gap between the two integer branches in the proof removes that possibility. This identifies a limitation of the specified relaxation, without identifying the actual neighbor graphs of the minimizers. Real configurations can mix rows, so this comparison is only about the chosen relaxation.

## 4. Stability under changing the kernel

The data give $|p(t)|\le 5/2$ by summing absolute coefficients in the Legendre basis, since $|P_l|\le1$. For $0\le z\le5/2$ and $|s-1|\le5\cdot10^{-6}$,
$z^s\ge z-3|s-1|$ by the mean value theorem (on $[0,1]$, $|z^s\log z|\le1/(es)$, and above one use the endpoint). Therefore $F(t)^s\ge \max(p(t),0)^s\ge p(t)-3|s-1|$. Both lower bounds lose at most $3|s-1|$ apiece. For the icosahedron all distances are in $[1,2]$, so its mean increases by at most $|s-1|$. The total possible loss is at most $8|s-1|\le40\cdot10^{-6}$, proving the claimed strict sign.

Run `python -B -I -X utf8 check.py` with the standard library. See the [exact check output](check_output.txt) and [research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
