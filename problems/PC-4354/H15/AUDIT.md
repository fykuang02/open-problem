# H15 · Proof and certificate audit

The checks below concern the [local H15 results](README.md). They separate the analytic implications from the finite arithmetic. We found no substantive gap in the three original arguments. The sharper single-mode bounds require the new minimization hypothesis in [STATION](STATION.md).

## Four projected fields

* With $M_{ij}=\langle v_j^\dagger v_i\rangle$, the forward and reverse quadratic forms give $M\succeq0$ and $S-M\succeq0$ even for complex states. Distinct sites cancel in the anticommutator. The two surviving opposite-spin products on a site have opposite signs. This gives $S_{03}=d$, $S_{12}=-d$ and $(\mathrm{av}\,M)_{12}=-d$, $(\mathrm{av}\,M)_{03}=0$, using zero-based indices. A principal minor yields $|d|\le\sqrt{p(1-p)}$. The integrated coefficient is bounded by $|c-\bar Y_{03}+\bar Y_{12}|$ only after including the factor $2|d|\le1$.
* The particle-removal ladder uses a subsequence with positive limiting norm. The small commutator of $B$ with its adjoint bounds the change of successive **squared** norms at fixed height. The volume limit precedes the height limit. The variance bound is automatic for exact eigenstates. A small excess in the appropriate sector also suffices by the linear-in-volume bound on the spectral width.
* [audit_nambu.py](audit_nambu.py) checked 96 momentum blocks in both orders, including complex onsite pair expectations. [verify_nambu.py](verify_nambu.py) checked all six original rows, 396,294 pairs of matrix inequalities. [audit_station.py](audit_station.py) independently applied $5(H-\mu N)$ to occupation bit strings on a $4\times4$ torus. It verified the full complex identity (3) at 288 combinations of states, momenta and chemical potentials, with both components nonzero. This tests the identity for arbitrary states. Vanishing of the averaged residual in the limit follows from the variational proof.

## Collective bound

* For a complex projection, $F=P\Delta$ gives $VS=\operatorname{Tr}(PC^{\mathsf T})$. The maximizing projection therefore uses the transposed pair matrix. [audit_collective.py](audit_collective.py) checks the signs and complex projection identities.
* The off-diagonal remainders in [COLLECTIVE, equation (3)](COLLECTIVE.md) have squared Frobenius norm $O(r)$ from the five possible overlapping supports at each site and $\|P\|_F^2=r$. Fourier transformation and Cauchy–Schwarz give $O(\sqrt{r/V})$ in bounded multiplier averages. The surviving diagonal term is proportional to the mean of $d(k)/w(k)$, which tends to zero by coordinate interchange in the continuum integral. The state and finite rectangle need no axis symmetry.
* For equation (4) the three signed error matrices are positive before their signs. The sum of their traces is at most $5\operatorname{Tr}G\le5r/2$. The trace norm bound is uniform over all projections, even if chosen using the state. The test weights are bounded because $w$ is bounded away from zero. The limiting optimization uses a fixed multiplier on a subsequence, with the zero-weight case handled separately.
* The normal disconnected matrix has operator norm at most $1/2$ by the exterior-square contraction and the vacuum coefficient bound. For averaging matrices with operator norm at most one and squared Frobenius norm $o(V)$, its normalized contribution vanishes. The collective integral checker gives $\bar w\le3.630569794$ and the joint amplitude stays below $0.41128$. The new individual estimates cannot be inserted as a collective bound.

## Strip trials and rounding

The integer tensor checks include sharp charges and a Gram row-sum bound $g=10001/10000$. Different right charges have disjoint row supports in the stack over physical states and left charges. Each environment has a fixed charge shift, so the maximum block norm suffices. The exact identity, parity or single creation transfer on an input error costs at most $g$ via the stacked matrix. Rounding one sandwich costs at most $193/2^{45}$ including its two multiplications. The signed high and low partial products stay within 64 bits, as do Gram absolute row sums. A worst-case addition including the wrapped terms is bounded by $180\cdot8\cdot2^{45}+2^{12}<2^{63}$.

The opening operator includes the parity at the first site, and intermediate sites propagate parity. Closing adds the transpose for the opposite direction. The per-site total absolute weights are 136 for open strips and 176 with the circumference-four bonds. The numerator upper endpoint is strictly negative. Using the **upper** positive denominator endpoint gives an upper bound on the ratio. The wrapped trial applies only to the fixed circumference.

| Trial | Counts per spin | Axial and diagonal bonds | Largest block | Energy per site rounded upward |
|---|---:|---:|---:|---:|
| Open $32\times4$ | 56 | 220 and 186 | 182 | −0.662601009030 |
| Wrapped $32\times4$ | 56 | 252 and 248 | 182 | −0.667614106513 |
| Open $16\times4$ | 24 | 108 and 90 | 121 | −0.798629858805 |

[cross_strip.py](cross_strip.py) checks both hopping geometries against Fock enumeration and tests signed length-192 products on both sides. [audit_strip_roundoff.py](audit_strip_roundoff.py) uses eight further rational tests with 1,568 occupation configurations per contraction. All had nonzero rounding errors for both norm and energy and stayed inside the certified bounds. A separate closed sum for the recurrences gives $u_{128}<2.827\cdot10^{-9}$ and $v_{128}<9.174\cdot10^{-9}$ (open) or $1.0937\cdot10^{-8}$ (wrapped). Tests on fixtures complement the analytic proof for all steps.

## Reproduction and scope

The [combined record](check_output.txt) contains the fast suite and the three separately replayed contractions. Both original 128-site output blocks matched the earlier record after generalizing the code to accept 64 sites. The [stationarity cone replay](station_output.txt) with third-party packages disabled matched the generator line by line. All 764,456 pairs were checked, including the two outside-interval rows. Negative controls failed as expected. A zero tail matrix and a deliberately negative interior witness failed the first cone. A zero interior candidate passed after the first diagonal shift and failed the second cone.

[audit_polynomial.py](audit_polynomial.py) independently evaluates the four scalar polynomials at all $7\times7$ products of seven distinct rational cosines for every one of the 38 endpoint tests. Coordinate degrees are at most six, so these tensor grids determine each polynomial. All 7,448 values agreed. The seven kernel coefficients were also checked by counting bounded compositions of four integers independently of the triangular convolution.

A [second implementation](INDEPENDENT.md) checked all 764,456 pairs independently with different arithmetic, reproducing the maxima of 378197 and 161724 in millionths. The [witness stream](H15-station-v1.bin.gz) can also be regenerated. Its gzip size was 39,160,633 bytes and SHA-256 was

~~~text
c3ca12cfff5d80431158e890810983a4c7cd70bb28c543d076d948fd42792405
~~~

Gzip metadata and numerical proposals can vary. Acceptance depends on the proved inequalities. No formal proof assistant or finite-size fit is used. This audit does not verify external H15 results, infer positive order, or establish a corner of the energy curve.
