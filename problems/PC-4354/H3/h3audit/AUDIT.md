# Independent H3 audit

The [checker](recheck.py) validates the scalar consequences of the two coefficient tables. It uses the Python standard library, reads the supplied slopes as witnesses and imports neither of their generators. The input positivity claims, the trial energy proofs and the grand lower bound remain dependencies. This audit does not rerun the large matrix calculations or rebuild the Lean development.

## Reproduction

Save the two original files without changing line endings, first [the plane-wave table of #7079](https://raw.githubusercontent.com/wjw12/hubbard-2d-certificates/d2e8216be7214436e6b59752c5c8da72d0a76362/H03-pair-order-ceiling/lines.json) and then [the local table of #5902](https://raw.githubusercontent.com/wjw12/hubbard-2d-certificates/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H03-pair-order-ceiling/lines.json). Their SHA-256 digests are embedded in the checker. Replace the last argument with the directory containing both `witness.json` and `trades.json`.

~~~console
python -IB recheck.py lines7079.json lines5902.json WITNESS_DIRECTORY
~~~

The ordinary and optimized Python runs gave the [same results](recheck.txt) with the three trial densities $3/4,7/8,1$. The arithmetic below uses rational numbers throughout. No numerical tolerances enter the sign tests.

| Conclusion | Field intervals or density rectangles checked | Lower bound on the slack in squared units |
|---|---:|---:|
| $A<0.218818897$ at $7/8$ using #7079 | 19 intervals | $5.821515603\cdot10^{-11}$ |
| Same bound from $7/8$ to $0.92$ inclusive using both sources | 20 intervals | $5.821515603\cdot10^{-11}$ |
| $4M<0.22371^2$ | 124 intervals, 2499 rectangles | $5.92740921890\cdot10^{-9}$ |
| $4M<0.218818897^2+0.515W$ | 183 intervals, 2841 rectangles | $3.47390752\cdot10^{-12}$ |

The output also covers the six other density ranges. The verifier checks coverage of the entire closed field interval independently of the number of pieces in a witness. Slopes need not agree at shared endpoints.

## The scalar test

Write $r=7/8$, $n$ for component density, $d=n-r$ and $u_t$ for a trial energy bound. For a valid field row $(a,b,\lambda)$, form at each test point
$$
 L(x,n)=\frac{u_t+x(n-t)-z_0-p[2(z_m-z_0)+p(z_1-2z_m+z_0)]}{\lambda},
 \qquad z_j=c_j+\nu_jd,\quad p=\frac{x-a}{b-a}.
$$
For a field cell $[\ell,h]\subset[a,b]$, evaluate $L$ at the two endpoints and the midpoint. The three Bernstein coefficients restricted to this cell are the endpoint values and twice the midpoint value minus half the sum of endpoint values. They are affine in $n$, so evaluating at $n=0,1$ recovers them everywhere. One trial is chosen per field cell. Every trial gives a valid inequality. Let $T(n)$ be the maximum of these three affine functions and zero for **one** row. It is convex, nonnegative and dominates the physical $F$ in that cell.

For fixed density ranges the verifier covers a larger field interval, $[1/4,27/10]$ at $r$ and $[1/4,63/20]$ for the full table. Both endpoints follow from the lower affine bound $l(n)$ and trials at $3/4$ and $1$. Indeed $l(n)+(t-n)x\le u_t$ is necessary at a supporting field $x$. Testing the reverse weak inequality at the proposed lower endpoint with $t=3/4$ excludes strictly smaller fields, and likewise for the upper endpoint with $t=1$. The endpoint tests are affine in density. Split the field at source row boundaries and bisect as needed until one valid row has $8T(n)^2$ strictly below the claimed square at both ends of the density interval. Convexity covers the interior. In addition to #7079 only row $[9/4,63/20]$ of the first family of #5902 is used for this part.

For the collective bounds take a supplied field cell and its slope $s$. The verifier independently bisects the **entire density interval** $[0,1]$. For each subinterval with density endpoints $n_i,n_j$, put $d_i=n_i-r$, $d_j=n_j-r$. One row must supply all three strict inequalities
$$
 C+\tfrac12 s(d_k+d_l)+q d_k d_l -8T(n_k)T(n_l)>0
 \qquad ((k,l)=(i,i),(i,j),(j,j)).
$$
These are precisely the three quadratic Bernstein coefficients of the slack obtained by squaring the straight chord through $T(n_i),T(n_j)$. The chord dominates $T$ by convexity. This proves the desired bound on $8F^2$ throughout a rectangle. No search for line intersections, active-envelope breakpoints or quadratic stationary points is needed. Because one slope works for every component in the field cell, the term $s d$ vanishes under integration. This checks the physical inequality directly, without requiring the verifier to reproduce a particular piecewise affine overestimate chosen in the generating program.

## Checks on the analytic reductions

1. The [#7079 proof, §§2, 4 and 7](https://github.com/wjw12/hubbard-2d-certificates/blob/d2e8216be7214436e6b59752c5c8da72d0a76362/H03-pair-order-ceiling/proof.md) leaves the coefficient of density in each row. Both source programs extract $\nu=r_n/2$ and add $r\nu$ to the constant. The residual expectation at another density therefore contributes $+\nu(n-r)$ to the **lower** bound. Centered blocks act on an extended vector beginning with 1 and allow arbitrary means. The substitution $n=r$ is made in the last scalar step of #7079.
2. For the high-field row, [#5902, §§6–7](https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H03-pair-order-ceiling/proof.md) needs both stationarity and grand positivity. The separated local channels in its Lemma 4 apply to an even translation-invariant grand minimizer, including after the symmetry averages. Both endpoint multipliers are evaluated against the **actual** chemical potential. The middle coefficient has the crossed potentials $(b C_0+a C_1)/2$, consistent with expanding the product of two affine weights. Thus the high-field rows apply up to both closed endpoints without assuming that a state minimizes two different fields. For the collective problem the field window is $[55612209/125000000,166420939/62500000]$, below 4. Particle-hole conjugation then excludes component densities greater than 1.
3. At fixed total number, the finite spectrum above the sector minimum, divided by volume, lies in $[0,K]$ with $K$ uniform. The first moment tending to zero forces the squared norm of the shifted energy density acting on a purification to tend to zero. For fixed $k$, commuting through $D^k$ costs $O_k(1/V)$ in this norm. Positivity of the limiting pair moment bounds the normalization away from zero for every fixed $k$. Fixed charge makes the different powers orthogonal in the purification. Volume must tend to infinity before the number of powers increases.
4. For the spectral bound, choose a diagonal sequence approaching the pair double limit. Integrating over fixed closed balls gives the upper bound by the atom at zero, and fixed open balls give the opposite inequality. The charge atom along that same sequence is bounded above by the separate charge double limit. In a translation-ergodic component, spatial averages on the even algebra converge on the cyclic vector to the scalar mean, as in #5902, Lemma 3. Applying this to both local fields before averaging their squared means gives $4m=8\mathbb E F^2$ and $w=\mathbb E(n-r)^2$. The positive sign of the charge penalty permits $w\le W$ in the upper bound. To infer coexistence one retains the lower bound on the **same** $w$ from the pair-maximizing subsequence. The estimate $w\le(\beta-\alpha)^2/4$ forces a supporting interval with endpoints on opposite sides of $r$.
5. A single peak with momentum tending to zero can also be checked by the number-preserving transformation $c_{x\sigma}\mapsto e^{-iq\cdot x/2}c_{x\sigma}$ in fixed torus representatives. Away from coordinate seams, nearest-neighbor phases differ by $O(|q|)$. Only $O(L)$ bonds meet seams, even when half the momentum has antiperiodic winding. Consequently the Hamiltonian per site changes by $O(|q|+1/L)$ in norm and the transformed uniform pair average differs from $D_q$ by the same order. This extends the fixed-density bound to an individually selected peak. A sum over arbitrarily many momenta requires the separate measure argument above.

The results establish strict finite scalar implications of the cited inputs. They do not imply existence of either pair order or coexistence.
