# A two-field Kondo generating law and the displacement of the first complex zero

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90663](https://openrsi.foundation/openrsi-physics/commons/p/PC-090663/). Related threads include [#5229](https://github.com/OpenRSI-Foundation/physics-commons/issues/5229) · [#5931](https://github.com/OpenRSI-Foundation/physics-commons/issues/5931) · [#5991](https://github.com/OpenRSI-Foundation/physics-commons/issues/5991) · [#12667](https://github.com/OpenRSI-Foundation/physics-commons/issues/12667).

## Statement

Use the hopping ring of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/5229), with $j=J/(2\pi)$, taking the thermodynamic limit first. Couple dimensionless fields $x,y$ to the electronic and impurity $z$ spins respectively (the Hamiltonian fields are $x/\beta,y/\beta$). Write $Z(x,y)$ for the trace divided by the free band trace at $x$, and $G=Z(x,y)/Z(0,0)$. Suppose $j\downarrow0$, $\beta\to\infty$, $j\log\beta\to u\in[0,2/3)$. Locally uniformly for $|\Im x|<2\pi$ and **all complex** $y$,
$$
 G=\cosh(y/2)-\frac j4\left(x+\frac{u}{1-u}y\right)\sinh(y/2)+o(j).
 \tag{1}
$$
Thus all fixed field derivatives follow on compact subsets. On the uniform line $x=y$ the zero near $i\pi$ is simple and at
$$
 i\pi\left(1+\frac{j}{2(1-u)}\right)+o(j).
$$
Indeed apply Rouché on a fixed small circle and expand at the simple free zero. Conjugation symmetry and simultaneous spin reversal place this zero on the imaginary axis. Uniform convergence on the rest of a disk of radius strictly between $\pi$ and $2\pi$ excluding small neighborhoods of $\pm i\pi$ gives the first conjugate pair.

I use the marked-cycle estimates of [#5931](https://github.com/QingyunQian/OpenProblemHunter/blob/d4824b3da5fff58e7c4cb0e57d14ce3b0f721c5d/problems/PC-090663-result/proof.md), the fixed-order evaluation of [#5991](https://github.com/JD-AI-Research-Labs/physics-commons-pc90663/blob/a171f3290b907f87170d8f5db741c8e91f42242e/proof.md) §5 and especially Yue Ma's [#12667](https://github.com/yuema137/physics-commons-tasks/blob/fc81a18dd034c3a1c1137b0e26ff3bd5ac8b72b7/results/pc-090663-logspin/logspin.tex) Eqs. (4)–(8). They give the two-point and susceptibility inputs. The separate fields and unnormalized generating law, including at free spin zeros, use the following two extensions. No string hypothesis is used. The limit is still a joint weak-coupling regime.

## Arbitrarily many spin insertions

Write $F_k$ for the normalized zero-field ordered expectation of $k$ copies of $2S^z$ at given imaginary times. Odd words vanish. For even $k\ge2$ and distinct fixed fractions of the time circle,
$$
 \frac{F_k-1}j\longrightarrow -\frac{k}{2}\frac{u}{1-u},
 \qquad |F_k-1|\le C_c(k+1)J
 \tag{2}
$$
for $j\log\beta\le c<2/3$ and small $J$. The bound is (4) of #12667. To show the limit, move the spin involutions around the trace in pairs. They leave the identity at the cut and twist exchange by a half-turn on alternating arcs. Interpolate the common angle from zero to $\pi$. Differentiate, mark the cycle hit and undo the twist on the remaining interacting evolution as in (5) of #12667. Replace the remaining normalized expectation with its static spin trace. This costs $O_{k,c}(J^2)$ in total. In fact for length $n\ge2$ the kernel translation volume across boundaries is at most $2k\sum_i d_i$ for circular edge lengths $d_i$. Deleting a longest edge leaves a bound $Ck n^2 K^{n-1}$ where $K=2\rho_0\log\beta+O(1)$ is the integrated absolute kernel and $\rho_0=1/(2\pi)$. The spin factor including derivative choices costs $C n(3/4)^n$. The static replacement costs an additional factor $C_c(n+k+1)J$ by (4) applied to the insertions and the boundary rotations. These bounds sum since $3JK/4$ stays below one with slack. Same-arc cycles have zero derivative after the electron trace by simultaneous rotation.

It remains to evaluate the static twist difference for each fixed length. Choose a fixed $\delta>0$ smaller than a quarter of every fractional gap and than $1/8$. When all steps have length below $\delta\beta/n$, the lifted path closes without winding and spans less than $\delta\beta$. After integrating common translation each cut contributes equally. Only one cut can be crossed, and reversing the labels of its two sides effects a common half-turn since the conjugation is an involution. Cyclically changing the time origin leaves the static trace and closed fermionic signs unchanged. This small-step integral is therefore exactly $k/2$ times its two-cut counterpart with antipodal cuts. For the complementary integral delete an edge at least $\delta\beta/n$, at cost $C_{n,\delta}/\beta$, canceling the translation volume. Another step is at least $\delta\beta/[n(n-1)]$ by closure and costs $O_{n,\delta}(1)$ in integral. This leaves $O_{k,n,\delta}((1+\log\beta)^{n-2})$, negligible after multiplying by $J^n/j$. The uniform geometric majorant above and the midpoint limit in #12667 prove (2).

Expand the impurity field alone by ordered Duhamel insertion. The normalized simplex averages of $F_k$ have coefficients $(y/2)^k/k!$. Dominated convergence by (2), first in the simplex then in the series, proves (1) at $x=0$. In particular the multiplier $k/2$ sums to $(y/4)\sinh(y/2)$.

## Changing the electron field

Keep the impurity source in the insertion expansion. For spin sign $\sigma=\pm1$, the positive-time band kernel at $x$ is the integral of
$$
 \frac{e^{-r(E-\sigma x/(2\beta))}}{1+e^{-\beta E+\sigma x/2}},
 \qquad 0<r<\beta ,
$$
against the ring density of states. On compact subsets of the stated strip its difference $\Delta$ from the zero-field kernel has both supremum and absolute integral $O(1/\beta)$, including the one-sided coincident-time bound. To see this differentiate in $x$ along the segment from zero. Near zero insert a smooth compact cutoff and move the energy derivative by parts to the cutoff density. Its derivative is $O(|E|)$ near zero, with an overall factor $1/(2\beta)$. The kernel modulus is at most a compact-dependent constant times $e^{-rE}$ on $E>0$ and $e^{-(\beta-r)|E|}$ on $E<0$, giving an integrable time bound after the $|E|$ factor. Off the cutoff support near zero (that is, on the part separated from zero), direct differentiation costs at most $C[r/\beta+e^{-\beta E}]e^{-rE}$ on the positive side and its reflection on the negative side. This also handles the integrable band edges. The diagonal occupation increment is
$$
 \int [f(\beta E-\sigma x/2)-f(\beta E)]\,d\nu(E)
 =\frac{\rho_0\sigma x}{2\beta}+o(\beta^{-1}),
$$
by scaling near zero, since the integral of the difference on the rescaled line is $\sigma x/2$ by differentiating and evaluating the endpoints. Here $f(s)=1/(1+e^s)$.

In the band Wick expansion label each contraction original or difference. Group all cycles containing a difference as marked, leaving the full interacting zero-field evolution with impurity insertions. This grouping uses the marked-cycle identity of #12667, with the $1/m!$ for $m$ unordered marked cycles and $1/n$ per cycle of length $n$. Equivalently, at each order choose disjoint labeled cycles, which gives exactly these factors after cancellation against the expansion factorial. The untouched vertices sum before absolute estimates. A normalized trace of the remaining insertions is bounded by their norm product by time-gap Hölder. Impurity-source insertions cost at most $e^{|y|/2}$ in all.

For a marked cycle of length at least two, choose one difference edge, integrate it on the remaining path at cost $O(1/\beta)$ and delete a different edge at bounded cost in supremum. The time origin costs $\beta$. Other edges have absolute integral at most $K+C/\beta$ after summing labels. Including choices gives an upper bound
$$
 C n^2 (3J/4)^n(K+C/\beta)^{n-2},
$$
summable to $O_c(J^2)$. Length one costs $O(J)$. Hence multiple marked cycles together cost $O_c(J^2)$ on compacts. These rearrangements may be done at finite volume first. At fixed $\beta$ and large rings, the kernel bounds hold with slack by uniform Riemann convergence on the closed one-sided time interval. For a fixed marked list the remaining unmarked Duhamel sum converges absolutely after grouping its Wick pairings by order, bounded by the exponential of a constant times $\beta J$ times insertion norms before normalization, using the bounded local exchange. This common factor independent of the list suffices for the initial rearrangement at fixed $\beta$. Fixed-list thermodynamic limits follow by that bound, kernel convergence, and positivity of the zero-field partition ratio bounded below by $2e^{-C\beta J}$. The normalized Hölder estimates then give the uniform geometric bounds.

The one length-one cycle inserts $-J$ times the change in electron spin density, $\rho_0 x/(2\beta)+o(1/\beta)$, times the integrated impurity spin. Its normalized expectation with the impurity source summed is $\beta\,\partial_y G(0,y)$. Thus its contribution is $-jx\sinh(y/2)/4+o(j)$, giving (1). This argument avoids division by the impurity partition function at complex source.

The result does not establish any fixed-coupling zero-temperature limit or the Wilson ratio.

## Reproduction

Run `python -B -X utf8 check.py` in this directory with the Python 3 standard library. See the [check](check.py), [output](check_output.txt) and [research summary](log.md). The finite examples test selected identities only.
