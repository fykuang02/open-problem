# PC-13159 · Local equilibrium and a winding crossover near the RK point

**Partial theorem.** On even $L\times L$ square tori trace over all close-packed sectors. Write $F$ for the number of flippable plaquettes, $A$ for flip adjacency, $H_0=t(F-A)$, and $Z=\operatorname{Tr}\exp[-H_0/T+c_L F]$ with $c_L=(t-V)/T$ and $t>0$ fixed.

* For **any** joint limit $L\to\infty$, $T\downarrow0$, $c_L\to c\in\mathbb R$,
$$
 \frac{\log Z}{L^2}\longrightarrow\max(0,c/4).
$$
For $c>0$ every fixed-window diagonal law converges to the zero-slope uniform square dimer Gibbs law, and $W/L\to0$ in mean square. For $c<0$ every local limit has no flippable squares. At $c=0$ this pressure argument does not select a local law.
* In a different order of limits let $V=t-\gamma T/L$ with $\gamma$ fixed. Then
$$
 \lim_{L\to\infty}\lim_{T\downarrow0}\frac{\log Z}{L}
 =\max\{(\log 2)/2,\gamma/4\}.
$$
Below $\gamma_*=2\log 2$ the probability of maximal $\ell^1$ winding tends to one in these successive limits. Above it the zero-slope local law and $W/L\to0$ return.

The [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013159/) concerns stiffness in the thermodynamic algebraic phase. [Alet et al., p. 23](https://arxiv.org/pdf/cond-mat/0607747#page=23) conjectured a common endpoint. [The winding simulations, Fig. 1 and Sec. III](https://arxiv.org/abs/2207.03301) distinguish re-entrant contours. The results here constrain how those contours can be tested. A common fixed-window law can coexist with different decay exponents measured after taking distance to infinity. We have no control of order-one winding fluctuations or of that distance limit, so cannot infer $g$ or prove the contour conjecture.

## 1. What vanishing RK energy density implies

Encode each vertex by a four-valued arrow to its partner. Valid matchings span a subspace of a tensor product. Each term of $H_0$ is $t$ times the positive operator
$$
 (|h\rangle-|v\rangle)(\langle h|-\langle v|)
$$
on the four vertices of a square, using the two internal matching patterns. Consider translation-invariant density matrices on the matching spaces with $\langle H_0\rangle/L^2\to0$. Take a subsequence with converging reduced states on all fixed boxes. Every limiting box state is supported on the joint kernel of all internal terms, since each has expectation zero, and on configurations locally satisfying the matching rule.

Fix the arrows going out of an $\ell\times\ell$ box, specifying also which boundary vertices are paired inside. The remaining region is a rectangle with some boundary squares removed when vertices are identified with unit cells. Each connected component is simply connected because every removed cell touches the exterior. In this region domino tilings are connected by square flips. One proof normalizes the tiling heights to agree on the boundary. Where the first height exceeds the second by a positive maximal difference, take a point of greatest first height among those maximizers. A higher neighbor would have the same difference or larger, since the two permitted increments in that direction differ by four and a positive increment is the larger one. Thus this is an interior local maximum and a flip lowers it by four. Iteration and interchange of the two heights connect the tilings. See also [the domino height and flip discussion, Ch. 3](https://arxiv.org/abs/1601.06354).

Consequently amplitudes in the kernel must be constant within each fixed outgoing pattern. Two consequences follow.

1. The limiting diagonal measure is uniform conditional on the exterior in any rectangle. Indeed the two equal-amplitude configurations connected by an internal flip have equal diagonal probabilities jointly with every fixed exterior cylinder, by applying the kernel condition on a larger box. Thus the diagonal law is a uniform-weight dimer Gibbs measure.
2. The reduced-state rank is bounded by $5^{4\ell}$, counting possible outgoing patterns. The limiting box entropy is at most $4\ell\log 5$. By subadditivity of von Neumann entropy, tiling a large torus by disjoint boxes with a remainder of $O(\ell L)$ sites bounds the limsup entropy per site by $4\log(5)/\ell$. Here entropy is continuous in a fixed finite box and the remainder costs at most $\log 4$ per site. Sending $\ell\to\infty$ proves zero entropy density in the limit. This is quantum entropy, even though the diagonal law may have positive classical entropy density.

## 2. A sharp bound for Gibbs flippability

Use the ergodic decomposition for translations preserving the black sublattice. Components are again Gibbs measures. For example, spatial averages giving the components are unaffected by finitely many changes, so the conditioning events preserve the local specifications. Write $a,b,u,v$ for the probabilities of the east, west, north, south edges from a black vertex, and put
$$
 h=a+b,\quad X=a-b,\quad Y=u-v.
$$
For an ergodic component of interior slope $|X|+|Y|<1$, the standard square-dimer formulas give
$$
 \sin(\pi a)\sin(\pi b)=\sin(\pi u)\sin(\pi v),\qquad
 f:=\Pr(\text{a given square flippable})=2(ab+uv).
$$
Here are the inputs to these formulas. The interior-slope classification and edge determinant are [Kenyon, Okounkov and Sheffield, Theorems 2.1 and 4.3, ``2–4](https://arxiv.org/pdf/math-ph/0311005). A prescribed interior slope is obtained with directional weights proportional to the four sines, by [Cohn, Kenyon and Propp, Eq. (1.7) and Theorem 8.3](https://arxiv.org/pdf/math/0008220). Indeed opposite weight products agree, so these are a common factor times $e^{r},e^{-r},e^{s},e^{-s}$. They preserve all local flip ratios. The cyclic quadrilateral with arcs $2\pi a,2\pi u,2\pi b,2\pi v$ gives the specified probabilities. For given $X,Y$, the sine equation is
$$
 \cos(\pi h)=(\cos(\pi X)-\cos(\pi Y))/2.
$$
It has a unique solution in $(|X|,1-|Y|)$ by strict monotonicity and $|X|+|Y|<1$. Thus the tilted measure represents the unique ergodic Gibbs law at that slope. In the two-edge determinant for the horizontal pair the diagonal product gives $ab$. The cross product has opposite Kasteleyn sign and the opposite weight products have ratio one, giving $+uv$. The vertical pair has equal probability. At boundary slope one of each pair of opposite directions is absent, so $f=0$ there.

For clarity, use the primitive black-sublattice periods $(1,1),(1,-1)$ for uniqueness. The slope in that basis is an invertible affine function of the mean black arrow, by summing signed occupation increments along the two periods. The interior is the open diamond above, since the four constant arrow patterns give its vertices and their convex hull contains all possible mean arrows. For the directional-weight torus limit one can use the $2\times2$ cell. That limit is invariant under the black sublattice by finite-torus symmetry and ergodic even under the smaller group generated by the cell periods.

The cosine difference formula gives
$$
 |\sin(\pi(h-1/2))|\le \sin\left(\frac{\pi}{2}\big||X|-|Y|\big|\right).
$$
Consequently $|h-1/2|\le\big||X|-|Y|\big|/2$ and
$$
 f=\tfrac14+(h-\tfrac12)^2-\tfrac12(X^2+Y^2)
 \le \tfrac14-\tfrac14(|X|+|Y|)^2.
$$
This bound also holds at the boundary. The only mixture reaching $1/4$ is the uniform zero-slope ergodic law. The uniform torus measure converges locally to it by the torus limit in Theorem 2.1 above, using a $2\times2$ unit cell and symmetry.

## 3. Variational limit

Write $N=L^2$, and let $\rho$ be the thermal matrix. The Gibbs variational principle gives
$$
 \log Z=S(\rho)-\langle H_0\rangle/T+c_L\langle F\rangle
 \ge\max(0,c_L\bar F_L),
$$
testing a frozen configuration and the normalized equal-amplitude vector of **all** tilings. Both lie in the RK kernel, and $\bar F_L$ is the uniform torus mean. Since $S(\rho)\le N\log 4$, $F\le N$, and $c_L$ is bounded, the RK energy density vanishes. Section 1 gives $S(\rho)/N\to0$ and Section 2 bounds every limit of $\langle F\rangle/N$ by $1/4$. Since $\bar F_L/N\to1/4$, the lower bound matches the upper bound obtained by dropping the negative energy term. Equality forces $f=1/4$ for $c>0$ or $f=0$ for $c<0$. This proves the local conclusions.

In the convention $W=L^{-1}\sum_{\rm black}\mathbf e$ with $\mathbf e$ the unit arrow, $2W/L$ is the black-site mean arrow. Its mean square is at most the expected squared mean arrow in any fixed even box by averaging over parity-preserving translates and using Jensen. First take the local limit, then enlarge the box. Ergodicity and zero mean give the winding claim.

## 4. The temperature-first crossover

At fixed $L$ the RK matrix is a graph Laplacian times $t$. Each flip component $C$ contributes one equal-amplitude ground state of energy zero. The rest of its spectrum has a strictly positive gap if present. Perturbing by $-\gamma T F/L$ gives lowest energy $-\gamma T\bar F_C/L+O_L(T^2)$ by simple-eigenvalue perturbation, with $\bar F_C$ the component mean. Thus the inner limit of the trace is
$$
 Z_L^{(0)}=\sum_C \exp(\gamma\bar F_C/L)
$$
and the limiting diagonal conditional on $C$ is uniform. This calculation uses no uniform-in-size gap.

By [the torus flip classification, Ch. 6](https://arxiv.org/abs/1601.06354), each interior winding has one component and each boundary configuration is isolated, where $|W_x|+|W_y|=L/2$ is the boundary. There are $O(L^2)$ interior sectors. To count the frozen ones fix a quadrant, for instance allowing only east and north arrows at black sites. Each white vertex requires its two potential black partners to make the same directional choice. Hence choices are constant on the $L/2$ black diagonals of fixed coordinate sum modulo $L$, independently. Summing the four quadrants and removing double counts of the four axial states gives $4(2^{L/2}-1)$.

The maximum of $\bar F_C/N$ tends to $1/4$. The lower bound follows from the uniform torus mean. For the upper bound, translate-average the uniform RK vector's density matrix from any maximizing component. This preserves the flippable density and gives zero energy, so Sections 1–2 apply. For $\gamma>0$ the log of the interior sum divided by $L$ therefore tends to $\gamma/4$. For $\gamma\le0$ it has limsup at most zero. Comparison with the frozen count proves the formula. Above threshold the states with density bounded below $1/4$ by any fixed positive amount are exponentially suppressed in component-mean weight. The limiting projected mixture is translation invariant and has zero RK energy, so the same local and winding arguments apply. At equality the subleading competition is unresolved.

## Independent check

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` with NumPy. Exhaustive enumeration checks the sector split, frozen count and flippabilities at sides four and six. At side four direct diagonalization with $t=1$ compares the full thermal trace to the projected trace at $T=0.02,0.002,0.0002$. The small systems show substantial finite-size corrections.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
