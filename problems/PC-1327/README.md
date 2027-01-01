# A volume-uniform free-energy separation of D4 from double clusters despite defects

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [Physics Commons PC-1327](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1327).

For $1/2\le\chi<\pi^2/16$ a doubled-site crystal beats a whole **fixed-width** neighborhood of single D4, allowing up to 4% missing sites and equally many unrestricted particles. The free-energy difference per particle in favor of the cluster is at least

$$
 0.07\, T\log(1/T)-O(T).
$$

This holds on the **same** sequence of periodic tori, uniformly in all sufficiently large volumes, with no quartic nondegeneracy hypothesis. It bounds canonical probabilities as well as restricted partition functions. It does not identify the globally favored crystal or exclude a phase with broader D4 order.

## Choice of ensembles and wells

Use the Fourier energy above the common ground level, in units with $k_B=1$,

$$
 E(X)=\frac1{2V}\sum_{0<|k|\le K}\widehat v(k)
       \left|\sum_{x\in X} e^{ik\cdot x}\right|^2.
$$

Assume bounded nonnegative weights supported there and bounded away from zero on every closed subinterval of $(0,K)$, covering the step and continuous positive interiors. The edge value is immaterial here. Normalize length so the single lattice has reciprocal $D=\{a\in\mathbb Z^4:\sum a_i\text{ even}\}$ with angular frequencies. Then $\rho=2/(2\pi)^4$ and $\chi=\pi^2K^4/32$.

Write $A$ for a direct basis. The double-site lattice has direct basis $AB$ with rational $B$ of determinant 2 arbitrarily near $2^{1/4}I$. For instance choose the first three diagonal entries rational near that scalar and the last to fix the determinant. Its reciprocal minimum still exceeds $K$ by strictness of the upper endpoint. Thus both configurations are stealthy on tori with periods $mA$ for arbitrarily large integers $m$ clearing denominators of $B^{-1}$. Write $N=m^4$. We can make the competitor arbitrarily close in shape to the double D4 of [#9723](https://github.com/OpenRSI-Foundation/physics-commons/issues/9723).

Use measure $dX/N!$. In the single well at least $0.96N$ distinct sites have a particle within radius $a$ of the site, after a common translation. In the cluster well each site has two within radius $a$. Take $a>0$ fixed sufficiently small. Denote restricted integrals by $Z_s,Z_c$. We prove, for $0<T<T_0$ and constants independent of $m,T$,

$$
 Z_s\le C^N T^{1.57N},\qquad Z_c\ge c^N T^{1.5N}.
$$

## A lower rank certificate

Use only frequencies $\eta\le |k|\le\sqrt{1.26}<K$, with small fixed $\eta>0$. The map $F$ of the corresponding Fourier sums divided by $\sqrt N$ is viewed with its Euclidean norm (both conjugates included). Then $E\ge c\|F\|^2$. At zero displacement, differentiating and using the unitary site Fourier transform gives the Gram blocks

$$
 D(q)=\sum_{k=q+G,\ G\in D,\ \eta\le |k|\le\sqrt{1.26}}kk^\top
$$

indexed by torus frequencies modulo $D$. The complex block computation counts real singular values with their actual multiplicities by complexifying the real Gram matrix. We show at least $3.30N$ singular values exceed a fixed $s>0$.

Take $q$ uniform on the Voronoi cell of $D$. The constraints from roots $\pm e_i\pm e_j$ are that the two largest absolute coordinates sum to at most 1. They imply $|q|\le1$ (maximize $x^2+3\min(x,1-x)^2$ for $0\le x\le1$), so longer vectors add no constraint. Initially set $\eta=0$. Almost everywhere $q$ contributes one dimension. In the sorted positive chamber take grid boxes of side $1/m_0$, $m_0=64$, with lower indices $(a_1,a_2,a_3,a_4)$ in decreasing weak order and $a_1+a_2+2\le m_0$. A root $e_i+e_j$ is available for subtraction throughout the box if

$$
 \sum_h(a_h+1)^2+2m_0^2-2m_0(a_i+a_j)<1.26m_0^2 .
$$

Count the available roots with $i=1$, all independent. When just the first two are available, also test $e_2+e_3$, which completes an independent triangle. Outside a null set $q$ adds one to these ranks. Count whole boxes across all sign permutations with repeated indices divided out, normalizing by cell volume 2. Giving all uncovered volume rank one yields a mean rank above 3.339 (integer certificate below).

Excluding a sufficiently small ball about zero and requiring singular values greater than $s$ still gives a mean above 3.31 by monotone convergence. Choose $s$ away from any atoms of the limiting singular-value distribution. Since changes of active sets occur on finitely many sphere pieces and the blocks are otherwise continuous, the threshold counts are Riemann integrable. The torus grid therefore gives the stated $3.30N$ bound eventually.

## Turning rank into a canonical upper bound

After deleting up to $0.04N$ site variables (four coordinates per site), the stiff subspace intersects the remaining coordinates in dimension $r\ge 3.14N$. On this intersection $S$, the unperturbed differential still has minimum expansion $s$. Uniformly on displacements of maximum site norm $2a$, the differential on the retained coordinates differs from the initial one by at most $Ca$ in operator norm. Indeed expand $e^{ik\cdot u_j}-1$ in powers. Each degree $h$ gives at most $4^{h+1}$ products of coordinate multiplications, the normalized site Fourier transform and frequency multiplications. The transform repeated at all allowed aliases has bounded norm since the alias count is bounded. Thus the term norm is at most $C4^{h+1} K^{h+1}(2a)^h/h!$. Arbitrary extra particles add a constant when their coordinates are held fixed.

Project $F$ orthogonally onto the initial image of $S$. On every affine slice parallel to $S$ the projected map is injective with Jacobian at least $(s/2)^r$, by integrating the differential error along segments in the convex product of balls. Hence the Boltzmann integral on each slice is at most $(C\sqrt T)^r$ by change of variables. The transverse projection volume is at most $C^N$, since it lies in a ball of radius $2a\sqrt N$ in dimension $h\le4N$ (use the ball volume bound $(C\sqrt{N/h})^h$).

Cover translations modulo one cell by a fixed $a$-net, hence the doubled tolerance. Sum over at most $2^N$ subsets of sites. Assigning distinct particle labels to the retained sites leaves a factor $1/b!$ for $b$ free particles, so their volume costs at most $V^b/b!\le e^V$. This proves the first bound.

## Cluster lower bound

At each double site take independent displacements of the form $u\pm v$, with $u,v$ uniform in four-balls of radii $\sqrt T,T^{1/4}$ respectively, independent across sites. Per site the configuration volume including the fixed Jacobian and division by $2!$ is $c T^3$. At frequency $k$ the random amplitude multiplier $2e^{ik\cdot u}\cos(k\cdot v)$ differs from 2 by $O(\sqrt T)$ uniformly. Its common expectation cancels in the lattice sum and its variance is $O(T)$. There are $O(N)$ frequencies, hence $\mathbb E E\le CNT$. Jensen gives the second bound. This argument only needs a lower estimate on the cluster integral, so even exactly flat directions cause no problem.

## Relation to earlier results

The stealthy framework is discussed by [Torquato, Zhang and Stillinger](https://arxiv.org/abs/1503.06436), [Torquato](https://arxiv.org/abs/1801.06924) and [Morse, Steinhardt and Torquato](https://arxiv.org/abs/2404.16819). The cluster mechanism and Bloch rank approach are due here to [#9723, proof §§2–3](https://github.com/xiaohuang-6/pc-1327-d4-stealthy-entropy/blob/eed761078d25dd77f7fcb9c7c9774a46fb26be6c/proof.md). Its quartic scaling argument requires control of soft directions. The two opposite one-sided estimates above avoid assigning them any universal exponent. They do not verify the proposed phase diagram, the upper endpoint, or comparisons to rotated incommensurate states.

## Reproduction

Run `python -B -X utf8 check.py` with the Python standard library. See [recorded output](check_output.txt) and the [research summary](log.md). The script checks finite calculations. The analytic argument requires expert review.
