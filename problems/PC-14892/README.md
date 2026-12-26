# PC-14892 · Rigidity of BCC against layer rotations and varying gaps

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014892/) · [Muratov and Novaga](https://arxiv.org/abs/2610.29732) · [Titov, Problem 69, #399](https://github.com/OpenRSI-Foundation/physics-commons/issues/399)

**Partial theorem.** For every compatible size $N=2n^3$, the BCC energy is attained uniquely, up to allowed symmetries, in the following class. Use length unit $a=2^{1/3}$ so the side of the torus is $n$ in these coordinates. There are $M=2n$ horizontal layers. Each is any unit square lattice
$$
 s_j+\Lambda_j,\qquad \Lambda_j=O_j\mathbb Z^2,\quad O_j\in SO(2),
 \qquad n\mathbb Z^2\subseteq\Lambda_j
$$
modulo the horizontal periods. The heights are increasing lifts $z_j$ with $z_{j+M}=z_j+n$ and
$$
 d_-:=97/200\le z_{j+1}-z_j\le103/200=:d_+ .
$$
Horizontal shifts and compatible rotations are independent across layers. The number of points per layer is $n^2$. Write $z_j=j/2+\delta_j$ and $\overline\delta=M^{-1}\sum_j\delta_j$. Define $D_j=1$ when the two lattices of layers $j,j+1$ differ. Otherwise let $t$ be their shift difference in an orthonormal basis of the common square lattice and set
$$
 D_j=1+\tfrac12(\cos(2\pi t_1)+\cos(2\pi t_2)).
$$
Thus zero deficit means the next layer has precisely the half-diagonal shift.

With Coulomb singularity $1/r$, I prove the quantitative bound
$$
 \frac{a}{N}\big(E_N-E_N^{\rm BCC}\big)
 \ge\frac1M\sum_{j=0}^{M-1}
 \left[\frac1{100}D_j+(\delta_j-\overline\delta)^2\right].
 \tag{1}
$$
For a Green function normalized with singularity $1/(4\pi r)$ multiply its energy difference by $4\pi$ in (1). A common orientation with the alternating shifts and constant offsets gives a compatible rotated BCC. I leave unrestricted configurations open.

The equal-gap case with a fixed square lattice orientation and arbitrary shifts is covered by [Denis Titov, #399](https://openrsi.foundation/openrsi-physics/tasks/frontier-jellium-bcc/). I extend that setting to different square lattices in different layers, including partial coincidences of reciprocal shells, and allow the layer heights to relax. No bound on the number of sites in a primitive cell is imposed.

## 1. Layer energy formula

Use $a$ as unit for positions and multiply energies by $a$. Work per horizontal area, so further division by $M$ gives the left side of (1). For every positive integer $l$ with
$$
 m_l=\#\{p\in\mathbb Z^2:|p|^2=l\}>0
$$
put $w_l=\sqrt l$. In the common horizontal frequency grid $n^{-1}\mathbb Z^2$ define the unit vector
$$
 U_{j,l}(p)=\frac{(-1)^{jl}}{\sqrt{m_l}}\,
 \mathbf1_{\{p\in\Lambda_j,\ |p|^2=l\}}e^{-2\pi i p\cdot s_j}.
$$
The dual of a unit square lattice is itself. Its density Fourier coefficients on the horizontal torus equal the indicated phases on the dual lattice and zero elsewhere by finite character orthogonality. The factor $(-1)^{jl}$ removes the phase in an ideal staggered stack, since $p_1+p_2\equiv p_1^2+p_2^2\bmod 2$ in lattice coordinates. Define
$$
 D_{j,r,l}=1-\mathrm{Re}\langle U_{j,l},U_{j+r,l}\rangle
 =\tfrac12\|U_{j,l}-U_{j+r,l}\|^2 .
$$
Here $D_{j,1,1}=D_j$ since sharing even one unit vector forces two square lattices to coincide.

Up to constants independent of the arrangement, the horizontal zero mode contributes
$$
 \sum_{0\le j<k<M} 2\pi\left(\frac{(z_k-z_j)^2}{n}-(z_k-z_j)+\frac n6\right)
 \tag{2}
$$
and the nonzero modes contribute
$$
 \sum_{j=0}^{M-1}\sum_{r=1}^\infty\sum_l
 \frac{m_l}{w_l}e^{-2\pi w_l(z_{j+r}-z_j)}
 (-1)^{rl}(1-D_{j,r,l}).
 \tag{3}
$$
To see this, the periodic zero mode solves the one-dimensional Poisson equation with source $4\pi(\delta_0-1/n)$, giving (2). The vertical line Green function at nonzero horizontal frequency $p$ is $e^{-2\pi|p||z|}/|p|$ by the derivative jump. Summing its periodic images and counting each pair once gives the forward sum (3). Terms with $r$ divisible by $M$ are constant image contributions. Interactions within one plane, including the point self-energy subtraction, are orientation independent. For instance, regularize the Green function by heat flow for time $\epsilon>0$. The horizontal sum at height zero depends only on the shell counts, and the subtracted diagonal term is point independent. On taking $\epsilon\downarrow0$ only off-plane differences need to be evaluated. Their Fourier series at positive separation converges absolutely, as does (3) by $d_->0$.

## 2. Comparing orientations and translations at fixed heights

The shell deficits obey
$$
 D_{j,1,l}\le l D_j,\qquad
 \sum_j D_{j,r,l}\le r^2 l\sum_j D_j.
 \tag{4}
$$
If lattices differ, $l=1$ is equality and for $l\ge2$ the inequality follows from $D_{j,1,l}\le2$, even for shells with only some frequencies shared. For the same lattice, subtract the ideal half-diagonal shift from the relative translation. Writing $x,y$ for the resulting coordinates multiplied by $2\pi$, the average of the cosines over the shell is the average of $\cos(p_1x)\cos(p_2y)$ by reflection symmetry. Use
$$
 1-\cos(p_1x)\cos(p_2y)
 \le p_1^2(1-\cos x)+p_2^2(1-\cos y)
$$
and the average $p_i^2=l/2$ in either direction. The second estimate of (4) follows by telescoping the unit vectors, using Cauchy–Schwarz and summing in $j$ with period $M$.

Compare (3) with a staggered stack in a common orientation at the same heights. All terms with $rl$ odd give a nonnegative excess. Keep just $r=l=1$ from these and pay for the others using (4). With $q_l=e^{-2\pi d_- w_l}$, the resulting lower bound is $H\sum D_j$, where
$$
 H=4e^{-2\pi d_+}-
 \sum_l m_l w_l\sum_{\substack{r\ge1\\rl\ {\rm even}}}r^2 q_l^r
 >1/100 .
 \tag{5}
$$

## 3. Height cost in the staggered stack

The excess in (2) over equal spacing is exactly
$$
 \frac{2\pi}{n}\sum_{j<k}(\delta_k-\delta_j)^2
 =4\pi\sum_j(\delta_j-\overline\delta)^2 .
$$
The linear part vanishes because at equal spacing the zero-mode forces cancel by pairing opposite separations on the circle. This identity holds for the chosen ordered lift without a smallness condition on individual $\delta_j$.

In (3) with $D_{j,r,l}=0$, compare $z_{j+r}-z_j$ to $r/2$ using Taylor's formula. At each fixed $r$ the first-order part sums to zero since $\sum_j(\delta_{j+r}-\delta_j)=0$. For even $r$ all second derivatives are nonnegative. For odd $r$ the second derivative of the sum over $l$ on $[r d_-,r d_+]$ is bounded below by $-4\pi^2 b_r$, where
$$
 b_r=\sum_{l\ {\rm odd}} m_l w_l q_l^r
 -\mathbf1_{\{r=1\}}\sum_{l\ {\rm even}}m_l w_l e^{-2\pi d_+ w_l}.
$$
We retain positive curvature for the even shells at the nearest separation. Each $b_r$ is nonnegative (for $r=1$ this also follows from the direct bounds below). Use
$\sum_j(\delta_{j+r}-\delta_j)^2\le4\sum_j(\delta_j-\overline\delta)^2$.
Including the Taylor factor $1/2$ gives a total height coefficient at least
$$
 V=4\pi-8\pi^2\left[
 \sum_{l\ {\rm odd}}m_l w_l\frac{q_l}{1-q_l^2}
 -\sum_{l\ {\rm even}}m_l w_l e^{-2\pi d_+ w_l}
 \right]>1 .
 \tag{6}
$$
Together (5) and (6) prove (1).

## 4. Scalar certificate

The [rational check](check.py) enumerates $p\ne0$ in the square $\max |p_i|\le8$ with $l=|p|^2$. It uses
$$
 \sum_{r\ge1} r^2q^r=\frac{q(1+q)}{(1-q)^3},
 \qquad \sum_{r\ge1,\ r\ {\rm even}}r^2q^r
 =\frac{4q^2(1+q^2)}{(1-q^2)^3}.
$$
Both losses in (5) and (6) outside the square are bounded above by
$24\sum_{j\ge9}j^2 20^{-j}$, using $8j$ points, $w_l\le\sqrt2j$, $q_l\le e^{-3j}<20^{-j}$ and the geometric sums. Successive terms in this tail have ratio below $1/10$. Negative tail terms may be dropped for upper bounds. For $b_1>0$ keep the four shortest positive summands and bound the negative terms from above. Exponentials use alternating Taylor bounds after division by 64 followed by six squarings. The check also tests a rational rotation sharing some but not all frequencies at squared radius five. Run `python -B -I -X utf8 check.py` and compare [output](check_output.txt).

For context see [Bétermin and Petrache on layer methods](https://arxiv.org/abs/1607.08716) and [Luo and Wei on three-site systems](https://arxiv.org/abs/2612.23538). Neither theorem is needed in the argument. [Research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
