# PC-15758 · Aligned-field obstruction and a logarithmic one-collision law at transverse fields

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015758/) · [Dettmann's survey](https://arxiv.org/pdf/1402.7010) · [Krapivsky and Redner, Sec. III](https://arxiv.org/abs/cond-mat/9612037)

Consider disks of radius $1/(2\sqrt2)<r<1/2$ at $\mathbb Z^2$. Only axial corridors are open. Write $w=1-2r$ and use constant acceleration $F$, without a thermostat. I obtain two results.

* With $F$ parallel to a corridor, smooth angular sampling at fixed speed already gives an rms speed lower bound of order $\sqrt t$ and a mean displacement lower bound linear in $t$ along the field. Thus the proposed rms and mean laws cannot hold without orientation restrictions.
* When $F$ has both components nonzero, all free-flight times from sufficiently large speed $V$ have a uniform upper bound. For the outgoing collision flux ensemble, the kinetic-energy increment of a single flight nevertheless has variance asymptotic to $(w^2|F|^2/(\pi r))\log V$. I also give the limiting symmetric form for this speed transition.

The second result identifies a logarithmic term in the deterministic dynamics. It does not justify iterating the averaged transition as a Markov chain. Typical long-time scaling, and even rms scaling for transverse fields, remain open here. The finite-horizon results discussed in [Dolgopyat and Nándori, Sec. 6.6](https://arxiv.org/pdf/1812.01174) and the thermostatted model of [Chernov and Dolgopyat](https://math.umd.edu/~dolgop/LorLog3.pdf) use different hypotheses.

## 1. The aligned case

Take $F=(g,0)$ with $g>0$, uniform free position modulo the lattice and independent uniform initial direction at speed $V_0>0$. Starting in the middle half of a horizontal corridor with $|v_y(0)|\le w/(4t)$ forces no collision up to $t$, since the vertical velocity stays constant. Its probability for large $t$ is
$$
 \frac{w}{2(1-\pi r^2)}\frac{2}{\pi}
 \arcsin\left(\frac{w}{4V_0 t}\right)\ge c/t.
$$
On it $|v(t)|\ge gt-V_0$. Hence $E|v(t)|^2\ge c' t$ for large $t$. Elastic reflection and constant forcing give the exact identity $2g(x(t)-x(0))=|v(t)|^2-V_0^2$, proving the mean bound too. A smooth initial density positive on a substrip about a parallel ray suffices by restriction. These rare flights do not by themselves control a median or distributional limit.

## 2. A uniform cutoff for transverse forcing

Assume $F_xF_y\ne0$. Parametrize a flight from $q$ on the reference circle by scaled time $s=Vt$,
$$
 Q(s)=q+su+\frac{F s^2}{2V^2},\qquad |u|=1.
$$
Write $L$ for $V$ times the first collision time, so the physical duration is $L/V$. I claim $L\le C_F V$ at large speed.

For any sequence $V\to\infty$ with $L\to\infty$, every limiting initial ray avoids disk interiors by convergence on compact intervals. An irrational straight direction is dense on the torus. For a primitive integer direction $p$ the row spacing is $1/|p|$, which must be at least $2r$ for any ray to survive. Thus the limit ray is axial and, starting on a disk, tangent at an axial tip. Use a signed permutation so the limiting direction is rightward and $q$ tends to $(0,r)$. Denote components in this frame by $x,y$ and those of $F$ by $F_x,F_y$.

For a fixed $K$, up to scaled time $KV$ the horizontal speed is $1+o(1)$ and vertical speed $o(1)$. At every successive integer horizontal coordinate $1,2,\ldots$ reached before collision, $Q_y$ must belong to $[r,1-r]$. Indeed the first such height tends to $r$, all admissible intervals are separated by $2r$, and consecutive height differences are $o(1)$. Between the samples the heights stay in this interval up to $o(1)$, also at the end pieces. If $L>KV$, the second difference of heights at $0,KV/2,KV$ has absolute value $|F_y|K^2/4\le 2w+o(1)$. Choose $K$ violating this for both possible nonzero normal components. A subsequence argument proves the cutoff.

## 3. Tail at scales below the cutoff

On the outgoing half-circle of velocities from each $q$ use collision probability
$$
 d\mu=\frac{(u\cdot n_q)_+}{4\pi r}\,dS(q)\,dS(u)
$$
with outward obstacle normal $n_q$. Expectations here are at prescribed initial speed. I show uniformly for large $V$ and $s\ge1$,
$$
 \mu(L>s)\le C/s^2,\qquad
 s^2\mu(L>s,\text{ specified oriented tip})\to\frac{w^2}{8\pi r}
 \quad(s\to\infty,\ s/V\to0). \tag{1}
$$
An oriented tip fixes both one of four axial directions and one of its two tangent points, using disjoint fixed small neighborhoods. They exhaust the tail by the compactness argument.

Use the coordinates of Sec. 2 and put $a=u_y$, $u_x=\sqrt{1-a^2}$. At integer horizontal crossings up to time $s$ the same height bounds apply uniformly since $s\le C_F V$. In particular $|a|\le C/s$ from the endpoints, and in the subcutoff limit $a\le(w+o(1))/s$. For fixed $u$ set $u^\perp=(-a,u_x)$ and
$$
 z=r-u^\perp\cdot q.
$$
The outgoing semicircle projects one-to-one onto the perpendicular diameter and $(u\cdot n_q)dS(q)=dz$ in absolute value. The initial straight ray has signed perpendicular offset $r-z+a$ from the next center $(1,0)$. The time of its closest approach tends to one, and the curved path differs by $O_F(V^{-2})$ there. Since the offset is positive near this tip, survival requires
$$
 0\le z\le a+C_F'/V^2. \tag{2}
$$
Together with $dS(u)=da/u_x$ this proves the tail upper bound (bounded $s$ are absorbed in the constant) and the limiting upper coefficient by integrating the triangle $0\le sz\le sa\le w$ up to vanishing errors.

Conversely fix small $\eta>0$. Use
$$
 \eta/s\le a\le (w-\eta)/s,\qquad 0\le z\le(1-\eta)a .
$$
For $s\to\infty$, $s/V\to0$ these starts survive to $s$ up to null tangencies. The vertical coordinate lies above $-r$ and below $1-r$ with a fixed margin from the upper row, by $q_y\to r$ and the $o(1)$ total forcing correction. The original disk cannot be rehit because the squared distance has positive second derivative throughout and nonnegative initial derivative. Centers in the same row to the left are behind the motion. At a potential encounter with $(j,0)$, $j\ge1$, the scaled time is $O(j)$ by horizontal speed and $j=O(s)$. The perpendicular offset is at least
$$
 r-z+ja-C j^2/V^2>r
$$
since $ja-z\ge\eta ja\ge\eta^2 j/s$ and $s^2/V^2\to0$. Thus every such encounter is excluded. Integrate the smaller triangle and send $\eta\downarrow0$ to prove (1).

## 4. The energy variance and the symmetric form

For $K=V^2/2$ and postflight speed $V'$,
$$
 \Delta K=F\cdot(Q(L)-q)=L F\cdot u+\frac{|F|^2 L^2}{2V^2}.
$$
The second term is uniformly bounded and $E_\mu L=O(1)$. For any continuous angular test $f$,
$$
 \frac{E_\mu[L^2 f(u)]}{\log V}\longrightarrow
 \frac{w^2}{4\pi r}\sum_{\text{eight tips}} f(u_{\rm tip}).
$$
Indeed integrate $2s E_\mu[1_{L>s} f(u)]$ up to $C_F V$. The interval $[1,V]$ after $s=V^z$ gives dominated convergence on $0<z<1$ by (1), and the two end remainders cost $O(1)$. The four horizontal and four vertical terms then give
$$
 \operatorname{Var}_\mu(\Delta K)\sim C_*\log V,\qquad
 E_\mu[(V'-V)^2]\sim C_* \frac{\log V}{V^2},\qquad
 C_*=\frac{w^2|F|^2}{\pi r}.
$$
Here $E_\mu\Delta K=O(1)$, $|V'-V|\le C$ by the duration cutoff and $2/(V'+V)=V^{-1}(1+O(1/V))$.

Let $P g(V)=E_\mu g(V')$. For smooth $f,g$ of compact support in $(0,\infty)$ put $f_R(V)=f(V/R)$ and similarly $g_R$. Then
$$
 \frac R{\log R}\int_0^\infty V^2 f_R(V)(I-P)g_R(V)\,dV
 \longrightarrow\frac{C_*}{2}\int_0^\infty f'(x)g'(x)\,dx. \tag{3}
$$
Indeed phase volume modulo the lattice is invariant under free acceleration, which has zero divergence, and specular collisions preserve flux. The outgoing collision flux is proportional to $V^2\,dV\,d\mu$ by polar velocity coordinates and the normal velocity factor. Reversing a collision-to-collision segment exchanges the endpoint speeds and preserves this measure: the flight carries outgoing to incoming flux and velocity reversal restores the outgoing section. This can be seen by matching short flow tubes at both endpoints. On all segments with at least one endpoint in the high-speed support, both speeds are within a fixed distance of each other by the cutoff applied in the appropriate time direction. Thus reversal applies on the relevant support without any recurrence assertion at low speeds.

Consequently the integral in (3) before rescaling equals half the integral against $V^2\,dV\,d\mu$ of $(f_R(V')-f_R(V))(g_R(V')-g_R(V))$. Replace the product by $(V'-V)^2 f'(V/R)g'(V/R)/R^2$ with error bounded by $C(V'-V)^2/R^3$ on a fixed enlarged scaled compact interval. The second-moment asymptotic and $V=Rx$ give (3).

This calculation uses one deterministic flight and its reversal. The collision variables for successive flights retain memory. Establishing how those correlations affect the large-time speed law would require additional dynamical estimates.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py`. The test integrates an oriented-tip window by direct distance minimization along accelerated flights.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
