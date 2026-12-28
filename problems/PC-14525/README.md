# PC-14525 · A transverse instability test for trapped NaCs rows

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014525/) · [Work log](log.md) · [Interval checks](check.py) · [Output](check_output.txt)

**Partial result.** In the compensated pair-potential model, a straight row of three or more separated, comparably populated droplets satisfying either size test below cannot be a local energy minimum at the nominal trap frequencies. If the axial forces balance, a transverse displacement lowers its energy even if the internal state of each droplet is held fixed. In the point limit I also give a signature for time-of-flight images. It distinguishes axial dilation from the amplification of a transverse perturbation. The size and population assumptions have not been verified for the experimental droplets.

[Zhang et al., Figs. 2–3 and Methods](https://arxiv.org/pdf/2507.15208) describe the slow-ramp arrays with two to four peaks after release, together with the limited spatial resolution. [Ciardi et al., Figs. 3–4 and End Matter](https://arxiv.org/pdf/2606.30589) compare preparation-dependent energies for 1,200 molecules and propagate separated clouds. [Melero et al., Eqs. (1)–(3)](https://arxiv.org/pdf/2607.06130) include the angular short-range correction and study 1,500 molecules using imaginary-time projection including wider confinement. Here the test is a necessary inequality for local stability of **the proposed row itself**, independent of which competing preparation had lower sampled energy. Transverse instabilities of repulsive dipolar chains are known in other geometries, e.g. [Cartarius et al.](https://arxiv.org/abs/1405.6685) and [the quantum chain study](https://arxiv.org/pdf/1111.0778).

## 1. Conditions and result

Write $m$ for molecular mass and $a_0$ for the Bohr radius. For pair displacement $(X,Y,Z)$ let $R$ be its length, $p=Y^2/R^2$, $q=Z^2/R^2$, $t=\sin(2\xi)$. Use the potential
$$
 U=D\frac{X^2-Y^2}{R^5}+\frac{C_6}{R^6}B(p,q),\qquad
 D=\frac{\hbar^2}{m}\,53100\sqrt{3}\,a_0 t,\qquad
 C_6=\frac{\hbar^2}{m}(3200a_0)^4.                                      \tag{1}
$$
Take $0.15\le t\le0.22$ (including $\xi=5.7^\circ$). Either take $B=1$ or the angular polynomial of Section 3. The latter uses the printed decimal parameters of Melero et al. as model inputs. Use harmonic confinement with frequencies $\omega_x,\omega_y,\omega_z$ and $\sqrt{\hbar/(m\omega_y)}\ge25000a_0$, consistent with the oscillator lengths in the End Matter of Ciardi et al. at the stated frequencies.

Consider $k$ groups with fixed populations $n_i$ and centers $(x_i,0,0)$ in increasing order. Put $d_{ij}=x_j-x_i$ for $i<j$ and $g=\min d_{ij}$. For each pair of groups, average over one uniformly chosen molecule of each and their joint spatial law. Orient displacements from $i$ to $j$, so $\langle X\rangle=d_{ij}$, $\langle Y\rangle=\langle Z\rangle=0$. No factorization of this joint law is needed. In either test $d=d_{ij}$ and the conditions apply to **each** pair.

- **Compact groups.** Almost surely $(X-d)^2+Y^2+Z^2\le (0.10d)^2$.
- **Axially thin groups.** $g\ge35000a_0$, $|X-d|\le0.02d$ almost surely, and
$$
 \langle Y^2+(3/11)Z^2\rangle\le(0.13d)^2 .
$$
  There is no hard transverse cutoff in this second test.

The allowed variations translate each group independently while preserving all relative internal coordinates. For classical clouds these are literal displacements. For quantum states they are also trial variations when the groups occupy separate axial regions with positive clearance and fixed occupation. In one particle-label sector translate the full correlated wave function by these group shifts, then symmetrize over sectors. With separated supports the sectors remain disjoint, so normalization, kinetic energy and all intragroup expectations are unchanged. This argument assumes finite kinetic energy and independent translatability. It does not justify assigning particles by their instantaneous order in an overlapping condensate.

**Theorem.** Under either test, for $k\ge3$ a local minimum requires
$$
 \left(\frac{\omega_y}{\omega_x}\right)^2\ge
 \begin{cases}
 2128/425 > 5 &\text{if populations are equal},\\
 2660/781 > 3.40 &\text{if }\max n_i/\min n_i\le 6/5.
 \end{cases}                                                          \tag{2}
$$
The nominal squared ratio is $(27/15)^2=3.24$. Even $(29/13)^2<5$ rules out the equal case. This last comparison varies the two frequency inputs across the quoted ranges independently as a sensitivity test. No confidence level is inferred. There is no exclusion of two droplets by (2). In fact the proof only requires axial force balance and nonnegative transverse curvature to derive (2).

## 2. Comparing lateral curvature and axial balance

Define $F_{ij}=\langle-\partial_X U\rangle$ and $K_{ij}=\langle-\partial_Y^2 U\rangle$. These are per molecular pair, averaged before multiplying by populations. Write $W_{ij}=n_i n_j$, $N=\sum_i n_i$. At a local minimum the center of mass must vanish. Scaling all $x_i$ while retaining internal coordinates, and separately translating the groups along $y$ by amplitudes $v_i$ times a small parameter, gives
$$
 \begin{aligned}
 \frac{m\omega_x^2}{N}\sum_{i<j}W_{ij}d_{ij}^2
       &= \sum_{i<j} W_{ij} d_{ij} F_{ij},\\
 m\omega_y^2\sum_i n_i v_i^2
       &\ge \sum_{i<j}W_{ij}K_{ij}(v_i-v_j)^2 .                 \tag{3}
 \end{aligned}
$$
Indeed the first relation is a vanishing first derivative, using the pair form of variance. The second is a nonnegative second derivative. If a transverse first derivative does not vanish then one sign of the displacement already lowers the energy. Equation (3) can be tested directly on separate-cloud simulation configurations even when neither size test holds, provided differentiation under the average is valid.

Section 3 shows that at a putative minimum both cases satisfy
$$
 F_{ij}\le 3\alpha D d_{ij}^{-4},\qquad
 K_{ij}\ge 7\beta D d_{ij}^{-5},\qquad
 \beta/\alpha\ge19/25,\quad \alpha,\beta>0 .                    \tag{4}
$$
Restrict to displacements with $\sum n_i v_i=0$. Then $N\sum n_i v_i^2=\sum_{i<j}W_{ij}(v_i-v_j)^2$. Dividing (3) and using (4) shows that $(\omega_y/\omega_x)^2$ is at least $7\beta/(3\alpha)$ times
$$
 \mathcal{R}=
 \frac{\sum_{i<j}W_{ij}d_{ij}^{-5}(v_i-v_j)^2}
      {\sum_{i<j}W_{ij}(v_i-v_j)^2}
 \frac{\sum_{i<j}W_{ij}d_{ij}^2}
      {\sum_{i<j}W_{ij}d_{ij}^{-3}}.                           \tag{5}
$$

**Three centers.** Displace only the middle group, then subtract the weighted mean. Put $H=\max n_i/\min n_i$. The ratio of largest to smallest pair weight for three centers is at most $H$. Replacing all weights in (5) by one therefore loses at most a factor $H^2$. Normalize the adjacent gaps to $a,b$ with $a+b=1$. The unweighted expression is
$$
 \frac{a^{-5}+b^{-5}}2\frac{1+a^2+b^2}{1+a^{-3}+b^{-3}}
 \ge\frac{48}{17}.
$$
In fact $(a^{-5}+b^{-5})/(a^{-3}+b^{-3})\ge (a^{-2}+b^{-2})/2\ge4$ by identical ordering and convexity. Also $a^{-3}+b^{-3}\ge16$ and $a^2+b^2\ge1/2$. Thus $\mathcal R\ge48/(17H^2)$.

**Four or more centers.** For a closest pair $i,j$, take $v_i=1/n_i$, $v_j=-1/n_j$, the others zero. Keeping only that pair in the first numerator gives a quotient at least $(n_i+n_j)/(N g^5)$. Use $d_{ij}\ge (j-i)g$ in the second quotient. This gives
$$
 \mathcal{R}\ge
 \frac{2}{2+(k-2)H}\frac{1}{H^2}
 \frac{\sum_{h=1}^{k-1}(k-h)h^2}{\sum_{h=1}^{k-1}(k-h)h^{-3}} .
$$
At $k=4$ the last quotient is $20/(3+2/8+1/27)$. For $k\ge5$ the numerator is $k^2(k^2-1)/12$ and the denominator is bounded by $5(k-1)/4$ using $1+1/8+\int_2^\infty x^{-3}dx=5/4$. Thus $\mathcal R\ge 2k(k+1)/(15H^3)\ge4/H^3$. Taking the minimum over the three cases proves (2).

## 3. Certifying the force bounds

Use $U_D$ and $U_6$ for the two terms of (1). Direct differentiation gives
$$
 \begin{aligned}
 -\partial_X U_D &= D X R^{-5}(3-10p-5q),\\
 -\partial_Y^2 U_D &= D R^{-5}(7-65p-5q+70p^2+35pq).
 \end{aligned}                                                    \tag{6}
$$
In particular, at zero transverse displacement the angular interaction gives a curvature magnitude $7D/d^5$, rather than the $3D/d^5$ for an isotropic inverse cube.

To bound the second term set $A=1-2p-q$, $P=7q-1$. The angular version of (1) is
$$
 \begin{aligned}
 B={}&1-0.037(3q-1)-0.003(35q^2-30q+3)\\
 &-0.153 A t-0.027 A P t-0.124[(1-q)^2-8p(1-p-q)]t^2 .
 \end{aligned}
$$
Here the square bracket expresses $\sin^4\theta\cos(4\phi)$ in Cartesian coordinates. Define
$$
 \begin{aligned}
 L &=6B+2p B_p+2q B_q,\\
 J &=-6B+2(1-p)B_p-2q B_q,\\
 T &=-(1-8p)J-2p[(1-p)J_p-qJ_q].
 \end{aligned}
$$
Then $-\partial_X U_6=C_6 X R^{-8} L$ and $-\partial_Y^2 U_6=C_6 R^{-8}T$. This follows by using $\partial_Y U_6=C_6Y R^{-8}J$ and differentiating again. Evaluating these polynomials on rational intervals gives
$$
 \begin{array}{c|cc}
   &L&T\\ \hline
 0\le p,q\le0.01 & 0<L<7&T>0\\
 0\le p,q\le1 & L<9&T>-61 .
 \end{array}
$$
The function *angular* in [check.py](check.py) supplies the interval arithmetic including the partial derivatives. For the isotropic version $L=6$ and $T=6(1-8p)$ satisfy the same inequalities.

**Compact test.** The offset condition implies $p+q\le0.01$: the sine of the angle of any allowed vector to the center line is bounded by radius divided by center distance. The mean squared distance is at most $1.01 d^2$ because the offset has mean zero. By convexity of $u^{-5/2}$ and (6),
$$
 K_{ij}\ge D(7-0.65)(1.01)^{-5/2}d^{-5}
       \ge 7D(22/25)d^{-5}.
$$
Take $\beta=22/25$. Applying (3) to any pair with the two opposite mass-weighted displacements used above, and dropping other nonnegative terms, implies
$$
 d^5\ge 7\beta(n_i+n_j)\frac{D}{m\omega_y^2}.
$$
Now $mD/\hbar^2>13500a_0$ and the oscillator length is at least $25000a_0$. Even $n_i+n_j\ge2$ forces $d>35000a_0$ at a local minimum. If $n_i+n_j\ge600$ the requirement strengthens to $d>114000a_0$.

For $|X/d-1|\le r<1$ and $\langle X\rangle=d$, convexity gives the chord bound
$$
 \langle X^{-j}\rangle\le d^{-j}C_j(r),\qquad
 C_j(r)=\tfrac12[(1-r)^{-j}+(1+r)^{-j}].
$$
Both tests now have $C_6/(Dd^3)\le c_*=3200^4/(13500\cdot35000^3)$. From $R\ge X$, the upper force bound for the compact test follows with
$$
 \alpha=10/9>C_4(0.1)+(7/3)c_* C_7(0.1).
$$
These choices give $\beta/\alpha>19/25$.

**Thin test.** For all transverse displacements one has
$$
 -\partial_Y^2 U_D
 \ge D\left[7 X^{-5}-
     \left(\tfrac{165}{2}Y^2+\tfrac{45}{2}Z^2\right) X^{-7}\right].
$$
Indeed, in (6) use $(1+u)^{-5/2}\ge1-5u/2$ for the positive constant term with $u=(Y^2+Z^2)/X^2$, use $R^{-7}\le X^{-7}$ in the negative terms, and discard the last two positive terms. The factor $3/11$ in the test is $45/165$. Use Jensen's inequality on $X^{-5}$ and the uniform bound $X\ge0.98d$ in the corrections. Together with the second polynomial enclosure these give admissible constants
$$
 \begin{aligned}
 \beta &=1-\frac{165(0.13)^2}{14(0.98)^7}
              -\frac{61c_*}{7(0.98)^8}>0.768 ,\\
 \alpha &=C_4(0.02)+3c_*/(0.98)^7<1.005 .
 \end{aligned}
$$
This proves (4) also in the thin case. These sufficient tests are conservative. A density that violates either support bound cannot be certified by that test on the basis of a fitted Gaussian width alone.

### A time scale for the trapped row

Consider the nominal frequencies and a stationary triplet or quartet of 1,500 molecules with $H\le6/5$. For this paragraph assume undamped classical center mechanics with group masses $m n_i$ and rigid shapes. Let $\Gamma_{\max}$ be the maximum of the right side of the second line of (3) divided by $m\omega_x^2\sum n_i v_i^2$. When $g\ge35000a_0$, (4) follows from the size test alone, and applying the proof of (5) to the axial balance gives the corresponding lower bound from (2) for $\Gamma_{\max}$. If $g<35000a_0$ in the compact test, the closest-pair trial and $n_i+n_j\ge600$ give instead
$$
 \Gamma_{\max}\ge
 \left(\frac{27}{15}\right)^2
 \frac{7(22/25)\,600\cdot13500\cdot25000^4}{35000^5}>6 .
$$
These statements do not assume transverse stability.

The least mass-normalized eigenvalue of the full rigid Hessian is at most $\omega_y^2-\Gamma_{\max}\omega_x^2$ by restricting to shifts along $y$. Thus there exists a growing normal mode with linear e-folding time at most
$$
 \frac{1}{\omega_x\sqrt{\Gamma_{\max}-(27/15)^2}}.
$$
The bounds give less than 27 ms, or less than 8 ms for equal populations. This is a test of a *stationary* rigid row. A changing ellipticity, dissipation, internal shape response or a very small initial perturbation makes the conversion to a visible breakup time model dependent.

## 4. Release test in the point-dipole limit

In this section only, replace each droplet with an undeformable point, keep just $U_D$ between them, and keep the microwave fields fixed after release. Assume a force-balanced collinear row released from rest. This asymptotic model also admits stationary rows that are saddles.

The ordered axial stationary point for given populations exists and is unique because the harmonic energy plus $\sum_{i<j}W_{ij}D d_{ij}^{-3}$ is strictly convex in this chamber and diverges at collisions and at infinity. All separations expand by the **same** factor $b(u)$, with $u=\omega_x t_{\rm flight}$. This holds even for unequal populations because all forces scale as $b^{-4}$ relative to the balanced initial forces. Substitution into Newton's equation and uniqueness give
$$
 b''=b^{-4},\qquad b(0)=1,\qquad b'(0)=0.
$$
Hence $b'^2=(2/3)(1-b^{-3})$ and $(b^2)''=4/3+2b^{-3}/3$. First bound $1+2u^2/3\le b^2\le1+u^2$, then substitute these bounds in the second derivative and integrate once more to obtain
$$
 1+\frac{2u^2}{3}+\frac23(\sqrt{1+u^2}-1)
 \le b^2\le\frac{2u^2}{3}+\sqrt{1+2u^2/3}.                    \tag{7}
$$

Let $\Gamma$ be an eigenvalue of the transverse destabilizing form
$$
 \frac{7D\sum_{i<j}W_{ij}d_{ij}^{-5}(v_i-v_j)^2}
      {m\omega_x^2\sum_i n_i v_i^2}.
$$
The trapped squared frequency is $\omega_y^2-\Gamma\omega_x^2$. On release the full transverse stiffness matrix scales as $b^{-5}$ and the axial-transverse mixed derivatives vanish by reflection symmetry. A linear displacement prepared along this eigenvector with zero initial velocity has gain
$$
 A''=\Gamma b^{-5} A,\qquad A(0)=1,\qquad A'(0)=0.
$$
If $\Gamma\ge1$ then $A\ge b$, since $A-b$ starts at rest from zero and solves a linear equation with nonnegative coefficient $\Gamma b^{-5}$ and forcing $(\Gamma-1)b^{-4}$. Integrating $A''\ge\Gamma b''$ gives
$$
 A\ge1+\Gamma(b-1).                                               \tag{8}
$$
Thus the free expansion can amplify a small transverse deformation even **relative** to the increasing axial spacing. The bound concerns the derivative at zero displacement, without any finite-amplitude continuation assumption.

For three equal populations $n$ the centers are $-d,0,d$ by symmetry. The equilibrium condition gives $d^5=(51/16)nD/(m\omega_x^2)$. The transverse mode $(1,-2,1)$ therefore has $\Gamma=112/17$. In contrast the sole relative $y$ mode of two point droplets has $\Gamma=7/3$ by (3) and exact force balance, below the nominal squared frequency ratio. The following intervals use $\omega_x/(2\pi)=15$ Hz. The axial column applies to any force-balanced point row. The gain column uses the equal triplet.

| Flight time | Axial factor from (7) | Lower bound on transverse gain |
|---:|---:|---:|
| 15 ms | [1.6793, 1.6911] | 5.47 |
| 20 ms | [2.0309, 2.0504] | 7.79 |
| 25 ms | [2.3960, 2.4227] | 10.19 |

Consequently, in this limit the in-trap spacing inferred at each time must lie between the observed center spacing divided by the upper and lower axial factors respectively. Disjoint intervals after propagating measurement errors reject the assumed release model for a reproducible preparation. In the equal triplet the signed displacement $y_2-(y_1+y_3)/2$ isolates the zigzag mode and its response relative to the spacing is amplified by a factor greater than four after 25 ms. These predictions concern droplet centers, not maxima of a blurred density image. A zero mean of this signed displacement across shots would not exclude fluctuations of either sign.

## 5. Interpretation and reproduction

Run **python -B -I -X utf8 check.py** with Python 3 in this directory. Only the standard library is required. Rational interval operations verify the angular enclosures, numerical inequalities in the stability proof and the time-of-flight bounds. The flight calculation uses $3.1415926<\pi<3.1415927$ with rational square-root bisection. The [output](check_output.txt) is an author check. The question has expert review and no official checker.

In a simulation, the first test to perform is (3) on fixed groups using measured or sampled pair forces and their derivatives. A negative direction would give a lower-energy **bent** neighbor of the proposed row. It would not establish a single droplet as the optimum. The analytical size tests show explicitly how much evidence on the cloud shapes is needed for one route to this conclusion. Wide disks, substantial population imbalance, overlapping groups or extra anisotropic terms from imperfect microwave compensation can invalidate their application. The finite-size tests in Sections 1–3 do not transfer the point-release factors to these regimes.

The experiment does not supply the required in-trap joint spatial distributions. Imaginary-time equilibration is also distinct from physical propagation after trap switch-off. A straight image alone does not identify the initial state or prove local stability. The actual number of confined droplets, the global energy ordering and the dynamics selecting the observed patterns remain open here.
