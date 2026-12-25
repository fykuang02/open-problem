# PC-15157 · A corner obstruction for three harmonic hard rods

[Physics Commons PC-15157](https://openrsi.foundation/openrsi-physics/commons/p/PC-015157/) · Partial result

**Theorem.** Suppose a first integral is real analytic only on the physical **interior**, with strict inequalities between successive centers at contact distance. Require that its values at interior points agree along every regular orbit segment (free motion and simple binary impacts). Then on the interior it is a function of the relative energy and the center-of-mass energy. This holds also on the reduced system with center of mass at rest, even if real analyticity is only on the interior of one fixed relative energy surface above minimum. No extension even to simultaneous contact is needed.

There is a smooth version of the local obstruction. On a fixed energy surface of the reduced system, a $C^\infty$ integral minus a constant has zero Taylor series on a strip of incoming directions at triple contact, in coordinates evaluating it strictly **before** the impacts. This is an infinite-order flatness constraint. It does not rule out smooth integrals that are flat there, or decide existence in the continuous or general piecewise smooth classes.

[Singh, Dhar and Moudgalya, Sec. 3, p. 5](https://arxiv.org/pdf/2607.18872#page=5) specify a power-series assumption around the unphysical phase-space origin. The following argument works locally at regular incoming and outgoing interior points on the two sides of the corner encounter. The obstruction comes from a second-order mismatch between the two orders of three binary collisions.

## 1. Physical geometry and two sections

Use unit mass and frequency by rescaling energy and time. Subtract the center of mass and work in the two-dimensional Euclidean plane of zero-sum positions and velocities. With rod length $a>0$, put $c=a/\sqrt2$. The unit inward normals of the two walls are the normalized successive coordinate differences. In an orthonormal frame with first axis along the bisector they are

$$
n_1=(1/2,\sqrt3/2),\qquad
n_2=(1/2,-\sqrt3/2),\qquad n_3=n_1+n_2=(1,0).
$$

The wedge is $n_i\cdot q\ge c$ for $i=1,2$, with vertex $u=(2c,0)$. The two velocity reflections are $r_i=I-2n_in_i^T$. Between impacts the free flow is $\Phi_t(q,p)=(q\cos t+p\sin t,p\cos t-q\sin t)$. The relative energy is $h=(|q|^2+|p|^2)/2$. Fix $h>2c^2$ and let $R=\sqrt{2h-4c^2}$.

Use the section of **free extensions** through $q_1=2c$ near the inward and outward radial rays. The intrinsic coordinates are

$$
 q=u+(0,y),\qquad
 p=(\pm\sqrt{R^2-y^2-z^2},z).
$$

The coordinate $q_1$ here is along the bisector, not a particle label. In the full system fix positive center energy and adjoin its phase $\theta$ advancing at unit speed. Suppress this phase in the reduced system.

The section itself is generally unphysical. Evaluate $f_-(y,z,\theta)$ by flowing the minus sign data freely for time $-\epsilon$ and evaluating the integral there. For $f_+$ use the plus sign and time $+\epsilon$. Use a sufficiently small fixed $\epsilon>0$. Both evaluation points are strictly inside the wedge for all sufficiently small $y,z$. This defines regular functions even at $y=z=0$ and uses no values of the integral at forbidden points.

For incoming $z$ near zero and nonzero small $y$, the local physical scattering has word $121$ on one side and $212$ on the other. To see this, unfold in the tangent wedge at the corner. The three wall crossings for word $121$ have, to first order in $y$, times

$$
-\frac{n\cdot(0,y)}{n\cdot p},\qquad n=n_1,n_3,n_2,
$$

relative to the reference section clock. At $z=0$ these are $\sqrt3 y/R,0,-\sqrt3 y/R$, strictly increasing for $y<0$. For $y>0$ interchange 1 and 2. These orders persist for small $z$. More explicitly, under the scaling of displacement and time by $|y|$, the acceleration contributes only $O(|y|)$ to scaled velocities on bounded intervals. The straight flights have transverse hits away from the vertex with positive distance to the other face at each hit, and outgoing normal velocities strictly positive after the third. The incoming and outgoing portions outside this scaled neighborhood are monotone in both normal coordinates for small $\epsilon$. This proves the itinerary and the absence of further local impacts.

Each word defines an analytic germ $S_w$ mapping the incoming section to the outgoing section. Solve each free contact equation near time zero, reflect, extend freely, then restore $q_1=2c$ on the outgoing flight, including the elapsed phase. Every implicit derivative in time is nonzero at the reference orbit. These germs exist for either sign of $y$, using signed flight durations when necessary. Their inverses use the reversed words. The two physical equalities $f_-=f_+\circ S_w$ hold on their respective open sides. Thus they hold on both sides for analytic integrals. Even for smooth integrals they hold to every order along $y=0$ by one-sided differentiation, also in the parameters $z,\theta$. In particular

$$
 f_-= f_-\circ C,\qquad C=S_{212}^{-1}S_{121}, \tag{1}
$$

as an identity of Taylor series in $y$ with smooth coefficients. Neither a law at the triple collision nor motion on the wrong side of a wall is invoked as a physical process.

## 2. Second-order mismatch

Near $y=z=0$ the analytic composition has the form

$$
 y'=y+d(z)y^3+O(y^4),\qquad
 z'=z+A(z)y^2+O(y^3),\qquad
 \theta'=\theta+O(y^3),
 \qquad A(0)=-18\sqrt3\,c^2/R^3 . \tag{2}
$$

Here we compute the coefficient, including the effect of restoring the section.

Represent each free flight by its extrapolated displacement $Y=q-u$ and velocity $p$ at the **same** reference clock time zero. For a physical reflection with inward normal $n$, the time $\tau$ satisfies

$$
(c+n\cdot Y)\cos\tau+(n\cdot p)\sin\tau=c.
$$

Let $P_c=-(c+n\cdot Y)\sin\tau+(n\cdot p)\cos\tau$. Back-propagating the reflected velocity to clock zero changes $Y$ by $2nP_c\sin\tau$ and $p$ by $-2nP_c\cos\tau$. Unfold after this step by reflecting both $Y$ and $p$ by $I-2nn^T$. The resulting map is

$$
 T_n:(Y,p)\mapsto
 \big(Y+2cn(1-\cos\tau),\ p-2cn\sin\tau\big).
$$

In unfolded variables the next normal is transformed by the inverse cumulative reflection. For the concatenated word $121212$ the successive normals are $n_1,n_3,n_2,-n_1,-n_3,-n_2$ and the final frame is the original one. The same contact time works for the inverse, $T_{-n}=T_n^{-1}$. The intermediate section may be skipped, since resetting a free clock then undoing the reset does not change any of the physical contact points or velocities. This applies to analytic germs by uniqueness of the near-zero contact roots.

Write $d_i=(n_i\cdot Y)/(n_i\cdot p)$ and $P_i=n_i\cdot p$. The leading increments in $(Y,p)$ of $T_{n_i}$ are

$$
 U_i=c n_i d_i^2,\qquad V_i=2c n_i d_i ,
$$

with errors of orders three and two in $Y$, respectively. In composing these increments, differentiation in $Y$ loses one power but is multiplied by a displacement of order two, while differentiation in $p$ is multiplied by one of order one. Thus each additional substitution costs at least one order. Opposite steps cancel the leading increments, and the pure second-order velocity terms cancel against those of their inverses, including the self-substitutions. For each ordered pair $i,j$ from the list $(1,3,2)$ the remaining second-order contribution is $D V_j(U_i,V_i)-D V_i(U_j,V_j)$, or

$$
 2c^2(n_i\cdot n_j)
 \left[
 \frac{n_j}{P_j}(d_i^2-2d_i d_j)
 -\frac{n_i}{P_i}(d_j^2-2d_i d_j)
 \right].
$$

In particular the displacement changes by $O(|Y|^3)$. At $z=0$ use $p=(-R,0)$ in the second-order terms, so $d_1=-\sqrt3 y/R$, $d_2=-d_1$, $d_3=0$. The pairs involving $n_3$ cancel and the other pair gives the transverse coefficient in (2). To restore the incoming section requires a time shift of order three because the longitudinal velocity is bounded away from zero. This changes neither the second-order coefficient nor the order-three displacement estimate, and advances the center phase only at order three. This proves (2).

## 3. A transverse family of free returns

Write $b_0(z,\theta)=f_-(0,z,\theta)$. At order two in (1) we get $A(z)\partial_z b_0=0$. Thus $b_0$ is independent of $z$ near zero. At the vertex both words take the incoming velocity to the outgoing one with the **same** transverse velocity, since $r_1r_2r_1=\operatorname{diag}(-1,1)$. Consequently $f_+(0,z,\theta)=b_0(\theta)$ as well.

A free flight starting at the vertex with velocity $(P,z)$, $P=\sqrt{R^2-z^2}$, returns to the line $q_1=2c$ at time

$$
 T(z)=2\arctan(P/(2c)).
$$

Its incoming section coordinates are $(z\sin T(z), z\cos T(z))$. The radial flight at $z=0$ lies strictly inside the wedge between its endpoints. Choose $\epsilon<T(0)/3$ small enough for Section 1. By compactness the segment from $\epsilon$ to $T(z)-\epsilon$ is physical and collision-free for small $z$, even though its extensions may cross a wall. Hence

$$
 f_-(z\sin T(z),z\cos T(z),\theta+T(z))=b_0(\theta). \tag{3}
$$

In the reduced system the right side is a constant already. In the full system set $z=0$ in (3). At energies where $T(0)/(2\pi)$ is irrational, continuity makes $b_0$ constant in phase. These energies are dense since $T(0)$ is strictly increasing in $h$. The conclusion extends to every $h$ by continuity of an integral on the physical interior, choosing a common local $\epsilon$ as $h$ varies. This last step assumes the full integral is defined for varying energies.

Subtract the constant at the given energies. If all coefficients below degree $k\ge1$ vanish in the incoming section, let $b_k(z,\theta)$ be the coefficient of $y^k$. From (1) at degree $k+2$,

$$
 A(z)\partial_z b_k+k d(z)b_k=0.
$$

There is no center-phase derivative at this order. From (3), dividing by $(z\sin T(z))^k$ and taking $z\to0$, we have $b_k(0,\theta)=0$ since $\sin T(0)>0$ and the initial phase is arbitrary. The linear equation and $A(0)\ne0$ give $b_k=0$ throughout a common interval about zero. Induction proves the smooth flatness assertion.

For a real-analytic integral this implies equality to the constant in an open set on the energy surface by the free flow box. The physical relative energy interior is connected. For $|q|<\sqrt{2h}$ the allowed positions are a convex intersection of the open wedge and disk, with a connected momentum circle over each point. The points with $p=0$ are in its closure. A fixed positive center energy adds a circle. Analytic continuation on this connected real-analytic manifold proves constancy throughout. The center-at-rest case follows directly by the reduced proof.

## Reproduction and limitations

Run `python -B -I check.py` with Python 3, SymPy and mpmath. The [script](check.py) recomputes the quadratic mismatch from the six **physical-frame** reflection equations without the unfolded expansion. It also checks both nearby physical itineraries numerically. See [output](check_output.txt) and [work log](log.md).

The numerical motivation is [Bagchi et al.](https://arxiv.org/pdf/2306.11713). The proof does not use a Lyapunov estimate or presume ergodicity. It handles a real-analytic integral on the physical interior even if singular at the unphysical origin. The flatness result for smooth integrals is local and does not exclude functional independence almost everywhere. No assertion is made for merely continuous integrals.
