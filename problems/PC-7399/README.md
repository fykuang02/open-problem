# PC-7399 · Equal force and torque strengths can give opposite almost-sure outcomes

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007399/) · [The motile active matter roadmap](https://escholarship.org/content/qt3tp1q95s/qt3tp1q95s.pdf) · [Peruani and Aranson, cold active motion](https://link.aps.org/accepted/10.1103/PhysRevLett.120.238101)

## Result

Measure time so that the propulsion speed is one. Write the conservative velocity as $F=-\nabla V$, absorbing mobility and time scaling into the potential. Fix any sup norms $A=\|F\|_\infty>1$ and $B=\|T\|_\infty>0$. For each of the three torque types there are two smooth stationary finite-range dependent environments with these same strengths and even the same joint law of the **force magnitude and torque field**. In one almost every trajectory converges to a bounded attractor. In the other almost every trajectory reaches arbitrarily large distances and there is no bounded attractor with a positive-volume basin. The force fields differ by sign. Almost every means for almost every environment, for Lebesgue-almost every initial position and heading.

Thus the proposed strength diagram is underdetermined by the stated statistical information. I also construct genuine attracting orbits at arbitrarily small positive strengths for all three types. This addresses what is possible across the class. It gives no transition line for a specified quenched law.

## 1. Local fields and their random placement

Use a homogeneous Poisson process of any fixed positive intensity in the plane. Retain exactly those points having no other point within distance $D$. Use independent marks at retained points, either a sign for the position-only torque or a preferred direction $\alpha$ for alignment, chosen uniformly. Each retained point carries a smooth field supported in a disk of radius $R$, where $D>20R$. Hence at most one disk contributes at a position. The field on any set depends only on the marked Poisson input within distance $D+R$, proving stationarity and finite-range dependence. There are almost surely infinitely many disks, by independent tests in disjoint large boxes. The constructed suprema are the actual strengths.

Inside a disk use polar coordinates relative to the center, with radial unit vector $e_r$. Choose $\lambda>B+1$ and a smooth radial profile $f$ with the following properties.

* $f(r)=\lambda r$ up to some $r_2>1/\lambda$. It increases to $A$ and then decreases to zero, vanishing smoothly for $r\ge R$.
* The outer crossing $b$ of $f=1$ is transverse with $f'(b)<0$. Thus $f>1$ for $1/\lambda<r<b$.

Such a profile follows by smoothly rounding a rising linear segment into a maximum and smoothly tapering a decreasing segment, choosing $1<\lambda r_2<A$. Use inward force $-f e_r$ or outward force $+f e_r$, with compactly supported potentials $\mp\int_r^R f(s)\,ds$ respectively. Both are smooth through the origin. Set the torque equal to a radial cutoff times one of
$$
 \pm B,\qquad -B\sin(\theta-\alpha),\qquad -B\sin(2(\theta-\alpha)).
$$
The cutoff equals one through $r_1$ with $1/\lambda<r_1<r_2$, and vanishes before $r_2$. Smoothness and separation give globally bounded derivatives and a complete flow with nonsingular finite-time maps on position and angle.

## 2. Consequences of crossing the outer circle

**Inward case.** Crossing to $r<b$ gives irreversible capture. The radial derivative is at most $1-f(r)$, so the trajectory reaches $r\le r_1$ in finite time if it did not start there. This smaller disk is forward invariant. There $x'=e(\theta)-\lambda x$ relative to the center. For the position-only torque the angle rotates with constant speed $\pm B$. The position converges exponentially to the periodic solution obtained by integrating the forcing from the infinite past, a circle of radius $1/\sqrt{\lambda^2+B^2}$. For either alignment torque the scalar angle converges to an equilibrium and the forced position converges to $e(\theta_\infty)/\lambda$. The unstable angle equilibria have zero-volume basins. For instance at any integer time after entry their exact angles form null sets, and one pulls back by a nonsingular finite-time map. Thus capture means attraction, including for the position-only torque.

**Outward case.** No trajectory can enter $r<b$ from outside. Those starting inside almost surely leave in finite time. In $r\le r_2$ the divergence in position-angle space is at least $2\lambda-2B>0$. Initial states staying there until time $t$ have volume at most the finite volume of that cylinder times $\exp(-(2\lambda-2B)t)$ by the Jacobian formula. Once at $r_2$, outward radial speed is at least $f-1>0$ until $b$. An asymptotic approach to $b$ without crossing can only lead to the saddle described below, since here the heading has become constant.

Outside the torque regions the heading is fixed until another torque region is reached. For either sign the motion with fixed heading is gradient ascent of $e(\theta)\cdot x-V(x)$. On $r\ge b$ its component along $e(\theta)$ is nonnegative. If such an orbit stays bounded, the squared speed is integrable and tends to zero (bounded derivatives give uniform continuity). Its limit set is connected and consists of stationary points. In a compact set there are finitely many relevant centers. On or outside the circle $r=b$ the only possible stationary points are at $r=b$ parallel to the heading for inward force, antiparallel for outward force. The same list applies to the torque-free outward annulus $r_2\le r<b$ including its limiting boundary. At those points the radial and transverse eigenvalues are $-f'(b),-1/b$ for inward force and $f'(b),1/b$ for outward force. Each is a saddle. For each heading its stable manifold has zero area. Fubini, countably many centers and pullback from integer times exclude all these exceptional orbits. This proves almost-sure unboundedness in the outward case.

## 3. Why the inward disks eventually catch almost every orbit

Until capture at $r<b$ there is no torque. Fix a deterministic starting state and orient coordinates $(x,y)$ with the heading along positive $x$. An outside path has nondecreasing $x$. In free space it moves horizontally. On a disk visit its total transverse displacement from entry at any point before exit is at most $2R$. Once it leaves a disk the straight ray does not reenter it before hitting another disk, by convexity. Between consecutive disk visits the center heights differ by at most $2R$. Their horizontal separation is therefore at least $\sqrt{D^2-4R^2}$ and must have positive sign by monotonicity and $D>20R$. Consequently any unbounded uncaptured path reaches arbitrarily large $x$.

There is a capture cross section of positive width. A horizontal incident ray aimed at a disk center enters $r<b$ transversely on the upstream side, with the inward force aiding propulsion. Continuous dependence gives a fixed tolerance $\varepsilon>0$ in transverse aim, which we take smaller than $R/4$.

The independence argument must allow for the exclusion distance in thinning the Poisson process. Here are details. Take successive vertical sections $x=L$ spaced by $10D$, starting ahead of the initial state. Whether the first arrival there before capture occurs, and its height $y_0$, are measurable from the Poisson input in $x\le L+R+D$. Indeed up to that arrival only the environment at $x\le L$ is needed. On arrival perform the following tests of fresh Poisson input.

1. Require a void in $L+R+D<x\le L+4D$, $|y-y_0|\le 10D$. Conditional on the past this has a fixed positive probability. Now the path up to $x=L+3D$ or failure to get there is determined. To see this, potential centers affecting it in the revealed strip can have their retention decided using the void. Centers farther to the right cannot reach it. The path cannot run out of the height window, since in a horizontal interval of length $3D$ the preceding separation estimate permits at most five visits, including any visit in progress. The resulting transverse variation is at most $10R$. This leaves more than the needed $R+D$ margin. In fact any contributing center lies at $x\le L+R+D$ and its retention needs information only through $L+R+2D$.
2. If it gets that far without capture, denote its new height by $y_1$. It is now moving freely. Require exactly one raw point in the disk of radius $\varepsilon/2$ about $(L+6D,y_1)$ and no other raw points in the rectangle $L+4D<x\le L+8D$, $|y-y_0|\le 10D$. This further test has fixed positive conditional probability. The point is retained because its entire exclusion disk is inside the rectangle. No intervening disk can steer the particle and the prescribed aim guarantees capture.

Failure ever to reach the intermediate section already prevents uncaptured arrival at the next section. Hence, uniformly over the revealed past on each arrival, the conditional probability of the next uncaptured arrival is at most $1-p$ for some $p>0$. Iteration rules out unbounded uncaptured paths for the deterministic starting state. Integrate over initial states on increasing bounded boxes and apply Fubini. The only remaining bounded uncaptured paths have null volume by the saddle argument in Sec. 2. This proves the almost-everywhere assertion.

## 4. Weak forces also permit local attraction

For any $A,B>0$ choose a ring of radius $r_0=1/B$ in each sufficiently large support disk. Use the inward convention $F=-f(r)e_r$ with a smooth signed compactly supported profile on an annulus, $f(r_0)=0$, $f'(r_0)>0$, $\max|f|=A$. Write $\varphi$ for position angle and $\psi=\theta-\varphi$. On a smaller annulus about the ring choose one of
$$
 T=B,\qquad T=B\sin(\pi-\psi),\qquad
 T=B\sin(2(3\pi/4-\psi)).
$$
Taper smoothly to zero off the annulus. These are respectively position-only, polar with preferred direction $\varphi+\pi$, and nematic with preferred axis $\varphi+3\pi/4$. They are nonsingular because the support avoids the center.

The equations $r'=\cos\psi-f(r)$ and $\psi'=T-\sin\psi/r$ have equilibrium $(r_0,\pi/2)$ with linearization
$$
 \begin{pmatrix}-f'(r_0)&-1\\ r_0^{-2}&0\end{pmatrix}.
$$
Both eigenvalues have negative real parts. Since $\varphi'=1/r_0$ along the orbit, this is an attracting circular motion with a positive-volume basin. The correlation range here can depend on $B$.

## 5. Weak-force escape for the three torque types

Suppose $0<A<1$ and $B>0$. For position-only torque we can give a positive-volume family escaping ballistically. Fix $0<d_0<\arccos A$. In one disk form a vector field
$$
 u=\sin(d_0)e_x+\nabla^\perp\psi,\qquad \nabla^\perp=(-\partial_y,\partial_x)
$$
with a compactly supported smooth bump $\psi$ equal to $\epsilon x^2$ near the center and of small $C^1$ norm. Let $m=\arg u$ (near zero), $d=\arcsin|u|$, and $\theta_\pm=m\pm d$. Choose the perturbation small so $d$ stays positive and $|m|+d$ is uniformly less than $\arccos A$. The two heading graphs coincide with the constant angles $\pm d_0$ outside the bump support. They require precisely the same position-only torque in zero force, since
$$
 e(\theta_+)\cdot\nabla\theta_+-e(\theta_-)\cdot\nabla\theta_-
 =2\operatorname{div}(\sin d\, e(m))=0 .
$$
Set $T$ equal to the common value. It is compactly supported and takes the nonzero value $2\epsilon\cot d_0$ at the center. Rescaling both angle functions by $(x,y)\mapsto(x/\ell,y/\ell)$ divides the resulting torque norm by $\ell$, so any $B$ is realized. Place a smooth radial potential of force norm $A$ in a disjoint surrounding annulus, taking $R$ and then $D$ large enough. Repeat at each retained point, keeping the same horizontal orientation. Where the force acts both heading graphs are constant. Everywhere we therefore have $T=(e(\theta_\pm)+F)\cdot\nabla\theta_\pm$. The graphs are invariant, and uniqueness of the smooth flow keeps the open interval of headings between them invariant. Throughout that interval the horizontal speed has a strictly positive lower bound $\inf\cos(|m|+d)-A$. Hence a positive fraction of starts escapes. This does not exclude traps outside the interval.

For either aligning torque there is also a simple escape example. Use the same stationary placement with any smooth potential of that strength, and a nonnegative amplitude taking values up to $B$ times $-\sin(j\theta)$, $j=1,2$. The direction has a deterministic preferred axis in the ensemble. The accumulated nonnegative amplitude acts as the time variable in the scalar angle equation, so the heading always converges. Projection along its limiting direction is eventually bounded below by $(1-A)/2$. This version uses homogeneity without rotational invariance. The strong-force pair above can use isotropic disorder.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py`. The check probes the local attracting orbits, saddle and separation inequalities, and the invariant heading graphs.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
