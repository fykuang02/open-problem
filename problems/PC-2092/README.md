# PC-2092 · A joint shrinking-range limit for spherical alignment

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002092/) · [Bouin and Frouvelle, introduction](https://arxiv.org/pdf/2604.05927#page=2) · [Fixed-kernel and kinetic theory](https://doi.org/10.1137/21M1405885)

**Partial theorem.** Take $d\ge2$, the unit flat torus, normalized sphere measure, a nonnegative $C_c^\infty$ spatial kernel of integral one and independent identically distributed particles with a smooth probability density. Suppose the local equation in the question has a smooth solution $f$ on $[0,T]$. I prove the requested joint limit under
$$
 R=R_N\to0,\qquad N R^{2d}\longrightarrow\infty .
$$
In fact each fixed number of labeled **paths** converges in total variation to independent copies of the local nonlinear process. Empirical measures converge in probability in the weak topology, uniformly in time. This includes polynomial ranges $R=N^{-\gamma}$ for $0<\gamma<1/(2d)$. The full condition $NR^d\to\infty$ and the whole-space problem are left open.

The point of the proof is a local exponential moment for the squared force error summed over particles. Simply squaring a large Poisson count would give an infinite exponential moment. I use a stopped dynamics, establish the estimate on the good set and bound the probability of reaching the stop under the interacting law.

## 1. Independent reference with the correct centering

Write $P_v=I-vv^{\mathsf T}$, $J[h](x)=\int vh(x,v)\,dv$, $F_R[h]=K_R*J[h]$ with periodization. Let $f_R$ solve
$$
 (\partial_t+v\cdot\nabla_x-\Delta_v)f_R
 =-\operatorname{div}_v(f_R P_v F_R[f_R])
$$
with the same data. For small $R$,
$$
 \sup_{t\le T}\big(\|f_R(t)-f(t)\|_{H^m}
 +\|F_R[f_R](t)-J[f](t)\|_\infty\big)\le C_T R
 \tag{1}
$$
for an integer $m>(2d-1)/2+2$. In particular the reference spatial density is bounded independently of $R$.

Here are details ensuring uniformity. For each fixed $R$ the nonlinear process exists globally by iteration of its deterministic mean field. Indeed for two bounded input fields with spatial Lipschitz and supremum bounds given by $\|K_R\|_{C^1}$, couple by the same Brownian motions. The squared mean distance at time $t$ is bounded by $C_{R,T}$ times the time integral of the squared supremum norm of the field difference by Itô's formula and Gronwall. The new fields obtained by convolution satisfy the same difference estimate and preserve the bounds. Iteration gives factorial convergence. The resulting field has bounded spatial derivatives of every order for fixed $R$. Smoothness in phase variables of the density follows also by transporting the initial density under the linear stochastic flow for that field. On the compact manifold all derivatives of the smooth drift and diffusion coefficients are bounded for fixed $R$, giving finite moments of derivatives of the flow and its inverse on finite intervals.

For a bound independent of $R$, take the equivalent Sobolev norm using words of length at most $m$ in spatial derivatives and infinitesimal rotations $\Omega_{ij}=v_i\partial_{v_j}-v_j\partial_{v_i}$. These span the tangent spaces, commute with $\Delta_v$ and are skew-adjoint. Commuting a word through transport costs at most $m$ derivatives since only its velocity factor is differentiated. Sphere divergence of a tangent field $Y$ is $\sum_{i<j}\Omega_{ij}(v_iY_j-v_jY_i)$. One rotation can therefore be integrated onto the test function, with commutator terms of order at most $m$ by the rotation Lie algebra. Writing $w=f_R-f$, the flux difference has norm at most $C_T(\|w\|_{H^m}+R)$ while $\|w\|_{H^m}\le1$. This follows from the Sobolev product estimate, the contraction of spatial convolution, and the first-moment translation bound
$\|(K_R-I)*J[f]\|_{H^m_x}\le C R\|f\|_{H^{m+1}}$, with $I$ denoting the point mass. Absorbing half the angular gradient energy gives
$$
 \frac{d}{dt}\|w\|_{H^m}^2\le C_T(\|w\|_{H^m}^2+R^2).
$$
This proves (1) by continuation. Using $f_R$ to center particle fluctuations keeps the deterministic kernel error out of the many-particle entropy.

## 2. Stopping and the independent probability of a stop

Let $Q$ be the product of $N$ reference path laws with drift $P_v F_R[f_R](t,x)$ and angular Brownian generator $\Delta_v$. Write $n=NR^d$. Partition space into equal cubes of side $1/\lceil R^{-1}\rceil\in[R/2,R]$. Let $\tau$ be the first time some closed cube contains at least $M n$ particles, with a large fixed $M$. This is a stopping time for continuous paths. Under $Q$, at grid times spaced by at most $R$ the number in the $R$-enlargement of a given cube is binomial with mean at most $C n$ by (1). The positions move at speed one. A hit implies such a count at the preceding grid time. Thus for $M$ large,
$$
 Q(\tau\le T)\le C_T R^{-d-1}e^{-c n}.
 \tag{2}
$$
Let $P$ be the law using the true interacting dynamics until $\tau$ and the independent reference drifts thereafter. The original paths can be coupled to agree with these through $\tau$ by strong uniqueness.

## 3. A good-set exponential moment

At any fixed time let $G$ mean all cube counts are below $Mn$ and put
$$
 D(x)=N^{-1}\sum_j K_R(x-X_j)V_j-F_R[f_R](t,x),\qquad
 S=\mathbf 1_G\sum_i |D(X_i)|^2.
$$
I claim that for constants independent of $N,R,t$, when $n\ge1$,
$$
 \log E_Q e^{a S}\le C R^{-d}+C\log(2N)
 \tag{3}
$$
for some fixed $a>0$.

First use a Poisson cloud of intensity $N f_R(t,x,v)\,dx\,dv$, retaining the deterministic denominator $N$. For a cube $B$ centered at $b$, let $U_B$ contain all positions contributing to $D(b+R z)$ for $z\in[-1,1]^d$, taking a fixed multiple of $R$ as its radius. On $G$, every $U_B$ contains at most $M' n$ points since it meets a bounded number of cubes. Put $G_B=\{\#U_B\le M'n\}$. With $Z_B(z)=\sqrt n D(b+Rz)$,
$$
 S\le M\sum_B \mathbf 1_{G_B}\sup_{z\in[-1,1]^d}|Z_B(z)|^2 .
 \tag{4}
$$

Each scalar component $Y$ of any $z$-derivative through a fixed order $k>d/2$ at a fixed $z$ is a compensated Poisson integral of a function $h$ supported in $U_B$ with $|h|\le C/\sqrt n$ and $\int h^2 N f_R\le C$. Indeed the scaled derivatives differentiate $K$ with no inverse powers of $R$ beyond its normalization. Consequently
$$
 \log E e^{\lambda Y}=\int(e^{\lambda h}-1-\lambda h)N f_R
 \le C\lambda^2,\qquad |\lambda|\le\sqrt n .
$$
On $G_B$, $|Y|\le C_0\sqrt n$ by counting the jumps and bounding the compensator. For $0\le u\le C_0\sqrt n$ use $\lambda=\pm c_0 u$ with sufficiently small $c_0>0$ to obtain
$\Pr(G_B,\ |Y|>u)\le 2e^{-c u^2}$. For larger $u$ this probability vanishes. Integrating the tail bounds $E\exp(c'\mathbf 1_{G_B}|Y|^2)$ uniformly. Now Sobolev embedding bounds the squared supremum in (4) by a constant times a sum of integrals of these squares. Jensen's inequality for the normalized sum and integral gives the same uniform exponential bound with a smaller coefficient for each summand of (4).

The intersection graph of the $U_B$ has bounded degree. Greedy coloring uses boundedly many colors. Apply Hölder over the colors, reducing $a$ by that number, and independence of disjoint Poisson restrictions within each color. The resulting log moment is at most $C R^{-d}$. Conditioning on exactly $N$ points costs at most $C+\frac12\log N$ by Stirling and gives (3), since $S$ is symmetric.

## 4. Returning to the original paths

Let $H_t$ denote relative entropy of $P$ with respect to $Q$ on paths through $t$. The spherical noise can be realized in Stratonovich form as $\sqrt2 P_v\circ dB$. A tangent drift change $P_v D$ costs at most $|D|^2/4$ per unit time by Girsanov and data processing. The integrands are bounded for fixed $N,R$, including after stopping. Entropy duality at each time and (3) imply
$$
 H_t \le \tfrac14\int_0^t E_P S_s\,ds
 \le \frac{1}{4a}\int_0^t (H_s+C R^{-d}+C\log(2N))\,ds.
$$
Here $s<\tau$ implies $G_s$, and the nonnegative good-set cost can be retained even after a stop. Thus $H_T\le C_T(R^{-d}+\log(2N))$. The binary entropy inequality and (2) give
$$
 P(\tau\le T)\le
 \frac{H_T+\log 2}{\log(1/Q(\tau\le T))}
 \le C_T\frac{R^{-d}+\log(2N)}{NR^d}=o(1).
$$
Indeed $n/\sqrt N\to\infty$. This is the step that requires the extra power of the interaction volume.

Exchangeability and entropy superadditivity over disjoint blocks of $k$ paths bound the relative entropy of the first $k$ paths by $H_T/\lfloor N/k\rfloor$. Pinsker's inequality and the stopping coupling transfer convergence to the original $k$ paths. By (1) and another one-particle Girsanov comparison the reference law converges in total variation to the local path law. This proves the path assertion. For bounded continuous path tests the first two marginals give convergence of empirical averages in mean square. A countable convergence-determining class on continuous path space gives weak convergence in probability of the empirical path law. Pushing forward by time evaluations gives uniform weak convergence of the marginals, for example by the bounded Lipschitz distance using the supremum path metric.

## Scope and verification

The local kinetic equation and the distinction between fixed and shrinking ranges are discussed by [Bouin and Frouvelle](https://arxiv.org/abs/2604.05927). The additional argument here treats the joint particle limit on a smooth interval. The stopping restriction is a proof limitation. The [check](check.py) exercises Poisson centering, occupancy truncation, periodic patch coloring and the size of the entropy-to-stop ratio. Run `python -B -I -X utf8 check.py` and compare [output](check_output.txt). See the [research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
