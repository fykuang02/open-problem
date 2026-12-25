# PC-1568 · A monodromy moment algorithm at every finite time on a periodic domain

[Physics Commons problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-001568/)

**Partial result.** For arbitrary statistically homogeneous periodic input laws supported in a bounded $H^1$ ball I give a convergent ensemble calculation of the periodic spectral law, the entire intensity distribution, the intensity correlation and the field coherence and spectrum for the focusing cubic NLS. It works on every fixed finite time interval with no restriction on the number of open spectral gaps or a soliton-dominance assumption. A truncation extends it to unbounded laws under a moment condition. The computation uses polynomial operations on joint moments of **based monodromy matrices**, with no evolution or averaging of individual realizations. The dimensions can be very large. I claim convergence, not numerical efficiency.

The periodic alternative is essential here. There is no infinite-line scattering theorem or uniform-in-period limit in this result. The time dependence includes transients of any finite duration. The last section shows why even homogeneous smooth input need not reach a stationary one-point law at long time.

For context see [Congy et al.](https://arxiv.org/abs/2307.08884), [Congy and El](https://arxiv.org/abs/2605.06306), the spectrum distinction in [#2917](https://github.com/OpenRSI-Foundation/physics-commons/issues/2917), and the short-time and special-ensemble results in [#5259](https://github.com/OpenRSI-Foundation/physics-commons/issues/5259). Discretization of nonlinear Fourier data has a substantial literature, for example [Wahls and Poor](https://arxiv.org/pdf/1402.1605). The construction here exploits closure of **the whole Laurent monodromy** and recovery at its extreme coefficients to propagate ensemble moments. It does not close the hierarchy at a fixed moment order.

## Spectral input

Write $P$ for the spatial period and $q=\psi$. Use the entire matrix $M_q(\lambda)=F_q(P,\lambda)$ with
$$
 \partial_x F_q=
 \begin{pmatrix}-i\lambda&q\\-\bar q&i\lambda\end{pmatrix}F_q,\qquad
 F_q(0,\lambda)=I.
$$
This is periodic scattering data with the base point and basis retained. Its trace determines the Floquet multipliers by $\mu^2-\operatorname{tr}(M)\mu+1=0$. The matrix also retains the eigenlines, and at degeneracies the entire germ is available. A trace law alone would lose essential information.

For $H^1$ norm bounded by $B$, joint mixed moments at any finite list of spectral parameters follow by the ordered exponential series. Multiply out the entries and integrate the supplied initial field correlations, including conjugates. The tail of each series at order $d$ is bounded by $\sum_{j>d}(P(|\lambda|+C_P B))^j/j!$. Hence on compact spectral sets this calculation is uniform. The entries are bounded there, so all joint moments determine their joint law by polynomial approximation. Evaluations at countably many dense parameters determine the entire random matrix. This also determines any measurable selection of spectral data, with no requirement of simple bands.

We record why this full continuum matrix law suffices as the starting point for the inverse step. On the bounded $H^1$ ball, compact in the uniform topology by the one-dimensional modulus of continuity and weak compactness, the map into entire matrices is continuous and injective. To check injectivity, compare fields $p,q$ with equal matrices. For real $\lambda$, the first column of $F_q(x)$ has the form
$$
 F_{11}=e^{-i\lambda x}\left(1+\int_0^x a(x,s)e^{2i\lambda s}ds\right),
 \qquad F_{21}=e^{-i\lambda x}\int_0^x b(x,s)e^{2i\lambda s}ds
$$
with bounded kernels on the triangle. Indeed at order $j\ge1$ of Duhamel expansion about the diagonal equation $s$ is the total time in component two, an alternating sum of the switching positions plus possibly $x$. Eliminate one switching position, with unit Jacobian. The remaining ordered volume is at most $x^{j-1}/(j-1)!$ and the product is bounded by $\|q\|_\infty^j$. The same holds for $p$.

Integrate the derivative of $F_p^{-1}F_q$ and use entry 21. With $d=q-p$ one obtains zero for the integral of
$\bar d F_{p,11}F_{q,11}+d F_{p,21}F_{q,21}$
over $[0,P]$. In its Fourier representation with phase $e^{-2i\lambda y}$, the leading density on $0<y<P$ is $\bar d(y)$. Every other contribution has $y=x-s$ with $0\le s\le2x$ and a bounded kernel (products give bounded convolutions). Fourier uniqueness gives
$|d(y)|\le C\int_y^P |d(x)|dx$ almost everywhere. Backward Gronwall gives $d=0$.

Thus inverse evaluation at any point is continuous on this compact spectral image. Joint expectations of continuous functions of finitely many reconstructed values are approximable by polynomials of finitely many entries of $M,\bar M$, by Stone–Weierstrass. If desired the approximation can be specified by search over rational polynomials: test uniform errors on the initial ball using finite nets and uniform continuity bounds for the **forward** map and the target sample function. Finite nets can be taken by Fourier truncation (uniform tail $O_P(B/\sqrt m)$ beyond mode $m$ by Cauchy–Schwarz) and quantization inside the remaining ellipsoid. The ordered exponential has a uniform Lipschitz bound on bounded spectral sets by Duhamel. A strict tolerance can therefore be met by dovetailing the polynomial and mesh searches. This is a static inverse procedure, independent of time evolution. In practice there is a direct initial-moment shortcut below.

## Discrete spectral flow and exact inverse readout

Put $h=P/N$, $N\ge3$. At time zero let $u_j=h q(jh,0)$ and $r_j=-\bar u_j$. Indices are cyclic. Use the transfer matrix and its based product
$$
 U_j(z)=\begin{pmatrix}z&u_j\\r_j&z^{-1}\end{pmatrix},\qquad
 M_j(z)=U_{j+N-1}(z)\cdots U_j(z).
$$
These polynomials in $z,z^{-1}$ have degrees between $-N$ and $N$. At $z=e^{-i\lambda h}$ the product converges to the continuum transfer based at $jh$, uniformly on compact $\lambda$ sets, by the first-order product integral and the uniform modulus of continuity of the $H^1$ ball. In particular $\det M_j=\prod_l(1+|u_l|^2)\to1$. Joint moments of their coefficients are directly polynomials in initial joint sample moments. Thus one can either use the continuum spectral law and static inverse above or compute the required refining spectral laws during the direct step.

There are four exact inverse identities:
$$
 [z^{N-1}]\,(M_j)_{12}=u_j,\quad
 [z^{1-N}]\,(M_j)_{12}=u_{j-1},\quad
 [z^{N-1}]\,(M_j)_{21}=r_{j-1},\quad
 [z^{1-N}]\,(M_j)_{21}=r_j .
$$
For instance the highest 12 term must switch to the first component immediately and stay there. More switches decrease the possible absolute degree.

Define
$$
 B_j(z)=\begin{pmatrix}
 z^2-1-u_jr_{j-1}& z u_j-z^{-1}u_{j-1}\\
 z r_{j-1}-z^{-1}r_j&1-z^{-2}+u_{j-1}r_j
 \end{pmatrix}.
$$
For the integrable Ablowitz–Ladik approximation
$$
 i\dot u_j+h^{-2}\big[(1+|u_j|^2)(u_{j+1}+u_{j-1})-2u_j\big]=0
$$
direct multiplication gives
$\dot U_j=(i/h^2)(B_{j+1}U_j-U_j B_j)$ and telescoping yields
$$
 \dot M_j=(i/h^2)[B_j,M_j].                                                 \tag{1}
$$
Thus the trace and determinant are conserved. Crucially **each based matrix evolves by itself**, because its extreme coefficients supply all four quantities in $B_j$. Retain coefficients of the commutator through degrees $\pm N$. Higher coefficients vanish on admissible data. This gives a polynomial vector field of degree at most three in the real and imaginary parts of the coefficients. For a two-point function only the joint law of two bases is needed. Their evolutions use the same autonomous vector field and their initial dependence is retained. No assumption of independent spectral phases is made.

## Ensemble steps with error control

For a real coordinate vector $X$ of one or two matrices, let $F$ be the field from (1), $\mathcal D=\sum F_l\partial_{X_l}$. Observables at mesh points are polynomials in $X$ by the inverse formulas, dividing by $h$ for field samples. For each target polynomial $f$ the mean after a short step is calculated by the series
$$
 \sum_{j\ge0}\frac{\Delta^j}{j!}\,\mathbb E\,\mathcal D^j f(X).
$$
Use it backwards on the observable over successive steps and take only one expectation on the **initial** moments. To see convergence, choose a common coefficient bound $R\ge1$ for the discrete solutions in the time interval. Such a bound follows already from conservation of $\prod(1+|u_l|^2)$ and the transfer product for fixed $h$. This conservation also precludes finite-time blowup. Put $\|f\|_R=\sum |f_a|R^{|a|}$ in monomial coordinates and $\Lambda=\max_l\|F_l\|_R/R$. Then
$$
 \|\mathcal D^j f\|_R\le \|f\|_R \Lambda^j\prod_{k=0}^{j-1}(\deg f+2k).
$$
Taylor's real-time remainder on the actual compact trajectories is bounded by the next such majorant times $|\Delta|^j/j!$ for truncation before order $j$. It tends to zero for $2\Lambda|\Delta|<1$. Divide any fixed horizon into finitely many such steps, approximating the current polynomial at each step to error below the target tolerance divided by the number of steps. Earlier transport does not amplify uniform observable error on the actual time slices, so the errors add. The calculation involves only polynomial recursions and the input correlation hierarchy.

## Continuum limit

Put $v=u/h$. Its equation is
$$
 i\dot v_j+\Delta_h v_j+|v_j|^2(v_{j+1}+v_{j-1})=0 ,
$$
where $\Delta_h$ is the centered second difference divided by $h^2$. This fixes the coefficient 2 in the limiting equation. We detail convergence to justify the moment algorithm at arbitrary finite times.

Use the grid norm $\|v\|_{1,h}^2=h\sum(|v_j|^2+|(v_{j+1}-v_j)/h|^2)$. Piecewise linear interpolation, or summing differences from a point below the mean square, gives a uniform bound into the sup norm. Pointwise products obey a uniform algebra estimate by the difference rule, and shifts preserve the norm. The cubic term is therefore Lipschitz on balls uniformly in $h$. The linear group is unitary in this norm by Fourier transformation. Sampling a periodic $H^1$ function is bounded in this norm by the embedding and the integral Cauchy–Schwarz inequality on each edge.

In the continuum the same algebra and Duhamel contraction give local $H^1$ existence and stability. The conserved mass $\int |q|^2$ and energy $\int(|q_x|^2-|q|^4)$ give a uniform global $H^1$ bound since
$\|q\|_\infty^2\le P^{-1}\|q\|_2^2+2\|q\|_2\|q_x\|_2$.
The identities follow for smooth solutions by integration by parts and for $H^1$ by approximation. Smooth solutions persist on bounded intervals: for integer $s\ge1$ the Fourier convolution inequality $\||q|^2q\|_{H^s}\le C_s\|q\|_{H^1}^2\|q\|_{H^s}$ follows by placing the weight on a largest frequency and summing the others in $\ell^1$. Gronwall applies.

For smooth data the sampled continuum solution has residual $O(h^2)$ in $\|\cdot\|_{1,h}$ by Taylor expansion, also differentiating the residual once in space. Duhamel and Gronwall up to a first error of size one give convergence on the given horizon. For each $H^1$ datum approximate it in $H^1$ by smooth functions and apply the same uniform Lipschitz bound in a fixed ball about the smooth grid trajectory. This proves convergence for each datum. A bound independent of the datum and mesh is needed for taking expectations. Here is a direct argument. The discrete mass and Hamiltonian
$$
 M_h=h^{-1}\sum \log(1+h^2|v_j|^2),\quad
 E_h=h\sum\left|\frac{v_{j+1}-v_j}{h}\right|^2
 -\frac{2}{h}\sum\left(|v_j|^2-h^{-2}\log(1+h^2|v_j|^2)\right)
$$
are conserved. The first follows from the determinant and the second is $2M_h/h^2-2h^{-1}\sum\operatorname{Re}(\bar v_jv_{j+1})$. Differentiate the latter sum and use the equation: the nonlinear contributions are real multiples of $i|v_{j-1}+v_{j+1}|^2$, and the remaining imaginary parts sum to zero. Initially both quantities are bounded uniformly by the sampling bound and the logarithm inequality $0\le x-\log(1+x)\le x^2/2$. Since each $h^2|v_j|^2\le e^{hM_h}-1$, one has $h\sum|v_j|^2\le e^{hM_h}M_h$. The discrete analogue of the continuum sup bound follows by telescoping squared magnitudes from a site below average and Cauchy–Schwarz. The negative term in $E_h$ has magnitude at most $h\sum |v_j|^4$. Absorb the resulting linear term in the difference norm by its square. This proves the required uniform $H^1$ grid bound for bounded inputs. It follows that finite-time field moments converge by dominated convergence, including moving grid points tending to prescribed locations.

### Uniform grid error on the initial ball

One can make the convergence uniform on the input ball in the sup norm with error $O_{B,P,T}(h^{1/4})$ through a fixed time $T$. Here is a quantitative argument. Write $\mathcal S_h$ for sampling and $\|\cdot\|_{2,h}$ for grid $L^2$. On each mesh interval the fundamental theorem of calculus and Cauchy–Schwarz give
$$
 \|\mathcal S_h f\|_{2,h}\le C(\|f\|_2+h\|f'\|_2).
$$
Truncate the initial Fourier series at index $m=\lfloor h^{-1/2}\rfloor$ and call its continuum solution $q^{(m)}$. Both continuum solutions and the original sampled discrete solution have uniform $H^1$ bounds as just proved. The continuum $L^2$ difference is $O(1/m)$ throughout $[0,T]$ by Duhamel since the cubic term is Lipschitz in $L^2$ under a common sup bound. Sampling thus gives $O(1/m+h)$ grid $L^2$ error. The smooth solution satisfies $\|q^{(m)}\|_{H^a}\le C m^{a-1}$ for integers $1\le a\le5$ by the Fourier estimate above.

Before sampling, the centered second difference error has $L^2$ norm at most $Ch^2\|q^{(m)}\|_{H^4}$ and derivative norm at most $Ch^2\|q^{(m)}\|_{H^5}$ by the Fourier multiplier bound. The nonlinear consistency error is $h^2 |q^{(m)}|^2\Delta_h q^{(m)}$, with the same upper bounds by the $H^1$ algebra estimate and the difference multiplier. Thus the sampled equation has residual $O(h^2 m^3+h^3 m^4)$ in grid $L^2$. The discrete cubic nonlinearity is Lipschitz there under uniform sup bounds, by factoring differences and using that shifts are isometries. Applying Duhamel to the actual discrete solution and this sampled comparator, including the initial error $O(1/m+h)$, gives $O(h^{1/2})$ grid $L^2$ error to the original continuum solution. Finally the squared grid sup norm is bounded by a constant times the grid $L^2$ norm times the grid $H^1$ norm by the telescoping inequality. This proves the rate. Moving from a spatial point to a nearest grid point costs $O(h^{1/2})$ by the continuum $H^1$ bound. All fixed-degree local moment errors inherit the $O(h^{1/4})$ estimate before arithmetic truncation.

## Reading the requested observables

Obtain the moments of $I=|q(x,t)|^2$ by powers of the 12 readout times its conjugate, scaled by $h^{-2}$ per power. On bounded support these determine the law. Specifically approximate the continuous Poisson kernel $\epsilon/(\pi[(y-I)^2+\epsilon^2])$ by Bernstein polynomials on the known intensity interval, take the grid and polynomial limits at fixed $\epsilon$, then let $\epsilon\downarrow0$. This recovers the density at Lebesgue points for absolutely continuous laws and the entire probability measure weakly in general. A density cannot be demanded for all input laws, for instance a plane wave of fixed amplitude.

At bases separated by the grid approximation to $r$, multiply the two intensity polynomials for $C_I(r)$ or one field readout by the conjugate of the other for $C_q(r)=\mathbb E q(x+r,t)\bar q(x,t)$. Homogeneity is preserved. In the $P^{-1}$ Fourier series convention the requested wave-action spectrum is $P^{-1}\int_0^P C_q(r)e^{-2\pi i m r/P}dr$. The corresponding transform of $C_I$ is the intensity spectrum. Grid sums converge by the same bounds and continuity. All limits here mean refinements with ensemble arithmetic tolerances tending to zero.

For unbounded inputs one sufficient hypothesis is $\mathbb E(1+\|q_0\|_{H^1})^8<\infty$. Use the initial moment integrals restricted to $\|q_0\|_{H^1}\le B$, available from the prescribed law. Take the continuum limits there before increasing $B$. The continuum energy bound above gives $\sup_t\|q(t)\|_{H^1}\le C_P(1+\|q_0\|_{H^1})^2$, sufficient for all requested second and fourth products. This includes smooth periodic Gaussian noise. No moment determinacy assumption on an unbounded law is used.

## Recurrence instead of a universal stationary endpoint

For an explicit obstruction see also the doubly periodic solutions studied in [arXiv:1912.03924](https://arxiv.org/abs/1912.03924). Here is a direct construction. Choose $d(0)=0$, $d'(0)>0$ and
$$
 d''=-4d-48d^5,\quad a=-6d^2,\quad C=1+3d^4,\quad \theta'=a+2d^2.
$$
The oscillator $d$ is periodic. At time zero take the real periodic oscillation between the two simple real roots of
$Q_x^2=-Q^4+2d'(0)Q+1$.
Evolve $Q_t=d(a-2Q^2)$. The identity
$$
 Q_x^2=-Q^4+aQ^2+2d'Q+C
$$
persists since the difference of the two sides has time derivative $-8dQ$ times itself by substitution. In particular $Q$ stays bounded and $Q_{xx}=-2Q^3+aQ+d'$ by continuity across turning points. The real scalar flow preserves distinct values. Since $d$ reverses sign under reflection about its half-period zero and $a$ is unchanged, the second half retraces the first. Finally $q=e^{i\theta}(Q+i d)$ solves NLS by direct substitution. Randomize the spatial origin uniformly over its period and multiply by an independent uniform phase. This smooth homogeneous law has recurrent, nonconstant intensity statistics: the minimum intensity is zero initially and strictly positive when $d\ne0$. Thus the ensemble algorithm cannot in general be replaced by a stationary final law.

Run `python check.py` with NumPy for inverse readout and Lax tests on fixed deterministic arrays. The check uses no sampled evolution.
