# PC-14575 · Extracting a signed Majorana mass from particle-number spectra on an open strip

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014575/) · [Work log](log.md) · [Checks](check.py) · [Output](check_output.txt)

**Partial result.** I give a finite-strip test of the hypothesis that a neutral Majorana branch accompanies the charge sector. At three equally spaced lengths a strict log-concavity test on inverse ground-energy staggerings decides compatibility with a uniform Majorana mass and determines that mass even with an unknown velocity and end correction. At one length the input is five nearby ground energies and two lists of low excitation energies, obtainable in fixed-particle-number calculations. The test removes a smooth charging energy and cancels common oscillator levels, even at crossings. Within an open massive Majorana model it determines the **signed** hybridization in units of the neutral finite-size energy, without knowing either mode velocity. I also bound errors in the test, including the variation with the two microscopic couplings.

This gives a way to distinguish a small neutral gap from a small neutral velocity, or a localized end level from a propagating gapless branch. It is not a numerical determination of the first Pfaffian width. No many-body spectrum at seven or more legs is claimed here.

## 1. Sectors and observables

Use the open strip and gauge of [Palm et al., Eq. (1) and Fig. 2](https://arxiv.org/pdf/2407.18873) with flux $1/6$, allowing either choice of the onsite cutoff in the question. At width $w=L_y$ take
$$
 N=(L_x-1)(w-1)/6 .
$$
The lengths $L_x=25,37,49,61$ used in the original scaling example yield **even** $N$ for every integer width. In particular seven legs give $N=24,36,48,60$. Longer strips with $L_x=12j+1$ have this same parity advantage. The five spectra use **identical** size, flux and couplings. Only their central sector has exactly the target filling. For increasing $N$ each relative detuning is at most $2/N$.

Let $E_r$ be the ground energy with $N+r$ bosons. Measure
$$
 P=\frac{-E_{-2}+4E_{-1}-6E_0+4E_1-E_2}{8}.                       \tag{1}
$$
Let $G_j^{e}$ and $G_j^{o}$ be the excitation energies in sectors $r=0$ and $r=1$ respectively, sorted **with multiplicity**, with their own ground energy subtracted, including the ground level. The $r=-1$ list gives a second check. At cutoff $U_*$ in excitation energy define
$$
 A(U_*)=\sum_j (U_*-G_j^{o})_+ -\sum_j (U_*-G_j^{e})_+,\qquad
 x_+=\max(x,0).                                                    \tag{2}
$$
Use $U$ for the Hubbard repulsion throughout. Equations (1) and (2) are defined directly for the lattice Hamiltonian. Their interpretation below makes additional assumptions.

## 2. What the edge hypothesis entails

Suppose there is a single peripheral charge branch and a Majorana branch, with no change of bulk topological sector and no trapped vortex switching the neutral boundary conditions. The physical boson of a bosonic Moore–Read edge contains one Majorana field times a charge vertex. See [the local operator and parity constraint, Eqs. (2.5)–(2.8)](https://arxiv.org/pdf/2004.01720#page=4) and compare [the even–odd effect in Pfaffian Coulomb blockade](https://arxiv.org/pdf/0909.3588#page=27). These motivate the following fixed-sector ansatz for a folded open strip. The two edges are parts of one perimeter, without separately fixed parities.

* The charge ground energy is a smooth function $C(r)$. For the exact test take it cubic or lower on the five sectors. All oscillator excitation energies form the same additive multiset $\mathcal C$ in the two lists, with a unique ground level at zero. Its spacings are unknown.
* The positive neutral energies are $0<\epsilon_0<\epsilon_1<\cdots$, the same in all five sectors. Occupations are fermionic and the parity of their sum equals $r\bmod 2$. The allowed low energies are the sums of the charge and neutral energies in that parity. The vacuum energy is included in $C$. If the reference parity is reversed, reverse the roles of the excitation lists and the sign of (1).
* The ansatz only has to hold through the levels used and the ground states in the five sectors, with the errors specified below. Charge transfer into bulk quasiparticles, sector relaxation or strong hybridization with other gapless modes can violate it.

In particular $E_r=C(r)+\epsilon_0\mathbf 1_{\{r\ {\rm odd}\}}$, so $P=\epsilon_0$. The stencil cancels the first four polynomial terms exactly. For $C$ four times differentiable, its residual is at most $\sup_{[-2,2]} |C^{(4)}|/8$ by applying the fundamental theorem of calculus four times.

**Cancellation of the unknown oscillator spectrum.** Form the multiset
$$
 \mathcal S=\left\{ c+\sum_{j\in J}\epsilon_j-\epsilon_0:
 c\in\mathcal C,\quad J\subset\{1,2,\ldots\}\text{ finite and odd in size}\right\}.
$$
Then with $X=\epsilon_1-\epsilon_0$,
$$
 A(U_*)=\sum_{z\in\mathcal S}\min\{2P,(U_*-z)_+\},\qquad
 X=\min\mathcal S=\inf\{U_*:A(U_*)>0\}.                            \tag{3}
$$
To prove this, toggle the lowest neutral oscillator while leaving all other occupations fixed. If $J$ is even in size, the odd state has that oscillator occupied and the even state does not. Their energies measured from their respective ground states agree. If $J$ is odd in size, the odd excitation is $z$ and the even excitation is $z+2P$. This proves (3) without assigning any eigenstate to a particular branch. For sorted spectra the same pairing implies $G_j^o\le G_j^e\le G_j^o+2P$ where the levels are resolved. A violation larger than the error allowance falsifies the ansatz.

The ratio to use is
$$
 R=X/P .
$$
Two features matter. The difference of the first excited gaps alone can vanish because the lowest excitation is charged in both lists. Conversely an exponentially small $P$ alone can be caused by a massive branch with a bound state at the ends.

## 3. Exact inversion in the open Majorana model

Neglect propagation delays around the short ends or absorb them into an effective length $\ell$. Assume opposite energy-independent reflection signs and uniform interedge hybridization. The one-particle operator on $[0,\ell]$ in units $\hbar=1$ is
$$
 H_n=-i v\sigma_z\partial_x+m\sigma_y,\qquad
 \psi_R(0)=\psi_L(0),\qquad \psi_R(\ell)=-\psi_L(\ell),
 \qquad v>0 .
$$
Here $m$ is an energy and its sign is relative to the stated end conditions. This is the open massive Ising spectrum, cf. [Oshikawa, Sec. II and Table I](https://arxiv.org/pdf/1910.06353), with the mass sign chosen so that positive large mass produces a bound state. The test below uses the first two positive energies rather than the lowest gap alone.

Write $t=m\ell/v$, $e_j=\epsilon_j\ell/v$. In the dimensionless coordinate the transfer generator is $i e_j\sigma_z-t\sigma_x$. Its square is $-(e_j^2-t^2)I$. The initial vector is the positive eigenvector of $\sigma_x$ and its final projection onto that same vector must vanish. Hence, for real wave number $k$,
$$
 \cos k-t\sin k/k=0,\qquad k\cot k=t,\qquad e_j=\sqrt{t^2+k_j^2}.      \tag{4}
$$
For $j\ge1$ use the unique root in $(j\pi,(j+1)\pi)$. On $(0,\pi)$ the left side $k\cot k$ decreases from 1 to $-\infty$. At $t=1$ take $k_0=0$ by continuity. Above 1 replace $k_0$ by $i\eta$ with $\eta\coth\eta=t$, giving $e_0=\eta/\sinh\eta$. Monotonicity follows by differentiating, using $\sin k\cos k<k$ and $\sinh\eta\cosh\eta>\eta$ for positive arguments. These conditions exhaust the positive levels. There is no finite-$t$ zero mode.

**Inversion theorem.** The map $t\mapsto R(t)=e_1/e_0-1$ increases strictly from 0 to infinity. In particular
$$
 R(0)=2,\qquad R'(0)=32/(3\pi^2).
$$
For real nonzero roots implicit differentiation gives
$$
 \frac{d}{dt}\log e_j=\frac{t-1}{e_j^2-t}.
$$
The denominator equals $k_j(k_j-\sin k_j\cos k_j)/\sin^2 k_j>0$. For $t<1$ the log derivative is thus more negative at $j=0$ than at $j=1$. For $t>1$ the first excited energy increases and the bound-state energy decreases. Continuity handles $t=1$. At zero the roots are $(j+1/2)\pi$, giving the stated slope. When $t\to-\infty$ both real wave numbers stay bounded and both energies are asymptotic to $|t|$. When $t\to+\infty$, $e_0\sim 2t e^{-t}$ while $e_1\sim t$. This proves the theorem.

Once $t$ has been inferred, $v/\ell=P/e_0(t)$ and $m=tP/e_0(t)$. A nonzero small velocity cannot by itself produce $R\ne2$ for the massless model. In this specific family a sequence with $R\to2$ forces $|m|\ell/v\to0$. At fixed width and fixed nonzero $m,v$ the large-length limits are instead 0 or infinity. A low-lying end state in the latter case coexists with a nonzero propagation gap.

## 4. Using ground states alone at multiple lengths

At fixed width and couplings suppose $m$ and $v$ are independent of length, and $\ell=L_x-1+d$ with an unknown common end correction $d$ in lattice units. Each length is centered at its own target filling. The following two tests require only (1).

**An offset-independent sign test.** Put $Q(\ell)=1/P(\ell)$. For any three equally spaced lengths $\ell-a,\ell,\ell+a$ with $\ell>a>0$,
$$
 \operatorname{sgn}\!\left[Q(\ell+a)-2Q(\ell)+Q(\ell-a)\right]
 =\operatorname{sgn}m.
$$
Thus $25,37,49$ and $37,49,61$ give two sign tests without fitting a velocity or a reflection delay. For $m=0$ the reciprocal is exactly $2\ell/(\pi v)$. Otherwise write
$$
 Q(\ell)=Y(t)/m,\qquad
 Y(t)=t/e_0(t)=
 \begin{cases}
 \cos k_0,&t<1,\\
 1,&t=1,\\
 \cosh\eta,&t>1.
 \end{cases}
$$
The function $Y$ is strictly convex. For $t<1$, $Y'(t)=\sin^3 k/(k-\sin k\cos k)$ at $k=k_0$. This decreases with $k$, because
$(2+\cos^2 k)\sin k-3k\cos k>0$ on $(0,\pi)$. Indeed this expression vanishes at zero and has derivative $3\sin k(k-\sin k\cos k)>0$. For $t>1$, $Y'(t)=\sinh^3\eta/(\sinh\eta\cosh\eta-\eta)$ increases with $\eta$ by the same differentiation, now using the positive derivative $3\sinh\eta(\sinh\eta\cosh\eta-\eta)$ of $(2+\cosh^2\eta)\sinh\eta-3\eta\cosh\eta$. Both slopes tend to $3/2$ at $t=1$. This proves strict convexity, hence the sign rule even when $m<0$.

Near the massless point $Y(t)=2t/\pi+8t^2/\pi^3+O(t^3)$ by (4). Consequently at fixed lengths as $m\to0$,
$$
 \frac{\pi}{4}
 \frac{Q(\ell+a)-2Q(\ell)+Q(\ell-a)}
      {[(Q(\ell+a)-Q(\ell-a))/2]^2}
 =m+O(m^2\ell/v).
$$
Only the sign test is exact at arbitrary mass. For noisy data put each $P$ in a positive interval, invert its endpoints and propagate the three intervals through the linear difference. A sign is determined only when zero is excluded.

**Three lengths also determine the magnitude, without $d$ or $v$.** Let $q_-,q_0,q_+$ denote the three measured reciprocals in increasing length order. For exact data, the necessary and sufficient conditions for the stated ground-staggering model with arbitrary common offset and positive effective lengths are
$$
 0<q_-<q_0<q_+,\qquad q_0^2>q_-q_+ .
$$
If they hold there is a unique mass, velocity and offset. A fourth length therefore gives a prediction with no free parameters.

To prove this, the inverse function of $Y$ above is
$$
 T(z)=\int_0^\infty \frac{z\,du}{z+\cosh u},\qquad -1<z<\infty.
$$
Indeed substitution of $\tanh(u/2)$ gives $z\arccos z/\sqrt{1-z^2}$ for $|z|<1$, its value 1 at $z=1$ and $z\operatorname{arcosh}(z)/\sqrt{z^2-1}$ above 1. Put $B_m(q)=T(mq)/m$ with $B_0(q)=\pi q/2$. The desired equations are $B_m(q_i)=\ell_i/v$. These quantities are positive and strictly increasing in $q$. Solve
$$
 J(m)=\frac{B_m(q_+)-B_m(q_0)}{B_m(q_0)-B_m(q_-)}=1,\qquad m>-1/q_+ .
$$

Here $J$ is strictly decreasing. The key fact is that $D(z)=z(\log T'(z))'$ decreases strictly. For $-1<z\le0$, $T'(z)=\int_0^\infty \cosh u/(z+\cosh u)^2\,du$ is decreasing and log-convex by Hölder's inequality applied to its log-convex integrand. Thus $D'<0$ there. For positive $z=e^s$ substitute $\sinh u=e^r$ to get
$$
 T'(e^s)=\int_{\mathbb R}\exp\{r-2\log(e^s+\sqrt{1+e^{2r}})\}\,dr.
$$
The integrand is jointly strictly log-concave. The logarithm of the sum inside is strictly convex since $\tfrac12\log(1+e^{2r})$ is strictly convex in $r$ and the log-sum-exp has strictly positive curvature in the difference of its arguments. The integral is strictly log-concave in $s$ as well. To see this directly, normalize the two positive slices at distinct $s_1,s_2$ into densities $f_1,f_2$ and transport equal quantiles by $r\mapsto h(r)$, so $f_2(h)h'=f_1$. At an interpolated $s$ use the variable $(1-\theta)r+\theta h(r)$, $0<\theta<1$. Joint strict log-concavity and $(1-\theta)+\theta h'\ge(h')^\theta$ bound the integral strictly above the geometric interpolation of the two slice masses times $\int f_1=1$. Its log derivative $D(e^s)$ is therefore strictly decreasing.

Each difference in $J$ integrates $T'(mq)$ over the corresponding $q$ interval. Its logarithmic derivative in $m$ averages $D(mq)/m$ with positive weights. This function decreases strictly in $q$ for either sign of $m$, with limit $qT''(0)/T'(0)$ at zero. Thus $J$ decreases strictly. Its left limit is infinity and its right limit is $\log(q_+/q_0)/\log(q_0/q_-)$ since $T(z)=\log(2z)+o(1)$ at infinity. This proves the criterion and uniqueness. Recover $v=a/[B_m(q_0)-B_m(q_-)]$ and the central effective length $vB_m(q_0)$. In particular the predicted reciprocal at the next length satisfies $B_m(q_{\rm next})=2B_m(q_+)-B_m(q_0)$.

The inverse also gives outer bounds from independent positive error intervals for the three $q$'s. Suppose every triple in the box is strictly ordered and passes the log-concavity test. Use low, high, low endpoints for the lower mass and high, low, high endpoints for the upper mass. Indeed $J(m)$ at fixed $m$ increases with either outer reciprocal and decreases with the middle one. Its root moves in the same directions. Increasing $q_+$ also moves the left boundary $-1/q_+$ to the right, so the domain restriction preserves this comparison. Near saturation of log-concavity the inferred mass may be ill-conditioned.

**If the length ratio is known**, two lengths suffice for a dimensionless mass bound. For $\ell'=r\ell$ with $r>1$,
$$
 H_r(t)=\frac{rP(\ell')}{P(\ell)}=\frac{e_0(rt)}{e_0(t)}
$$
decreases strictly from $r$ to zero, crossing one at $t=0$. To prove it let $\phi(t)=t(\log e_0)'(t)$. On the real root branch
$$
 \phi(t)=1-\frac{k\sin^2 k}{k-\sin k\cos k}
        =1-\frac{1}{2\int_0^1 [\sin(kx)/\sin k]^2 dx}.
$$
For $0<x<1$ the ratio inside increases with $k$ since $k\cot k$ decreases. Thus $\phi$ decreases with $t$. On the bound-state branch replace both sines by hyperbolic sines. The ratio decreases with $\eta$ since $\eta\coth\eta$ increases, and $\phi$ again decreases with $t$. The limits agree at $t=1$. Now $(\log H_r)'=[\phi(rt)-\phi(t)]/t<0$ away from zero, proving the assertion by continuity and the earlier asymptotics.

For example with $r=2$ the [certified values](check_output.txt) give $H_2(-0.02)>1.00808$ and $H_2(0.02)<0.99188$. Data $P(\ell)=1\pm0.002$ and $P(2\ell)=0.5\pm0.002$ in common units therefore imply $|m|\ell/v<0.02$. This is a hypothetical resolution example. The raw pair $L_x=25,49$ has this ratio in effective lengths only for $d=0$.

## 5. A finite resolution test

Let the measured value of (1) be $\widehat P$ and suppose $|\widehat P-P|\le\delta_P$. If each ground energy has absolute numerical and model error at most $d_0$, take $\delta_P=2 d_0+\sup |C^{(4)}|/8$. If the ordered excitation lists have errors at most $d_1$ per level, including sector dependence of the common spectrum, and cover every level through $U_*+d_1$, then
$$
 |\widehat A(U_*)-A(U_*)|\le\delta_A=(J_o+J_e)d_1
$$
using the number $J_o,J_e$ of included levels. Indeed the positive part is 1-Lipschitz. Absolute eigenenergy errors have to be propagated through ground-energy subtraction to obtain $d_1$. One must also ensure that no unresolved level can enter below the cutoff. A bound on the energy variance of one trial state would not ensure this.

Take $P_\pm=\widehat P\pm\delta_P$ with $P_->0$ and $A_\pm=\widehat A(U_*)\pm\delta_A$. Equation (3) implies
$$
 \begin{aligned}
 A_+<2P_- &\quad\Longrightarrow\quad X\ge U_*-A_+,\\
 A_->0 &\quad\Longrightarrow\quad X<U_* .
 \end{aligned}                                                      \tag{5}
$$
The first implication uses just the contribution of the lowest moved level. A negative $A_+$ would itself reject the model. The cutoffs for the two bounds may be chosen separately. Divide the nonnegative lower bound by $P_+$ and the upper bound by $P_-$ to enclose $R$.

The following brackets come from (4) by rational arithmetic.

| $t$ | $R(t)$ |
|---:|---:|
| $-2$ | [0.79826, 0.79827] |
| $-1$ | [1.21675, 1.21676] |
| $-1/2$ | [1.54367, 1.54368] |
| $-1/4$ | [1.75224, 1.75225] |
| $-1/10$ | [1.89566, 1.89567] |
| 0 | 2 |
| $1/10$ | [2.11202, 2.11203] |
| $1/4$ | [2.29599, 2.29600] |
| $1/2$ | [2.65162, 2.65163] |
| 1 | [3.60333, 3.60334] |
| 2 | [7.18166, 7.18167] |

**Resolution example.** Use energy units with $\widehat P=1$. Suppose the low lists through $2.101$ read $0,1,2,2$ for even and $0,1,2,2,2$ for odd, with higher levels certified above the cutoff. These are synthetic spectra with exact charge-neutral coincidences. The first gaps agree. At $U_*=2.1$ one gets $\widehat A=0.1$. For $\delta_P=0.002$ and $d_1=0.001$, (5) gives
$$
 \frac{1991}{1002}\le R<\frac{1050}{499}.
$$
The table then implies $|m|\ell/v<0.1$, or neutral correlation length $v/|m|>10\ell$ for nonzero mass. For example, if $\ell=60$ lattice spacings this threshold corresponds to more than 600 spacings. This is an explicit accuracy target, not a measurement at seven legs.

## 6. Variation across microscopic couplings

An additional bound applies to the **actual finite lattice** without the edge ansatz. Keep the flux and $t_x$ fixed, and let $c_w=\cos(\pi/(w+1))$. In a $k$-boson sector set
$$
 D_k=\begin{cases}
 \lfloor k/2\rfloor & \text{at most two bosons per site},\\
 k(k-1)/2 & \text{without this cutoff}.
 \end{cases}
$$
All ordered excitation energies within that sector change by at most
$$
 4 c_w k|\delta t_y|+D_k|\delta U| .                                \tag{6}
$$
For even $N$ the combination (1) changes by at most
$$
 4 c_w N|\delta t_y|+
 \begin{cases}
 (N/2)|\delta U| & \text{with cutoff},\\
 [N(N-1)+1]|\delta U|/2 & \text{without}.
 \end{cases}                                                       \tag{7}
$$
To prove these estimates, the transverse hopping derivative on one particle is a direct sum of length-$w$ open paths. Phases on each path can be gauged away. The sine eigenvectors give norm $2c_w$. On $k$ bosons the norm is at most $2c_w k$, also after projecting onto allowed occupations. The interaction derivative is a diagonal operator between zero and $D_k$. By the min-max principle the ordered eigenenergies therefore move by at most $2c_w k|\delta t_y|$ from hopping and **in the same direction** by at most $D_k|\delta U|$ from repulsion. Taking differences gives (6). In (1) sum the absolute hopping bounds, but for repulsion take the larger of the weighted positive and negative parts. These are $(N-1)/2,N/2$ with the cutoff, and both $[N(N-1)+1]/2$ without it.

For a rectangular parameter cell, add (7) with the half widths to the center error for $P$. Add (6) to the excitation errors in the relevant sectors, ensuring that the next excluded levels cannot enter. Then (5) tests every point of the cell for compatibility with the stated mass range, **if** the assumed edge-model discrepancy bounds apply throughout. The microscopic inequalities hold through level crossings and can be conservative for long strips. They cannot supply the model discrepancy. This distinguishes an interval calculation from extrapolating an isolated fitted value of $c$.

## 7. Limits of the inference

The observable can complement the spatial entanglement slope used by Palm et al. For instance, in a symmetric two-layer comparison with integer layer charges $n_1,n_2$ and imbalance energy $B(n_1-n_2)^2$, $B>0$, the lowest imbalance is unique at even charge and twofold at odd charge. With common excitations, cubic-or-lower charging energy and no splitting, this gives $P=B$ and $A(U_*)=U_*$ sufficiently near zero. Thus $X=0$, separated from the massless prediction even though the ground-energy staggering is nonzero. This comparison covers only a particular bilayer model.

A shared additional gapless oscillator sector could cancel from the threshold just as the charge excitations do. The test alone does not count all modes or establish chirality. A single parity effect cannot identify non-Abelian order. The low spectra, charge smoothness, accuracy of the massive free-fermion description and possible changes of bulk sector must be checked in the microscopic model. The onset width and parameter window for central charge $3/2$ remain open.

## Reproduction

Run `python -B -I -X utf8 check.py` here using Python 3 and its standard library. The script bisects (4) with sign enclosures for $\cos k-t\sin k/k$ or the hyperbolic counterpart. For the tabulated cases $|t|\le2$ and $k\le6.2$ in the search brackets. After keeping even powers through 48 the absolute remainder is at most $3 k^{50}/50!$ by summing the Taylor tail geometrically. Integer square roots and outward rounding give the table. It also brackets the length-doubling ratio and verifies the curvature sign for two masses. Six additional numerical tests invert three lengths and check a fourth for synthetic spectra with $v=7/5$, $m/v=0,\pm1/120$ and offsets 0 and 5. These last inversion tests use floating-point arithmetic. The program checks 1,629 integrated counting identities with degeneracies, the finite-resolution example, the even sector choices and the coefficients of (7). See [output](check_output.txt). These are author checks. The site specifies expert review.
