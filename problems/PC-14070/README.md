# PC-14070 · Residual spin diffusion on either side of the SU(3) point

**Partial result within the high-temperature nested Bethe equations.** Give the two spin states weights $e^h,e^{-h}$ and the spectator weight $z>0$, fixed and different from one. Put $r=2/(2+z)$. With the same permutation coupling $J$, compare with a two-state chain with weights $e^{\pm h}$. In the giant-string scaling the surviving row has $r$ times the two-state total density, but **the same dressed scattering kernel**. This last assertion includes the dressing by both rows, even when the active row has no bare momentum.

On every compact giant-string window the two active-particle contributions to $h(DC)_{qq}$ have equal limits in the two models, where $q=\mathrm{diag}(1,-1,0)/2$ in the three-state chain. If these windows exhaust the leading term in both, the projected diffusivity coefficient has ratio $1/r$. With the same scalar self-consistency prescription this gives the conditional prediction
$$
 \lambda_3(z)/\lambda_2=1/\sqrt r .
$$
Below I prove the compact-window result, leaving exhaustion and the dynamical prescription as assumptions. Temperature is infinite at fixed dimensionless chemical potentials.

## Thermodynamic inputs

Use the [nested character and density solution](https://arxiv.org/pdf/2009.08425), especially Eqs. (107), (114), (122). Denote by $H_s$ the complete homogeneous polynomial of degree $s$ at the three weights. The rectangular characters are $X_{0s}=1$, $X_{1s}=H_s$, $X_{2s}=z^s H_s(e^h,e^{-h},1/z)$ and $X_{3s}=z^s$. All the ratios below are invariant under common rescaling of the weights. Set
$$
 n_{as}=\frac{X_{a-1,s}X_{a+1,s}}{X_{as}^2},\qquad
 m_{as}=\tfrac12\partial_h\log(n_{as}^{-1}-1),\qquad
 K_s(u)=\frac{s}{2\pi(u^2+s^2/4)}.
$$
One common sign for the magnetizations is immaterial. Write $F$ for the total density and take the velocity up to a common sign,
$$
 F_{as}=\frac1{X_{11}}\left[
 \frac{X_{as}X_{a-1,s-1}}{X_{a-1,s}X_{a,s-1}}K_{s+a-1}
 -\frac{X_{as}X_{a+1,s+1}}{X_{a+1,s}X_{a,s+1}}K_{s+a+1}\right],
 \quad v_{as}=J\partial_u\log F_{as}.
$$
The velocity follows from differentiating the dressed momentum derivative since the bare exchange energy is proportional to $2\pi J K_s$ at row one and all fillings are independent of $u$. For two states use $X_{1s}=B_s=\sinh((s+1)h)/\sinh h$ and $X_{2s}=1$.

Put $x=hs,\ y=hu$ with $h\downarrow0$. Uniformly on compact sets with $x>0$ the active row $a$ is 1 for $z<1$ and 2 for $z>1$, and
$$
 n_{as}/h^2\to\mathrm{csch}^2 x,\quad h m_{as}\to x\coth x-1,\quad
 F_{as}(y/h)/h^2\to r\Phi(x,y),\qquad
 \Phi=\coth x\,K_x(y)-\partial_x K_x(y)>0 .
$$
The velocity divided by $h$ tends to $J\partial_y\log\Phi$. For two states these formulas have $r=1$.

To check the switch, for $z<1$ expand $X_{1s}=\sum_{j=0}^s z^j B_{s-j}$ and $X_{2s}=\sum_{j=0}^s z^j B_j$. The former is $B_s/(1-z)$ times $1+O(h)$ and the latter is $[(1-ze^h)(1-ze^{-h})]^{-1}$ up to exponentially small errors. For $z>1$ exchange these two expressions with $z$ replaced by $1/z$ and multiply each by $z^s$. The inactive filling is exponentially small in $1/h$. Explicitly the growing hyperbolic sum at $q_*=\min(z,1/z)$ has numerator
$$
 \frac{e^{(s+1)h}}{1-q_*e^{-h}}-\frac{e^{-(s+1)h}}{1-q_*e^h}
$$
over $2\sinh h$ up to exponentially small tails. This justifies differentiation at fixed $s$ after multiplying by $h$, and gives the two coefficients inside the density brackets as $1\pm h\coth x+O(h^2)$ in order. The common row offset in the kernel lengths cancels. The density limit follows with its first rapidity derivative. Positivity follows from $x\coth x>1$ and $\partial_x\log K_x(y)\le1/x$.

## The dressed scattering limit

The bare kernel in Fourier rapidity is conveniently expressed with $L$ the nearest-neighbor adjacency on positive lengths (Dirichlet at zero), $C$ the swap of the rows (zero in rank one), and $t=2\cosh(k/2)$. In the sign convention with dressing $I+K n$, put
$$
 K=(t-L)^{-1}(L-C),\qquad T=(I+K n)^{-1}K .
$$
Here $K$ is a matrix, distinct from the Lorentzians $K_s$. To see the fused-kernel expression, the Green function of $t-L$ is
$(e^{-|s-j||k|/2}-e^{-(s+j)|k|/2})/(2\sinh(|k|/2))$
for $k\ne0$. Its entries are sums of $e^{-l|k|/2}$ at lengths $|s-j|+1,|s-j|+3,\ldots,s+j-1$. Multiplying by $L$ gives the two shifted same-row sums with the zero-length term omitted. The negative unshifted sum is the nearest-row coupling. Equivalently the resulting dressing operator is exactly the one in Eq. (114) of the character reference after multiplying by $t-L$. Changing the overall scattering sign with the dressing convention leaves the squared kernel unchanged.

For any $hs\to x>0$, $hj\to x'>0$ and fixed $\omega\ne0$,
$$
 h\,T_{as,aj}(h\omega)\longrightarrow G_\omega(x,x'),
 \quad\left[-\partial_x^2+\omega^2/4+2\,\mathrm{csch}^2 x\right]G_\omega
 =2\delta_{x'} .
$$
The boundary conditions are zero at zero and decay at infinity. The same limit holds for the two-state chain. The convergence also holds in $L^2(d\omega)$ on the full real axis.

**Proof.** Let $f=T e_{aj}$ at $k=h\omega$, $p=(1-n)f$, $U=n/(1-n)$ and $B=t(t-C)^{-1}$. The column equation is
$$
 [(t-L)+(t-C)U]p=(L-C)e_{aj}.
$$
After left multiplication by $B$ the matrix $A=B(t-L)+tU$ is self-adjoint, bounded below by $(2/3)(t-L)$, since $B$ commutes with $L$ and has spectrum in $[2/3,2]$. It is invertible for each nonzero $k$. The source $B(L-C)e_{aj}$ has bounded coefficients and bounded support size. The inverse order bound and Cauchy–Schwarz for $A^{-1}$ show that any entry of $p$ at length $s$ is bounded by a constant times
$$
 \sqrt{\min(s,d_k)\min(j+1,d_k)},\qquad d_k=1/(2\sinh(|k|/2)).
$$
Indeed the scalar Green diagonal is bounded by both $s$ and $d_k$. This bounds $hp$ on compact lengths by $C'\min(1,1/|\omega|)$, also for the inactive row. The bound for $hf$ at active scaled lengths follows since $n=o(1)$ there.

For each fixed $\omega\ne0$, the energy $\langle p,Ap\rangle=O(1/h)$ by evaluating the source against $p$. Therefore the piecewise linear interpolation of $hp$ has bounded $H^1(0,\infty)$ norm, with zero trace. The discrete gradient part uses $h\sum_s|p_s-p_{s-1}|^2$, and $t-2$ is of order $h^2$. Take a locally uniform converging subsequence. Test the original column equation against smooth compactly supported functions of $hs$ away from zero and shift the second difference onto the test function. In the active row $U/h^2\to\mathrm{csch}^2 x$ and the inactive coupling is exponentially small by the two-row estimates. The source tends to $2\delta_{x'}$ in this row. This gives the displayed differential equation. The $H^1$ zero-trace solution is unique by positivity, testing the difference against itself by approximation. Near zero one can use $\int |g/x|^2\le4\int|g'|^2$ from integration by parts and Cauchy–Schwarz for compactly supported $g$, followed by density. Thus every subsequence gives the same limit. The preceding square-integrable majorant proves the last assertion.

By Plancherel, in rapidity coordinates the inverse transform evaluated at $(y-y')/h$ converges in $L^2$ of the difference variable, **without** a residual factor of $r$ or $h$. This reasoning avoids a pointwise bound at coincident rapidities.

## Consequence for the spin projection

Use the two-body expression of [De Nardis, Bernard and Doyon, Eq. (9)](https://arxiv.org/pdf/1807.02414) with species sums. I take its extension to the nested model as a kinetic hypothesis. The reference states the general extension as a conjecture after Eq. (10). The comparison below is a theorem for that functional. For each pair the integrand for $(DC)_{qq}$, up to common conventions, is
$$
 \tfrac12\,n(1-n)F\,n'(1-n')F'\,|v-v'|\,
 (T^{\rm dr})^2\left(m/F-m'/F'\right)^2 .
$$
Primes label the second particle. The dressed kernel is symmetric by $T=K(I+n K)^{-1}$ and $T^{\rm dr}$ denotes its rapidity transform. Restrict both strings to the active row and $\epsilon\le hs,hj\le M$, $|hu|,|hu'|\le M$ with fixed $0<\epsilon<M$. Multiply the double sum and integral by $h$. In scaled variables the powers are $h^{1-4+8+1-6}=1$. The two densities contribute $r^2$ and the squared displacement contributes $r^{-2}$. Everything else has the same limit. To pass to the integral use step functions in the two lengths and $L^2$ convergence of the kernel for each pair, which gives $L^1$ convergence of its square on the rapidity rectangle. The bound is uniform for lengths on this compact set, so dominated convergence finishes the proof.

In the zero-field limit the on-site susceptibility is $\chi_3=r/4$ compared with $\chi_2=1/4$. If the complement contributes vanishingly in the iterated large-window limit, including mixed rows, then $D_0=\lim h(DC)_{qq}/\chi$ has ratio $1/r$ for finite nonzero coefficients. Applying [the scalar prescription of De Nardis et al., Eq. (6)](https://arxiv.org/pdf/2003.13708), $\lambda\propto D_0\sqrt{\chi}$, gives the stated conditional ratio. This is a projected coefficient. Mode mixing at nonzero field and the validity of this prescription for real-time spin relaxation require separate work.

## Scope and checks

[Bulchandani et al.](https://arxiv.org/pdf/2103.01976) discuss the residual symmetry problem. These limits are nonuniform as $z\to1$. At $z=1$ both rows remain active. No statement about finite temperature or a uniform chemical-potential crossover follows.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The test constructs the characters by positive sums, tests the full density recurrence and independently solves the two-row sparse column at $\omega=2.2$, $x=1$, $x'=1.5$ with a cutoff at scaled length 13. At $h=1/1280$ the kernel ratio is about 0.99952 on both sides of the symmetry point. The cutoff is for illustration only. See [output](check_output.txt).
