# PC-2082 · Uniform escape from moving tubes and low-rank spaces on exponential time scales

## Statement with a preprint input

Let $M=\lambda^{-2}$, $H=\Delta+\lambda V$ on the square lattice with standard independent Gaussian $V$, and $\psi(t)=e^{-itH}\delta_0$. Fix $0<\epsilon<1/2$, $0<\beta<1$, $0<\rho<1$. Conditional on [Yang and Yin, Proposition 2, eq. (2.5)](https://hexagonmath.org/pdf/2612.01988v1#page=5), there is a $c>0$ such that for large $M$ the following holds with probability at least $1-\exp(-c M^\beta)$.

Simultaneously for every start time $s\in\mathbb R$ and $T\ge\exp(M^\beta)$ put $U=\min(T,\exp(cM))$. For **every** orthogonal projection $P$ of rank at most $U^{1-\epsilon/3}$,
$$
 \frac1T\int_s^{s+T}\|P\psi(t)\|^2\,dt\le \rho .
$$
The subspace may be selected after seeing the realization and the interval and must be fixed within it. In particular, for every rectifiable planar path $z(t)$ of length at most $U^{1/2+\epsilon/2}$ on this interval,
$$
 \frac1T\int_s^{s+T}\sum_{|x-z(t)|\le U^{1/2-\epsilon}}|\psi(t,x)|^2\,dt\le \rho .
$$
The origin state is unfiltered. The spatial conclusion includes any stationary center. It also gives a lower bound $(1-\rho)U^{q(1/2-\epsilon)}$ for time-averaged absolute moments of order $q>0$ around such a path.

The comparison with [Black, Drogin and Hernández](https://arxiv.org/abs/2506.06468) is about the time scale. Here the lower bound reaches a small exponential in $M$, with an exponent loss in space. It supplies neither the $\sqrt{M}$ enhancement nor a matching upper bound or diffusion profile. The starting time scale leaves a gap above polynomial times. The constant in the exponential may depend on the desired escaped fraction.

## Spectral concentration at one site

Let $\mu$ be the spectral measure of $\delta_0$. Choose two fixed compact regular intervals $I_-,I_+$ inside $(-4,0)$ and $(0,4)$, respectively, and write $B=I_-\cup I_+$. Their endpoints can be chosen so that, except with probability $e^{-c_0 M}$,
$$
 \mu(B^c)\le\rho/8.
$$
Indeed, the free measure is the pushforward of normalized Haar measure by $2\cos k_1+2\cos k_2$ and has no atoms by slicing. Take $0\le f\le1$ smooth supported on $B$ with free expectation greater than $1-\rho/32$. Fourier inversion and Duhamel give
$\mathbb E|\mu(f)-\mu_{\rm free}(f)|\le C_f\lambda$
since $\mathbb E\|V e^{-it\Delta}\delta_0\|^2=1$ and $\int |t\widehat f(t)|dt<\infty$. Changing the Gaussian field by an $\ell^2$ vector $h$ changes $\mu(f)$ by at most $C_f\lambda\|h\|_2$ by the same formula with a bounded diagonal difference. To justify these steps one can first keep only finitely many random coordinates, setting the others to zero. The constants are uniform. Gaussian concentration for a Lipschitz function gives the exponential probability estimate there. The finite-coordinate operators converge in strong resolvent sense by convergence on the common core of finitely supported vectors, so the estimate passes to the limit using the strict slack in the expectation.

Put $u_f=1/2$, $u=u_f(1-\epsilon/6)$ and $u'=u/2$. Use the cited Proposition 2 on the plane with these exponents, $D=2$, $\eta_0=\beta/2$. It bounds all masses in a given regular interval at the origin for sets of diameter $\le V_0^{-u_f}$ by $V_0^{-u}$, where $V_0=L_0^2$ and $M^{\eta_0}\le1+\log V_0\le c_*M$. The failure probability is at most $C(1+V_0^{u_f})V_0^{-7}$. This recent estimate is assumed here.

Take $L_0$ the next power of two above or equal to $U$. Thus $V_0^{-u_f}=1/L_0$. For small enough $c$ the hypotheses hold. A union bound over both intervals and the geometric sequence of sizes, starting with $L_0\ge e^{M^\beta}$, costs at most $C e^{-c_1 M^\beta}$. On this common event, uniformly in $T$,
$$
 \sup_{|J|\le 1/T} \mu(B\cap J)\le 4 U^{-1+\epsilon/6}
$$
for intervals $J$, since at most two pieces of length $1/L_0$ suffice for each component.

## From one site to arbitrary probes

Use a finite-scale variant of the [Guarneri spectral transport argument](https://faubox.rrze.uni-erlangen.de/dl/fi6NRZqyNQpHdARouR9UTK/Scattering.pdf?inline=&skipCounter=true#page=12). Write $\nu=\mu|_B$ and $m=\sup_{|J|\le1/T}\nu(J)$. In the cyclic spectral representation, any unit probe has component $g$ with $\|g\|_{L^2(\nu)}\le1$. Majorize the normalized time window by $e^{1/4}T^{-1}\exp(-(t-s-T/2)^2/T^2)$. After Fourier integration the absolute kernel on $L^2(\nu)$ is at most
$C\exp(-T^2(E-E')^2/4)$ uniformly in $s$. Dividing either half-line from $E$ into pieces of length $1/T$ bounds every row integral by $2Cm\sum_{k\ge0} e^{-k^2/4}$. Symmetry and $2|g(E)g(E')|\le |g(E)|^2+|g(E')|^2$ bound the averaged squared overlap of the filtered packet with each probe by $C'm$. Sum over a basis of the range of $P$ and restore the complement by the squared triangle inequality. This gives
$$
 2C'm\,\operatorname{rank}P+2\mu(B^c)
 \le 8C'U^{-\epsilon/6}+\rho/4 \le \rho.
$$
The deterministic argument gives simultaneity without a union bound over times or subspaces. Finally a path of length $l$ is covered by $1+\lfloor l/r\rfloor$ balls of radius $r$ using arc length. Its radius-$r$ tube visits at most $C(r^2+lr)$ lattice sites for $r\ge1$ by doubling those radii. At $r=U^{1/2-\epsilon}$ this is $O(U^{1-\epsilon/2})$. Project onto all those sites at once.

## Research record

[PC-2082](https://openrsi.foundation/openrsi-physics/commons/p/PC-002082/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy compares the exact window and Gaussian kernels for 15 translated windows and checks 15 tube counts. It does not test the probabilistic input.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
