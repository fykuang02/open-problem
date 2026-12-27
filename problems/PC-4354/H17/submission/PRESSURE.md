# An independent local pressure test for an affine segment

This note proves a criterion without a droplet theorem or any claim about a strong-coupling ground state.

## 1. Thermodynamics at fixed coupling

Use the nearest-neighbor square torus of even side $L\ge4$, hopping one, fixed finite $U\ge0$, and the centered Hamiltonian $H^c$ of [CRITERION.md](CRITERION.md). For $Q_A=\sum_{x\in A}(1-n_x)$ let
$$
 G_\sigma=H^c-\sigma Q_\Lambda,\quad
 p_L(\sigma)=L^{-2}\min\operatorname{spec}G_\sigma,\quad
 p(\sigma)=\min_{-1\le d\le1}\{e(d)-\sigma d\}.
$$
We minimize over the entire Fock space. Our $p$ is the minimum grand energy per site, with the opposite sign from the usual pressure. The fixed-count thermodynamic convergence in [CRITERION.md, Section 2](CRITERION.md) implies $p_L(\sigma)\to p(\sigma)$ by compactness of the density interval, for each fixed $\sigma$. Set $\mu=e'_+(0)$ and $d_*=\max\{d:e(d)-\mu d=e(0)\}$. Then $p(\mu)=e(0)$ and
$$
 d_*=\lim_{\eta\downarrow0}\frac{p(\mu)-p(\mu+\eta)}{\eta}.
 \tag{P1}
$$
Testing $d_*$ gives the lower bound on the quotient. Testing a minimizer $d_\eta$ of the shifted problem in the unshifted problem bounds the quotient above by $d_\eta$. Every accumulation point as $\eta\downarrow0$ minimizes at $\mu$, proving the formula. This includes $d_*=0$.

## 2. Exact finite boundary comparison

For any subset $F$ in this same torus, write $n=|F|$, $b=|\partial F|$ for its number of unoriented cut bonds and $\Omega_F(\sigma)$ for the minimum of the induced grand Hamiltonian on $F$. Then
$$
 \left|\Omega_F(\sigma)-n p_L(\sigma)\right|\le b .
 \tag{P2}
$$
To see this, average a minimizing density matrix over translations and particle-number rotations. Let $T$ be its mean hopping energy on the crossing bonds, including their sign. The mean internal grand energy on $F$ is exactly $n p_L(\sigma)-T/2$. Each site owns its onsite term and half of each incident bond. Summing these contributions over $F$ counts the internal terms and half the crossing energy. This proves the upper comparison since $|T|\le2b$. For the reverse comparison, replace the state in $F$ by its grand minimizer with definite count and take its product with the old marginal outside. This is an admissible trial because the total count is free. It has zero mean crossing energy. Minimality before replacement gives $\Omega_F(\sigma)\ge n p_L(\sigma)+T/2$. Both estimates are independent of shape, number of components and field.

For any normalized state $\psi$ define $a(\psi)=\langle G_\mu\rangle_\psi-L^2p_L(\mu)$. The product of the two induced minimizers is a trial and the cut hopping norm is at most $2b$. The complement cancels, giving for every $\eta>0$
$$
\begin{aligned}
 a(\psi)&\ge \langle G_{\mu,F}\rangle_\psi-\Omega_F(\mu)-2b\\
 &\ge\eta\langle Q_F\rangle_\psi
    -n[p_L(\mu)-p_L(\mu+\eta)]-4b .
\end{aligned}\tag{P3}
$$
Here $G_{\mu,F}$ uses only the terms internal to $F$. In particular there is no finite-size remainder proportional to the volume of the complement.

## 3. A criterion for sets of arbitrary shape

Let an ensemble consist of normalized states and associated fixed sets $F$, with arbitrary correlations between the choice of set and the state. Bars denote means of $a,n,b$ and $q=\langle Q_F\rangle_\psi$ in this ensemble. If $\bar n>0$ then
$$
 \frac{\bar q}{\bar n}
 \le\frac{p_L(\mu)-p_L(\mu+\eta)}{\eta}
    +\frac{\bar a+4\bar b}{\eta\bar n}.
 \tag{P4}
$$
Consequently **$d_*$ is the largest limiting mean density obtainable on such sets with $(\bar a+\bar b)/\bar n\to0$**, including when the total net hole density tends to zero. First let $L\to\infty$ at each fixed $\eta$ in (P4), and only then take $\eta\downarrow0$. In particular it is enough to capture a fixed fraction $\alpha>0$ of the net holes $h$ in mean area at most $Bh$ while spending $o(h)$ grand excess and $o(h)$ boundary length. Then $d_*\ge\alpha/B$. There is no lower bound on $h/L$ in this implication. If the selection involves measurement of the original state, its energy cost must be included in $\bar a$.

For the converse let $0<r\le d_*$. In a square $F$ of side $l\to\infty$ with $l/L\to0$, take the open minimizing state at deficit nearest $r l^2$. Outside, take a grand minimizer at $\mu$. By (P2), open-square convergence, $p_L(\mu)\to e(0)$ and $e(r)-\mu r=e(0)$, this product costs $o(l^2)$ above the torus grand minimum and has $q/n\to r$. To also prescribe a dilute **total count**, instead take $L=o(l^2)$, for instance $l=\lfloor L^{3/4}\rfloor$, and put exactly zero deficit in the complement. By spin reflection each region has its centered minimum at half filling. Cutting at zero total deficit bounds the sum of the two half-filled regional energies above by the torus half-filled energy plus $2b$. The latter torus energy is at most $L^2e(0)+8L$ by [CRITERION.md, (3)](CRITERION.md), and the open square at half filling costs at least $l^2 e(0)$. Also $L^2p_L(\mu)\ge L^2p(\mu)-4L$ by opening the two seams and tiling. Together these bounds give the same $o(l^2)$ excess at fixed total deficit nearest $r l^2$. For $d_*=0$ the value zero is attainable with a half-filled state and $F=\Lambda$.
