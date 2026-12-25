# Propagation before the crossover

We identify a microscopic velocity operator in the inverse-square limit. This result applies to the endpoint itself and to sequences of positive parameters satisfying $\kappa^2 t\to0$ as $t\to\infty$. It takes no fixed-parameter Euler limit inside that limit. In this file the exchange is one. At $\kappa=0$ set $h_r=1/r^2$. Use the Pauli-word fibers of [Section 1 of the Drude argument](drude.md) with Fourier sign $e^{-ikx}$. Let $s^\pm=S_0^1\pm i S_0^2$ in the anchored space, so $\|s^\pm\|^2=1/2$. Define
$$
 J_*^3=\sum_{i<j}\frac1{j-i}(\mathbf S_i\times\mathbf S_j)^3,
 \qquad D_*=[J_*^3,\cdot]\big|_{k=0}.                           \tag{V1}
$$
This defines an operator by the sector limits below. It is self-adjoint after closure. It differs from the spin-current **vector** at the inverse-square point.

For every real $p,u$ we prove the strong limits
$$
           e^{iut L_\kappa(p/t)}s^\pm
                   \longrightarrow e^{\pm iup D_*}s^\pm .        \tag{V2}
$$
In particular the normalized spin correlation at this scale tends to the characteristic function of the probability measure
$$
             d\nu(v)=2(s^+,dE_{D_*}(v)s^+).
$$
It is symmetric by spatial reflection and has variance $\pi^2/12$. Indeed $D_*s^+=\mathcal J_*^+$ by spin rotations, so $2\|D_*s^+\|^2=4\sum_{a\ge1} a^{-2}/8$. The scalar correlation assertion follows by spin isotropy, using the fiber pairing $(s^+,e^{iutL_\kappa(p/t)}s^+)$. A rotation by $\pi$ about the first spin axis exchanges $s^+$ and $s^-$ and reverses $D_*$. All these symmetries are tracial. We distinguish the microscopic identification from any proposed explicit kinetic formula for $\nu$.

## 1. Bounds on fixed size sectors

Write $\mathcal K_{\le b}$ for the span, closed in the fiber, of words with at most $b$ occupied sites. We use the following estimates, uniform in momentum.

* A translation-invariant linear combination of two-site Pauli tensors whose relative coefficients have square sum $M^2$ acts by commutator on $\mathcal K_{\le b}$ with norm at most $C_b M$. The image lies in $\mathcal K_{\le b+1}$.
* For three-site tensors the corresponding bound is $C_b M$, with the square sum over both relative positions and output in $\mathcal K_{\le b+2}$.

To see this, first impose finite range. A nonzero Pauli commutator needs an odd number of overlapping sites with different occupied letters. Such sites remain occupied. If a two-site term adds a site, the other is retained. At a fixed output there are at most $C_b$ choices for those two positions and the labels, after which the input is determined up to translation. For each input the sum of squared coefficients of these transitions, counted before combining duplicate words, is bounded by $C_b M^2$, by anchoring at a retained position. Apply Cauchy-Schwarz over the bounded number of choices per output and then sum. The removal block is the adjoint for real coefficients. For complex coefficients use the adjoint tensor.

For a three-site term adding two sites use the same argument, and take adjoints for removal of two. An unchanged size either has all three sites retained, which gives a bounded choice on both sides, or has one retained site, one removal and one addition. In the latter case mark the retained site and the remaining unchanged sites. Anchor at the marked retained site and fix the background letters and positions. The matrix from the removed position to the added position is bounded in Hilbert-Schmidt norm by $C M$ for each fixed choice of the changing letters, including any restrictions imposed by the background. Passing from the unmarked inputs to this direct sum of marked spaces costs at most $C_b$, since there are at most $b^2$ ways to mark an input. The same holds at the output. The choice of anchor changes only phases of modulus one. This proves both estimates, and finite-range limits now exist in norm between the indicated sectors.

In particular $L_\kappa$ is well defined also at zero range parameter by the sector construction of the Drude proof. The ordinary interaction is absolutely summable, so the analytic-vector bound there applies at every momentum directly by absolute row and column sums. The action on each finite vector is continuous in momentum. The exponential propagation bound of that proof is not needed here. The first estimate above implies
$$
        \|(L_\kappa(k)-L_{\kappa,\le t}(k))|_{\mathcal K_{\le b}}\|
                            \le C_b t^{-3/2}                     \tag{V3}
$$
for the omission of bonds longer than $t$, since $h_r\le r^{-2}$.

## 2. Essential self-adjointness of the velocity

For the signed kernel $1/r$ a linear size bound is available. Work first in the full trace space on the chain. In the size-raising part of $[J_*^3,\cdot]$, record the newly occupied site $y$. For each of a fixed number of choices of spin axes, the contribution with this new site has norm bounded by a constant times
$$
                 \left\|\sum_{x\ne y}\frac{[S_x^a,X]}{y-x}\right\|_2.
$$
Indeed the site $y$ is first projected to be unoccupied, and the new Pauli letter is then inserted. That projection commutes with the displayed commutators for $x\ne y$. Both bond orientations give the same signed kernel. The sum in $y$ of the squares is bounded by $C\sum_x\|[S_x^a,X]\|_2^2\le C b\|X\|_2^2$ on the sector of size $b$. This uses the discrete Hilbert transform with Hilbert-valued entries. Its bound follows by Fourier transformation from the uniform boundedness of $\sum_{r=1}^N\sin(rk)/r$, obtained by splitting at $1/|k|$ and summing the rest by parts. This reasoning holds for every symmetric range truncation. Forgetting which site was added costs at most $\sqrt{b+1}$ by Cauchy-Schwarz at each output. Thus the raising block has norm $C(b+1)$. The lowering block follows by adjoints.

For finite range the same bound holds in every fiber by Fourier decomposition and continuity of the bounded sector blocks in momentum. Section 1 gives norm convergence on fixed sectors. Hence $D_*$ has the linear size bound and the analytic-vector proof of self-adjointness in the Drude argument applies verbatim. In particular the union of bounded-size sectors is a core and $s^\pm$ are analytic vectors for $D_*$ with a positive radius.

## 3. A truncated rotation generator

Take $t\ge1$, write $\tau=\tanh\kappa$ and $w_a=\tau\coth(\kappa a)$ for $a\ge1$, interpreted as $1/a$ at $\kappa=0$. Use the cutoff $\phi$ of (Y4) and the strictly finite-range charge
$$
 Q(t)=\sum_{i<j} w_{j-i}\phi((j-i)/t) C_{ij}^3,
 \qquad D_t(k)=[Q(t),\cdot]\big|_k .
$$
Here $C_{ij}=\mathbf S_i\times\mathbf S_j$. In contrast to (Y4) the cutoff multiplies the whole kernel. On each bounded-size sector $D_t(p/t)\to D_*$ in operator norm. Indeed the kernel differs from $1/a$ in $\ell^2$ by at most $C(t^{-1/2}+\kappa\sqrt t)$ when $0\le\kappa\le1$, by $0\le\coth u-1/u\le1$ and the error of $\tau/\kappa$ from one. The momentum variation of a fixed finite cutoff tends to zero in sector norm. Use Section 1 for the tails.

We also have
$$
         \|[L_\kappa(k),D_t(k)]|_{\mathcal K_{\le b}}\|
              \le C_b(t^{-3/2}+\kappa t^{-1/2})                  \tag{V4}
$$
for $0\le\kappa\le1$. By Jacobi it suffices to estimate the three-site coefficients of $[H,Q(t)]$. The same-bond term telescopes in the translation sum defining this generator, even when acting on a density of nonzero momentum. For $a,b\ge1$ and $c=a+b$ use the commutator calculation preceding (Y5). With $\phi_j=\phi(j/t)$ the first coefficient, after canceling the uncut terms multiplied by $\phi_c$, is
$$
       h_a w_b(\phi_c-\phi_b)
             +h_c\{w_a(\phi_a-\phi_c)+w_b(\phi_b-\phi_c)\}.
$$
The other interchanges $a,b$. Here $w_a\le C(\kappa+1/a)$. In the first term if $a<t/2$, then $t/2\le b\le 2t$ on the support, and the difference is at most $Ca/t$. Its squared sum is bounded by $C(\kappa+1/t)^2/t$. For $a\ge t/2$ use $\sum h_a^2\le Ct^{-3}$ on that tail and $\sum_{b\le2t}w_b^2\le C(1+t\kappa^2)$. For the remaining terms use $\sum_{c>t} c^{-4}(1+c\kappa^2)$. Section 1 proves (V4). To justify the Jacobi identity first cut off the exchange at finite range, then pass to the limit at fixed $t$. In the original three-site formula the finitely supported $w_a\phi_a$ and the square-summable tails of the exchange give convergence of the coefficients in the two-offset square sum. By (V3) the estimate also holds with $L_{\kappa,\le t}$.

## 4. The propagation limit

Put $k=p/t$ and $D_t=D_t(k)$. The microscopic continuity equation gives
$$
 t L_\kappa(k)s^\pm
     = \sum_{r\ge1} h_r\,t\frac{e^{ikr}-1}{i} C_{0,r}^\pm
                  \ \longrightarrow\ p\mathcal J_*^\pm
                  = \pm p D_* s^\pm ,                          \tag{V5}
$$
using domination in the squared sum by $C p^2/r^2$. For any fixed nonnegative integer $n$, the vectors and their generator actions satisfy
$$
 \begin{aligned}
       D_t^n s^\pm&\longrightarrow D_*^n s^\pm,\\
       t L_\kappa(k) D_t^n s^\pm&\longrightarrow
                                   \pm p D_*^{n+1}s^\pm .
 \end{aligned}                                                   \tag{V6}
$$
The first assertion follows by the fixed-sector convergence. The second follows by commuting the generator through the $n$ factors using (V4), since $t^{-1/2}+\kappa\sqrt t\to0$. Both hold also with $L_{\kappa,\le t}$. The norms on the left are at most $C_n$ and $C_n(1+|p|)$ respectively, uniformly when $\kappa\sqrt t\le1$. The densities generating the first vectors may be supported in $[-2nt,2nt]$ by repeated commutation of $Q(t)$ with a single-site spin. For the second vectors with cutoff exchange enlarge by a further $t$ on each side.

For clarity, (V6) implies (V2) by a graph approximation on the cyclic subspace. The spectral measure of $s^\pm$ for $D_*$ has a finite exponential moment by analyticity. Polynomials are dense also in its $(1+v^2)$ weighted $L^2$ space. Indeed a vector orthogonal to all polynomials gives a finite measure with an analytic Fourier transform in a strip by Cauchy-Schwarz, all derivatives zero at zero, and hence zero Fourier transform. Thus finite linear combinations of $D_*^n s^\pm$ form a core on that cyclic subspace. For any such combination $a$ use its approximant $a_t$ from (V6). For $z=\pm i$,
$$
    (tL_\kappa(k)-z)^{-1}(\pm pD_*-z)a\ \longrightarrow\ a,
$$
by applying the bounded resolvent to the difference from $(t L_\kappa(k)-z)a_t$, using the spin sign in $\pm p$. Density extends the convergence of the resolvents to the cyclic subspace, whose limit is invariant under both limiting resolvents. It extends to products and then to continuous functions vanishing at infinity by the algebra generated by the resolvents. Finally approximate the unitary function on a large compact interval and bound the spectral tail on $s^\pm$ by the uniform second moment from (V5). This proves (V2).
