# A power bound by repeated three-spin replacement

[Three-spin tensor](../../iteration/cut/README.md) · [Previous bound](../../iteration/faster.md) · [String normalization](../../advance/inverse.md) · [Finite checks](check.py) · [Output](check_output.txt)

Consider the infinite spin-half isotropic chain with $S_i=\sigma_i/2$, exchange one, $H=\sum_i S_i\cdot S_{i+1}$, product trace $\omega$, $D=i[H,\cdot]$ and Heisenberg dynamics $U_s$. Use $J_i=S_i\times S_{i+1}$ and $B_i(v)=\int_0^v U_sJ_i\,ds$. All spatially untransformed norms are tracial second norms. Put
$$
 W(v)=\sup_{L\ge1}L^{-1/2}\left\|\sum_{i=1}^L B_i^z(v)\right\|_2,
 \qquad V(v)=\|B_0^z(v)\|_2^2 .
$$
The following argument gives some $\epsilon>0$ and a constant $C$ such that for $T\ge2$,
$$
 \sup_{0\le v\le T}\max(W(v),V(v))\le C T^{1/(1+\epsilon)} . \tag{1}
$$
For the single-bond Lanczos mass, it implies on both sides of every sufficiently late node
$$
 \mathcal M(x)\ge\mathcal M(x-)\ge c x^{1+2\epsilon}. \tag{2}
$$
The exponent gain here can be very small. The argument gives no value of the conjectured quadratic mass coefficient.

The essential observation is that differentiating a product of a three-spin primitive and spectator spins produces further terms with **one current**, even when the derivative hits a spectator. We keep those terms and apply the same static replacement again at a shorter scale. No dynamical independence between spins or current is used.

## 1. Uniformity in the number of spectators

Take $m\ge1$, a fixed slot $1\le p\le m$, and a finite tensor of coefficients $K(\mathbf i;\boldsymbol\alpha)$ indexed by integer positions and $m$ spin axes in $\{1,2,3\}$. Its support has $i_{a+1}-i_a\ge d$ for every consecutive pair, with $d\ge4$ a real scale. Put
$$
 J_p(K)=\sum_{\mathbf i,\boldsymbol\alpha}K(\mathbf i;\boldsymbol\alpha)
 J_{i_p}^{\alpha_p}\prod_{a\ne p}S_{i_a}^{\alpha_a}.
$$
Here and below all coefficient norms use counting measure on **all** position tuples and all axes, extending by zero. Let $\Delta_j$ be the forward difference in the $j$th position. Use
$$
 N_d(K)=\sum_{k\ge0}\frac{d^k}{(k!)^2}
 \sum_{j_1,\ldots,j_k=1}^m
 \|\Delta_{j_1}\cdots\Delta_{j_k}K\|_{\ell^2},\qquad
 |K|_d=2^{-m}N_d(K).
$$
These sums converge for finite tensors. The static norm of $J_p(K)$ equals $2^{-m}\|K\|_{\ell^2}/\sqrt2$. In fact the position of the current in the ordered word is prescribed, and its three component tensors are orthogonal and have squared coefficient norm two in spin units. The same argument gives a fixed constant times $2^{-m}\|K\|_{\ell^2}$ as an upper bound for replacing any one slot by a bounded tensor on a fixed number of additional ordered sites. The coefficient then includes those site indices in its norm. All constants below are independent of $m,p$.

We record two estimates. First, shifts preserve $N_d$, and
$$
 \sum_{j=1}^m N_{d/2}(\Delta_j K)\le C d^{-1}N_d(K). \tag{3}
$$
Indeed the ratio of the weights of order $k$ on the left and order $k+1$ on the right before the $d^{-1}$ factor is $(k+1)^2 2^{-k}/d$.

Second, replace position $x=i_p$ by $x<y<z$, keeping $x$ as a coordinate of the old tensor. Multiply the old tensor at these retained coordinates by $H_0(y-x,z-y)$, where $H_0$ is a scalar lattice kernel. Fixed shifts of the old tensor are allowed. A fixed bounded transformation from one old spin index to three new ones is also allowed. The resulting tensor $\widetilde K$ obeys
$$
 N_{d'}(\widetilde K)\le C N_{d'}(K)\,P_{d'}(H_0). \tag{4}
$$
Here $P_b$ is the same norm as $N_b$ on the two gap coordinates, with differences in the three directions $(-1,0),(1,-1),(0,1)$ corresponding to $x,y,z$. The kernel already enforces the order. To verify (4), expand each iterated finite difference by the shifted product rule. For each assignment of differences to factors, the squared sum over the full lattice of the resulting product factors exactly into a squared norm on the old coordinates and one on the gaps, by the bijection $(x,y,z)\leftrightarrow(x,y-x,z-y)$. Fixed shifts in either factor preserve this statement. Differences hitting the old factor use only retained position indices. Differences hitting the new factor use only the three displayed positions. For $k=a+b$ the binomial coefficient for choosing $a$ old-factor differences satisfies $\binom{k}{a}/(k!)^2\le1/((a!)^2(b!)^2)$. This proves (4) without any dimension loss. Use it separately for each output current slot.

## 2. The replacement at one scale

Choose a fixed large integer $N$ and a small $\eta\in(0,1/20)$, specified later. Set
$$
 r_j=4^{j-N}\eta d\quad (1\le j\le N),\qquad
 r_-=r_1,\quad r_+=r_N,\qquad
 f_n=N^{-1}\sum_{j=1}^N\phi(n/r_j),\qquad \delta_n=f_n-f_{n+1}.
$$
Use a smooth cutoff $0\le\phi\le1$ equal to one on $(-\infty,1]$ and zero on $[2,\infty)$ with $|\phi^{(k)}|\le C^{k+1}(k!)^2$. For instance integrate a normalized bump proportional to $\exp(-1/(u-1)-1/(2-u))$ on $(1,2)$ from the argument to $2$. At distance $a$ from the nearer endpoint the bump is bounded by $C e^{-c/a}$ on the complex circle of radius $a/2$. Cauchy's bound followed by maximizing $a^{-k}e^{-c/a}$ gives the stated estimates. Work at sufficiently large $d$ that $r_-\ge 100$.

With $J_{x,y}=S_x\times S_y$ for $x<y$, introduce
$$
 A_x^\alpha=\sum_{0<a<n} f_n
 \left[(S_x\cdot S_{x+a})S_{x+n}^\alpha
       -S_x^\alpha(S_{x+a}\cdot S_{x+n})\right].
$$
Let $A_p(K)$ use this in the active slot. The tensor in spin units is $T^\alpha_{bce}=\delta_{bc}\delta_{e\alpha}-\delta_{b\alpha}\delta_{ce}$, with Kronecker symbols here. The occupied positions of the triple stay strictly between any neighboring spectators. By static orthogonality,
$$
 \|A_p(K)\|_2\le C r_+ |K|_d .
$$
Expand $J_p(K)+2D A_p(K)$ by the product rule. Suppress all indices other than the active ones in the following formulas, writing $K_x$ for the tensor with active position $x$. All old spectator factors are retained unless a derivative hits them.

**Two-site output of the triple.** Its combination with the original current at positions $(x,x+b)$, $b\ge1$, has coefficient of $J_{x,x+b}^\alpha$
$$
 \delta_b K_x+\tfrac12 f_{b+1}(K_x-K_{x-1}). \tag{5}
$$
Indeed the adjacent pairs of a triple of span $n$ give
$f_n(2J_{x,x+n}-J_{x+1,x+n}-J_{x,x+n-1})/2$ in the doubled derivative by the [spin-half commutator](../../iteration/cut/README.md). Use $f_1=f_2=1$ to combine the $b=1$ term with the original current. Since $\sum_{b\ge1}\delta_b^2\le C/r_-$ and $\sum_{b\ge1} f_{b+1}^2\le C r_+$, (3) bounds the whole two-site output in static norm by
$$
 C(r_-^{-1/2}+r_+^{1/2}/d)|K|_d .
$$

**Four-site output of the triple.** Retain the current as one slot. In the new ordered triple of slot positions $x<y<z$, put $n=z-x$. With the same tensor $T^\alpha$ and factor two, the two types have coefficients
$$
 \begin{array}{c|c|c}
 \text{three factors} & \text{coefficient before }2T^\alpha & \text{restriction}\\ \hline
 J_x,S_y,S_z & \delta_{n-1} K_x+f_{n-1}(K_{x+1}-K_x)&y-x\ge 2\\
 S_x,S_y,J_z & -\delta_n K_x & z-y\ge 1
 \end{array} \tag{6}
$$
For a bond with one site occupied, use $D S_i=J_{i-1}-J_i$ for the corresponding boundary expansions. Expanding the interior spin cancels between the two parents with identical span. The first spin gives $f_{n-1}K_{x+1}-f_nK_x$, the last gives $f_{n+1}K_x-f_nK_x$. Contributions to one word with both ends adjacent are both retained. The restriction in row one keeps the new spins off the current. No contraction between a spectator and a triple occurs because the range is at most $2r_++2$.

**Derivative of a spectator.** When the derivative hits slot $a\ne p$, reindex $J_{i_a-1}-J_{i_a}$ to get a current at $i_a$ and three ordinary spins at $x,y,z$ with coefficient
$$
 2 T^\alpha f_n\,(\Delta_a K)_x. \tag{7}
$$
This is the step that keeps the replacement closed. The total cost of these terms will be controlled by (3), irrespective of the number of spectators.


## 3. Separating newly inserted slots

Write $u=y-x,v=z-y$, and $\Psi_q(u,v)=(1-\phi(u/q))(1-\phi(v/q))$. Start with $q_0=r_-/16$ and take $q_j'=2^{-j}q_0$ for $j\ge0$. Use the pieces
$$
 \Theta_0=\Psi_{q_0},\qquad
 \Theta_j=\Psi_{q_j'}-\Psi_{2q_j'}\quad(j\ge1).
$$
Stop just before the first $q_j'<q_{\min}$, where $q_{\min}\ge 4$ is an absolute constant chosen below. Take $d$ large enough for at least one piece. Put $q=q_j'$ for a retained piece. Each piece forces $u,v>q$ and, for $j\ge1$, $\min(u,v)\le4q$. Therefore the restrictions in (6) hold automatically. All older gaps outside the new triple remain at least $d-2r_+-3$. The complements after this partition have $u$ or $v$ at most $4q_{\min}$ and are bounded directly, imposing the original order and restrictions.

For some absolute $\theta\in(0,1/4)$, set $d_j'=\theta q$ and choose $q_{\min}\ge4/\theta$. The bounds needed for (4) are
$$
 \begin{aligned}
 P_{d_j'}(\Theta_j\,\delta_{u+v+b})
   &\le C\,2^{-j/2}/\sqrt N,\\
 P_{d_j'}(\Theta_j\,f_{u+v+b})
   &\le C\,2^{-j/2} r_+ ,
 \qquad b\in\{0,-1\}. \tag{8}
 \end{aligned}
$$
We detail these bounds to track constants through the iteration. Use the smooth extensions to real arguments. A summand of $\delta$ before division by $N$ has derivatives of order $k$ bounded by $C^{k+1}(k!)^2/(r_l q^k)$, by integrating one additional derivative of $\phi$ across the unit shift and using $q\le r_l$. The index $l$ here labels one of the $N$ radii. The same bound holds after multiplying by the cutoff $\Theta_j$ by the product rule. For fixed $b$ these terms have disjoint supports in $u+v$, each in $[r_l-1-b,2r_l-b]$. Counting integer lattice points, uniformly over real offsets of the lattice, gives at most $Cr_l^2$ pairs on each support at $j=0$, and $Cq r_l$ pairs at $j\ge1$ by the restriction on the lesser gap. Thus the second norm of each order-$k$ directional derivative, for a prescribed sequence of directions, is at most
$$
 C^{k+1}(k!)^2 q^{-k}\, 2^{-j/2}/\sqrt N .
$$
Here we summed squares over $l$ and used $q/r_l\le2^{-j}$ when $j\ge1$. For $f$ the pointwise derivative estimate is $C^{k+1}(k!)^2 q^{-k}$ and the support count is at most $C r_+^2$ at $j=0$ or $Cq r_+$ for $j\ge1$. All these estimates include directional derivatives in the three directions of (4). Iterated finite differences are integrals of the corresponding derivatives evaluated at a common real shift of the lattice, so the same norm bounds hold by Minkowski. Taking $\theta$ sufficiently small absorbs $3^k$ direction sequences in the sum for $P_{d_j'}$. This proves (8) with constants independent of $N,\eta$.

The omitted strips at $\min(u,v)\le4q_{\min}$ cost at most $C_{N,\eta}d^{-1/2}|K|_d$ in static norm. Indeed their coefficient norms for $\delta$ and $f$ are respectively $O_{N,\eta}(d^{-1/2})$ and $O_{N,\eta}(\sqrt d)$ by the same counting at order zero. The second type always multiplies a first difference of $K$, paid for by (3). Ordered word positions within each output type determine the slots uniquely, including on the strips. Apply the triangle inequality across output types.

Consequently the full replacement has the form
$$
 J_p(K)=-2D A_p(K)+E+\sum_{j,\ell} J_{p_{j,\ell}}(K_{j,\ell}),\qquad
 \|E\|_2\le C_{N,\eta}d^{-1/2}|K|_d,
$$
$$
 \sum_\ell |K_{j,\ell}|_{d_j'}\le
 C\,2^{-j/2}(N^{-1/2}+\eta)|K|_d. \tag{9}
$$
Each child has $m+2$ slots with separation at least $d_j'$. The index $\ell$ distinguishes the rows of (6) and all choices in (7). To obtain (9) apply (4) and (8) to the principal terms, and in all first-difference terms apply (3) with $d_j'\le d/2$. The factor $r_+/d=\eta$ accounts for the latter, including the sum over the new active slots. Ratios of the spin normalizations $2^{-m}$ are absolute constants.

## 4. Descent in the spatial scale

Choose $N$ large and $\eta$ small so that the right side of the following bound at $\epsilon=0$ is strictly less than $1/2$. Then choose $0<\epsilon<1/2$ sufficiently small to retain the strict inequality,
$$
 C(N^{-1/2}+\eta)
 \left(\frac{16\cdot4^{N-1}}{\theta\eta}\right)^\epsilon
 \sum_{j\ge0}2^{-j(1/2-\epsilon)} <\frac12 . \tag{10}
$$
The constant is the one in (9), chosen independently of $N,\eta$. Fix all these parameters from now on. For every $4\le d\le T^{1/(1+\epsilon)}$ we claim
$$
 T^{-1}\sup_{0\le t\le T}
 \left\|\int_0^t U_s J_p(K)\,ds\right\|_2
 \le C_* d^{-\epsilon}|K|_d . \tag{11}
$$
Up to a fixed scale where the replacement starts this follows from the static norm with $C_*$ large enough. Above that scale apply (9). The integrated derivative costs at most $4\|A_p(K)\|_2/T\le C d^{-\epsilon}|K|_d$, and the static error at most $C_{N,\eta}d^{-\epsilon}|K|_d$. Every child has scale in $[4,d/2]$, so induction on dyadic ranges and (10) bound the child sum by $(C_*/2)d^{-\epsilon}|K|_d$. Increasing $C_*$ once to absorb the fixed costs proves (11) uniformly. In particular the iteration never needs time factorization for spatially separated observables after evolution.

## 5. Single-bond transfer and Lanczos mass

Take $d=T^{1/(1+\epsilon)}$ and $m=1$ in (11). For $|k|\le d^{-1}$ use
$$
 K_x=L^{-1/2}e^{ikx}\psi(x/L)
$$
on the $z$ axis, for a real smooth compactly supported bump with $\int\psi^2=1$ and derivative bounds $C^{a+1}(a!)^2$ as above. For $L$ arbitrarily large compared with $d$, $N_d(K)\le C$ uniformly. Indeed the derivatives of the scaled bump sum geometrically in this norm once $L\ge C' d$, and the phase contributes at most $\sum_{a\ge0}(d|k|)^a/(a!)^2$ by the shifted product rule. For each fixed time the spatial covariances of $B^z$ are absolutely summable by finite-speed localization as in the [translation-fiber argument](../../yangian/README.md). Taking $L\to\infty$ in the squared norm gives the corresponding fiber norm squared, since the normalized bump autocorrelation tends to one for each fixed shift. Therefore
$$
 \|B_0^z(t)\|_k\le C T d^{-\epsilon}=C d,\qquad 0\le t\le T,\quad |k|\le d^{-1}.
$$
For the other momenta $|k|\le\pi$ use $\|B_0^z(t)\|_k\le C/|k|$ directly from spin continuity. A Fejér average of the squared fiber norm is bounded by $C d^2$, and its unweighted average by $C d$ after integrating the inverse square above $1/d$. This proves (1).

For clarity, the [Lanczos mass](../../advance/inverse.md) is built from the positive coefficients of the ordinary tracial Liouvillian starting at the normalized bond current, with
$$
 w_n=\prod_{j=1}^n\frac{b_{2j-1}^2}{b_{2j}^2},\qquad
 x_n=\sum_{i<n}\frac1{w_i b_{2i+1}^2},\qquad
 \mathcal M(x)=\sum_{x_n\le x} w_n.
$$
The [single-bond comparison and triangular trial](../../iteration/faster.md) give
$$
 \frac{x}{1+x\mathcal M(x-)/T^2}\le R_J(1/T)
 \le C\sup_{0\le t\le T}V(t)\le C' T^{1/(1+\epsilon)} .
$$
Set $T=(x/(2C'))^{1+\epsilon}$. Rearrangement gives (2), including both cumulative sums at $x=x_n$. Equivalently the mass divided by $x^2$ is bounded below by $c x^{-1+2\epsilon}$. This remains compatible with a vanishing ratio, a divergent one, or no limit. In particular it does not establish convergence to a finite positive $A$ or the proposed magnetization-transfer coefficient. The width estimate here is an upper bound.

The [finite tests](check.py) check the replacement including displaced parent coefficients and spectator differences by direct rational Pauli multiplication. They do not test the asymptotic conclusion.
