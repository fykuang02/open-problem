# The inverse-square limit

Use $J=1$ and the standard spin-half normalization. At $\kappa=0$ the current kernel and the level-one kernel with nearest-pair coefficient one both equal $1/r$, which is square summable. The current at this endpoint is [the conserved rapidity operator](https://arxiv.org/pdf/2407.08727#page=3), up to conventions. With one ordered orientation $i<j$ its squared norm per site in the tracial state is $\pi^2/48$.

For every fixed positive $\kappa$ the Yangian kernel with the same normalization has a constant tail $\tanh\kappa$. The corresponding finite-chain charge has a quadratic leading variance, and its ordered spin area is preserved at Euler scale. [The velocity argument](drude.md) uses that tail to eliminate a spin Drude atom. This concerns the realization of the symmetry, without inferring a change of abstract symmetry algebra or postulating a gas of independent thermal quasiparticles.

Nevertheless, with $C_\kappa(t)=(\mathcal J,\alpha_t\mathcal J)$, the uniform estimate of [Section 6 of the lower bound](lower.md) gives
$$
 \sup_{0\le t\le T}\left|C_\kappa(t)-\frac{\pi^2}{48}\right|
                    \le C(\kappa+\kappa^2 T),\qquad 0<\kappa\le1 .
$$
Indeed the equal-time discrepancy $\frac18\sum_r(r^{-2}-r^2 h_r^2)$ is $O(\kappa)$ by splitting at $1/\kappa$ and using $1-r^2 h_r\le C(\kappa r)^2$ below the split. Since $M_2(t)=2\int_0^t (t-u)C_\kappa(u)\,du$, the same bound applies to the discrepancy of $M_2(t)/t^2$ from $\pi^2/48$ uniformly for $0<t\le T$. Thus the almost ballistic window is quantified without interchanging limits. For instance the two iterated limits of $M_2(t)/t^2$ as $t\to\infty$ and $\kappa\downarrow0$ are zero when time goes first and $\pi^2/48$ when the range parameter goes first.

## Instantaneous current variance

Here we quantify the time scale obtained by applying the [instantaneous-variance estimate](https://arxiv.org/pdf/2503.15756#page=2) to the bare current in this model.

Use $J=1$ and $S=\sigma/2$. For $i<j<k$ let $a=j-i$, $b=k-j$, $c=a+b$, $h_a=\sinh^2\kappa/\sinh^2(\kappa a)$ and $f_a=a h_a$. Set $T_i=S_i^z(\mathbf S_j\cdot\mathbf S_k)$ with the two cyclic variants. For the uniform spin current $\mathcal J$ in the per-site Hilbert space, the same-bond commutator telescopes. The coefficient of $T_i-T_j$ in $i[H,\mathcal J]$ is
$$
 D(a,b)=h_a(f_c-f_b)+h_c(f_a+f_b)
       =(2a+b)h_ch_a+b h_ch_b-b h_a h_b,
$$
and that of $T_j-T_k$ is $D(b,a)$. The Gram matrix of these two differences has diagonal entries $1/16$ and off-diagonal entries $-1/32$, by orthogonality of Pauli strings. Distinct pairs of spacings are orthogonal. Therefore
$$
 \|[H,\mathcal J]\|^2
 =\frac{1}{16}\sum_{a,b\ge1}\left(2 D(a,b)^2-D(a,b)D(b,a)\right).
$$
With $u=\kappa a$, $v=\kappa b$, $w=u+v$, the addition formula for $\sinh$ gives
$$
 D(a,b)=\frac{2\sinh^4\kappa}{\kappa}
 \frac{u\sinh v-v\sinh u\cosh w}{\sinh^2u\,\sinh v\,\sinh^2 w}.
$$
For $w\le1$ the numerator of the fraction is $O(uv w^2)$. For $w\ge1$ bound its terms separately, using $u/\sinh^2u\le1/u$, $v/\sinh v\le1$ and $\cosh w/\sinh^2 w\lesssim e^{-w}$. Thus uniformly for $0<\kappa\le1$,
$$
 |D(a,b)|\lesssim \frac{\kappa^2}{a}e^{-\kappa(a+b)}.
$$
At fixed $a$ and $\kappa b\to x>0$, one has $\kappa^{-2}D(a,b)\to 2(1-x\coth x)/(a\sinh^2x)$. Use dominated convergence on $\mathbb N\times(0,\infty)$ with $b=\lceil x/\kappa\rceil$. The mixed term in the squared norm costs $O(\kappa^4\log^2(1/\kappa))$ as $\kappa\downarrow0$. This proves
$$
 \|[H,\mathcal J]\|^2\sim
 \frac{\zeta(2)}{2}\,\kappa^3
 \int_0^\infty \frac{(x\coth x-1)^2}{\sinh^4 x}\,dx,
 \qquad
 \|\mathcal J\|^2\longrightarrow\frac{\zeta(2)}8 .
$$
The integral equals $1/3-\pi^2/45$. Indeed set $Q=\operatorname{csch}^4x$ and $F(z)=\int_0^\infty x^{z-1}Q(x)\,dx$. Expansion in powers of $e^{-2x}$ for $\Re z>4$ gives
$$
 F(z)=\frac{8\Gamma(z)}{3\cdot 2^z}\left(\zeta(z-3)-\zeta(z-1)\right).
$$
Use $Q''=16Q+20Q\operatorname{csch}^2x$ and $Q'=-4Q\coth x$. For $\Re s>3$, integration by parts gives
$$
 \int_0^\infty x^s (x\coth x-1)^2 Q(x)\,dx
 =\left(1-\frac{s+1}{2}+\frac{(s+1)(s+2)}{20}\right)F(s+1)+\frac{F(s+3)}5.
$$
The left side is analytic for $\Re s>-1$. Evaluate the continued identity at zero using $F(1)=2/3$ and $F(3)=-1/3-\pi^2/9$.

The direct estimate $\|\mathcal J(t)-\mathcal J\|\le |t|\|[H,\mathcal J]\|$ therefore guarantees a window of order $\kappa^{-3/2}$. [The truncated Yangian estimate](lower.md) gives a longer guaranteed interval of order $\kappa^{-2}$. For the matching upper bound on the first fixed fractional loss of current memory see [the threshold theorem](uniform.md). The [onset calculation](onset.md) identifies the asymptotic loss before that scale.
