# PC-2709 · Where the two SU(3) levels carry the spin weight

**Partial result within thermodynamic Bethe ansatz (TBA).** Regulate the unpolarized state by $e^{2h q}$ per site, $q=\mathrm{diag}(1,-1,0)/2$, at infinite temperature. Both nested levels have the **same limiting measure of spin susceptibility** in the scaled length and rapidity plane, of mass $1/12$ each. Their ballistic current weights in the convention without a temperature factor satisfy
$$
 \mathcal D_a(h)=\frac{2}{27}J^2 h^2\log(1/h)+O(J^2h^2),\qquad a=1,2,\qquad h\downarrow0.
$$
In particular the logarithmic coefficient for the sum is $4/27$. This computes the regulator dependence and rapidity scales on a regular Cartan ray. It does not equate a ballistic curvature with the zero-field KPZ amplitude.

## Inputs and units

Use the mode resolution of [Ilievski et al.](https://arxiv.org/pdf/2009.08425), Eqs. (14), (107), (114), (122)–(123). Put $b=h/2$, $s=1,2,\ldots$, and write
$$
 H_s=\frac{\sinh((s+1)b)\sinh((s+2)b)}{\sinh b\,\sinh(2b)},
 \qquad K_l(u)=\frac{l}{2\pi(u^2+l^2/4)} .
$$
Indeed both rectangular characters are $H_s$, by expanding $[(1-t e^h)(1-t)(1-t e^{-h})]^{-1}$ and using inversion symmetry. Hence $n_s=H_s^{-1}$, $m_s=\tfrac14\partial_b\log(H_s-1)$ up to an overall sign, where the derivative is with respect to the field conjugate to $q$. The total mode densities are
$$
 F_{1s}=\frac{R_s K_s-K_{s+2}}{H_1},\qquad
 F_{2s}=\frac{K_{s+1}-K_{s+3}/R_{s+1}}{H_1},
 \qquad R_l=\frac{\sinh((l+2)b)}{\sinh(lb)} .
$$
For example in Fourier space the recursion is $(2\cosh(k/2) - n_s\,\mathrm{swap})F_s-\sum_{r=s\pm1}(1-n_r)F_r=\delta_{s1}(1,0)^t$, omitting zero length. The formulas solve it using $\widehat K_l=e^{-l|k|/2}$.

Define
$$
 dW_{as}=n_s(1-n_s)m_s^2 F_{as}(u)\,du,\qquad
 \mathcal D_a=\sum_s\int (v_{as})^2 dW_{as},\qquad
 |v_{as}|=J|\partial_u\log F_{as}|.
$$
The last normalization is for $-J\sum P$. A flipped color hops with amplitude $-J$ and costs $2J(1-\cos p)=J/(u^2+1/4)$ at $u=\tfrac12\cot(p/2)$. Fusion sums this Lorentzian to $2\pi J K_s$ by telescoping, with vanishing bare source at level two. At infinite temperature the fillings are rapidity independent, so differentiation commutes with dressing of the momentum derivative $2\pi K_s$.

## The full susceptibility measure

Push the sum over $s$ to $x=bs,\ y=bu$. Write $K_x(y)$ with the same convention as above, $g=x\coth x-1$. On compact sets with $x>0$, each row has
$$
 n_s/b^2\to2\,\mathrm{csch}^2 x,\quad b m_s\to g/2,\quad
 F_{as}(y/b)/b^2\to \Phi(x,y)=\tfrac23(\coth x\,K_x(y)-\partial_x K_x(y)).
$$
These follow by Taylor expansion of the exact formulas, including one $y$ derivative. Thus $|v|/(Jb)\to|\partial_y\log\Phi|$. In the measure the two factors $1/b$ come from the length sum and the rapidity integral. The limit per row is
$$
 \tfrac12\,\mathrm{csch}^2 x\,g^2\Phi(x,y)\,dx\,dy.
$$
As $\int K_x\,dy=1$, its mass is
$$
 \frac13\int_1^\infty t(t\,\mathrm{arccoth}\,t-1)^2dt=\frac1{12}
$$
by $t=\coth x$. A primitive with $A=\mathrm{arccoth}\,t$ is $[(t^4-1)A^2-2(t^3-t)A+t^2]/4$, with endpoints $1/4,1/2$.

For tightness when $bs\le1$ use $n_s\lesssim s^{-2},\ m_s\lesssim b s^2,\ \int F_{as}\lesssim 1/s$ by the exact ratios. The contribution below $bs=\epsilon$ is $O(\epsilon^2)$. Above $bs=1$ the bounds become $O(b^2 e^{-2bs}), O(s), O(b)$ respectively, giving an exponentially small far tail in $x$ times a polynomial. On compact $x$ intervals away from zero, $\Phi$ and the rescaled $F$ are bounded by $C/(1+y^2)$ by a difference quotient of $K_x$. The convergence therefore holds for bounded continuous tests and exhausts the static on-site variance $1/6$.

## Why the velocity moment needs an extra scale

The squared velocity in scaled units is unbounded at the small-$x$ end. For $bs\le1$,
$$
 n_s(1-n_s)=\frac{2}{s^2}[1+O(1/s+(bs)^2)],\quad
 m_s=\frac{b s^2}{6}[1+O(1/s+(bs)^2)].
$$
For the second estimate expand the exact logarithmic derivative using $t\coth t=1+t^2/3+O(t^4)$ and divide by $1-n_s$.

Uniformly in this range we have
$$
 s^3\int \frac{(\partial_u F_{as})^2}{F_{as}}du
 =\frac{16}{3}+O(1/s+(bs)^2).
$$
To verify it first set $b=0$. With $l=s+a-1$ and $B_l=u^2+l^2/4$, the density becomes $(s+3-a)(l+1)/(6\pi B_l B_{l+2})$. At $u=s y$ the rescaled $s^2 F$ is $f(y)=1/[6\pi(1/4+y^2)^2]$ up to uniform relative $O(1/s)$, and the scaled log derivative is $-4y/(1/4+y^2)$ with the same relative accuracy off its zero. Direct integration gives $\int f'^2/f=16/3$.

For positive $b$ each density is $3/H_1$ times its zero-field value plus a nonnegative multiple of one Lorentzian. Indeed $R_l\ge(l+2)/l$ and its difference from this ratio is $O(b^2 l)$ by the bounded derivative of $\log(\sinh t/t)$ divided by $t$ on $[0,3]$. The added mass is $O(b^2 s)$. Both components have absolute log derivative at most $4/s$. For two positive components $P,Q$ the difference between the sum of their Fisher integrands and the integrand for $P+Q$ is $PQ(\partial\log P-\partial\log Q)^2/(P+Q)$. Thus the integral changes by $O(b^2/s)$, including the normalization, as required. The same decomposition bounds $|v|$ by $4J/s$ also for $bs>1$.

Multiplying the estimates gives per string $J^2(8b^2/27s)[1+O(1/s+(bs)^2)]$. The integrated error is $O(J^2 b^2)$, as is the part above $1/b$ by the tail bounds. Substituting $b=h/2$ gives the stated coefficient.

## What remains

[Ye et al.](https://arxiv.org/pdf/2205.02853) probe superdiffusion with SU(3) domain walls. Our equilibrium calculation leaves the permutation Hamiltonian fixed and changes only the charge bias. [De Nardis et al.](https://arxiv.org/pdf/2003.13708) use a weak-field kinetic limit for the rank-one problem. Here both rows have leading weight. Their equal thermodynamic masses do not count two independently propagating classical polarizations. In particular the calculation does not resolve correlations of physical stacks in the classical description, establish a scalar field cutoff at the symmetry point, or determine $\lambda/J$.

## Reproduction

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The finite-field test integrates both rows on the whole rapidity axis by tangent quadrature, truncates at $bs=20$, checks the site variance independently and compares successive slopes with $2/27$. It also integrates the limiting velocity and susceptibility formulas. See [output](check_output.txt).
