# A quantitative check against the Hubbard collision kernel

Fürst, Mendl and Spohn describe the degenerate one-dimensional collision geometry in [Eqs. (4.1)–(4.3)](https://arxiv.org/pdf/1207.6926#page=10). For the on-site collision expression see Fürst, Lukkarinen, Mei and Spohn, [Eq. (84) and the subsequent discussion](https://arxiv.org/pdf/1306.0934#page=15) and [Appendix A](https://arxiv.org/pdf/1306.0934#page=17). Here we evaluate its linearization in a velocity-dependent spin channel with a finite-time energy kernel. This comparison is independent of the microscopic proof of (P1).

Use $d\mu(k)=dk/(2\pi)$ on the circle, $e_k=-2\cos k$, $v_k=2\sin k$ and $\nu$ the law of $v_k$. For an incoming up and down pair $a,b$ and outgoing up and down pair $c,d$ put $d=a+b-c$ modulo $2\pi$ and $E=e_a+e_b-e_c-e_d$. At $n_{\uparrow,\downarrow}(k)=1/2\pm\epsilon f(v_k)$ the derivative of the Pauli gain minus loss factor is $(-f_a+f_b+f_c-f_d)/4$, where $f_k=f(v_k)$. Indeed gain is $(1-n_{a\uparrow})(1-n_{b\downarrow})n_{c\uparrow}n_{d\downarrow}$ and loss exchanges occupied and empty factors. The diagonal conservative commutator vanishes.

Remove the coupling squared and set
$$
 \delta_T(E)=\frac1{2\pi T}\left|\int_0^T e^{isE}\,ds\right|^2,\qquad
 L_T f(a)=\frac{2\pi}{4}\int \delta_T(E)
           (-f_a+f_b+f_c-f_d)\,d\mu(b)d\mu(c).
$$
For any Lipschitz $f$ on $[-2,2]$ and $T\ge1$ we have
$$
 \sup_a|L_T f(a)-(\mathsf B f)(v_a)|
 \le C\,\operatorname{Lip}(f)T^{-1/3},\qquad
 (\mathsf B f)(v)=\tfrac12\int\frac{f(w)-f(v)}{|w-v|}\,d\nu(w).
 \tag{F1}
$$

Indeed $c\leftrightarrow d$ removes $f_c-f_d$ exactly. Put $A=|\cos((a+b)/2)|$, $P=(a-b)/2$, $x=\cos P$, $s=|\sin P|$. Then $|v_a-v_b|=4As$ and $|E|=4A|x-\cos(c-(a+b)/2)|$. Off the null set $As=0$, scaling the energy kernel gives
$$
 L_T f(a)=\tfrac12\int \frac{f_b-f_a}{|v_a-v_b|}J\,d\mu(b),\qquad
 J=\pi s\int_{-1}^1\delta_R(x-y)\rho(y)\,dy,\quad
 R=4AT,\qquad \rho(y)=\frac1{\pi\sqrt{1-y^2}} .
$$
Write $\gamma=Rs^2$. We claim
$$
 |J-1|\le C\min\{1,\log(2+\gamma)/\gamma\}.
$$
The kernel has mass one by Parseval and is bounded by $C\min\{R,1/(R u^2)\}$ at argument $u$. Every interval of length $\ell$ has $\rho$-mass at most $C\sqrt\ell$. Splitting at $|y-x|=1/R$ and summing over doubling shells outside gives $J\le C s\sqrt R$, sufficient for $\gamma\le1$. For $\gamma>1$, on $|y-x|\le s^2/4$ the relative density error $|\pi s\rho(y)-1|$ is bounded by $C|y-x|/s^2$. Its kernel integral is at most $C\log(2+\gamma)/\gamma$. Outside this interval the unweighted kernel mass is $O(1/\gamma)$. The weighted mass on a doubling shell of inner radius $\ell\ge s^2/4$ is at most $Cs/(R\ell^{3/2})$, also summing to $O(1/\gamma)$.

Uniformly in $a$, $\mu_b\{As^2\le z\}\le C z^{1/3}$, since $A$ or $s$ must be at most $z^{1/3}$. The region $\gamma\le1$ contributes $O(T^{-1/3})$ to the integral of $|J-1|$. Each region $2^j<\gamma\le2^{j+1}$ for $j\ge0$ contributes at most $C T^{-1/3}(j+1)2^{-2j/3}$. This proves (F1), including at the velocity extrema.

For a second Lipschitz function $g$, symmetry of $J$ under $a\leftrightarrow b$ improves the tested error to
$$
 \left|\int g(v_a)\big[L_Tf(a)-(\mathsf Bf)(v_a)\big]\,d\mu(a)\right|
 \le C\operatorname{Lip}(g)\operatorname{Lip}(f)
 \frac{\log^2(2+T)}{T}.
$$
Indeed the absolute integrand after symmetrization is at most the product of the Lipschitz constants times $As|J-1|$. For $s\le T^{-1/2}$ integrate the bound $Cs$, and otherwise integrate $C\log(2+T)/(Ts)$ in the half-angle.

For $F_b(v)=e^{ipbv}$ and $a\ge0$, symmetrization gives
$$
 \int_0^a\int F_{a-b}(v)(\mathsf B F_b)(v)\,d\nu(v)\,db
 =-\tfrac14\int_0^a \mathbb E
 \frac{(F_{a-b}(v)-F_{a-b}(w))(F_b(v)-F_b(w))}{|v-w|}\,db .
$$
This is precisely (P1) since $\chi=1/8$. The same computation gives $\int v(\mathsf Bv)\,d\nu=-\mathbb E|v-w|/4=-4/\pi^2$ by the uniform measure on the two half-angles modulo $\pi$. Formula (F1) controls this single insertion for bounded $a$ and compact complex $p$. It supplies no estimate on repeated collisions or on the full microscopic evolution at a fixed nonzero $U^2t$.
