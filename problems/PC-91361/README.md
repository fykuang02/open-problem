# PC-91361 · A microscopic susceptibility floor for the interacting Kitaev chain

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091361/) · [Miura, Shimomura and Totsuka](https://arxiv.org/abs/2310.19493) · [#14908](https://openrsi.foundation/openrsi-physics/commons/r/PCR-14908/) · [Kuprel v1.7.0](https://github.com/Kuprel/oqm-b28/releases/tag/v1.7.0). This revision proves a uniform one-sided microscopic bound and retains the more general conditional criterion. The problem archive reports a stronger ceiling in v1.7.0 than in #14908. We do not claim to improve that unconditional ceiling. Neither their computer certificates nor uniqueness of a finite-ring ground branch are required below.

## A single extensive observable

Write $g=\alpha^{-1}-1$, $B=\sum_j\beta_j$, $C=i\sum_j\beta_j\beta_{j+1}\gamma_j$, $V=\{B,C\}$, all on the specified ring. The anticommutation relations yield $B^2=L$ and $V=2i\sum_j(\beta_{j+1}-\beta_j)\gamma_j$. Define
$$
 F_L(g)=\frac{2E_L(\alpha)}{L\alpha^2}=g^2-u_L(g),
 \qquad u_L(g)=-\frac1L\lambda_{\min}(C^2+gV).
$$
Use the limits $F=2e(\alpha)/\alpha^2$ and $u=g^2-F$. The function $u_L$ is convex and uniformly Lipschitz since $\|V\|\le4L$. Its susceptibility measure $\chi_L=u_L''/2$ is positive, including possible atoms. On a simple analytic ground branch of $C^2+gV$ its density is
$$
 L^{-1}\sum_{j>0}|\langle j|V|0\rangle|^2/(\lambda_j-\lambda_0).
$$
For a locally constant ground multiplicity use the normalized average over a ground basis and sum only outside the ground space, by taking the trace of second-order perturbation theory. This is important for the supersymmetric doublet. The measures converge vaguely to $\chi=u''/2$ on the open coupling range, by testing against second derivatives of smooth functions and local uniform convergence. This formulation includes crossings without assigning them an ordinary derivative.

## Revision. A microscopic lower bound with no spectral assumptions

For **every** $1\le g\le59/50$ the functions
$$
 u_L(g)-\eta g^2,\qquad u(g)-\eta g^2,\qquad \eta=1/2187500
$$
are convex (for the finite rings take $L\ge 10$). Thus $\chi\ge\eta\,dt$ in the interior, including measures with singular parts. In particular, for any two zeros $1\le a<b\le59/50$,
$$
 F(c)\le(1-\eta)\min\{(c-a)^2,(b-c)^2\},\qquad a\le c\le b .
$$
This gives the requested strict $p=1-\eta<1$ in the response test, i.e. a strict improvement to the elementary two-zero envelope. It does not improve every numerical bound obtained by other methods. No assertion about the location of the first zero is needed. In the original variables the window is $50/109\le\alpha\le1/2$.

### Local representation

Set $Z_i=i\beta_i\gamma_i$, $P_i=-i\beta_{i+1}\gamma_i$, $U=\sum_i(Z_i+P_i)$, $W=\sum_i Z_iP_{i+1}$. The translates $c_i=i\beta_i\beta_{i+1}\gamma_i$ of the cubic charge square to one, anticommute on disjoint supports and satisfy $c_i c_{i+1}=c_{i+1}c_i=Z_iP_{i+1}$. Hence $V=-2U$ and
$$
 K(g)=(C^2+gV)/2=L/2-gU+W,\qquad u_L(g)=-2\lambda_{\min}(K(g))/L .
$$
On any interval of consecutive sites, in its own ordering, take $\beta_j=(\prod_{k<j} Z_k)X_j$ and $\gamma_j=-(\prod_{k<j} Z_k)Y_j$. Then $P_i=X_i X_{i+1}$ within the interval. Even local matrices are words in the local $Z_i$ and adjacent $P_i$ (pair any $X$ factors by strings of bonds). They therefore embed consistently as even fermionic operators in any larger interval. Translate these **fermionic** operators around the ring. No periodic spin boundary convention is required. The state with all $Z_i=+1$ has zero expectations for each $P_i$ and $Z_i P_{i+1}$, giving $\lambda_{\min}(K(g))/L\le1/2-g$.

### A five-site inequality

Use sites 1 through 5 and let $U_5$ contain the five fields and four internal bonds. The two integer arrays in [check.py](check.py) specify a real skew matrix $A_g$ on three sites and a real symmetric matrix $B_g$ on four sites at the endpoints. Divide entries by 10000. Fill the strictly upper triangle for $A_g$, then the upper triangle including the diagonal for $B_g$, in row-major order, keeping only pairs of equal bit parity in lexicographic binary order. All other independent entries vanish. Interpolate both matrices affinely in $g$. The following operator inequality holds:
$$
 g(I-Z_2-P_2)+Z_2P_3+
 [U_5,I\otimes A_g\otimes I]+ I\otimes B_g-B_g\otimes I
 \ \ge\ d I,\qquad d=1/125.
$$
Indeed, after subtraction of $dI$ and multiplication by 10000 the endpoint matrices have all 32 leading principal minors positive. The attached short certificate reconstructs the matrices and checks each sign by fraction-free integer elimination with exact divisions. All entries on the left are affine in $g$. The skew matrices have maximum absolute row and column sums at most $16/25$, hence also $\|A_g\|\le16/25$.

Sum the translated inequalities. The four-site terms telescope. Only the fields and bonds within the displayed block can fail to commute with its central three-site operator. Thus with $T$ the sum of translates of $A_g$, every ground state of $K(g)$ satisfies
$$
 \langle[U,T]\rangle/L\ge d
$$
by the preceding trial-state bound. This commutator estimate is the chain-specific input.

### Variational curvature

Hold $T$ fixed at the base point $g$. For any $g+s$ in the window, use the trial state $e^{tT}\psi$ for a normalized ground vector $\psi$ at $g$. The derivative at $t=0$ of the trial energy per site for $K(g+s)$ is $-s\langle[U,T]\rangle/L$ by stationarity. The absolute second derivative is at most
$$
 \|[[K(g+s),T],T]\|/L
 \le 4(16/25)^2\{(59/50)(3\cdot5+4\cdot6)+5\cdot7\}<140.
$$
In fact a term on $r=1,2,3$ sites meets at most $r+2$ translates, and each union with a meeting translate has length at most $r+2$, meeting at most $r+4$ translates. Disjoint even terms commute. Unitary conjugation preserves the norm bound at every $t$.

Taking $t=sd/140$ gives
$$
 u_L(g+s)\ge u_L(g)+2s\langle U\rangle/L+(d^2/140)s^2 .
$$
Subtract $\eta g^2$ to get a supporting line at every base point and pass convexity to the pointwise limit. At an interior contact with $g^2$ the slope of $u$ equals $2g$. At an endpoint of the proof window one may also use the outside inequality $u\le g^2$ on the full coupling line, since $(gB+C)^2$ is positive for all real $g$ and $u_L$ is convex there. For example any subsequential limit of finite-ring supporting slopes at a contact is forced to equal $2g$ by that global quadratic upper bound. Using the two contact lines proves the stated envelope.

Run **python -IB -X utf8 check.py** in this folder. The [output](check_output.txt) covers the endpoint inequalities, row norms and curvature arithmetic. No optimizer is needed to verify the proof.

## Transport of susceptibility into the interior

Take zeros $a<b$ of $F$ in the $g$ variable and let $\ell=b-a$. At each zero, $u$ touches $g^2$ from below so both one-sided derivatives are $2g$ by convexity. For the endpoint $g=1$ the same argument uses the finite-chain variational inequality $F_L\ge0$ on both sides, or the right derivative of $u$ fixed by the exact zero state at $g=1$. Thus the restriction of $\chi$ to the interval has mass $\ell$ and the same first moment as Lebesgue measure, ignoring exterior endpoint atoms. For $a<c<b$ put
$$
 G_c(t)=\frac{(\min(c,t)-a)(b-\max(c,t))}{\ell},
 \qquad H_c=G_c(c).
$$
The Dirichlet Green identity with $F''=2(dt-\chi)$ gives
$$ F(c)=2\int_a^b G_c(t)\,(d\chi-dt). $$
If $F(c)=h>0$, define $m=(\chi-dt)_+((a,b))=(dt-\chi)_+((a,b))$. Then
$$ h\le 2 H_c\left(m-\frac{m^2}{2\ell}\right),\qquad
 \frac m\ell\ge 1-\sqrt{1-\frac{4h}{\ell^2}} . $$
Indeed the tent $G_c/H_c$ is uniformly distributed on $[0,1]$ under normalized Lebesgue measure. The deficit measure has density at most one, so its cheapest placement is the bottom $m/\ell$ quantile. Positive excess can at most sit at the apex. Finally $H_c\le\ell/4$. Thus a reentry requires both a susceptibility excess and a deficit. Either one-sided bound $\chi\le dt$ or $\chi\ge dt$ over the interval would suffice to preclude it.

A sharper test is available if $(1-p)dt\le\chi\le(1+q)dt$ with $0<p\le1$ and $q>0$. Fill the bottom fraction $m/(p\ell)$ at deficit density $p$ and the top $m/(q\ell)$ at excess density $q$. Optimizing the resulting quadratic in $m$ yields
$$
 \max_{[a,b]} F\ \le\ \frac{\ell^2}{4}\frac{pq}{p+q}.
$$
This constant is sharp for nonnegative semiconcave profiles with the indicated susceptibility bounds. At the midpoint take deficit density $p$ on the outer fraction $q/(p+q)$ split equally between the ends and excess density $q$ on the central fraction $p/(p+q)$. Double integration with zero initial value and slope produces a nonnegative symmetric hump meeting the bound. This is a scalar extremizer, not a claimed spin-chain state.

## A finite-ring diagnostic

The tent integral can be evaluated without differentiating singular spectra. It equals half the difference between the linearly interpolated endpoint values of $u_L$ and $u_L(c)$. Equivalently $2\int G_c(d\chi_L-dt)$ equals $F_L(c)$ minus its linear interpolation from $a,b$. Hence a true positive island of height $h$ forces this finite-size measurement to approach $h$ even if all three finite-ring ground energies are strictly positive. Conversely an isolated positive finite-size value is insufficient. Deciding connectedness still requires stronger response control or a nonvanishing limiting tent excess. The criterion alone does not settle connectedness.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
