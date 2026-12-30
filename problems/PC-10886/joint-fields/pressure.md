# Pressure at the scale of thermal and magnetic fluctuations

Retain the conditional inputs and notation in the [main note](README.md). The proof uses the joint test limits and the uniform bound (8) of [the field argument](fields.md), and the bounded log density across a fixed relative gap in H Corollary 14.10. It does not exchange the thermodynamic limit with local weak convergence.

Write $D=E$ for $E<3/2$ and $D=3/2$ otherwise. Thus the limiting energy random distribution scales with dimension $D$. Let $Q_L=[0,L)^3$ and $\theta=(s,t)$. On a finite lattice set $A$ put
$$
 W_{R,A}(\theta)=\sum_{x\in A}\left(\frac{s\varepsilon_x}{N_R}
                     +\frac{t\sigma_x}{R^3a_R}\right),\qquad
 F_{R,A}(\theta)=\log\langle e^{W_{R,A}(\theta)}\rangle_c ,
$$
where the reference law is the infinite critical state. The finite variables are centered, so $F\ge0$. We use $Q_l$ also for its intersection with the lattice. Define
$$
 P(\beta,h)=\lim_{\Lambda\uparrow\mathbb Z^3}\frac1{|\Lambda|}
  \log\sum_{\sigma_\Lambda}
   \exp\left(\beta\sum_{e=xy\subset\Lambda}\sigma_x\sigma_y
                   +h\sum_{x\in\Lambda}\sigma_x\right)
$$
on increasing cubes. The field $h$ is the coefficient in the exponent.

## 1. Passing from finite boxes to pressure

The pressure exists by tiling and deleting edges across interfaces, at a cost at most $|\beta|$ per deleted edge in log partition function. By critical uniqueness,
$$
 P_\beta(\beta_c,0)=3\langle \sigma_0\sigma_{e_1}\rangle_c .
$$
Indeed finite free-box pressure derivatives are averages of bond expectations. Along any boxes tending to infinity and parameters tending to $(\beta_c,0)$, expectations of bonds moving to infinite distance from the boundary have this critical limit, by subsequential local compactness, the finite-range Gibbs rule and uniqueness. A boundary layer of fixed thickness has negligible volume. The convergence of the derivatives in this joint sense and integration of finite-volume derivatives give the identity.

For fixed $R$, let $\delta_R=2/N_R$ and $\eta_R=1/(R^3a_R)$. Define
$$
 \Gamma_R(\theta)=R^3\left[
 P(\beta_c+s\delta_R,t\eta_R)-P(\beta_c,0)
                   -s\delta_R P_\beta(\beta_c,0)\right].
$$
Then
$$
 \Gamma_R(\theta)=\lim_{l\to\infty}\frac{R^3}{l^3}F_{R,Q_l}(\theta).
 \tag{11}
$$
Indeed each interior bond is counted twice. In the conditional partition functions given the exterior, removing all boundary contacts costs at most $C_{R,\theta}l^2$ in each log partition function uniformly in the exterior. The centering is exactly $s\delta_R P_\beta(\beta_c,0)$ per site. This proves (11) after averaging the conditional ratios.

### Two uniform bounds

First, if $A_i$ are $m$ boxes or subsets of boxes of diameter at most $u$ and the supports of their spin variables including incident bonds have mutual gaps at least $cu$ for fixed $c>0$, then
$$
 \left|F_{R,\cup_i A_i}(\theta)-\sum_i F_{R,A_i}(\theta)\right|
     \le C(c)m .
 \tag{12}
$$
Apply H Corollary 14.10 with each support against the union of the others, then integrate nonnegative exponentials. This works for coefficients of either sign and inhomogeneous profiles. The bound is independent of the magnitudes of the coefficients and of the number or diameter of the remaining components.

Second, cover any $A$ by $m$ cells of the grid of side $R$. For $\theta$ in a compact set $K$,
$$
 0\le F_{R,A}(\theta)\le C_K m .
 \tag{13}
$$
A single cell has this bound from (8), which there uses only the supremum of the test, uniformly even for changing subsets. Color grid cells by their index modulo four in each coordinate. Supports of one color are separated even after adding the incident bonds (for large $R$). Apply Hölder over colors and (12) within each color. The finite small scales can be bounded separately. The same argument gives (13) for arbitrary uniformly bounded profiles, with the constant depending only on the bounds.

### Removing the uncovered corridors

Set $F_{R,L}^*(\theta)=L^{-3}F_{R,Q_{LR}}(\theta)$ for integer $L\ge1$. These functions are uniformly bounded on compact sets by (13) and uniformly Lipschitz there by convexity and the bound on a larger compact set. Fix $0<\omega<1/4$ and set $g=\lceil \omega L\rceil$. In a cube of side $m(L+g)R$, take the first $LR$ sites in each coordinate of each tiled cube of side $(L+g)R$. Call the union of retained boxes $B$, the remaining sites $G$, and the whole cube $A$. Let $p=(L/(L+g))^3$ and $T=m^3(L+g)^3$. Then for all large $R$,
$$
 \left|T^{-1} F_{R,B}(\theta)-pF_{R,L}^*(\theta)\right|
    \le C(\omega)L^{-3},\qquad
 T^{-1} F_{R,G}(\theta)\le C_K(1-p).
$$
These follow from (12) and (13). With $0<\alpha<1/2$, two applications of Hölder give
$$
 \begin{split}
 F_{R,A}(\theta)
 &\le(1-\alpha)F_{R,B}(\theta/(1-\alpha))
        +\alpha F_{R,G}(\theta/\alpha),\\
 F_{R,B}((1-\alpha)\theta)
 &\le(1-\alpha)F_{R,A}(\theta)
        +\alpha F_{R,G}(-(1-\alpha)\theta/\alpha).
 \end{split}
$$
Divide by $T$, send $m$ to infinity using (11), and use the uniform local Lipschitz bound. We obtain
$$
 \sup_{\theta\in K}|\Gamma_R(\theta)-F_{R,L}^*(\theta)|
 \le C_K\alpha+C_{K,\alpha}(\omega+1/L)+C(\omega)L^{-3}.
 \tag{14}
$$
The order of the choices matters. First take $\alpha$ small, then $\omega$ small depending on it, then $L$ large depending on both.

For each fixed $L$ the exponential test limit gives locally uniformly
$$
  F_{R,L}^*(\theta)\ \longrightarrow\,
  F_L^*(\theta)=L^{-3}\log\mathbb E
       \exp\{sY(1_{Q_L})+t\Phi(1_{Q_L})\}.
$$
Uniformity follows from the same Lipschitz bound. Applying (14) to two different large $L$ and then sending $R$ to infinity proves that $F_L^*$ is Cauchy on every compact set. Its limit $\mathcal P$ is also the locally uniform limit of $\Gamma_R$. This proves the pressure assertion without any prior assumption on the continuity of the thermal scaling limit in a boundary condition.

## 2. Shape, sign and response

Write $\Lambda(s,t)=\log\mathbb E\exp\{sY(1_{Q_1})+t\Phi(1_{Q_1})\}$. By the joint dilation law,
$$
 F_L^*(s,t)=L^{-3}\Lambda(L^{3-D}s,L^{3-\Delta}t).
$$
This convergence extends to real $L\to\infty$ by comparison with the integer part, rescaling the arguments by factors tending to one and using the local Lipschitz bound. Hence for every $u>0$,
$$
 \mathcal P(u^{3-D}s,u^{3-\Delta}t)=u^3\mathcal P(s,t).
 \tag{15}
$$
The limit is convex, finite and even in $t$. Put $p=3/(3-D)$ and $q=3/(3-\Delta)$. Then
$$
 \mathcal P(s,0)=A_{\operatorname{sgn}s}|s|^p,\qquad
 \mathcal P(0,t)=B|t|^q ,
 \qquad A_+,A_-,B>0 .
$$
To see strict positivity, divide the $L$ cube into unit cubes. At any fixed coefficient the joint log moment in the pure thermal direction is superadditive on disjoint supports of a common sign. On the lattice this follows by integrating mixed second derivatives of log partition functions. They are sums of covariances of bonds with coefficients of like sign, nonnegative by GKS. Even for a negative thermal tilt the altered couplings remain positive for all sufficiently large $R$ because $N_R\to\infty$. Use free finite exhaustion and pass first to the critical state with finite perturbations, then to the continuum. In the pure spin direction the same argument uses FKG. Therefore the limit per unit volume is at least the corresponding unit-cube log moment, strictly positive by centering and nonzero variance. In the independent white-noise case the formula specializes to $\mathcal P(s,t)=s^2/2+B|t|^q$.

Since $\mathcal P(s,t)\ge\mathcal P(s,0)$ by convexity and spin reversal, it is positive off the origin. By (15) and compactness of $|s|^p+|t|^q=1$ it is comparable to $|s|^p+|t|^q$ globally.

For the pure thermal response set
$$
 \psi_\pm(x)=P(\beta_c\pm x,0)-P(\beta_c,0)\mp xP_\beta(\beta_c,0),
 \qquad x>0 .
$$
For fixed $u>0$, locally uniformly in that variable,
$$
 R^3\psi_\pm(u\delta_R)\to A_\pm u^p,\qquad
 R^3\delta_R\,\psi'_\pm(u\delta_R)\to p A_\pm u^{p-1}.
 \tag{16}
$$
Here both one-sided derivatives are allowed. The assertion about derivatives follows by trapping slopes between nearby secants of the locally uniformly converging convex functions. Since $\delta_R\to0$ and $\delta_{R+1}/\delta_R\to1$, the first index beyond any fixed start where $\delta_R\le x$ satisfies $x/\delta_R\to1$ as $x\downarrow0$. This proves regular variation at zero of $\psi_\pm$ with index $p$, regular variation of their slopes with index $p-1$, and the common ratio limit $A_+/A_-$ for the two signs, separately for the remainders and the slopes. No extrapolation of a second derivative from convexity is used.

In particular for $E\ge3/2$ the above first index gives $\psi_\pm(x)\sim V_R x^2/8$ and $\psi'_\pm(x)\sim V_R x/4$. This covers slow divergence of $V_R$ at equality. For $E<3/2$, (16) gives an excess mean per bond at $\beta_c\pm u/(3R^3d_R)$ asymptotic to $\pm p A_\pm u^{p-1}d_R$ in the sense of translation-invariant energy density or of either pressure slope.

The theorem concerns one isotropic lattice. It does not identify the limiting pressure of a different Hamiltonian or assert commutation of the zero-field derivative and scaling limits in the ordered phase.
