# Bond derivatives of the inverse covariance and the field at a prescribed mean

Use a finite Ising ferromagnet with spins $\pm1$, one term $K_{ab}\sigma_a\sigma_b$ per edge and site fields $h_a$. All parameters are finite and nonnegative. Write $C$ for the connected covariance, $G_{ab}=\langle\sigma_a\sigma_b\rangle$ for a raw moment, and $m_a=\langle\sigma_a\rangle$. Full support makes $C$ positive definite.

## 1. A matrix lower bound from two columns

For $a\ne b$ let $E=(e_a,e_b)$, where $e_a,e_b$ are coordinate vectors. Put
$$
 g=G_{ab},\qquad X=\begin{pmatrix}0&1\\1&0\end{pmatrix},
 \qquad A=I_2+gX .
$$
In the positive semidefinite order,
$$
 \boxed{\quad \partial_{K_{ab}} C^{-1}
 \succeq E(2g A^{-1}-X)E^\top .\quad}                         \tag{1}
$$
This bound is exact for an isolated pair in zero field.

First take zero field, so $C=G$. Define $M_{ij}=-\kappa_4(\sigma_a,\sigma_b,\sigma_i,\sigma_j)/2$ using the fourth joint cumulant. For every real $v$, [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) bounds the covariance of $\sigma_a,\sigma_b$ under a field $uv$ by its value at zero. The second derivative at zero is $-2v^\top Mv$, so $M\succeq0$. Spin flip and $\sigma_a^2=\sigma_b^2=1$ give
$$
 \partial_{K_{ab}} C=CEXE^\top C-2M,\qquad
 ME=gCE,\qquad E^\top M E=gA.
$$
For example, $\kappa_4(\sigma_a,\sigma_b,\sigma_i,\sigma_a)=-2gG_{ia}$. Projecting on these two columns gives
$$
 M\succeq g CEA^{-1}E^\top C .
$$
For $g>0$ minimize $(v-Ez)^\top M(v-Ez)$ over $z\in\mathbb R^2$. At $g=0$ use $M\succeq0$ alone. The inverse differentiation formula now proves (1).

For the fields in the statement add a ghost spin $o$ with bonds $K_{ao}=h_a$ in zero field. The enlarged covariance and the top left block of its inverse are
$$
 \widetilde C=
 \begin{pmatrix}G&m\\m^\top&1\end{pmatrix},
 \qquad (\widetilde C^{-1})_{V,V}=(G-mm^\top)^{-1}=C^{-1}.
$$
Indeed, conditioning on a positive ghost recovers the original law. The old raw pairs are unchanged. Restrict (1) for the enlarged graph to the old coordinates. For a ghost edge the same calculation gives $\partial_{h_a}C^{-1}\succeq 2m_a e_a e_a^\top/(1-m_a^2)$, also obtained by [the field derivative argument](../layer-comparison/response.md).

## 2. Integrated order and Fourier modes

Define the Bethe Hessian at zero magnetization by
$$
 H(K)= I+\sum_{ab}E_{ab}
 \big[\sinh^2 K_{ab}\, I_2-\sinh K_{ab}\cosh K_{ab}\, X\big] E_{ab}^\top .
$$
The matrix
$$
 C(K,h)^{-1}-H(K)-\operatorname{diag}(\sinh^2 h_a)               \tag{2}
$$
is positive semidefinite and nondecreasing in every coupling and field in that order. Indeed the eigenvalues of $2g A^{-1}-X$ on the symmetric and antisymmetric lines are $-(1-g)/(1+g)$ and $(1+g)/(1-g)$. Both are increasing. GKS gives $g\ge\tanh K_{ab}$ by keeping just the edge. At this lower value the two eigenvalues become $-e^{-2K_{ab}}$ and $e^{2K_{ab}}$, the eigenvalues of the derivative of the corresponding block in $H$. Also $m_a\ge\tanh h_a$. Thus all partial derivatives of (2) are positive semidefinite and (2) vanishes at the origin.

For comparison, [Saade, Krzakala and Zdeborová, §2](https://arxiv.org/pdf/1609.08269) give an entrywise correlation bound using the inverse Bethe Hessian in a high-temperature region. Equation (2) compares quadratic forms and requires no invertibility or positivity of $H$. Inverting the order $C^{-1}\succeq H$ to get $C\preceq H^{-1}$ requires $H\succ0$.

On a translation-invariant nearest-neighbour torus with sides at least three and uniform field, let $\lambda(p)>0$ be the eigenvalue of $C$ at frequency $p$, $\chi_h=\lambda(0)$ and $g_i=G_{0,e_i}$. Vary all couplings in direction $i$ together. Each site lies in two such edges. Summing (1) gives
$$
 \partial_{K_i}\lambda(p)^{-1}
 \ge\frac{4g_i-2(1+g_i^2)\cos p_i}{1-g_i^2},\qquad
 \partial_{K_i}\chi_h\le 2\frac{1-g_i}{1+g_i}\chi_h^2 .          \tag{3}
$$
In particular the covariance eigenvalue decreases strictly when $\cos p_i< 2g_i/(1+g_i^2)$. The inverse susceptibility estimate at zero field bounds the directional current disconnection probability of [Currents §4](../fixed-ratios/current.md) by $(1-g_i)/(1+g_i)$. For this last assertion in infinite volume integrate the zero-mode bound for $1/\chi$ first on a compact subcritical coupling interval. The [torus tail bound](../layer-comparison/order.md) gives convergence at the endpoints, bounded convergence applies to the right side, and the subcritical derivatives are continuous.

## 3. Comparison at prescribed magnetization after retuning

Still on the torus, let $h_K(v)$ be the uniform positive field at which the common mean is $v\in(0,1)$. This field exists uniquely by strict positivity of the variance and saturation at large field. Fix one bond $ab$ in direction $i$ and write $m=m(h)$, $g=g_i(h)$, $s=\tanh K_i$. The fixed-level derivative is
$$
 -\partial_{K_i}\frac{h_K(v)}v=\frac{\partial_h g}{m\chi_h},
 \qquad h=h_K(v).
$$
This follows by commuting derivatives of the pressure per site. The right side is nonnegative by GKS.

Delete just this bond by weighting by $(1-s\sigma_a\sigma_b)/(1-sg)$. The pair and the two endpoint means become
$$
 \bar g=\frac{g-s}{1-sg},\qquad
 \bar m_a=\bar m_b=\frac{m(1-s)}{1-sg}.
$$
The GHS inequality in the deleted graph implies $\partial_h\bar g\le\partial_h(\bar m_a\bar m_b)$. Differentiate the two fractions, using $\partial_hm=\chi_h$. This gives
$$
 \frac{\partial_h g}{2m\chi_h}
 \le \left[\frac{1+s}{1-s}-\frac{2sm^2}{1-sg}\right]^{-1}
 \le\frac{e^{-2K_i}}{1-m^2}.
$$
The bracket is positive since $g\le1$ and $2s\le1+s$. Integrate at fixed $v$ along the line segment between two coupling vectors $K,K'$. With $[x]_+=\max(x,0)$ this yields
$$
 \boxed{\quad
 (1-v^2)\left(\frac{h_K(v)}v-\frac{h_{K'}(v)}v\right)
 \le \sum_i [e^{-2K_i}-e^{-2K'_i}]_+ .\quad}                    \tag{4}
$$
Interchanging the endpoints controls the opposite sign. In the limit $v\downarrow0$ on a finite torus this also follows from (3).

For $K=\beta_c(J)J$ and $K'=\beta_c(J')J'$ in three dimensions the same estimate holds for the infinite-volume critical isotherms. At either endpoint the critical mean vanishes at zero field by [Aizenman, Duminil-Copin and Sidoravicius, Corollary 1.4](https://arxiv.org/pdf/1311.1937#page=8). The positive nearest-neighbour interactions are reflection positive across the coordinate planes and their random-walk energy is comparable to $|p|^2$ near zero, giving transience in dimension three. At positive fields uniqueness gives continuity and convergence of the periodic means. The means are strictly increasing since the finite-volume derivative is at least $1-m^2$ by FKG and local conditioning bounds $m$ away from one on bounded field intervals. They tend to one since $m\ge\tanh h$. Bracket each inverse by two fixed fields on either side and pass to the limit in (4). The intervening coupling vectors need no infinite-volume inverse. For a fixed change of shape the right side need not tend to zero as $v$ decreases. Thus (4) controls absolute changes and leaves the logarithmic comparison of the isotherms open.

## 4. Strict second differences at positive field

Consider any transitive finite graph in a uniform field $h>0$. Let $T=\sum_{i\in V}\sigma_i$ and
$$
 r_{ij}=\partial_h G_{ij}=\operatorname{Cov}(\sigma_i\sigma_j,T).
$$
This is $|V|$ times the single-bond derivative of the spatially averaged magnetization. In the zero-field ghost representation the covariance uses $\sigma_o T$ in place of $T$. The squared-distance argument of [Strict comparison §§1–2](strict.md) applies with $s_i=\langle\sigma_i\sigma_o\rangle$ in the enlarged model. Indeed the signed-field inequality there gives
$$
 \operatorname{Cov}(\sigma_o T,W^2)\le
 2\langle \sigma_o W\rangle\langle T W\rangle
$$
for real linear combinations $W$ of the original spins. It suffices to annihilate the first factor. Thus $r_{ij}/(s_i s_j)$ are squared distances, including after changing a single old edge. The $s_i$ remain positive because $h>0$.

For three distinct vertices use $g=G_{xy},\, l=G_{yz},\, k=G_{xz}$ and $q=\langle \sigma_x\sigma_y\sigma_z\sigma_o\rangle/m$ in the enlarged graph. Formula (3) of [Strict comparison](strict.md) holds verbatim, since the changed means follow by the same tilt and the changed responses by differentiating in $h$. Consequently its incident-pair estimate (5) holds with the original row-sum bound $H_0$ replaced by $H_0+h$ for the conditioning estimate. Its proof uses only the distances and $A_3\ge0$.

Here is an explicit second-difference bound valid both for these responses and the zero-field susceptibility responses of that proof. For $0<u\le\min(\tanh K_{xy},1/2)$,
$$
 r_{xz}\le 2(r_{xy}+r_{yz})
 -\frac{u}{1+2u}\big[(1-u)r_{xy}+3r_{yz}\big].                 \tag{5}
$$
In both settings GKS gives $q\ge\max(g,l)$ and $k\ge gl$ by pairing the overlapping spin products. In the susceptibility case sum the four-point lower bounds over the fourth vertex. Put $D=1-ug$. At $t=-u$, expansion of the squared-distance inequality $2A_1+2A_2-A_3\ge0$ gives
$$
 D(1+2u)\big[2(r_{xy}+r_{yz})-r_{xz}\big]
 \ge u F r_{xy}+3uD r_{yz},
 \qquad F=2+2q-2g+k-2l+u(2q-4g+2k-l).
$$
Replace $q,k$ by their lower bounds. As a function of $l$ the resulting expression decreases up to $l=g$ and increases thereafter, since the slopes are $g-2+u(2g-1)$ and $g+u(1+2g)$. Its value at $l=g$, minus $(1-u)D$, is
$$
 (1-g)^2+u(2g^2-2g+1-ug)\ge0.
$$
Here $2g^2-2g+1\ge1/2\ge ug$. This proves (5).

For example, the temperature path of [Strict comparison §4](strict.md) also compares positive-field means uniformly for $0<h\le h_0$ by replacing $H_0$ there by $H_0+h_0$ throughout the constants. The same chain rule applies to the spatially averaged mean with these $r_{ij}$. Taking the thermodynamic limit gives $m_B(\beta_0-\eta/3,h)\ge m_A(\beta_0,h)$ in that interval, including $\beta_0=\beta_*$ by the finite path argument at positive field. Taking $h\downarrow0$ gives the plus-state comparison. The temperature shift uses a strict gap between the transition points and does not put both models at their own transitions.
