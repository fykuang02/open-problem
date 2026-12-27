# The second-virial entropy of hard spheres up to a linear scaled density

Feng-Yuan Kuang · Huazhong University of Science and Technology · [PC-11306](https://openrsi.foundation/openrsi-physics/commons/p/PC-011306/) · Partial result

## Claim and inputs

Take the thermodynamic limit first. Write $\Phi=2^d\phi$ and

$$
 a=\tfrac12\log(e/2)=0.1534264097\ldots .
$$

I obtain, for every fixed $0<c<a$, some $\kappa_c>0$ and sufficiently large $d$,

$$
 s_{\rm ex}(\Phi)=-\frac{\Phi}{2}+O_c\!\left(\Phi\,e^{-\kappa_c d}\right),
 \qquad 0<\Phi\le cd.                                             \tag{1}
$$

This is the unconstrained canonical gas. The proof also puts this density range inside the analytic branch reached below the spectral activity threshold. It does not reach a general freezing density or a crystal-suppressed branch on the $d\log d$ scale.

[Charbonneau, Morse, Perkins and Zamponi](https://arxiv.org/pdf/2109.03063) formulate the second-virial prediction. [Jenssen, Joos and Perkins](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hard-sphere-model-and-sphere-packings-in-high-dimensions/230F9C40FC941DA38505046530C2F2A1) provide a canonical entropy lower bound. The main input used here is the spectral analysis of [Göbel et al.](https://arxiv.org/pdf/2606.28009), especially Theorems 1.1 and 1.12, Proposition 1.2 and Section 7. Their Corollary 1.10 gives canonical analyticity for fixed $c<\log(2/\sqrt 3)=0.143841\ldots$. I use the uniform spectral gap under spatially varying reductions of the activity to estimate the probability of a cavity, then bound the opposite error by a two-insertion estimate.

Rescale lengths so that the ball $B$ of **exclusion** radius $R$ has volume 1. The physical sphere radius is $R/2$, the intensity is $\rho=\Phi$, and activity $z$ is in inverse exclusion-volume units. The ideal-gas subtraction makes this change of units harmless. Fix $c<b<a$. With $z_*$ the spectral threshold in the same units, the cited proposition gives $\log z_*=(a+o(1))d$. For $0<z\le e^{bd}$ put

$$
 \gamma=1-z/z_*=1-O_b(e^{-\kappa d})
$$

with a positive exponent which may be decreased below. All local observables are in the unique stationary grand canonical gas at $z$ unless another law is specified.

## 1. A void bound for arbitrary thinning weights

For every activity field between zero and $z$ the cited spectral bound gives, in finite volume, for real bounded compactly supported $f$,

$$
 \operatorname{Var}\sum_{x\in X} f(x)
 \le\gamma^{-1}\mathbb E\sum_{x\in X} f(x)^2 .                    \tag{2}
$$

Indeed the quadratic form in Theorem 1.12, Eq. (9), on multiplying its test function by the square root of the activity, is bounded below by $-z/z_*$ times the original squared norm by Eq. (2) of that paper. The unit death rate makes the Dirichlet form of the linear statistic exactly the right-hand expectation before the factor $\gamma^{-1}$. Take the bulk limit in free boxes. In this use every inhomogeneous law is just a bounded local reweighting of the homogeneous one, with positive normalizing denominator. Local counts are bounded at fixed $d$ by packing, ball boundaries have zero expected count, and the cited uniqueness and spatial mixing identify the translation-invariant limit and its intensity with the bulk density of Section 7. Thus only finite-volume inequalities and local convergence are needed.

For $0\le w\le1$ of bounded support put $F(s)=\mathbb E\prod_{x\in X}(1-sw(x))$ and $v=-\log F$. Subscript $s$ in this paragraph indicates the law tilted by the product. For $0\le s<1$, let $f=w/(1-sw)$. Direct differentiation gives

$$
 v'=\mathbb E_s\sum f,\qquad
 v''=\mathbb E_s\sum f^2-\operatorname{Var}_s\sum f
 \ge -(\gamma^{-1}-1)\frac{v'}{1-s}.
$$

Here $f^2\le f/(1-s)$ and the tilt only lowers activities. Consequently $v'(s)\ge v'(0)(1-s)^{1/\gamma-1}$. Integrating and passing to the endpoint gives

$$
 \mathbb E\prod_{x\in X}(1-w(x))
 \le \exp\left(-\gamma\rho\int w\right).                          \tag{3}
$$

For the exclusion ball, the insertion identity $\rho=z\Pr(X\cap B=\varnothing)$ follows by marking a center in the grand canonical series, or the GNZ formula. Thus, for $g=\log(z/\rho)$,

$$
 g\ge\gamma\rho,\qquad \rho\le\max(1,bd/\gamma).                  \tag{4}
$$

The second assertion follows by distinguishing $\rho<1$ and $\rho\ge1$.

## 2. Reversing the estimate

Let $K=|X\cap B|$, $Z(t)=\mathbb E t^K$ for $0\le t\le1$. From now on subscript $t$ denotes the law tilted by $t^K$, so the activity in $B$ is $tz$. Write $\mu(t)=\mathbb E_t K$ and $I_x=\mathbf 1\{X\cap B_x=\varnothing\}$ for $B_x=x+B$. Set

$$
 A=tz\int_B I_x\,dx,\qquad
 T(t)=(tz)^2\int_{B^2}\mathbf 1_{\{|x-y|<R\}}\,\mathbb E_t[I_x I_y]\,dx\,dy .
$$

$A$ is the available birth rate in the ball. By one and two marked insertions,

$$
 \mathbb E_t A=\mu,\qquad \mathbb E_t KA=\mathbb E_t K(K-1),\qquad
 \mathbb E_t A^2=\mathbb E_t K(K-1)+T .
$$

In the last equality the only extra pairs are two separately allowed insertions that conflict with each other. Therefore $\operatorname{Cov}_t(K,K-A)=\mu$ and $\mathbb E_t(K-A)^2=\mu+T$. Cauchy–Schwarz gives $\operatorname{Var}_t K\ge\mu^2/(\mu+T)\ge\mu-T$. In particular

$$
 \frac{d}{dt}\frac{\mu(t)}t=\frac{\operatorname{Var}_t K-\mu(t)}{t^2}
      \ge-\frac{T(t)}{t^2},\qquad
 g=-\log Z(0)=\int_0^1\frac{\mu(t)}t\,dt.                         \tag{5}
$$

The direction matters. An upper bound on $T/t^2$ controls how much $\mu(t)/t$ can grow as we reduce the activity from its original value.

## 3. Two insertions in a partially depleted ball

Temporarily assume $g\le\rho+1$. I show that for a fixed positive $\eta$ and all sufficiently large $d$,

$$
 T(t)/t^2\le \rho^2 e^{-\eta d},\qquad 0<t\le1.                    \tag{6}
$$

The volume of pairs in $B^2$ for which **any** of $|x|,|y|,|x-y|$ is below $R/2$ is at most $3\cdot2^{-d}$. Even bounding the two indicators by 1 gives a contribution relative to $\rho^2$ at most $3\exp(2\rho+2-d\log 2)$, since $z=\rho e^g$. This is exponentially small by (4) and $2a<\log 2$.

For the remaining pairs, set $U=B_x\cup B_y$. Two exclusion balls at separation $uR$ for $0\le u\le2$ have intersection volume at most $(1-u^2/4)^{d/2}$ by enclosure in a ball about their midpoint. Apply (3) with weight 1 on $U$ and $1-t$ on $B\setminus U$, zero elsewhere. The integral of the weight is at least $3-t-\epsilon_d$ with $\epsilon_d=3(15/16)^{d/2}$ by subtracting three pairwise overlaps. Hence

$$
 \mathbb E_t[I_x I_y]=\frac{\mathbb E[t^K I_x I_y]}{Z(t)}
 \le \exp\{-\gamma\rho(3-t-\epsilon_d)+\min(g,-\rho\log t)\}.       \tag{7}
$$

The two denominators used here are $Z(t)\ge Z(0)=e^{-g}$ and Jensen's $Z(t)\ge t^\rho$.

Multiplying (7) by $z^2/\rho^2$ bounds the integrand relative to $\rho^2$ in (6) by $\exp(3+C_d\rho)$ with

$$
 C_d=\max\{0,\ 3-\gamma(5/2-\epsilon_d),\
 2+\log 2-\gamma(5/2-\epsilon_d),\ 2-\gamma(2-\epsilon_d)\}
 =1/2+o(1).
$$

Indeed use $g$ in the minimum for $t\le1/2$. For $t\ge1/2$ use $-\rho\log t$, whose combination with the linear term is convex, so both endpoints suffice. Using only the empty-ball denominator all the way to $t=1$ would lose too much.

It remains to include the conflict indicator. Its integral over $B^2$ is at most

$$
 (0.9)^d+(1-0.9^2/4)^{d/2}\le 2e^{-q d},\qquad
 q=\min\{-\log(0.9),-\tfrac12\log(1-0.9^2/4)\}.
$$

This follows by splitting at $|x|=0.9R$ then using the midpoint bound for $B\cap B_x$. Since $q-a/2>0.028$, (4) proves (6). For example $\eta=0.01$ works eventually at each fixed $b<a$.

## 4. Continuation in activity and the canonical entropy

Integrate (5) from $t$ to 1. Since $\mu(1)=\rho$,

$$
 \mu(t)/t\le\rho+(1-t)\rho^2e^{-\eta d},
 \qquad g\le\rho+\tfrac12\rho^2e^{-\eta d}.
$$

This strictly improves the temporary assumption for large $d$, uniformly by (4). The density is continuous on the whole activity interval by the cited theorem and Section 7. For small $z$ one has $\rho\le z$ and $\rho/z=\Pr(K=0)\ge1-\rho$, so $g\to0$. A first point $g-\rho=1$ is therefore impossible. Combining with (4) gives uniformly

$$
 \log(z/\rho)=\rho\,[1+O_b(e^{-\kappa_b d})],\qquad 0<z\le e^{bd},       \tag{8}
$$

absorbing polynomial factors by reducing the positive exponent. At $z=e^{bd}$ the density is $bd-\log(bd)+o(1)$ by (8) and $\log z=\log\rho+g$. In particular it exceeds $cd$ eventually. The strictly increasing density below $z_*$ thus reaches every target in (1).

For clarity, let $p(z)$ denote the pressure in the chosen units and $\psi(\rho)$ the thermodynamic limit of the canonical log partition function per volume, including the factorial. By [Göbel et al., Proposition 7.1](https://arxiv.org/pdf/2606.28009), $\psi(\rho)=p(z)-\rho\log z$ at $\rho=zp'(z)$. Thus $\psi'(\rho)=-\log z(\rho)$, also by the supporting-line formula when using a continuous inverse. The ideal gas term is $\rho(1-\log\rho)$. Both terms vanish at zero, and hard spheres have only configurational exclusion. Consequently

$$
 s_{\rm ex}(\Phi)=-\frac{1}{\Phi}\int_0^\Phi\log\frac{z(u)}{u}\,du .
$$

Equation (8) yields (1) with a two-sided error. This argument only takes $d$ large after working with infinite-volume quantities at a fixed $d$. It uses neither a truncation of the virial series at these densities nor the existence of a metastable disordered state.

## Checks and boundaries of the claim

The [program](check.py) and [output](check_output.txt) test the insertion identities exactly in a discrete hard-core analogue where coincident insertions also conflict. They check both exponential margins and illustrate the estimates conditional on a supplied gap value. These calculations do not estimate the actual spectral gap. The continuum gap input is the cited theorem. In particular (1) addresses the liquid entropy on a linear interval, not the full conjecture about a possible $d\log d$ regime or the glass theory of [Parisi and Zamponi](https://arxiv.org/abs/0802.2180).
