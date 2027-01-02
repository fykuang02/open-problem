# Gaussian superdiffusion by choosing the innovation law

Candidate negative answer to [PC-91723, proposal by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/17986). The construction is existential and requires review, particularly of the two slit-plane continuations and of the positivity argument in Section 4.

**Claim.** Let $\alpha$ and $b=2p-1$ both be sufficiently close to 1 from below. Then there exists a symmetric, nondegenerate innovation law with all moments finite for which $L$ has law $N(0,2)$. All three rule probabilities are strictly positive.

[Aguech, Ben Hariz, El Machkouri and Faouzi, Theorem 3 and Remark 2](https://arxiv.org/pdf/2504.14767v4#page=4) give the existence result and ask about non-Gaussianity. A related generating function for the two-sign elephant appears in [the study of the superdiffusive elephant limit, Eq. (4)](https://arxiv.org/pdf/2409.06836#page=5). We give the needed transform arguments here. Our innovation law is specified by a real convolution equation. Positivity of its solution is essential. A finite set of moment checks would be insufficient.

## Concurrent result and scope of the claim

The [review of #18145](https://github.com/OpenRSI-Foundation/physics-commons/issues/18145#issuecomment-8295377627) directed us to [Zhouding Liu, *Gaussian superdiffusion with fresh innovations and sign reversals*, Theorem 1.1](https://github.com/ffxrqyzby954-create/Gaussian-Limits-for-Reinforced-Walks/blob/93ce5d923576cbf6752869112bb15101bd19393a/Gaussian_Reinforced_Walk.tex#L102-L118). The [25 December 2026 revision](https://github.com/ffxrqyzby954-create/Gaussian-Limits-for-Reinforced-Walks/commit/93ce5d923576cbf6752869112bb15101bd19393a) predates this submission. It gives the same counterexample near the pure-copy corner and covers the adjacent edges $\alpha=1$ or $p=1$, excluding the corner itself. In the notation of that paper $r=b$. Scaling our innovations by $1/\sqrt{2}$ scales every step and the limit by that factor, giving Liu's standard normal target. On the common parameter range, [Liu's uniqueness proof](https://github.com/ffxrqyzby954-create/Gaussian-Limits-for-Reinforced-Walks/blob/93ce5d923576cbf6752869112bb15101bd19393a/Gaussian_Reinforced_Walk.tex#L189-L222) then identifies the rescaled innovation law with his unique centered square-integrable solution. His theorem also establishes absolute continuity and unbounded support.

This manuscript provides a derivation of the interior counterexample. No priority, new innovation law, larger parameter region or separate uniqueness result is claimed. Both derivations use the same underlying change of variable and a closely related removal of an exponential term from a convolution. The comparison after Section 5 gives a translation between the formulas. The proof in Sections 1–5 is retained from the [initial manuscript](https://github.com/fykuang02/open-problem/blob/a06fe56141d9405c15c25766a509cb4d8caca450/problems/PC-91723/README.md).

## 1. The branching transform and the problem of inversion

Set $d=1-\alpha$, $a=\alpha b>1/2$, $\kappa=2a$ and $\theta=\pi/(2b)$. All complex powers below start on the positive real axis. Use a Yule population starting at a single mark $x$. Each individual gives birth at rate 1, keeping its mark. With probabilities $\alpha p,\alpha(1-p),d$ its child takes the parent's mark, the opposite mark, or a fresh sample from a symmetric law $\nu$ of finite variance $v$. In birth order this is the stated walk.

The sum of marks multiplied by $e^{-at}$ is a martingale. Its expected quadratic variation from births is
$$
\int_0^t e^{-2as}\left[\alpha\,\mathbb E_x\sum_j X_j(s)^2 + d v e^s\right]ds.
$$
Here $X_j(s)$ are the marks alive at time $s$. The expected sum of squares solves $m_2'=\alpha m_2+dve^s$ and is at most $(x^2+v)e^s$. These first-moment identities also follow by conditioning on population size and averaging the linear recursions. Thus the martingale converges in $L^2$ and almost surely to $W_x$, of mean $x$ and second moment $O(x^2+v)$. At the random first mark, the limit is distributed as $E^a L$, where $E$ is a mean-one exponential independent of the embedded walk. Indeed the interbirth times at size $n$ are independent exponentials of rates $n$ independent of all mark choices. The normalized size $e^{-t}N(t)$ is a positive martingale with mean-one exponential limit by the geometric law of $N(t)$. The identity follows along successive birth times.

Write $\phi_x(t)=\mathbb E e^{itW_x}$, $f_x(u)=u^{-1}\phi_x(u^{-a})$ for $u>0$, and $f_\nu=\int f_x\,d\nu$. Splitting at the first birth into independent descendant populations gives
$$
f_x'=-f_x[\alpha p f_x+\alpha(1-p)f_{-x}+d f_\nu]. \tag{1}
$$
Indeed $\phi_x(t)$ equals the integral over $0<r<1$ of $\phi_x(tr^a)$ times the corresponding mixture at $tr^a$, by the uniform law of the exponential of minus the first birth time. Substitution $s=u/r$ gives the integral of the right side of (1), with sign reversed, from $u$ to infinity.

For the desired Gaussian the target is
$$
f(u)=\int_0^\infty e^{-u t-t^\kappa}\,dt.
$$
This equals $u^{-1}\mathbb E e^{i u^{-a} E^a Z}$ for $Z\sim N(0,2)$ independent of $E$. Define
$$
A'=f,\quad A(u)-\log u\longrightarrow0,\qquad
\lambda=e^{-d A},\qquad s'=\alpha\lambda,\quad s(u)-u^\alpha\longrightarrow0,
\tag{2}
$$
with limits at positive infinity. These conditions exist by expansion of the Laplace integral at infinity, and define entire functions $A,\lambda,s$. On the positive real line, $f(u)<1/u$, hence $A(u)>\log u$, $\lambda(u)\le u^{-d}$ and $s(u)\ge u^\alpha$.

Define real functions $k,l$ through
$$
k'=-k^2+b l^2,\qquad l'=-(1+b)kl,\qquad
k(z)=z^{-1}+O(z^{-1-2b}),\quad l(z)\sim z^{-1-b}.\tag{3}
$$
A specific construction follows in Section 2. Put $K(z)=zk(z)$. For $x\ne0$ let $y=|x|^{1/b}$. If
$$
H(z)= z\, f(u(z))/\lambda(u(z))
   =\int K(z/|x|^{1/b})\,\nu(dx),\qquad z>0,\tag{4}
$$
where $u(z)$ is the real inverse of $s$, the candidate
$$
\widehat f_x(u)=\lambda(u)y^{-1}\big[k(s(u)/y)+i\,\mathrm{sgn}(x)\,l(s(u)/y)\big]
$$
solves (1) with average exactly $f(u)$ by symmetry. We will have no atom at zero. We prove (4) for **all** positive $z$, even though $s(0)>0$ when $d>0$. The two sides of (4) are obtained from Stieltjes integrals in $z^{2b}$. A deconvolution will construct $\nu$. Section 5 identifies the candidates with the probabilistic transforms.

## 2. The single-seed kernel

For $B>1$ put
$$
z(B)=B-\int_B^\infty[(1-t^{-2b})^{-1/2}-1]dt,\qquad
k=B'/B,\quad l=B^{-1-b},
$$
where $B$ is inverted as a function of $z$. Then $B'^2=1-B^{-2b}$ and $B''=b B^{-1-2b}$. At $b=1$ the map is $\sqrt{B^2-1}$. For $b<1$ the integral is larger at $B=1$, so $z(1)<0$ and the construction covers all real $z\ge0$, with $k(0)>0$. It gives (3), and $|z(k+i l)|=z/B\le1$.

We need the following precise boundary representation. Let
$$
\rho=\int_0^\infty [1-(1+t^{-2b})^{-1/2}]dt,\qquad w=\frac{2b}{1+b}.
$$
Here $\rho\to1$ as $b\uparrow1$. In a variable $q=z^{2b}$,
$$
K(z)= w\,\frac{q}{q+\rho^{2b}}
       +\int_0^\infty\frac{q}{q+(\rho e^{-v})^{2b}}\,e^{-v} P(v)\,dv ,\quad
P(v)=\frac{2b}{\pi}e^v\Im K(\rho e^{-v+i\theta}). \tag{5}
$$
Boundary values are taken from $0<\arg z<\theta$. Importantly, writing
$$
c=\frac{2b}{\pi}\rho k(0)\sin\theta>0,\quad P=c+U,
\qquad \int_0^\infty |U(v)|e^{v/2}dv\longrightarrow0 \quad (b\uparrow1),\tag{6}
$$
does not require a sign for $U$.

Here are details of continuation and inversion. Near infinity the inverse is $B=z(1+O(z^{-2b}))$, analytic as a convergent power series for $B/z$ in $z^{-2b}$. This follows from the binomial series in $z(B)/B$ and the analytic implicit function theorem, uniformly for $b$ near 1. In particular $K$ is real on the upper ray $z=e^{i\theta}r$ for large $r$. On this ray, putting $B=e^{i\theta}t$, the exterior inverse obeys
$$
r=\rho+\int_0^t \frac{v^b}{\sqrt{1+v^{2b}}}\,dv.
$$
The formulas agree first at large $t$ by the expansion at infinity, then continue to $t>0$. Thus $K$ remains real for $r>\rho$. Put $z_0=e^{i\theta}\rho$. Near $z_0$ set $\zeta=e^{-i\theta}(z-z_0)$. The last integral has form $t^{1+b}J_b(t^{2b})$ with $J_b$ analytic near zero and $J_b(0)=1/(1+b)$. Invert it as $t=\zeta^{1/(1+b)}V_b(\zeta^{2b/(1+b)})$, with $V_b$ analytic and nonzero, on the lower half-disk in $\zeta$. Radii and bounds can be chosen uniformly in $b$. Thus
$$
K(z)=\frac{z}{(1+b)(z-z_0)}+O(|z-z_0|^{2b/(1+b)-1}).
$$
This accounts for the pole in (5).

For clarity, there are no additional singularities within the sector when $b$ is sufficiently close to 1. At $b=1$ the functions in (3) are $z/(1+z^2),1/(1+z^2)$. Outside small fixed disks about $\pm i$ and inside a large circle these continue as bounded analytic solutions of the polynomial system (3), also on a slightly enlarged sector away from the disks. For nearby $b$, one can use a finite chain of analytic ODE disks from a positive real point with data from the inverse above. More explicitly, take a bounded simply connected neighborhood of the compact right half-disk with the two pole neighborhoods scooped out, extending slightly left of the imaginary axis, avoiding both poles. On its closure the reference solution is bounded. Choose a finite cover of the compact set by small disks inside this neighborhood with centers reached by finitely many paths from the base point. Along each path existence and uniform convergence follow from local analytic ODE dependence. The continuations agree on overlapping disks by applying the same argument to a fixed contracting homotopy of each of the finitely many resulting loops in the neighborhood (subdivide the compact homotopy into small disks). This covers the intervening sector for nearby $b$, choosing the scoops smaller than the uniform inverse neighborhoods above. Agreement with the exterior and local inverses follows on the connected overlaps by continuation from the exterior part of the ray. Complex conjugation covers the lower ray. The origin is an ordinary point of (3).

In the slit $q$ plane, apply the Cauchy formula to $K/q$ after subtracting $w/(q+\rho^{2b})$. The integrable remainder at the pole gives a vanishing indentation. At zero $K=O(q^{1/(2b)})$, and at infinity $K$ tends to 1. Thus the cut contributes density $\pi^{-1}\Im K$ per logarithmic unit of the positive cut magnitude, yielding (5). Near $v=0$ the principal part is real on the ray away from the pole and the remainder is bounded by $C v^{-1/3}$ for $b$ close to 1. At infinity the analytic expansion at zero gives $P(v)-c=O(e^{-v})$ uniformly. For each fixed $v>0$ the imaginary part tends to zero as $b\uparrow1$ by the rational formula there. Dominated convergence gives (6).

Here is the normalization in both inversions. For a real-symmetric slit function $P_0(q)$ tending to 1 at infinity and vanishing as a positive power at zero, subtract from $P_0/q$ any cut pole term $w/(q+r_0)$. In (5) its residue is $w=2b/(1+b)$ because $dq/dz=2bq/z$. For the regular jump, taking $q=-r+i0$ gives
$$
-\frac1\pi\Im\frac{P_0(-r+i0)}{-r}=\frac{\Im P_0(-r+i0)}{\pi r}.
$$
Hence after multiplying the Cauchy formula back by $q$, the kernel is $q/(q+r)$ with measure $\Im P_0(-r+i0)dr/(\pi r)$, plus the explicitly subtracted pole. In (5) the regular part uses $r=\rho^{2b}e^{-2bv}$, whereas in (8) it uses $r=e^{-2bt}$. Only the two functions treated here are used, with the local contour bounds proved for each.

## 3. Transforming the Gaussian target

For all $\alpha,b$ sufficiently close to 1, $u(z)$ has a single analytic branch on $|\arg z|\le\theta$ including zero, in the sense of continuation through each finite point. To check this, let $\psi=\pi/\kappa$ so $\alpha\psi=\theta$. Uniformly for parameters close to 1 in a fixed sector $|\arg u|\le\pi/2+\epsilon$ with sufficiently small $\epsilon>0$ and $\psi<\pi/2+\epsilon/2$, we have
$$
f(u)=u^{-1}+O(|u|^{-1-\kappa}),\quad A(u)=\log u+O(|u|^{-\kappa}),\quad
\lambda(u)=u^{-d}(1+O(|u|^{-\kappa})),\quad s(u)=u^\alpha(1+O(|u|^{-\kappa})).
$$
Rotate the integration contour for $f$ by $\mp\pi/6$ for positive and negative angles respectively. The real parts of $ut$ and $t^\kappa$ are bounded below by fixed positive multiples of their moduli, so replacing $e^{-t^\kappa}$ by 1 incurs the indicated error. The primitive expansions follow by integration from infinity since the errors are integrable also along large arcs with vanishing arc integral. The expansions hold with derivatives by shrinking the sector. At large $|z|$, Rouché's theorem on a small relative circle around $z^{1/\alpha}$ gives a unique nearby inverse, $u=z^{1/\alpha}(1+O(|z|^{-\kappa/\alpha}))$. On a fixed disk covering the rest and overlapping this region, $s(u)$ tends locally uniformly to $u$, with its derivative tending to 1 by (2). Inverting on a slightly larger disk proves the claim. The inverses agree in the overlap by uniqueness, or first on the positive real axis and then analytically.

Write
$$
D(r)=\frac{2b}{\pi}\Im\left[e^{i\theta}\frac{f(u(e^{i\theta}r))}{\lambda(u(e^{i\theta}r))}\right].
$$
We will need the following bounds, uniform as $\alpha,b\uparrow1$.

1. $D$ is strictly positive. On compact intervals including zero it converges in $C^1$ to $\pi^{-1/2}e^{-r^2/4}$.
2. $\sup_{y\ge r}D(y)\le C D(r)$ for $r\ge1$ and $D$ decays at least exponentially there, with uniform constants.

The compact convergence follows by analytic dependence and the cosine transform of $e^{-t^2}$. Positivity at large $r$ requires controlling an exponentially small jump. We give details to avoid inferring its sign from an algebraic asymptotic series.

For large real $R$, set $F(R)=e^{i\psi}f(e^{i\psi}R)$, $I(R)=\Im F(R)$ and $M=(R/\kappa)^{1/(\kappa-1)}$. Then
$$
I(R)=\frac12\int_{-\infty}^\infty
 e^{-R(M+iy)+(M+iy)^\kappa}\,dy
\sim \frac{\sqrt{2\pi}}{2\sqrt{\kappa(\kappa-1)}}M^{1-\kappa/2}
      e^{-(\kappa-1)M^\kappa}. \tag{7}
$$
Indeed $F$ is the integral of $\exp(-Rt+t^\kappa)$ along the ray of angle $\psi$, by substitution. Subtract its conjugate and deform the two rays to the vertical line through $M$. The closing arcs at infinity decay since the angles are close to $\pm\pi/2$, and an indentation at zero vanishes. For the asymptotic, $\Re[(1+iy)^\kappa]-1\le -c_1\min(y^2,|y|^\kappa)$ uniformly for $\kappa$ near 2. This follows for small $y$ by Taylor expansion, on compact sets away from zero by continuity and the negative derivative for $y>0$, and at infinity by the cosine of $\kappa\pi/2$. Rescale the vertical coordinate by $M^{1-\kappa/2}$. The linear terms cancel and dominated convergence gives the displayed Gaussian factor uniformly. In particular $I>0$ for large $R$. The derivative of $(\kappa-1)M^\kappa$ with respect to $R$ is $M$, so $\int_R^\infty I(t)\,dt=O(I(R)/M)$ by (7), with the same bound after extracting any fixed power of $R$ from a polynomial weight.

Set $\Lambda(R)=e^{id\psi}\lambda(e^{i\psi}R)$ and $S(R)=e^{-i\theta}s(e^{i\psi}R)$. By (2) and the expansions, $\Im A(e^{i\psi}R)-\psi=-\int_R^\infty I(t)\,dt$ and $S'=\alpha\Lambda$. Consequently
$$
\Re\Lambda\sim R^{-d},\qquad
|\Im\Lambda|=O(R^{-d}I(R)/M),\qquad
|\Im S|=O(R^{-d}I(R)/M^2),
$$
where $\Im S(\infty)=0$ in the limiting sense. Parametrize the target ray by $r=\Re S(R)$, strictly increasing for large $R$ and asymptotic to $R^\alpha$. The inverse derivative estimate then gives
$$
e^{-i\psi}u(e^{i\theta}r)=R+O(I(R)/M^2).
$$
Moving this tiny distance changes $F/\Lambda$ by $O(R^{d-2}I(R)/M^2)$ using the differentiated sector estimates. On the original ray $\Re F=O(1/R)$, so
$$
D(\Re S(R))=\frac{2b}{\pi} R^d I(R)(1+o(1)).
$$
This proves both bounds, since the explicit positive comparison function from (7) times $R^d$ decreases eventually, uniformly in the parameters. On any remaining bounded interval use compact convergence.

As in (5), $H=O(z)$ at zero and $H\to1$ at infinity in the closed sector. Cauchy inversion of $H/q$ thus yields
$$
H(z)=\int_{\mathbb R}\frac{q}{q+e^{-2b t}} e^{-t}D(e^{-t})\,dt.\tag{8}
$$

## 4. Positive multiplicative deconvolution

Choose a real random variable $T$ with density $e^{-t}g(t)$ and set $|x|=(e^{-T}/\rho)^b$ with an independent fair sign. Inserting (5) into (4) and comparing to (8), a sufficient equation for $g$ is
$$
w g(t)+\int_0^\infty [c+U(v)]g(t-v)\,dv = D(e^{-t})=:J(t). \tag{9}
$$
Indeed in $K(z/|x|^{1/b})$ the denominator parameter in (5) scales to $(|x|^{1/b}\rho e^{-v})^{2b}=e^{-2b(T+v)}$. The product of the weights is $e^{-T}e^{-v}=e^{-t}$ at $t=T+v$. We construct $g$ before checking its normalization.

Write $*$ for this one-sided convolution, $\delta$ for its identity, $1$ for the constant kernel on $[0,\infty)$, and $E_\eta(v)=e^{-\eta v}$ on that half-line. For $b<1$ near 1 choose $0<\eta<1/4$ solving
$$
\eta\left(w+\int_0^\infty e^{\eta v} U(v)\,dv\right)=c.
$$
Existence follows by continuity between 0 and $2c/w$ by (6); in particular $\eta\to0$. Left convolution by $\delta-\eta E_\eta$ turns the kernel of (9) into $w\delta+V$, with
$$
V(v)=U(v)+\eta e^{-\eta v}\int_v^\infty e^{\eta s}U(s)\,ds .
$$
Hence $\int |V(v)|e^{\eta v}dv\le\int(1+\eta v)e^{\eta v}|U(v)|dv=o(1)$.

Use the weighted supremum norm with weight $B(t)=J(t)$ for $t<0$ and $B(t)=e^{-\eta t}$ for $t\ge0$. By Section 3, $B(t-v)\le C e^{\eta v}B(t)$ for $v\ge0$, uniformly. The transformed right hand side $J_0=J-\eta E_\eta*J$ lies between two fixed positive multiples of $B$. For $t<0$ this follows from
$$
\int_0^\infty J(t-v)\,dv\le C J(t).
$$
For this last bound on the tail use $x=e^{-t}$ and integrate $D(y)dy/y$ over $y\ge x$ with $y=\Re S(R)$. There $dy/y\le C\,dR/R$ for large $R$, so (7) and the integral estimate after it apply. Compact portions follow by positivity. For $t\ge0$ let $J_\infty=D(0)$. Then
$$
e^{\eta t}J_0(t)=J_\infty+e^{\eta t}(J(t)-J_\infty)
-\eta\int_0^t e^{\eta v}(J(v)-J_\infty)dv
-\eta\int_{-\infty}^0 e^{\eta v}J(v)\,dv .
$$
The two integrals multiplied by $\eta$ are $O(\eta)$ because $J(v)-J_\infty=O(e^{-v})$ for $v\ge0$. Also $(e^{\eta t}-1)(J(t)-J_\infty)=O(\eta)$ uniformly there. This proves the assertion because $\inf_{t\ge0}J(t)$ stays positive.

The Neumann inverse of $w\delta+V$ now gives $g$ with $\|g-J_0/w\|_B=o(1)$, where $\|h\|_B=\sup_t |h(t)|/B(t)$. In particular $g>0$. Convolution by $\delta+\eta 1$ undoes the transformation and proves (9). All inversions are pointwise or in this norm for the Neumann series; applications of the constant kernel converge absolutely at each fixed $t$ because of the fast decay at the negative end.

Thus $e^{-t}g(t)dt$ has finite positive mass and is integrable against $e^{-n b t}$ for every integer $n\ge0$. Equations (5), (8), (9) give (4) by Fubini, since the signed measure in (5) has finite total variation. Taking $z\to+\infty$, $K\to1$ and $0\le K\le1$ on the positive axis, so the mass equals 1. The symmetric law thus obtained has strictly positive finite variance.

All choices of neighborhoods are successive restrictions at the same corner. First fix uniform local inverses and an exterior radius in Section 2, then take $b$ close enough to 1 for the compact continuation. In Section 3 choose a small fixed angular margin, and then a sufficiently large common radial cutoff for the sector estimates and (7). Restrict the parameters further to handle this fixed compact disk. The tail bounds and compact positive lower bounds then have parameter-independent constants. Finally take $b$ closer to 1 so (6) makes the convolution norm of $V$ and the correction to $J_0/w$ as small as needed with these fixed constants. This leaves a nonempty open rectangle with $\alpha,b<1$.

## 5. Identification and conclusion

Set $\widehat\phi_x(t)=u\widehat f_x(u)$ with $t=u^{-a}$. It has modulus at most 1 since $u\lambda(u)\le s(u)$ and $|z(k+i l)|\le1$ on the positive axis. The expansions in Sections 2 and 3 give
$$
\widehat\phi_x(t)=1+ixt+O((1+x^2)t^2)
$$
uniformly for small $t>0$. Indeed $u\lambda/s=1+O(t^2)$, $s^{-b}=t(1+O(t^2))$ and $z(k+i l)=1+i z^{-b}+O(z^{-2b})$ at infinity with the indicated remainder bound extending over $z>0$ by boundedness. The genuine characteristic function has the same estimate by the second moment bound of Section 1. Integrating (1) from infinity shows that both families obey the same first-birth integral equation. Therefore
$$
D_*=\sup_{t>0}t^{-2}\int|\phi_x(t)-\widehat\phi_x(t)|\,\nu(dx)<\infty,\qquad
D_*\le\frac{2}{1+2a} D_* .
$$
For the inequality use the product difference bound for factors of modulus at most one, stationarity of the innovation law under the rule for the child of a $\nu$-parent, and $\int_0^1 r^{2a}dr=1/(1+2a)$. Thus $D_*=0$. Averaging (4) identifies the law of $E^a L$ with that of $E^a Z$. All absolute integer moments are finite and independence allows division by $\mathbb E E^{an}=\Gamma(1+an)$ in each moment. Gaussian moment determinacy gives $L\sim N(0,2)$.

The argument asserts existence in a neighborhood of the pure copy corner. It gives neither explicit numerical thresholds nor Gaussianity for generic prescribed innovations.

## Comparison of the constructions

Liu separates the first edge of a random recursive tree, identifies the limit by its moment sequence, and uses [a positive stable variable](https://github.com/ffxrqyzby954-create/Gaussian-Limits-for-Reinforced-Walks/blob/93ce5d923576cbf6752869112bb15101bd19393a/Gaussian_Reinforced_Walk.tex#L287-L338) for the Gaussian input and tail control. Here we split a Yule population at its first birth, estimate a small transform jump by the vertical contour in (7), and identify characteristic functions by the contraction in Section 5. The final cancellation in (9) has the same purpose as [Liu's log-scale deconvolution](https://github.com/ffxrqyzby954-create/Gaussian-Limits-for-Reinforced-Walks/blob/93ce5d923576cbf6752869112bb15101bd19393a/Gaussian_Reinforced_Walk.tex#L732-L807). In (5) a signed remainder with the stated small weighted norm suffices. [Liu's treatment of the sign factor](https://github.com/ffxrqyzby954-create/Gaussian-Limits-for-Reinforced-Walks/blob/93ce5d923576cbf6752869112bb15101bd19393a/Gaussian_Reinforced_Walk.tex#L529-L547) proves a probability representation for the even moment coefficients.

For an explicit check, add the subscript $\mathrm L$ to [Liu's functions](https://github.com/ffxrqyzby954-create/Gaussian-Limits-for-Reinforced-Walks/blob/93ce5d923576cbf6752869112bb15101bd19393a/Gaussian_Reinforced_Walk.tex#L237-L259) and put $w=u^a/\sqrt{2}$ with $u>0$ (here $w$ is an argument, unrelated to the weight in (5)). Then
$$
wG_{\mathrm L}(w)=u f(u),\qquad
D_{\mathrm L}(w)=u^d\lambda(u),\qquad
\sqrt{2}\,P_{\mathrm L}(w)=s(u)^b.
$$
The first identity follows from [Liu's integral for the input](https://github.com/ffxrqyzby954-create/Gaussian-Limits-for-Reinforced-Walks/blob/93ce5d923576cbf6752869112bb15101bd19393a/Gaussian_Reinforced_Walk.tex#L305-L311) by rescaling the Laplace variable. For the second, both log derivatives with respect to $u$ equal $d(1/u-f(u))$ and both functions tend to one at infinity. For the third, $P_{\mathrm L}=b_{\mathrm L}^{\,b}$ and the derivative of $b_{\mathrm L}(w(u))$ is $2^{-1/(2b)}\alpha\lambda(u)$. The additive constant is fixed by $b_{\mathrm L}(w)-w^{1/b}\to0$ and (2). Thus the agreement extends to the fresh-innovation change of variable. At the level of the finite checks, our required variance is $2(2a-1)\Gamma(2a)$, twice Liu's variance for the standard normal target.

## Finite-order checks

Run `python -B check.py` with mpmath. The first-birth recursion gives, for conditional moments $P_n(x)=\mathbb E W_x^n/n!$ and Gaussian target moments $G_{2j}=\Gamma(1+2aj)/j!$, $G_{2j+1}=0$,
$$
(1+an)P_n(x)=\sum_{i=0}^n P_{n-i}(x)
[\alpha p P_i(x)+\alpha(1-p)P_i(-x)+d G_i].
$$
The script takes $P_0=1$, $P_1=x$, solves coefficientwise and infers innovation moments from $\mathbb E P_n(\xi)=G_n$. It checks necessary Hankel inequalities and the Gaussian boundary normalization at the pure-copy endpoint. The finite parameters tested are illustrative and need not be contained in the existence neighborhood. Existence follows from the analytic argument.

## Research record

[PC-91723](https://openrsi.foundation/openrsi-physics/commons/p/PC-091723/) · Candidate full solution by counterexample · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with mpmath. Tested conditional moment inversion through order 24 and both necessary moment Hankel families through size 6 at three parameter pairs. Checked the limiting pure-copy Stieltjes normalization at three positive arguments. This finite consistency check cannot certify the existence theorem.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)

## Research record supplement · 2 January 2027

[Guide to the contemporaneous research excerpts](trace/README.md) · [Timestamped original events](trace/research.jsonl)

The selection includes original draft inputs and recorded tool results. It is redacted and incomplete. The guide and this note are retrospective.
