# When a contact current changes the nucleation exponent at a partially wetted wall

[Langford and Omar](https://arxiv.org/pdf/2407.06462) distinguish mechanical, capillary and Ostwald tensions in active nucleation. [Zhao et al.](https://arxiv.org/abs/2405.20651) address currents in the contact-angle balance, and [Das and Chelakkot](https://arxiv.org/abs/2503.15476) vary wall reorientation. Here the question is how a **localized, conserved transport mechanism** at the rim would affect the weak-noise barrier if the cap angle were already known. I obtain an angular relevance threshold and an exactly solvable case in a diffusion-limited closure. A nonzero circulation by itself is insufficient.

## Model and result

Consider a three-dimensional dilute phase above a flat wall with a spherical dense cap of curvature radius $R$ and fixed contact angle $0<\theta<\pi$ measured in the dense phase. The cap has excess mass
$$
 M=\tfrac{4\pi}3 f\Delta\rho R^3,\qquad
 f=(2-3\cos\theta+\cos^3\theta)/4 ,
$$
where $\Delta\rho>0$ is the density contrast. Work at a specified **far-field** supersaturation $\delta>0$, in units with unit gas mobility. The deterministic gas current is minus the gradient of a diffusion potential. Its boundary values are $\delta$ at infinity and $g/R$ on the cap, with the same $g>0$ as for a bulk droplet. This assumption concerns the diffusion boundary value, without identifying $g$ with mechanical tension. Assume rapid relaxation to cap shape, quasistatic gas transport, no loss through the solid and no exchange at the base. The domain is effectively infinite on the scale of the critical cap.

In addition, prescribe an active sheet current on the exposed wall, radially outward with magnitude $j(s)$, $s=\rho-R\sin\theta$ the wall distance from the rim and $\rho$ cylindrical radius. Use a fixed smooth profile supported in $0<s_0\le s\le s_1<\infty$ in physical units. It adds to the current, so that its **surface divergence must be balanced by the gas**. For example this can represent a thin transport layer extracting particles just outside the cap and releasing them farther away. It transports zero net mass out of the system. We assume persistent projected transport as the cap gets large and a fixed angle over that range. These are additional testable inputs, not general consequences of activity. They can fail if shape modes relax slowly or the wall currents close locally.

Let
$$
 \lambda=\frac{\pi}{2(\pi-\theta)}.
$$
For the projected white current noise below and a nonnegative nonzero $j$, the wall-to-bulk action barrier ratio as $\delta\downarrow0$ behaves as follows.

* For $\theta>\pi/2$ the ratio tends to $f$.
* At $\theta=\pi/2$ it tends to $\tfrac12(1+\int j\,ds/g)^3$, which may exceed one.
* For $\theta<\pi/2$ the ratio grows as a positive constant times $\delta^{-3(1/\lambda-1)}$. The critical wall radius scales as $\delta^{-1/\lambda}$ instead of $\delta^{-1}$.

These are barriers along the wall and bulk channels separately. A sample with both channels available need not use the wall. The result is a conditional mechanism, not evidence that any given active Brownian wall realizes the prescribed current.

## Projection onto cap mass

Let $h$ solve the exterior Laplace problem, one on the cap, zero at infinity and reflecting on the exposed wall. The solution can equivalently be constructed by even reflection and the exterior potential of the cap and its mirror. By scaling,
$$
 \int_{\rm gas}|\nabla h|^2\,d^3x=C_\theta R.
$$
Write $J$ for the gas current and $\nu$ for the outward normal of the gas domain. On the exposed plane $J\cdot\nu=\nabla_{\parallel}\cdot\mathbf j$ supplies the sheet. Integrating $\nabla h\cdot J$ and integrating the plane term by parts gives the cap uptake as
$$
 \dot M=\int_{\rm gas}\nabla h\cdot J+
            \int_{\rm wall}\nabla_{\parallel}h\cdot\mathbf j .
$$
The first term for $J=-\nabla\mu$ depends only on the potential boundary values by integration against the harmonic $h$. Thus the drift is
$$
 b=C_\theta R(\delta-g/R)+
  2\pi\int(R\sin\theta+s)\partial_\rho h\,j(s)\,ds . \tag{1}
$$
In particular, a divergence-free localized total current tangential to all boundaries gives zero projected contribution. One must measure the constitutive excess and accompanying exchange, not simply the speed of a circulating flow.

Use additive conserved gas-current noise of covariance $2\epsilon$ times the identity per unit space and time, with gas potential enforcing quasistatic current conservation. The projected mass diffusion coefficient divided by $\epsilon$ is $D=C_\theta R$ by the same projection. Independent tangential sheet-current white noise with bounded variance density $2\epsilon d(s)$ on this strip adds $2\pi\int (R\sin\theta+s)d(s)(\partial_\rho h)^2ds$ to $D$. These are model assumptions on coarse-grained noises, defined by projecting against the displayed square-integrable weights at fixed $R$. No microscopic fluctuation-dissipation identity is assumed. Use the leading weak-noise action, taking the small-noise limit first.

## Edge calculation

The mixed wedge exponent is familiar from [diffusion around evaporating drops](https://arxiv.org/abs/1111.6752). Here we need its tangential derivative on the wall. For fixed $s$ in the strip,
$$
 \partial_\rho h=-c_\theta\lambda R^{-\lambda}s^{\lambda-1}
 [1+O(R^{-1})],\qquad c_\theta>0. \tag{2}
$$
Here is a derivation including the nonzero coefficient. Scale first to $R=1$. Invert in a sphere centered at a different point of the contact circle. The sphere of the cap and the plane become two planes meeting in a straight edge. The Kelvin transform of $1-h$ is positive harmonic near the selected edge point with Dirichlet condition on one face and Neumann on the other. The inversion factor has zero normal derivative on the reflecting plane. The wedge angle is $\pi-\theta$.

In a small ball centered on that edge, take azimuth $\phi$ from the reflecting face and polar angle $\psi$ from the edge. Separation in azimuth gives $\cos(\nu\phi)$, $\nu=(2k+1)\lambda$, $k\ge0$. Regular angular modes in $\psi$ are $(\sin\psi)^\nu$ times the degree-$l$ Gegenbauer polynomials in $\cos\psi$ of parameter $\nu+1/2$, $l\ge0$. Indeed substitution in the angular equation gives the orthogonal polynomial equation with weight $(1-z^2)^\nu$ on $-1<z<1$, and radial powers $\nu+l$ and $-(\nu+l+1)$. Boundedness excludes the latter. These modes are complete by cosine expansion and polynomial density with this weight. Project boundary data from a smaller concentric sphere onto them. The first mode is strictly positive in the interior, so its coefficient is positive. The next homogeneity is at least $\lambda+1$ since $2\lambda>1$. Thus the remainder in angular $L^2$ is $O(r^{\lambda+1})$ at distance $r$ from the center. On the reflecting face transversely away from the edge this gives the corresponding differentiated bound $O(r^\lambda)$ by even reflection and interior estimates on balls of radius proportional to $r$ (integrate the angular estimate over radii first). Inverting back preserves the leading power and positivity along the transverse wall ray by smooth conformality. This proves (2). The same estimate with a further derivative follows in the same balls.

Consequently
$$
 \frac b{C_\theta R}
 =\delta-\frac gR-\frac{a_\theta}{R^\lambda}+O(R^{-\lambda-1}),\qquad
 a_\theta=\frac{2\pi\sin\theta\,c_\theta\lambda}{C_\theta}
 \int s^{\lambda-1}j(s)\,ds ,
 \qquad \frac D{C_\theta R}=1+O(R^{-2\lambda}).
$$
For a hemisphere, $h=R/|\mathbf x|$ about the base center and $C_\theta=2\pi$, so the last deterministic subtraction is exactly $\int j(s)/(R+s)\,ds$. This also fixes the sign and normalization. A sign-changing current with zero weighted moment loses the leading rim term. An amplitude decaying faster than $R^{-(1-\lambda)}$ for acute angles is likewise irrelevant to leading order. This is a constraint on extrapolation from small caps.

## Action and density

Let $(p,k)$ be $(1,g)$ for obtuse angles, $(1,g+a_\theta)$ at a right angle, and $(\lambda,a_\theta)$ for acute angles with positive moment. Then $R_c\sim(k/\delta)^{1/p}$. Beyond a fixed large lower cutoff the drive opposing growth is eventually decreasing by the differentiated edge expansion. Define the barrier from this cutoff to the large critical cap, allowing a bounded extra microscopic cost below the cutoff. For the scalar action
$$
 I=\frac14\int (\dot M-b)^2/D\,dt
$$
completing the square shows that the minimum cost against the drift is $-\int b\,dM/D$, attained in the infinite-time limit by the reversed drift. Therefore
$$
 B_\theta\sim 4\pi f\Delta\rho\,
 \frac{k p}{3(3-p)}(k/\delta)^{(3-p)/p}.
$$
Indeed integrate $R^2(k/R^p-\delta)$ to $R_c$. Errors $o(R^{-p})$ in opposing drive and $o(1)$ in relative noise are lower order by splitting off a fixed initial interval. For bulk set $f=1,p=1,k=g$. The ratio is
$$
 \frac{B_\theta}{B_{\rm bulk}}\sim
 f\frac{2p}{3-p}\frac{k^{3/p}}{g^3}\delta^{-3(1/p-1)} .
$$
A useful simultaneous test is that the ratio divided by $f(R_c/R_{c,\rm bulk})^3$ tends to $2p/(3-p)$. A shift in mean flux and a change of the leading noise normalization need not pass the same test.

Finally the density for first reaching the coexistence pressure is a separate mass-balance input. For a wide slit of width $H$ assume a planar gas branch at the target pressure with interior density $\rho_g(H)$ and integrable boundary excesses $\Gamma_1,\Gamma_2$ whose integrated overlap error is $o(1)$. Then
$$
 \bar\rho_{\rm onset}=\rho_g(H)+(\Gamma_1+\Gamma_2)/H+o(H^{-1}).
$$
This follows by integrating the profile. Only if $\rho_g(H)-\rho_g(\infty)=o(H^{-1})$ may that shift be dropped at this accuracy. If the interior diffusion potential has slope $1/\chi>0$ at onset and adsorption responds smoothly with bounded derivative, the additional mean density to place a large cap of radius $R$ at criticality in a lateral reservoir is asymptotic to $\chi k/R^p$ for $H\gg R$, measured from that slit onset. The lateral area must be large enough to neglect cap depletion. These formulas require separate pressure, adsorption and transport data. They do not predict a finite-time pressure jump, an absolute active coexistence density, or the barrier for a specific microscopic wall without these measurements.

## Research record

[PC-8997](https://openrsi.foundation/openrsi-physics/commons/p/PC-008997/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy solves the exact hemispherical radius relation and integrates its finite-strip barrier at three supersaturations. It compares the normalized integral for three angles with the asymptotic coefficient.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
