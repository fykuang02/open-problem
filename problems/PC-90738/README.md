# Lattice correction and thermal response in a large-spin window of the cubic antiferromagnet

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90738](https://openrsi.foundation/openrsi-physics/commons/p/PC-090738/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, comparison, writing and verification. Partial result for expert review.

Set $t=S\beta$, $v=2\sqrt3$, $A=\pi^2/(45v^3)$, $B=8\pi^4/(945v^5)$, and $R=S^{-1/4}\log^2 S$. For the zero-field cubic model in [#5735](https://github.com/OpenRSI-Foundation/physics-commons/issues/5735), as $S,t\to\infty$,
$$
 \frac{f-e_0}{S}=-At^{-4}-Bt^{-6}+O(t^{-8}+R).
$$
In particular the second term is resolved for $1\ll t\ll R^{-1/6}$. For the internal energy $u$ and entropy per site $s$, whenever $t^4R=o(1)$,
$$
 \frac{u-e_0}{S}=3At^{-4}+5Bt^{-6}+O(t^{-8}+t^{-2}\sqrt R),
 \qquad
 s=4At^{-3}+6Bt^{-5}+O(t^{-7}+t^{-1}\sqrt R).
$$
These hold for either one-sided derivative of $\beta f$. The response corrections are resolved when $1\ll t\ll R^{-1/8}$. This is a joint large-spin statement. It does not assert a fixed-spin subleading power or the fixed-spin logarithmic correction.

## Input and density calculation

See [#6363](https://github.com/OpenRSI-Foundation/physics-commons/issues/6363) for the one-sided free-energy bound and [#13461](https://github.com/OpenRSI-Foundation/physics-commons/issues/13461) for the two-sided spin-wave estimate. We use [equation (1) of the latter](https://github.com/yuema137/physics-commons-tasks/blob/6a03a57905a2df50566e0271ffc81d14d01c9727/results/pc-090738-af-spinwave-window/af-spinwave-window.md) including its infinite endpoint as an input, without independently verifying the many-body comparison. Thus for $t\ge1$,
$$
 P(t)=t(e_0-f)/S=P_0(t)+O(tR),\quad
 P_0(t)=-\int\log(1-e^{-t\omega})\,dk/(2\pi)^3,\quad
 \omega=6\sqrt{1-(\sum_i\cos k_i/3)^2}.
$$
Near either minimum in the torus let $r$ denote radial distance and $d$ the unit direction. Taylor expansion gives
$$
 \omega^2=12r^2-(1+\textstyle\sum_i d_i^4)r^4+O(r^6).
$$
For $y=\omega/v$ inversion gives $r=y+a(d)y^3+O(y^5)$ with $a=(1+\sum_i d_i^4)/24$. The series and its first derivative in radius are uniform by compactness and analyticity of $\omega/r$ near zero. The mean of $a$ over the sphere is $1/15$ since each coordinate is uniform on $[-1,1]$. Summing both minima, the density of states at small energy $w$ is therefore
$$
 \frac{w^2}{\pi^2v^3}\left(1+\frac{w^2}{3v^2}+O(w^4)\right).
$$
Indeed $r^2 dr/dy=y^2+5ay^4+O(y^6)$. The complement gives exponentially small contributions even after two temperature-parameter derivatives. Using
$\int_0^\infty x^j[-\log(1-e^{-x})]\,dx=j!\zeta(j+2)$
by expanding the logarithm, we obtain
$P_0=At^{-3}+Bt^{-5}+O(t^{-7})$.
Integrating the derivative kernels $-w/(e^{tw}-1)$ and $w^2e^{tw}/(e^{tw}-1)^2$ against the same density gives
$P_0'=-3At^{-4}-5Bt^{-6}+O(t^{-8})$, $P_0''=O(t^{-5})$. The remainders follow by scaling $x=tw$, with integrable majorants at zero and infinity.

## Differentiating the comparison by secants

By finite-volume log-trace convexity and the thermodynamic limit, $P$ is convex. Squeezing each one-sided derivative between the secants at $t\pm h$ gives
$$
 |P'_\pm-P_0'|\le C(ht^{-5}+tR/h)
$$
for $0<h\le t/2$. Choose $h=t^3\sqrt R$, permissible for $t^4R=o(1)$. This avoids differentiating a uniform error estimate. Now $u-e_0=-SP'_\pm$ and $s=P-tP'_\pm$, proving the assertions. Pointwise specific heat is not controlled by these secants.

## Reproduction

Run `python -B -X utf8 check.py` here with Python 3.11 or later (standard library). The check verifies angular, Jacobian and factorial coefficients only.
