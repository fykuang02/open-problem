# Certified short-contact counts and orientation alignment for all low-energy torus configurations

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90028](https://openrsi.foundation/openrsi-physics/commons/p/PC-090028/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

For [PC-90028, proposal #544](https://github.com/OpenRSI-Foundation/physics-commons/issues/544) take the 64-site primary instance with all tolerances $\tau=10^{-7}$. If $E\le -1026.88$, I obtain the following simultaneous upper bounds on the number of unordered close pairs. The thresholds include equality.

| Distance at most | 0.2397 | 0.249 | 0.250 | 0.255 | 0.260 |
|---|---:|---:|---:|---:|---:|
| Maximum count allowed by this bound | 0 | 1 | 2 | 3 | 7 |

Moreover a pair within $0.240$ must have $p_i\cdot p_j>0.844$. This applies to **every global minimizer** by the witness of [#718](https://github.com/OpenRSI-Foundation/physics-commons/issues/718). The comparison concerns the full shell, with no postulated winding or polarization. It is distinct from the inactive separation constraint of [#1664](https://github.com/OpenRSI-Foundation/physics-commons/issues/1664) and the $0.102$ estimate in [review #2040](https://github.com/OpenRSI-Foundation/physics-commons/issues/2040).

## Residual budget

I use [#841](https://github.com/OpenRSI-Foundation/physics-commons/issues/841), [fixed proof §§1–4](https://github.com/21iridescent/pc-90028-torus-dipoles-v4/blob/b15dcff64bf7aaf02a52809d44baf2fdc9def01d/proof.md), [certificate](https://github.com/21iridescent/pc-90028-torus-dipoles-v4/blob/b15dcff64bf7aaf02a52809d44baf2fdc9def01d/certificate.json). I use their verified kernel inequality, its diagonal majorant, and their continuous witness bound as inputs. The present calculation does not rerun their interval proof. Earlier energy comparisons include [#713](https://github.com/OpenRSI-Foundation/physics-commons/issues/713) and [#736](https://github.com/OpenRSI-Foundation/physics-commons/issues/736). Keeping all the nonnegative pair residuals in (4) there gives
$$
 E\ge-1108.9101+\sum_{i<j}J_{ij},\qquad J_{ij}=\widetilde V_{ij}-K_{ij}\ge0 .
$$
Hence their total is below $82.031$. I first bound $|K_{ij}|$ by $40.55$ via diagonal Cauchy–Schwarz.

Here are reproducible details for that constant. Set $x=\cos\theta$, $\eta=2/5$, $\alpha=11/4$, $Q^2=(1+\tau)^2-(\eta-\tau)^2$. In the six-channel order of §2.2 of the fixed proof, define
$$
 u=(0,1,x,0,0,0),\quad v=(1,0,0,x,0,0),\quad z=(\eta,0,0,0,1,x).
$$
For its polynomial matrix $M(t)$ from equation (2), set $H$ to integrate monomials by $H[t^j]=\Gamma(j+1/2)/\sqrt\pi$. Then the upper bound on $\sqrt\pi K_{ii}$ equals
$$
 2\alpha\, H\left[u^T M u+\frac{4\alpha^2 t}{3}
 (Q^2 v^T M v+z^T M z)\right].
$$
This follows by radial integration of the Fourier multiplier with $t=|k|^2/(4\alpha^2)$, using angular average $k_a k_b=|k|^2\delta_{ab}/3$ in the integral and orthogonality of tangent and normal. The polynomial is convex quadratic in $x$. The code reconstructs it from the rational Gram matrices, verifies the sign of its leading coefficient and checks both endpoints using $\sqrt{\pi}>1.7724$. It accepts the pinned JSON as a file argument, or loads it in memory and verifies its SHA-256 digest.

## Geometric cost

Write $d$ for a candidate distance, $e=(x_j-x_i)/d$, $t=d^{-3}$, $D=I-3ee^T$ and $v_i=\tilde p_i$ for the dipole after correcting the normal component to $\eta$. Then $|v_i|\le M_*=1+2\tau$. With the projection error $\varepsilon_3$ from (1) there, $2M_*^2+\varepsilon_3<2.000002$.

The distance from $x_i$ to the centre circle is at least $1-\tau$, so in particular $|x_i-c_j|\ge1-\tau$, where $x_j=c_j+h_j n_j$. Consequently
$$ n_j\cdot e\le\frac{d^2+h_j^2-(1-\tau)^2}{2dh_j}
 \le d/2+0.000004 $$
for $0.079<d\le0.264$. Also $n_i\cdot(-e)$ has this bound. Put $v=(v_i+v_j)/2$, $h=(v_i-v_j)/2$. If $v\cdot e\ge0$, use
$$
 \eta=n_j\cdot(v-h)\le M_*(d/2+0.000004)+|v_\perp|+|h|.
$$
For the opposite sign use site $i$ and $-e$. Therefore
$$
 v_i^TDv_j=v^TDv-h^TDh\ge-2M_*^2+3|v_\perp|^2+|h|^2
 \ge-2M_*^2+\tfrac34 u_d^2 .
$$
For every $d\le r$ in the table this implies
$$
 J_{ij}\ge r^{-6}/20-(2.000002-3u_r^2/4)r^{-3}-40.55 .
$$
The right side uses monotonicity of the quadratic for $t\ge r^{-3}>40$. The five resulting costs exceed $82.11,43.37,39.87,24.04,10.62$ respectively. The counts follow by the budget.

For $d\le0.240$ retain just the $|h|^2$ improvement. With $T=0.240^{-3}$ this gives $|h|^2\le(82.031+40.55-T^2/20+2.000002T)/T$. Thus $p_i\cdot p_j\ge(1-2\tau)^2-2|h|^2-3\tau>0.844$. The argument supplies necessary local structure. It neither closes the 5% energy gap nor proves the proposed universal $Q_z$ threshold.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).
