# A clipped electric-field test at moderate kinetic excess

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-1838](https://openrsi.foundation/openrsi-physics/commons/p/PC-001838/) · Research note. OpenAI Codex assisted with the derivation, writing and checks. Independent review is pending.

## Moderate kinetic excess

I obtain the following **candidate bound for the revised target**, with a very small explicit variation threshold. Use the card's conventions $q=2$, $T$ with no factor $1/2$, $K=(3/5)(3\pi^2)^{2/3}$, $I=\int\rho^{4/3}$, $u=\int|\nabla\rho|/I$ and $w=I^{-1}\int(\sqrt{\rho T/K}-\rho^{4/3})_+$. Then

$$
 u\le10^{-200},\quad w\le1/10
 \quad\Longrightarrow\quad E_{\rm ind}\ge-1.444\,I .
$$

The numerical margin is small. The main idea is to force a positive cost in either the smeared electric field or the repulsion lost by smearing. A bounded field probe controls arbitrarily large local kinetic ratios with the exact first-moment weight in $w$. All constants below are intentionally loose.

[Li #302](https://github.com/OpenRSI-Foundation/physics-commons/issues/302) identified the failure of convergence in probability. [Zhang #812, v3](https://github.com/OpenRSI-Foundation/physics-commons/issues/812) obtains the sharp order near the Dirac endpoint. [Challenge #6226](https://github.com/OpenRSI-Foundation/physics-commons/issues/6226) addresses the high-energy branch. I use the revised moderate-excess target. Background on sharp density-only limitations is in [Lewin, Lieb and Seiringer](https://arxiv.org/abs/2203.12473). The uniform-ball slack and the idea of integrating by parts against fluctuations are related to [Purohit #14027](https://github.com/OpenRSI-Foundation/physics-commons/issues/14027) on hydrogen stability. The present real-space force test uses disjoint supports and density-dependent radii, avoiding dependence on the total kinetic energy of the sample.

## 1. Electrostatics

Put $n_*=3/(4\pi)$, $\gamma=n_*^{1/3}$, $a(x)=(n_*/\rho(x))^{1/3}$ and $H=\int\rho/a=I/\gamma$. Set $a=\infty$ at vacuum. Expectations use the position law of the state. Write $a_i=a(x_i)$, let $\chi_a$ be the uniform probability density on the radius-$a$ ball, $C(x)=1/|x|$, and

$$
 E=-\nabla C*(\sum_i\chi_{a_i}(\cdot-x_i)-\rho),\qquad
 D=\mathbb E\int|E|^2/(8\pi),\qquad
 s=\mathbb E\sum_{i<k}(C-C*\chi_{a_i}*\chi_{a_k})(x_i-x_k).
$$

Newton's formula gives $s\ge0$ and each pair cost increases with either radius. At equal radius $a$ the cost at separation $d$ is

$$
 S_a(d)=\frac{(2-d/a)_+^4((d/a)^2+8d/a+10)}{160d},
$$

by integrating the sphere intersection volume. Expanding the field square, using the self energy $3/(5a)$, gives

$$
 E_{\rm ind}=D+s-\frac35H-\int \rho(x)(C-C*\chi_{a(x)})(x-y)\rho(y)\,dx\,dy .
$$

Replacing $\rho(y)$ by $\rho(x)$ in the last integral gives $3H/10$ since the kernel integrates to $2\pi a^2/5$. Section 2 bounds its upward error by $10^{-5}H$. We prove $D+s>0.0044H$, implying the displayed claim since $(0.90001-0.0044)/\gamma<1.444$.

## 2. Scale estimates

Let $\tau=10^{-5}$ and sum over lengths $l=\exp(j\tau)$, $j\in\mathbb Z$, using $\theta_l(x)=(1-|\log(a(x)/l)|/\tau)_+$, zero at vacuum. These weights sum to one where $\rho>0$. On their support $a/l\in[e^{-\tau},e^\tau]$. Put $n_l=n_*/l^3$. Call a neighbor a peer at scale $l$ when $0.999\le a_k/l\le1.001$.

The common translation estimate uses $L=10^{20}$ and $f_l$ equal to $\rho$ clipped to $[L^{-3}n_l,L^3 n_l]$. Subtracting the lower clipping constant gives an integrable function. By the Sobolev chain rule and finite overlap $\sum_l\|\nabla f_l\|_1\le10^8\|\nabla\rho\|_1$. In particular

$$
 J=\sum_l\iint_{|x-z|\le4Ll}
 \frac{|f_l(x)-f_l(z)|}{l^3|x-z|}\,dx\,dz
 \le 300 L^3\,10^8 u I .
$$

Indeed the $L^1$ norm of each translation difference is bounded by distance times gradient norm. Here $\rho\in W^{1,1}$ by finite kinetic energy. A second useful bound by geometric summation is

$$
 Q=\sum_l l^{-1}\int_{a(y)<l/L}\rho(y)\,dy\le 2\cdot10^5 H/L.
$$

For the background error in Section 1 insert $\theta_l(x)$ and keep the positive difference only. On $|x-y|\le2l$ use $C-C*\chi_{a(x)}\le1/|x-y|$ and $\rho(x)\le 2n_l$. The truncated difference costs at most $2J$. The upper tail costs at most $20Q$ by integrating the kernel in $x$. This proves the stated error.

To compare disparate scales use a deterministic cutoff. Choose $h_l$ as the piecewise linear function of $\rho/n_l$ equal to one within $0.0002$ of one and zero outside distance $0.0005$, linear in between. Write $p_l(x)$ for its average on $B_l(x)$. Use $q_l=\min(1,(4p_l-1)_+)$ and $\eta_l=\theta_l q_l$. We have

$$
 \mathbb E\sum_{i,l}\frac{\theta_l(x_i)-\eta_l(x_i)}l
 \le 10^5 J,\qquad
 \sum_l\int\rho|\nabla\eta_l|\le10^{14}u I.
$$

For the first use $h_l(x)=1$ on active centers, $1-q_l\le 2(1-p_l)$, and the Lipschitz constant $4000/n_l$ against $f_l$. For the second, $\rho|\nabla\theta_l|\le|\nabla\rho|/(3\tau)$ on at most two active scales. In the convolution term use $\rho\le2n_l$ at the center and the gradient bound for $f_l$. Also, for any probability kernels $\psi_l$ supported in $B_l$ with $\|\psi_l\|_\infty\le2l^{-3}$,

$$
 \sum_l\int\frac{\rho\theta_l}{l}
 (1-\psi_l*\rho/n_l)_+\le 0.00004H+10J .
$$

Indeed $\rho(x)/n_l\ge e^{-3\tau}$ on active centers and $(\rho(x)-\rho(z))_+\le2|f_l(x)-f_l(z)|$, even below the lower clipping level.

Here is the estimate protecting against close nonpeers. At each scale take any subset of active centers with $q_l(x_i)>0$ and center separations at least $l$. They may depend on the configuration. Put $A=\max(l,a_k)$. Then

$$
 \mathbb E\sum_l\sum_{i\ {\rm selected}}\frac1l
 \sum_{k\ {\rm nonpeer}}\left(\frac lA\right)^3
 {\bf1}_{|x_i-x_k|\le2A}<10^{-7}H . \tag{1}
$$

Indeed $p_l>1/4$ on selected centers. The radius-$l$ balls have multiplicity at most 27 by packing radius-$l/2$ balls. Replace each selected center by the fraction of its ball with $|\rho(z)/n_l-1|\le0.0005$, multiplied by four. Summing centers and then using only the one-particle density at $y=x_k$ bounds the left side of (1) by

$$
 30\sum_l\int_{|\rho(z)/n_l-1|\le0.0005} dz
 \int_{\text{nonpeer } y,\ |z-y|\le3A}
 \frac{\rho(y)}{l A^3}\,dy .
$$

For $a(y)<l/L$ this is at most $4000 Q$. For $a(y)>Ll$ split into $2^m Ll<a(y)\le2^{m+1}Ll$, $m\ge0$. The inner integral in each shell is at most $1000 n_l 2^{-3m}/(lL^3)$. The outer sets at $z$ meet fewer than 100 scales with $n_l/l\le2\rho(z)/a(z)$, so this part costs at most $10^8 H/L^3$. On the remaining nonpeers $\rho(y)\le 1000|f_l(y)-f_l(z)|$, and $1/(l A^3)\le3/(l^3|z-y|)$. Thus this part is at most $10^5 J$. These estimates prove (1).

## 3. A force test with disjoint supports

Assume for contradiction $D+s\le0.0044H$. Put $b=0.58$, $b_0=0.46$. Take $\psi$ proportional to $\min(1,(b-|z|)_+/(b-b_0))$, normalized to integral one, and $\psi_l=l^{-3}\psi(\cdot/l)$. Thus $8\pi\|\psi\|_\infty=24(b-b_0)/(b^4-b_0^4)<43$ and $8\pi\|\nabla\psi\|_\infty<352$.

Set $d_i=\min_{k\ne i}|x_i-x_k|$, infinite for a singleton. Let $g(r)$ increase linearly from zero at 1.16 to one at 1.42, constant outside. Write $g_{il}=g(d_i/l)$, $\eta_{il}=\eta_l(x_i)$. For each active center let $d'_{il}$ be the closest distance to **any other** center with $a_k\ge0.999l$, with no upper cutoff on its radius. Use the following scalar inequalities in units $l=1$ for $S=S_{0.999}$,

$$
 1-g(r)\le20 S(r),\qquad |g'(r)|^2\le1300 S(r),\qquad
 (\psi*\chi_a)(r)/n_*\le 6S(r)
 \quad(1.16\le r,\ 0.999\le a\le1.001).
$$

Only the third requires the displayed restrictions. For the first two use monotonicity of $S$ and the interval checks in `check.py`. For the third, bound the integral by $\|\psi\|_\infty/0.999^3$ times the intersection volume of balls of radii $b,1.001$, and use the same rational checks.

On summing over ordered pairs with $a_k\ge0.999l$ the expected sum weighted by $\theta_l(x_i)/l$ of $S(|x_i-x_k|/l)$ costs at most $2s$ by scaling and monotonicity. Replacing $d_i$ by $d'_{il}$ in the loss $1-g_{il}$ costs at most (1) because the difference is zero unless $d'_{il}>1.16l$ and some neighbor with $a_k<0.999l$ is closer than $1.42l$. Such a neighbor has $A=l$ and contributes one in (1). Such centers are separated by $1.16l$ at each scale since active centers are mutually peers. Likewise where $g'$ is nonzero the centers are separated, and a closest neighbor with $a_k<0.999l$ costs at most $0.26^{-2}$ times (1). It follows that

$$
 \mathbb E\sum_{i,l}\eta_{il} g_{il}/l\ge0.99997H-40s,\quad
 \mathbb E\sum_{i,l}\eta_{il}|g'(d_i/l)|^2/l\le2600s+0.000002H.
$$

The positive neighbor source satisfies

$$
 \mathbb E\sum_{i,l}\frac{\eta_{il}g_{il}}l
 \sum_{k\ne i}(\psi_l*\chi_{a_k})(x_i-x_k)/n_l
 \le 12s+0.000002H.
$$

Here the peer estimate for the source uses **both** radius cutoffs. For nonpeers the summand inside is at most $10(l/A)^3{\bf1}_{|x_i-x_k|\le2A}$, by the smaller sup norm of the convolved probabilities.

Use the radial projection $P_B$ onto the closed ball of radius $B=1.4$ in vector space. Define

$$
 F_{il}=\int\psi_l(z-x_i)P_B(l^2 E(z))\,dz,\qquad
 G_i=\sum_l\eta_{il}g_{il} F_{il}.
$$

For distinct particles the balls $B_{bl}(x_i)$ of all terms with $g_{il}>0$ are disjoint across particles even for unequal lengths, because the distance exceeds $2b$ times the larger length. For one particle the weights sum to at most one. Thus

$$
 \mathbb E\sum_{i,l:g_{il}>0}\frac{\eta_{il}}l
 \int\psi_l(z-x_i)|l^2E(z)|^2\,dz\le43D. \tag{2}
$$

This also bounds the corresponding sum for $|F_{il}|^2$ by Jensen. Integration by parts under the position law yields

$$
 |\mathbb E\sum_i\operatorname{div}_{x_i}G_i|
 \le 2\int\sqrt{\rho T}\,(\mathbb E_x |G|^2)^{1/2}
 \le 2.99(\sqrt{43DH}+0.1 B H).
$$

Here the conditional average uses a particle sampled at $x$, summing over spins and remaining coordinates. For the $\sqrt K\rho^{4/3}$ part apply Cauchy–Schwarz with $\rho/a$ and (2), since $1/a\le e^\tau/l$. The excess uses $|G|\le B$, $w\le0.1$ and $2\gamma\sqrt K e^{\tau/2}<2.99$. In expanding the divergence the gradient of $\eta$ costs at most $B10^{14}uI$. The derivative of $g$ costs at most $\sqrt{43D(2600s+0.000002H)}$ by (2).

## 4. Recovering the field divergence

With no clipping and $a_i$ frozen, the divergence of $F_{il}$ in $x_i$ is exactly

$$
 \frac3l\left(\sum_{k\ne i}\frac{(\psi_l*\chi_{a_k})(x_i-x_k)}{n_l}
 -\frac{(\psi_l*\rho)(x_i)}{n_l}\right).
$$

Indeed differentiation of the translating test sees $l^2\operatorname{div} E$, and translation of the self field cancels its own contribution. We detail three errors.

* When the translating test differentiates, $|P_B(v)-v|\le |v|^2/(4B)$. Using $8\pi\|\nabla\psi\|_\infty$ and disjointness as in (2) gives total error at most $352D/(4B)$.
* On the test ball the self field is $(z-x_i)/a_i^3$. Translation of this source after projection contributes $-l^2\operatorname{tr} DP_B(l^2E)/a_i^3$ in the average. For $t=|v|/B>1$, $3-\operatorname{tr}DP_B(v)=3-2/t\le t^2$, with zero loss inside. Hence the upper error is bounded by $1.001\cdot43D/B^2$ using (2).
* Varying the self radius costs at most $3be^{3\tau}|\nabla a_i|/a_i$ per weighted term, since projection is contractive. Its expected sum is at most $2uI$ by the chain rule. Other particle radii are fixed when differentiating in $x_i$.

The weak derivatives here can be justified first for finitely many lengths. On each active density band the self radius is a Lipschitz function of the clipped density, and can be extended by clipping to that band before differentiating the weighted test. All other sources are independent of the differentiated variable. The convolution against the translated Lipschitz probe allows the product and Sobolev chain rules for almost every fixed configuration of the others. On the clipping sphere the differential can be taken as the identity on tangential derivatives since the radial derivative of the norm vanishes almost everywhere on its level set. For integration against the probability law, the bounded tests have derivative integrable with density weight, by these estimates or the bounded band cutoffs. One can truncate the configuration probability density at height $m$, integrate the Sobolev product with a spatial cutoff, and pass $m\to\infty$ and then remove the cutoff by dominated convergence. Its weak gradient is integrable by finite kinetic energy. Finally all scale sums pass by the stated bounds, using nonnegative majorants on absolute errors and the nonnegative source integrals.

Combining the bounds with $x=s/H$, $y=D/H$, including the background deficit of Section 2, gives

$$
 2.99 \le 156x+2.99(\sqrt{43y}+0.14)
 +\sqrt{43y(2600x+0.000002)}
 +\left(\frac{352}{4B}+\frac{1.001\cdot43}{B^2}\right)y.
$$

The right side is below $2.75$ throughout $x,y\ge0$, $x+y\le0.0044$ by the outward rational tests below. This contradiction proves the claim.

The independently reproducible checks cover scalar inequalities only. The disjointness, density gates, Sobolev differentiation and electrostatic comparison are analytical steps requiring independent review. No claim is made for the optimal coefficient or for practically sized $u$.

## Reproduction

Run `python -B check.py` and compare with [the recorded output](check_output.txt). See [research log](log.md) for scope and provenance.
