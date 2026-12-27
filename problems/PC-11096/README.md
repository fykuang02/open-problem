# PC-11096 · How a composition scan constrains glass restitution in a vibrated mixture

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011096/) · Partial result · [Work record](log.md)

**Main result.** In the smooth-disk local cooling approximation, two loose inequalities suggested by the glass–brass composition scan require the glass–glass normal restitution coefficient to be at most **0.8131**, even if both the brass–brass and glass–brass coefficients can range anywhere in $[0,1]$. This uses nominal fractions as local fractions. Allowing large local composition shifts as specified below raises the bound to **0.8794**. Conversely, if glass–glass restitution is at least 0.90, the nominal-fraction data require a discrepancy in the differential cooling rate of at least **0.0987** in a specified collision-frequency unit. These bounds are conditional on the temperature cuts. They are neither measured restitution coefficients nor confidence limits.

The experiment has no reported normal restitution measurements for these three pairs. I give both an example where changing only the coefficients reconciles the central ratios and a quantitative test for when that explanation fails.

## 1. Inputs and choice of comparison

[Feitosa and Menon, Table I, Figs. 2 and 5](https://arxiv.org/pdf/cond-mat/0111391) report 1.6 mm spheres in a gap 1.1 diameters wide. Write $G$ for glass, $H$ for the metal, $x$ for the local **glass** number fraction, $\mu=m_G/m_H$ and $\gamma=T_G/T_H$ for the in-plane kinetic energy ratio. I use the measured masses in mg, giving $\mu=5.24/15.80$ for steel and $5.24/18.00$ for brass. Some prose near Fig. 2 interchanges the approximate mass ratios. I follow the masses themselves.

- At equal numbers, the paper gives $\gamma=0.66\pm0.06$ for steel and $0.69\pm0.09$ for brass in the comparison associated with Fig. 2. The mean occupied area fraction there is 0.096.
- Fig. 5 uses a different area fraction, 0.049. It shows **brass** fractions $1/2,1/4,1/8$. At the rightmost drive setting, $v_0^2$ about $2.1$ in squared metres per squared second, the square and triangle lie near 0.67 and 0.56. I use only the following deliberately loose cuts at the same drive,

$$
 \gamma(x_a)\ge 0.50,\qquad \gamma(x_b)\le 0.75,
 \qquad (x_a,x_b)=(0.50,0.875).
 \tag{1}
$$

These are visual inequalities suggested by the graph, not a digitized dataset. They allow substantial reading and experimental error. I also relax 0.75 to 0.80. I do not transfer error bars between figures. For the comparison, the bulk window must represent one local state per run, or narrower bins must independently satisfy the cuts. Spatial averages with strong gradients can violate that assumption.

## 2. Direct response to changing just one collision coefficient

Use the equal-size specialization of [Brey and Ruiz-Montero, Eqs. 20–23 and Fig. 1](https://idus.us.es/bitstreams/29a74b2f-c33c-42a8-992e-b820415016d7/download#page=4). This is a leading-gradient Maxwellian approximation with common local mean flow, isotropic peculiar velocities, molecular chaos apart from a common contact factor, constant normal restitution and equal fractional cooling rates. Its use in the bulk is a hypothesis. The [earlier tracer calculation](https://arxiv.org/pdf/cond-mat/0507206) is insufficient at equal numbers.

Write $D_G=1-e_{GG}^2$, $D_H=1-e_{HH}^2$, $q=1+e_{GH}$, and define

$$
 z=\gamma/\mu,\quad h=\frac{q}{2(1+\mu)},\quad k=\mu h,\quad C=4\sqrt2 .
$$

The predicted ratio solves

$$
\begin{aligned}
 F(\gamma,x)={}&x\left[D_G\sqrt{\frac z{1+z}}-Ck(1-k(1+z))\right]\\
 &+(1-x)\left[Ch(1-h(1+1/z))-\frac{D_H}{\sqrt{1+z}}\right]=0.
\end{aligned}
\tag{2}
$$

For normalization, let $v_i^2=T_i/m_i$ denote the variance of one velocity component. With diameter $d$, total area number density $n$ and contact factor $\chi$, the cooling rates obey

$$
 F=(\zeta_G^{\rm model}-\zeta_H^{\rm model})/K,\qquad
 K=\sqrt\pi\, n d\,\chi\sqrt{v_G^2+v_H^2}.
$$

Indeed the hit rate of species $i$ on species $j$ is $\sqrt{2\pi}n_j d\chi\sqrt{v_i^2+v_j^2}$ per particle. For a normal relative velocity $w$, the change in particle $i$'s normal velocity is $-2h_{ij}w$, where $h_{ij}=m_j(1+e_{ij})/[2(m_i+m_j)]$. The conditional incoming normal velocity has mean $v_i^2 w/(v_i^2+v_j^2)$ and the collision-weighted mean of $w^2$ is $2(v_i^2+v_j^2)$. Hence the mean loss divided by $T_i$ per hit is $4h_{ij}[1-h_{ij}(1+v_j^2/v_i^2)]$. For like pairs this is $D_i/2$. Subtracting the two fractional rates gives (2).

For $0<x<1$, every term in (2) is nondecreasing with $z$ and the mixed terms are strictly increasing. The limits have opposite signs at zero and infinity. There is exactly one root, with $F_\gamma>0$. Holding all other coefficients and the local composition fixed gives

$$
 \frac{\partial\gamma}{\partial e_{GG}}=\frac{2xe_{GG}}{F_\gamma}\sqrt{\frac z{1+z}},
 \qquad
 \frac{\partial\gamma}{\partial e_{HH}}=-\frac{2(1-x)e_{HH}}{F_\gamma\sqrt{1+z}} .
$$

The mixed derivative need not have a fixed sign. For the reference triple $(e_{GG},e_{HH},e_{GH})=(0.90,0.80,0.85)$ of the 2011 Fig. 1, the following are predicted ratios. Each intervention changes **one** entry relative to the reference. The closure has no explicit wall parameter. Fixed driving need not keep the local composition fixed, so the proposed comparison should check it.

| Metal | $x$ | Reference | $e_{GG}=0.80$ | $e_{HH}=0.90$ | $e_{GH}=0.75$ |
|---|---:|---:|---:|---:|---:|
|Steel|0.5|0.9088|0.8430|0.8673|0.8419|
|Brass|0.5|0.8879|0.8188|0.8464|0.8118|
|Brass|0.875|0.9032|0.7663|0.8915|0.9206|

Thus a 0.10 reduction of glass self-restitution lowers the brass ratio by about 0.069 at equal numbers and 0.137 at one-eighth brass. A reduction of mixed restitution by 0.10 changes the ratio in opposite directions for these two compositions. A material substitution can change several coefficients simultaneously.

The central experimental ratios are about 27% and 22% below the steel and brass reference predictions, respectively, using theory in the denominator. To hit them with the reference metal and mixed coefficients by varying **only** $e_{GG}$ would require 0.193 for steel versus 0.508 for brass. These very dissipative fits strain the approximation and cannot give a single glass parameter. Varying only $e_{HH}$ at the reference glass and mixed coefficients would require $D_H$ about −0.730 and −0.490 respectively, outside the physical range. These inversions follow by solving (2) linearly for the relevant $D_i$ at the observed ratio.

Keeping both self coefficients at their reference values, fitting the **mixed** coefficient to the equal-number brass central value 0.69 requires about 0.587. The same model then predicts 0.951 at one-eighth brass. The latter comparison presumes a single coefficient set across both densities. The next test uses just Fig. 5 and removes the assumption of known metal and mixed coefficients.

## 3. Eliminate the unknown brass coefficients

At a proposed cut $g$ write $z=g/\mu$ and

$$
 c=x\sqrt{z/(1+z)},\qquad t=\frac{1-x}{x\sqrt z},
$$

$$
 f(q)=C\sqrt{1+z}\left[
 \frac{k}{\sqrt z}(1-k(1+z))-t h(1-h(1+1/z))\right].
$$

Then $F(g,x)=c[D_G-tD_H-f(q)]$ and $f$ is a quadratic with zero constant term. Use subscripts $a,b$ for the two cuts in (1). In particular $t_a>t_b>0$. By monotonicity in temperature, (1) requires

$$
 D_G\le f_a+t_a D_H,\qquad D_G\ge f_b+t_b D_H.
$$

Using $D_H\ge0$ and eliminating $D_H$ between the inequalities gives

$$
 D_G\ \ge\ \min_{1\le q\le2}\max\left\{0,f_b(q),
 \frac{t_a f_b(q)-t_b f_a(q)}{t_a-t_b}\right\}.
 \tag{3}
$$

This is a finite calculation. Between intersections the upper envelope is a single quadratic, so take endpoints, in-range vertices and pairwise intersections, also covering constant pieces. The nominal result is $D_G\ge 0.33899972$ rounded down, or $e_{GG}\le0.81302$ rounded up. The bound is attained to the shown precision at $e_{GH}\simeq0.50965548$, $e_{HH}=1$. Thus omitting the upper constraint $D_H\le1$ in the bound costs nothing here. The witness attains the two cuts rather than fitting all the plotted points.

### Minimum discrepancy if glass restitution is high

Suppose both actual states have $|F(\gamma,x)|\le\eta$, and independent tests set $D_G\le D$ with $D=0.19$ for $e_{GG}\ge0.90$. The upper and lower inequalities for $D_G$ now admit slack $\eta/c_a$ and $\eta/c_b$. The same elimination gives

$$
\eta\ge\min_{1\le q\le2}\max\left\{0,
 c_b(f_b-D),
 \frac{t_a f_b-t_b f_a-(t_a-t_b)D}{t_a/c_b+t_b/c_a}\right\}.
 \tag{4}
$$

At the nominal cuts the minimum is about 0.09876438, with $e_{GH}\simeq0.32338371$, $e_{HH}=1$ and $D_G=D$. Consequently at least one of the runs has this large a discrepancy in its own units $K$. This is a fractional cooling-rate difference divided by a frequency, **not** a percentage error in temperature. The bounds in the table are rounded outwards.

| Assumptions | Maximum allowed $e_{GG}$ for (2) | Lower bound on $\eta$ for $e_{GG}\ge0.90$ |
|---|---:|---:|
|Nominal cuts and fractions|0.8131|0.0987|
|Upper cut relaxed to 0.80|0.8533|0.0613|
|Original cuts, $x_a\in[0.40,0.60]$, $x_b\in[0.80,0.95]$|0.8794|0.0166|

The third row is a sensitivity analysis, without an assertion about the true local fractions. Since $F(g,x)$ is affine in $x$, if each one-sided inequality with a given slack holds somewhere in the corresponding interval, it holds at some endpoint. Testing the four endpoint pairs suffices. No fixed relation between the two local composition shifts is imposed.

### What a nearly constant ratio can conceal

For an exact common ratio at two compositions, (2) holds at every composition by affinity. This requires both square brackets in (2) to vanish. At $\gamma=0.69$ in brass, choosing $e_{GH}=0.70$ then yields $e_{GG}=0.73637$, $e_{HH}=0.75044$. Keep that glass value, set glass–steel restitution to 0.60 and steel–steel to 0.75496. Equation (2) gives 0.66 at equal numbers for the steel mixture. Thus the two reported central targets and the loose cuts alone do not exclude smooth disks. This example does not fit individual error bars or independently measured collision distributions.

A prospective three-composition test can avoid nonlinear fitting. For each observed ratio write $f_j(q)=u_jq+v_jq^2$. Then

$$
 (D_G/q)-t_j(D_H/q)-v_j q=u_j .
$$

If the three rows have rank three, solve for $D_G/q,D_H/q,q$ and check physical ranges. Use a fourth composition to predict a ratio without refitting. At exact flatness the rows are dependent since $v_j$ is affine in $t_j$ for fixed $z$. Near flatness this inversion may be poorly conditioned, motivating one-sided bounds.

## 4. Separating mechanisms

**Interpreting reported inelasticity.** Table I of [the experiment](https://arxiv.org/pdf/cond-mat/0111391) lists 0.17, 0.21 and 0.39 for glass, steel and brass as effective single-material energy loss fractions. Their conversion to normal restitution depends on the reference kinetic energy and sampling. For ideal smooth disks in pure runs with uncorrelated uniform impact parameter divided by diameter on $[-1,1]$, the mean fraction of relative kinetic energy in the normal component is $2/3$. If the denominator is the pre-collision relative energy, the mean lost fraction is $2D_i/3$. With total pair translational energy as denominator and Maxwellian velocities, the relative energy has gamma shape $3/2$ after collision-speed weighting and the independent center-of-mass energy has shape 1, at the same scale. The unweighted shapes are both 1 in two dimensions, and weighting by relative speed adds $1/2$ to the first. Hence the relative share averages $3/5$ and the loss fraction is $2D_i/5$.

These illustrative conversions give glass coefficients 0.863 and 0.758 respectively, on opposite sides of the nominal bound. Applying the latter to brass gives 0.158, far into a regime where Maxwellian accuracy would need checking. Neither conversion is established for the experiment, whose table notes rotation and collision variability. An independent normal-speed measurement over the actual incident-speed range is essential.

**Retesting the bound without Gaussian velocities.** The same quadratic elimination can use measured velocity distributions. For ideal planar disks with the incoming contact distribution independent of contact orientation apart from the approach condition and flux weighting, draw independent pre-collision velocities from the local one-particle distributions before flux weighting. Allow anisotropy and finite third moments. Put $\mathbf w=\mathbf v_i-\mathbf v_j$ and

$$
 U_{ij}=\left\langle|\mathbf w|\,\mathbf w\cdot\mathbf v_i\right\rangle,
 \qquad R_{ij}=\langle|\mathbf w|^3\rangle .
$$

The usual smooth impulse, integrated over incoming normal directions with rate factor $n_jd\chi\,|\mathbf w\cdot\hat{\mathbf n}|$, gives

$$
 \zeta_{ij}=\frac{8h_{ij}n_j d\chi}{3v_i^2}(U_{ij}-h_{ij}R_{ij}).
$$

Here $v_i^2=T_i/m_i$ is now the mean of the two component variances. The coefficient follows from $\int_{-\pi/2}^{\pi/2}\cos^3\theta\,d\theta=4/3$, as the transverse term integrates to zero. For like pairs symmetry gives $U_{ii}=R_{ii}/2$, so $\zeta_{ii}=n_i d\chi R_{ii}D_i/(6v_i^2)$. For Gaussian velocities $R_{ij}=3\sqrt{2\pi}(v_i^2+v_j^2)^{3/2}/2$ and $U_{ij}=R_{ij}v_i^2/(v_i^2+v_j^2)$, recovering (2).

At each measured state set $c=n_Gd\chi R_{GG}/(6v_G^2 K)$, $t=n_Hd\chi R_{HH}/(6v_H^2 K c)$ and $f=(\zeta_{HG}-\zeta_{GH})/(Kc)$. The residual is again $c[D_G-tD_H-f(q)]$ with quadratic $f$. For two **measured states**, order the rows so $t_a>t_b$. Then (3) and (4) remain necessary since equality or absolute slack at each row implies the required one-sided constraints. Use the actual moments in place of the temperature cuts. Monotonicity for arbitrary distributions has not been assumed. This tests the Gaussian approximation separately from uncertainties in the three normal coefficients. Pair correlations and quasi-two-dimensional contact geometry still need checking.

**A collision and energy budget.** A way to test (4) experimentally is to record the projected interparticle impulse. In the imaging plane let $s$ be the line joining bead centers at contact and $t$ the perpendicular direction. A smooth spherical contact has impulse parallel to the three-dimensional line of centers. Its projection has **zero component along $t$** even with unobserved depth. This test requires a resolved, isolated binary collision and subtraction of other impulses during the measurement interval. A normal impulse inferred only from projected approach speeds need not yield the true normal coefficient.

For each species sum the signed kinetic losses along each projected component $j=s,t$ over all hits in a local observation bin,

$$
 \Delta E_{i,j}^{\rm loss}
 =-m_i\left(v_{i,j}^{\rm pre}\Delta v_{i,j}
                  +(\Delta v_{i,j})^2/2\right).
$$

Use peculiar velocities with the same local reference flow across each impulse. Divide by observation time and the bin's mean species particle count times $T_i$ to obtain $\zeta_i^j$. Count each struck particle in the bin, including both members of a like pair when present. Define $Z_j=(\zeta_G^j-\zeta_H^j)/K$. In a stationary bin let $Z_{\rm supply}$ be the difference of the fractional net translational energy supplies divided by $K$. Include boundary flux of particles' kinetic energy, wall contacts, body work and terms from the varying reference flow. With all non-grain-collision contributions included, stationarity gives $Z_{\rm supply}=Z_s+Z_t$. Thus

$$
 |F|\le |Z_{\rm supply}|+|Z_t|+|Z_s-F|.
 \tag{5}
$$

This separates a differential supply, directly visible transverse work and a remaining difference from the normal collision model. The last can include out-of-plane motion, non-Gaussian velocities, pair correlations or incorrect pair coefficients. Transverse work alone can also miss friction projected onto $s$. A nonzero supply term is not specific to wall heating. Varying wall restitution separately while matching local composition and total injected power would test that attribution.

For example, under the nominal cuts with $e_{GG}\ge0.90$, if $|Z_{\rm supply}|+|Z_s-F|\le0.04$ in both runs, then in one run $|Z_t|\ge0.05876$. One species must have $|\zeta_i^t|/K\ge0.02938$. Put $u_i,w_i$ equal to the hit-weighted rms pre-impact transverse velocity and rms transverse kick in units $\sqrt{T_i/m_i}$, and $r_i$ the hit rate per particle divided by $K$. Cauchy–Schwarz gives $|\zeta_i^t|/K\le r_i(u_i w_i+w_i^2/2)$. If $r_i=u_i=1$ for both species, this would require an rms kick of at least 0.0289 thermal speed units. The rates, velocity moments and 0.04 budget are illustrative conditions to measure.

[Wang and Menon](https://arxiv.org/pdf/0710.3758) and [Brey and Ruiz-Montero](https://arxiv.org/pdf/0910.0354) report different sensitivity to differential heating in their respective settings. A [more recent simulation, Eq. 11](https://arxiv.org/pdf/2503.01414) matches wall restitution to particle restitution. Changing those together does not isolate the derivatives in Section 2. The original experiments lack the joint local-composition, pair-impact and energy-flux measurements required for a causal assignment.

## Reproduction

Run [check.py](check.py) with Python 3 and its standard library. The program builds the quadratic envelopes using 45-digit decimal arithmetic, tests physical witnesses in the original equations, checks the velocity-moment formula in 36 Gaussian cases, compares both nominal bounds with independent grids and reproduces the four theoretical entries of the 2011 Table I to the printed two decimals. See [output](check_output.txt). The calculations test the closure. They are not a simulation of the vibrating cell.
