# PC-564 | How far can a single branch hopping parameter go?

Partial result for [PC-564](https://openrsi.foundation/openrsi-physics/commons/p/PC-000564/). I test a shared mobility across architectures by eliminating the backbone contribution or bounding it from below. I use the numerical ranges in [Bačová et al., Tables 1, 2 and 5](https://eprints.whiterose.ac.uk/id/eprint/78833/1/bacova-ma-2014-003936-v2.pdf) as literal input intervals. These are deterministic sensitivity tests. They do not assign confidence levels, establish microscopic universality or refit the trajectories.

**Main comparisons.** Within the specified additive friction model, the published 882 and comb ranges require a hopping diameter exponent of at least 1.201 for identical hopping parameters, even allowing arbitrary common nonnegative backbone friction. At exponent $4/3$ all five pure simulation rows admit $1/p^2=18.5$ at nominal calibration. Two polystyrene combs also admit this value with branch-on-branch arm times. With loss-peak times, even letting the common $p$ float would require a bare entanglement time of at least 1.948 ms in the $4/3$ scenario below.

## 1. Which diameter is measured?

I use the path convention of [Bačová et al., Eqs. 9–11, 20 and 25](https://eprints.whiterose.ac.uk/id/eprint/78833/1/bacova-ma-2014-003936-v2.pdf). A short arm relaxes on time $\tau_a$. A hop of rms size $p a_h$ takes place along the tube of diameter $a_h$. Mapping that contour to a coarser or finer tube of diameter $a$ supplies a second length factor $a_h/a$. The model adds inverse diffusivities from $q$ identical arms and the bare chain, projected onto the same contour. Write

$$
a^2=a_0^2\Phi^{-\alpha},\qquad a_h^2=a_0^2\Phi^{-h},
\qquad R=p^{-2},\qquad B=3\pi^2\tau_e Z.
$$

Here $\Phi$ is tube survival at arm relaxation, $Z$ is the undiluted backbone entanglement count and $\tau_e$ the bare entanglement time. Allowing $h\ge0$ to differ from the dilution exponent $\alpha$ interpolates between bare hops ($h=0$) and fully dilated hops ($h=\alpha$), and allows a more general effective power law. The latter need not correspond to a physical nested tube if $h>\alpha$.

For the reptation plateau $H=\langle r^2\rangle/\sqrt t$ of the branch region, the Gaussian curvilinear walk gives $D=\pi H^2/(4a^2)$. Thus

$$
D^{-1}=\frac{B}{a_0^2\Phi^\alpha}+
        \frac{2q\tau_a a^2 R}{a_h^4}
\quad\Longrightarrow\quad
Y=\frac{C}{H^2}-B=2q\tau_a R\Phi^{2h},
\qquad C=\frac{4a_0^4}{\pi}.
\tag{1}
$$

The cancellation of the mapping diameter is already implicit in that work and explicit there for arm-only drag. Even including the projected chain term, these plateaux at given survival cannot separately estimate $\alpha$. Imposing $h=\alpha$ supplies extra information. A different choice of walk contour for the same hop length changes the test.

## 2. A calibration-independent incompatibility and a feasible witness

Table 2 of the [source manuscript](https://eprints.whiterose.ac.uk/id/eprint/78833/1/bacova-ma-2014-003936-v2.pdf) supplies the following reduced-unit inputs. All have $Z=16$. The first three vary side-arm length at a central branch, Y4212 moves the two-entanglement arm off center and the comb adds another such arm. I exclude the two linear-chain blends because their faster constraint release changes the backbone term.

| System | $q$ | $H$ | $\tau_a/1000$ | $\Phi$ |
|---|---:|---:|---:|---:|
|881|1|0.066 ± 0.003|37 ± 9|0.849 ± 0.011|
|882|1|0.031 ± 0.001|439 ± 65|0.685 ± 0.013|
|883|1|0.023 ± 0.001|2133 ± 507|0.500 ± 0.023|
|Y4212|1|0.036 ± 0.001|349 ± 80|0.678 ± 0.009|
|comb|2|0.036 ± 0.002|401 ± 57|0.593 ± 0.010|

Use subscripts $m$ for 882 and $c$ for comb. Since $H_m\le0.032<0.034\le H_c$, subtracting any common $B\ge0$ only increases the ratio $Y_m/Y_c$ when both are positive. Consequently for **every** common $C>0$,

$$
\frac{R_m}{R_c}=\frac{Y_m}{Y_c}
\frac{2\tau_{a,c}}{\tau_{a,m}}
\left(\frac{\Phi_c}{\Phi_m}\right)^{2h}
\ge
\left(\frac{34}{32}\right)^2\frac{688}{504}
\left(\frac{0.583}{0.698}\right)^{2h}.
\tag{2}
$$

The right side crosses unity at $h=1.201070$ (rounded). At $h=1$ it demands $p_c^2/p_m^2\ge1.07508$. This compares the effective drag per arm after accounting for survival and arm time. It cannot isolate branch position from arm count. The discrepancy is modest. Relaxing both adverse $H$ endpoints by relative fractions $\delta$ in opposite directions multiplies the bound by $[(1-\delta)/(1+\delta)]^2$. A further 1.81% would remove this particular obstruction at $h=1$.

**Joint test.** At fixed calibration, for row $i$ the lower endpoint is

$$
L_i(h)=\frac{C/(H_i^+)^2-B}{2q_i\tau_{a,i}^+(\Phi_i^+)^{2h}} .
$$

Upper endpoint $U_i$ uses all minus signs. Here all numerators stay positive. Monotonicity and continuity over each box give the full interval. Allowing all combinations within the boxes, a shared $R$ exists exactly when $\log L_i-\log U_j\le0$ for every ordered pair. Each inequality is affine in $h$. At $\tau_e=1800$, $a_0=8.92$, their intersection is $[1.244908,2.263844]$ to six decimals. The lower end comes from 882 versus comb, the upper from 883 versus 881. Even over the source range $8.79\le a_0\le9.05$, the lower limit cannot fall below 1.24214. The active lower pair's ratio decreases with $C$ by direct differentiation, and the largest $C$ attains this limit.

At $h=4/3$ and nominal calibration the joint range is $18.16349$ to $18.75110$, rounded. This is a stringent test of *exactly* common $R$. The source instead compares dispersion and already favors dilated hops with backbone friction. Dependence between $\tau_a$ and survival may remove part of the feasible set. Systematic errors, rounding or an architecture-dependent chain contribution may enlarge it.

## 3. Testing the arm clock against terminal stress

For experiments let $F=M_b/(M_b+qM_a)$ be the backbone mass fraction, a static dilution approximation distinct from the measured simulation survival. Take $Z=M_b/M_e$, $z=ZF^\alpha$ and use $F$ for $\Phi$ in the friction law. The linear-chain rescaling in [Eqs. 13–16 and 27–28 of the source](https://eprints.whiterose.ac.uk/id/eprint/78833/1/bacova-ma-2014-003936-v2.pdf) assumes that contour fluctuations and reptation slow by the same factor. With

$$
J(z)=1-3.38 z^{-1/2}+4.17 z^{-1}-1.55 z^{-3/2},
\quad \tau_d=3z^3J(z)\tau_{e,\mathrm{dil}},
\quad D=\frac{a^2}{3\pi^2 z\tau_{e,\mathrm{dil}}},
$$

eliminating the effective time and $D$ gives

$$
\tau_d=\frac{Z^2 J(z)}{\pi^2}\left[B+2q\tau_a R F^{2h}\right].
\tag{3}
$$

The source's experimental approximation uses $B=0$, $\alpha=h=1$. I retain chain friction and vary both powers. The following 170 °C polystyrene rows share $M_b=860$ kg/mol and $M_e=16$ kg/mol in the Ferry convention. Times are seconds. Terminal time is $\eta_0 J_0$ from extrapolation, where $J_0$ is recoverable compliance. The last three columns are alternative arm clocks from the branch-on-branch model, loss peak and relaxation modulus.

|Sample|$M_a$ (kg/mol)|$q$|$F$|$\tau_d$|BoB|$\tan\delta$|$G(t)$|
|---|---:|---:|---:|---:|---:|---:|---:|
|1 PS732|25.7|26|0.56275|3200–3900|0.07–0.11|0.04–0.05|0.16|
|2 PS742|47|29|0.38686|7700–13000|0.8–1|0.7–0.9|1.3|

Put $j=J(z_2)/J(z_1)$, $s=(29/26)(\tau_{a,2}/\tau_{a,1})(F_2/F_1)^{2h}$ and let $b$ be the fraction of the bracket in (3) due to $B$ for sample 1. For a common PS hopping parameter,

$$
r=\tau_{d,2}/\tau_{d,1}=j[b+(1-b)s],\qquad
b=\frac{3 Z^3 J(z_1)\tau_e}{\tau_{d,1}} .
$$

Here $1.97436\lesssim r\le4.0625$. For $s\ge s_{\min}>1$, it follows that
$b\ge\max(0,(s_{\min}-4.0625/j)/(s_{\min}-1))$.
Multiplication by $3200/[3Z^3J(z_1)]$ bounds the required bare time from below. Both adverse terminal endpoints occur together. Conversely the upper time uses $s_{\max}$, $7700/3900$ and 3900. In fact at fixed $s>1$, eliminating $R$ gives

$$
\tau_e=\frac{s\,\tau_{d,1}-\tau_{d,2}/j}{(s-1)3Z^3J(z_1)}.
$$

Since $r>j$ throughout the input ranges shown below, this increases in $s$ and the first terminal time, and decreases in the second. Negative trial values are excluded. Zero is feasible whenever the resulting continuous range crosses zero. Positive $R$ follows from $r>j$.

|$(\alpha,h)$|Loss clock $r$ at $B=0$|Minimum $b$ for loss clock|Minimum bare time (ms)|Common PS $R$ with BoB at reference time|With $G(t)$|
|---|---:|---:|---:|---:|---:|
|$(1,1)$|6.360–10.222|0.418|5.585|11.08–14.26|7.61–8.78|
|$(1,4/3)$|4.954–7.962|0.218|2.912|16.25–26.86|11.17–13.76|
|$(4/3,4/3)$|4.575–7.353|0.136|1.948|17.54–31.32|12.06–14.84|

The reference time uses the source's PS BoB input 0.5 ms at 13 kg/mol, converted to $0.5(16/13)^2=0.7574$ ms **assuming fixed segmental friction and Gaussian Rouse scaling**. This is an illustrative calibration. The minimum times do not use that conversion. The last two columns come from directly intersecting the two $R$ intervals in (3). Thus at $h=4/3$ the BoB clock permits the simulation witness at both displayed dilutions, whereas the modulus clock permits a common PS value outside the nominal simulation interval. The loss clock fails even the PS-only test at reference time. Transferring $R$ across chemistries is an extra hypothesis. Varying exponents here holds tabulated arm estimates fixed, without rerunning BoB.

How large a change in hopping power would rescue the loss clock? At the reference time let $b_*=3Z^3J(z_1)\tau_e/3200$, the largest possible $b$. Since $r>j$ we need $s>1$. Hence

$$
(29/26)\,14\,(F_2/F_1)^{2h}\le
\frac{4.0625/j-b_*}{1-b_*}.
$$

The 14 comes from $0.7/0.05$. This requires $h\ge1.53633$ for $\alpha=1$ and $h\ge1.43343$ for $\alpha=4/3$, rounding down. Both exceed the fully dilated value in their own scenarios. A hop tube between the bare and dilated tubes cannot accomplish this under that calibration.

The source already flags a weakly entangled PS732 loss peak and an incompletely attained PS742 terminal regime. Measuring a bare linear-chain time independently, extending the terminal window and timing arm relaxation separately would distinguish a biased clock from failure of common mobility.

## 4. A spacing prediction

With fixed $M_b,M_a$ and regularly spaced arms of mean mass spacing $\ell=M_b/q$, $F=(1+M_a/\ell)^{-1}$. For common $R$ and chain term, the local slope of (3) is

$$
\frac{d\log\tau_d}{d\log q}
=-\alpha(1-F)\frac{zJ'(z)}{J(z)}
+(1-b)\left[1+\frac{d\log\tau_a}{d\log q}-2h(1-F)\right],
$$

with $b$ now the sample's chain fraction. For $z\ge 3$ both $J$ and $J'$ are positive by substitution and differentiation. With a spacing-independent arm time, the arm contribution inside the bracket of (3) peaks at $\ell=(2h-1)M_a$ for $h>1/2$. Beyond that density the full terminal time must decrease for positive $\alpha$ while the entangled rescaling remains valid. For $h=4/3$ and $M_a=25.7$ kg/mol this boundary is 42.8 kg/mol. An increasing terminal time there would require a sufficiently increasing arm time or a change of model assumptions. More quantitatively, for $\alpha=h=4/3$, nondecreasing terminal time requires

$$
\frac{d\log\tau_a}{d\log q}\ge
(1-F)\left(2h+\frac{\alpha zJ'(z)}{(1-b)J(z)}\right)-1.
$$

Even at the most permissive $b=0$, the threshold slopes are 0.397 and 1.061 (rounded) for a local density series about PS732 and PS742 respectively, holding the corresponding arm mass fixed. The two PS rows change both length and spacing and cannot test this derivative alone.

The model gives no microscopic arm-time law, spacing-disorder correction or independent determination of $\alpha$. The [original review](https://arxiv.org/pdf/1505.02673) and [later short-arm simulations](https://link.springer.com/article/10.1007/s11249-021-01432-y) motivate treating those limits separately. Reproduce the interval calculations with **python check.py** and compare with [saved output](check_output.txt). See [work record](log.md).
