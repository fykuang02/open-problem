# A local transverse instability test for a row of double-dressed NaCs droplets

[Zhang et al.](https://arxiv.org/pdf/2507.15208) report two to four droplets along $x$ for slow ramps to positive ellipticity, and trap frequencies in Hz of $15(2),27(2),53(4)$ along $x,y,z$. [Ciardi et al.](https://arxiv.org/pdf/2606.30589) discuss fragmentation into disks narrow along $x$ and metastability. [Melero et al.](https://arxiv.org/pdf/2607.06130) include angular terms in the core. The general possibility of transverse buckling in a dipolar chain is familiar, see [Astrakharchik et al.](https://arxiv.org/abs/0806.0039). Here the angular dependence of the interaction and a **local three-lobe test** lead to a quantitative exclusion independent of spacing and of the number of other lobes. A second test compares scale responses to a microscopic core and to a local fluctuation term.

## Result

Use the compensated positive-ellipticity model with pair energy
$$
 V(\mathbf r)=D(x^2-y^2)/|\mathbf r|^5+A(\hat{\mathbf r})/|\mathbf r|^6,\qquad D>0 .
$$
The first term is Eq. (2) of Ciardi et al. with $D=C_3\sin(2\xi)$. The second allows the angular dependence of Eq. (3) of Melero et al. The trap is harmonic. For the opposite sign interchange the repulsive and attractive axes, transforming the trap and core too.

Consider a straight row along $x$. In the point-lobe approximation keep the dipolar interaction between centers, neglect overlap and the interlobe core, and assign mass $m$ per molecule. For any three consecutive lobes with populations $n,\nu n,n$ and arbitrary positive spacings, a necessary condition for a local energy minimum is
$$
 \boxed{\frac{\omega_y^2}{\omega_x^2}\ge \frac73\frac{\nu+2}{\nu+1/16}.} \tag{1}
$$
For equal populations the right side is $112/17\simeq6.588$, versus the nominal $3.24$ for the quoted trap. Even $(29/13)^2\simeq4.976$ is smaller (an illustrative pair of frequencies, without a statistical interpretation). At nominal frequencies the middle lobe would have to be at least $5357/1088$ times as populous as either equal neighbor. The two-lobe point model instead needs just $\omega_y^2/\omega_x^2\ge7/3$ for this transverse test.

The many-body version below retains a strict exclusion at the nominal frequencies for equal reference populations with four normalized errors each at most $1/6$. These errors include kinetic stress in the bridges and directional curvature of the **actual** pair energy. Thus observing three peaks alone does not imply instability. Broad disks may be far from the center limit.

## Derivation with arbitrary other lobes

Write the successive gaps as $a,b$, $S=a+b$, $A_j=a^{-j}+b^{-j}$. Move the three centers axially with velocities $(-1,0,1)$ and leave all others fixed. Stationarity gives
$$
 m\omega_x^2 n S\le F_0=3Dn^2(\nu A_4+2S^{-4}).
$$
Any exterior lobe contributes a nonnegative derivative of the pair energy: it is closer to the approaching outer center of the triple than to the receding one. The equality for an isolated triple thus becomes an inequality in the stated direction.

Next move the same three centers parallel to $y$ with velocities $(1,-2/\nu,1)$, holding all others fixed. Since
$$
 \partial_{yy}V_{\rm dip}(x,0,0)=-7D/|x|^5 ,
$$
exterior lobes can only further destabilize this test. Nonnegative curvature requires
$$
 m\omega_y^2 n(2+4/\nu)\ge B_0=7Dn^2\nu(1+2/\nu)^2 A_5.
$$
Dividing gives (1) because $S A_5\ge2 A_4$ by inverse ordering of the gaps and their inverse fifth powers, and $A_4\ge32 S^{-4}$ by convexity. Both become equalities for $a=b$. For two lobes the relative axial force balance and the relative transverse curvature involve the same reduced mass and the coefficients 3 and 7, yielding the stated two-lobe test. A nonnegative test does not prove a ground state.

## An exact many-body version with measurable residuals

Let $\Psi$ be a normalized bosonic ground state with finite form energy. Assume a positive smooth angular core bounded away from zero, or a regularized potential for which the variations below are integrable. Write $x_i$ for the first coordinate, $\Delta f=f(x_i)-f(x_j)$ in a pair, and
$$
 T_\alpha[w]=\frac{\hbar^2}{m}\int \sum_i w(x_i)|\partial_{\alpha_i}\Psi|^2\,d^{3N}\mathbf r.
$$
Use real smooth bounded profiles $f,g$ with bounded derivatives through order three. Choose plateaus at the three nominal centers with the axial and transverse values above, zero on other lobes, and interpolate through the valleys. Define
$$
 X=\left\langle\sum_i x_i f(x_i)\right\rangle,\qquad
 G=\left\langle\sum_i g(x_i)^2\right\rangle ,
$$
$$
 F=-\left\langle\sum_{i<j}\Delta f\,V_x(\mathbf r_i-\mathbf r_j)\right\rangle+
 T_x[f']-\frac{\hbar^2}{4m}\left\langle\sum_i f'''(x_i)\right\rangle,
$$
$$
 B=-\left\langle\sum_{i<j}(\Delta g)^2 V_{yy}(\mathbf r_i-\mathbf r_j)\right\rangle-
 T_y[(g')^2].
$$
The exact necessary conditions are
$$
 m\omega_x^2 X=F,\qquad m\omega_y^2 G\ge B . \tag{2}
$$

Indeed push all particles by $x\mapsto x+t f(x)$ with the inverse square-root Jacobian on the transported wavefunction. The first derivative of kinetic energy is $-T_x[f']+(\hbar^2/4m)\langle\sum_i f'''(x_i)\rangle$ by the product rule and integration by parts. The other terms give the derivatives of the trap and pair energy. For the second test use $y\mapsto y+t g(x)$, a volume-preserving shear. The only modified kinetic derivative is $\partial_x-tg'(x)\partial_y$ per particle. Its contribution to the second variation is $T_y[(g')^2]$. The potential terms now yield (2). These maps preserve permutation symmetry and are bi-Lipschitz for small $t$. Pair differences of the profiles are $O(|\mathbf r_i-\mathbf r_j|)$ so even the differentiated core terms are bounded by a constant times the original inverse sixth power. This justifies the variations by domination. No orbital ansatz or preassigned membership of particles in lobes was used.

For reference parameters $n,\nu,a,b$ test the four one-sided inequalities
$$
 X\ge(1-\alpha)nS,\quad F\le(1+\beta)F_0,\quad
 B\ge(1-\gamma)B_0,\quad G\le(1+\delta)n(2+4/\nu),
$$
with errors in $[0,1)$. By (2), multiply the right side of (1) by
$$
 \frac{(1-\alpha)(1-\gamma)}{(1+\beta)(1+\delta)} .
$$
At common error $1/6$ and $\nu=1$, the resulting threshold is $2800/833\simeq3.361>3.24$. At common error $1/20$ it still exceeds $(29/13)^2$. The errors require one- and two-body densities and kinetic stresses, for example from an in-trap ground-state calculation. A narrow valley in a time-of-flight image cannot bound them. If a row is stable with small $\alpha,\delta$, (2) sets a minimum necessary deviation in the directional interaction or stress from the center model.

## Separating the dilation costs of two stabilization models

For an independent test consider **trial-state energies** under a uniform dilation of all coordinates by $r^j$, $r>1$, with microwave couplings fixed. Let $U$ be the undilated harmonic energy and put $W_j=E_j-U r^{2j}$. For the inverse-power microscopic Hamiltonian above,
$$
 W_j=T r^{-2j}+V_3 r^{-3j}+V_6 r^{-6j}.
$$
Here $V_6$ includes the full angular core and all correlations of the original state. In a local extended Gross–Pitaevskii functional of the kind discussed by [Kwak et al.](https://arxiv.org/abs/2608.19180), suppose the energy consists of kinetic, harmonic, contact plus dipolar, and a fixed positive local term proportional to $\int n^{5/2}$. The same expression then has final power $p=9/2$ in place of 6 since the density scales as $r^{-3j}$. The kinetic and degree-three coefficients may differ between descriptions.

Form
$$
 R_j=W_{j+2}-(r^{-2}+r^{-3})W_{j+1}+r^{-5}W_j .
$$
The lower powers cancel exactly, leaving $V_p r^{-pj}(r^{-p}-r^{-2})(r^{-p}-r^{-3})$. Thus $R_1/R_0=r^{-p}$ for a nonzero last term. At $r=6/5$ the predictions are about $0.335$ and $0.440$. If each $W_j$ has error at most $\epsilon$, each $R_j$ has error at most $\epsilon(1+r^{-2})(1+r^{-3})$. A more efficient exact theory-side test uses stationarity at $j=0$, which gives $2U=2T+3V_3+pV_p$ and hence $(p-3)V_p=2U-3W_0+T$.

These are comparisons for dilation of a fixed state and its short-range structure. They do not identify the relaxed equation of state: microscopic pairs may readjust during slow compression. The distinction can be used in simulations by comparing the scaled trial energy with a separately relaxed state at the same size. No inference of the binding transition order, actual equilibrium profiles or absolute density follows without those data.

## Research record

[PC-3364](https://openrsi.foundation/openrsi-physics/commons/p/PC-003364/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Rational comparisons cover 1936 spacing and population choices and two error budgets. Finite differences check transverse curvature and synthetic energies check the four-scale filter.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
