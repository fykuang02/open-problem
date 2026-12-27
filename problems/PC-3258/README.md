# PC-3258 · Which non-Gaussian cages can lower the HNC arrest density?

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003258/) · [Work record](log.md) · [Calculation](check.py) · [Numerical output](check_output.txt)

**Partial result.** I extend the fixed-shape, one-scale spinodal of [Mangeat and Zamponi, Eq. (30)](https://arxiv.org/pdf/1510.03808) in two ways. A distribution of Gaussian widths shared across replicas **cannot lower** the arrest threshold in this approximation, regardless of its breadth. For a genuinely non-Gaussian cage obtained by redrawing the width within each cage, I give a bound for arbitrary bounded width mixtures and compute the shift for two binary mixtures. They raise the threshold in $d=8,9,11$. An explicit narrower-than-Gaussian family lowers it by about 0.010–0.011 at the tested shape, removing only 5.6–6.7% of the discrepancy with published central fits.

The HNC liquid is solved at each density and used unchanged across shapes. These are constrained spinodals. No fit of a cage shape to trajectories or extremization over all molecular densities is assumed.

## 1. Simulation target and interpretation

[Charbonneau, Hu, Kundu and Morse, Eqs. (12)–(13), Table II and Fig. 6](https://arxiv.org/pdf/2111.13749) give the following liquid-side estimates, using a power law for diffusivity with free exponent. They specify the high-density fit window by $\widehat\varphi>(1+\widehat\varphi_d)/2$ and discuss excluding the Stokes–Einstein breakdown regime. I use their reported fits directly. The lower cutoffs here are computed from their central values.

| $d$ | Fit $\widehat\varphi_d$ | Exponent | Lower cutoff | Gaussian calculation | Excess |
|---:|---:|---:|---:|---:|---:|
| 8 | 2.087(10) | 2.02(9) | 1.5435 | 2.2350 | 0.1480 |
| 9 | 2.225(5) | 2.05(3) | 1.6125 | 2.4029 | 0.1779 |
| 11 | 2.53(3) | 2.22(15) | 1.765 | 2.7279 | 0.1979 |

The Gaussian column is my numerical baseline. The fitted quantities describe avoided arrest. Agreement of liquid pressure at $d=13$ alone cannot calibrate the shape of the displacement law or its arrest threshold.

[Hard-sphere cage measurements around Fig. 3](https://arxiv.org/pdf/1205.4057) show broad tails even at the individual-cage level. This motivates separating a non-Gaussian law *within* each cage from a distribution *among* Gaussian cages. The [fluctuation study in minimally structured models](https://arxiv.org/pdf/2312.07643) and [Mari–Kurchan Gaussian calculation](https://arxiv.org/pdf/2304.11100) concern different liquid structure. I do not transfer their non-Gaussian parameters to hard spheres. The [replica mismatch mechanism of Ikeda and Zamponi](https://arxiv.org/pdf/2607.26793) changes how many replicas participate in a molecule. Here all replicas participate.

## 2. One-scale extension at fixed pair structure

Set the hard-sphere diameter to one, $V_d=\pi^{d/2}/\Gamma(1+d/2)$, $h=2^d\varphi/d$ and number density $\rho=dh/V_d$. Fix $g_h(r)$ from ordinary liquid HNC. Use the product pair ansatz and the same first correction in the ring expansion as [Mangeat and Zamponi, Eqs. (5)–(18)](https://arxiv.org/pdf/1510.03808). Change only the molecular one-body density to
$$
 \rho_m(\bar x)=\rho\int dX\,\mathbb E_s
 \prod_{a=1}^m P_{A,s}(x_a-X),\qquad
 P_{A,s}(u)=A^{-d/2}P_{1,s}(u/\sqrt A).
$$
The tag $s$ is drawn once per molecule, independently between molecules. A deterministic non-Gaussian shape needs no tag. I take even isotropic shapes, with unconditional variance $A$ per coordinate. The shape, tag law and relative weights are fixed as $A$ changes.

**Ideal contribution.** At fixed $x_1$ the joint density divided by $\rho$ is a probability density in the $m-1$ relative vectors. It rescales by $A^{-d(m-1)/2}$. Thus its ideal entropy has exactly the $A$ dependence $d(m-1)\log A/2$. This dimensional identity holds at integer $m$ and I continue the explicit scale factor to $m$ near one, as in the replica prescription. The shape-dependent constant matters for variation of shape and complexity. It drops out of the scale derivative alone.

**Interaction contribution.** For two tags let $K_{A,st}=P_{A,s}*P_{A,t}$ be the law of the difference of independent displacements. Integrating each replica first at fixed tags replaces the Gaussian term of Eq. (10) by
$$
 Q_m=\mathbb E_{s,t}\big[(K_{A,st}*g_h^{1/m})^m\big]-g_h .
$$
The order of averaging and the power is essential. As in Eq. (18) the entropy correction per molecule is $\rho\int Q_m/2$. At $m=1$, $\int Q_1=0$ by normalization, with constant backgrounds subtracted before integration. Write $q_{st}=K_{A,st}*g_h$. Then
$$
 \left.\partial_m\int Q_m\right|_{m=1}
 =\int\big[\mathbb E_{s,t}q_{st}\log q_{st}-g_h\log g_h\big].
$$
Here $0\log0=0$. The second term arises from differentiating the liquid power inside the convolution. Differentiate the total entropy in $\log A$, divide by $(m-1)d/2$ and take the limit. The constrained spinodal criterion is
$$
 1=h\max_A F(A,h),\qquad
 F=-\frac1{V_d}\int d^dr\,\mathbb E_{s,t}
 [(\partial_{\log A}q_{st})\log q_{st}].
 \tag{1}
$$
The maximizing scale is reoptimized for each shape. I assume the integrals and derivatives converge and the integration by parts below has no boundary term, as for a bounded short-range liquid correlation convolved with finite positive-width Gaussian mixtures. The replica approximation itself is not a controlled exact finite-dimensional free energy.

## 3. Two bounds for arbitrary variance mixtures

Let $G_A$ be a centered normal with covariance $AI$, and $q_t=G_{2t}*g_h$ for a heat time $t$. Suppress $h$. The heat equation and integration by parts give
$$
 F_G(t)=\frac{t}{V_d}\int\frac{|\nabla q_t|^2}{q_t}.
$$

**Shared variance (S).** Choose $P_{A,s}=G_{As}$ with $s>0$, $\mathbb E s=1$. For independent tags $s,s'$ put $T=(s+s')/2$. In Eq. (1) the result is
$$
 F_S(A)=\mathbb E F_G(AT)\le\sup_{t>0}F_G(t).
 \tag{2}
$$
Consequently at every density failing the Gaussian test $h\sup F_G<1$, this family also fails. The infimum of densities passing cannot move down. No monotonicity in density is needed. This argument holds for unbounded positive tags too when the averages and derivatives exist. It depends on independent, structure-blind tags and a common scaling of all variances.

**Independently redrawn variance (I).** Now choose the same deterministic shape $P_A=\mathbb E_s G_{As}$ for every molecule. Tags are redrawn for each replica independently. The smoothed pair input is $\bar q=\mathbb E q_{AT}$ and
$$
 F_I(A)=\frac1{V_d}\int
 \frac{\nabla\bar q\cdot\mathbb E[t\nabla q_t]}{\bar q},
 \qquad t=AT.
$$
Averaging the Gaussian $F_G$ directly would implement S instead. The difference $F_I-F_S$ is the $\log A$ derivative of
$V_d^{-1}\int[\mathbb E q_t\log q_t-\bar q\log\bar q]$. Convexity controls the sign of this integral, not of its derivative.

Suppose $T_-\le T\le T_+$ with $T_->0$, and let $\kappa=T_+/T_-$. Then
$$
 F_I(A)\le
 \frac{2+\sqrt\kappa+1/\sqrt\kappa}{4}\,\mathbb E F_G(AT).
 \tag{3}
$$
Indeed use $4a\cdot b\le|\sqrt{\tau}\,a+b/\sqrt{\tau}|^2$ for $a=\nabla\bar q$, $b=\mathbb E[t\nabla q_t]$. Weighted Cauchy–Schwarz with weight $q_t$ yields
$$
 F_I(A)\le \mathbb E\left[\frac{(t+\tau)^2}{4t\tau}F_G(t)\right].
$$
Set $\tau=A\sqrt{T_-T_+}$ and bound the factor by its endpoint value. This proof allows a hard core and an oscillatory pair distribution. It requires no common sign of the radial gradients.

If the single-particle variance factors lie in $[1-b,1+b]$, the factor in (3) is at most $(1+1/\sqrt{1-b^2})/2$. For a Gaussian score $Y=h\sup_t F_G(t)<1$, reaching unity therefore requires
$$
 b\ge b_{\min}=\sqrt{1-(2/Y-1)^{-2}}.
$$

| $d$ | $Y$ at central fit | Necessary $b_{\min}$ | $Y$ at fit plus quoted error | Necessary $b_{\min}$ there |
|---:|---:|---:|---:|---:|
| 8 | 0.87883 | 0.621 | 0.88665 | 0.605 |
| 9 | 0.87405 | 0.630 | 0.87743 | 0.624 |
| 11 | 0.88910 | 0.600 | 0.90544 | 0.562 |

For example, a variance ratio at most three gives a multiplier at most 1.07736. With these numerical inputs this fails even at the upper comparison points. This is a necessary-condition test at those densities. The continuum inequality uses the global supremum. The numerical application uses a finite search for that peak, detailed below, without interval certification.

## 4. Finite shape changes and a local derivative

Use $\alpha(U)=d\langle |U|^4\rangle/[(d+2)\langle |U|^2\rangle^2]-1$ and distinguish the displacement $U$ from a cage center from the displacement $U_1-U_2$ between two replicas of a particle.

- **G** is Gaussian.
- **I** and **S** take $s=1\pm b$ with equal probabilities. The pair scale $T$ then has weights $(1,2,1)/4$ on $(1-b,1,1+b)$. Both give $\alpha(U)=b^2$. Their two-replica displacements have $\alpha=b^2/2$ for I and $\alpha=b^2$ for S, since conditional on the variances the difference is Gaussian with variance equal to their sum.
- **M** is a shared-width law chosen to *match I's entire two-replica displacement density* at every fixed $A$. Give each molecule a shared variance factor with the law of $T$ from I. Then both I and M yield $\mathbb E_T G_{2AT}$ for that displacement. For a pair of different particles in M, the factor in (2) is instead the mean of two draws of $T$, giving weights $(1,4,6,4,1)/16$ at $1+jb/2$, $j=-2,\ldots,2$. This distinction matters for using self-displacement data as input. The I and M spinodals below are close but different even though their scaled two-replica distributions agree.
- **N** tests negative excess kurtosis. Let $U=\sqrt{1-b}\,X+\sqrt b\,Y$ with independent $X\sim G_A$ and $Y$ uniform on the sphere of radius $\sqrt{dA}$. Then $\alpha(U)=-2b^2/(d+2)$, by adding fourth cumulants. Use independent $U$ in every replica and $b=0.9$. This deliberately strong narrowing tests the opposite sign. It does not reproduce the reported broad tails.

The table reports changes in $h_d$ relative to the Gaussian baseline. Values use the 192-core-point calculation. Digits are retained for comparing paired calculations, not as accuracy guarantees.

| Cage and parameter | $d=8$ | $d=9$ | $d=11$ |
|---|---:|---:|---:|
| I, 0.4 | +0.00960 | +0.01109 | +0.01412 |
| S, 0.4 | +0.01678 | +0.01940 | +0.02480 |
| M, 0.4 | +0.00811 | +0.00937 | +0.01197 |
| I, 0.8 | +0.04462 | +0.05141 | +0.06500 |
| S, 0.8 | +0.09612 | +0.11194 | +0.14459 |
| M, 0.8 | +0.04036 | +0.04683 | +0.06015 |
| N, 0.9 | −0.00985 | −0.01032 | −0.01108 |

N gives thresholds $2.2251,2.3926,2.7168$. The fractions removed, $-(h_N-h_G)/(h_G-h_{\rm fit})$, are respectively 6.66%, 5.80% and 5.60%. Neither I nor N was optimized to match the data. In particular, the larger binary width ratio of nine lies outside the useful exclusion range of (3) and was evaluated directly.

### Perturbation near a Gaussian

For an independent-replica shape with single-coordinate variance $A$, consider a deformation whose characteristic function at wave number $k$ has the expansion
$$
 \widehat P_A(k)=e^{-Ak^2/2}
 [1+\epsilon(Ak^2)^2/8+o(\epsilon)] .
$$
Here $\epsilon$ is the leading single-displacement $\alpha$ and the expansion must remain valid under the integrations and scale derivative. This is a restriction on the whole deformation. A small measured fourth cumulant alone does not imply it. For I this follows by expanding $\cosh(bAk^2/2)$ with $\epsilon=b^2$. For N use the spherical characteristic function below with $\epsilon=-2b^2/(d+2)$.

Set $q=q_A=G_{2A}*g_h$, $W_j=A^j\partial_A^j q$. Squaring the multiplier to convolve two independent particles gives $q+\epsilon W_2/4+o(\epsilon)$. Since $\partial_{\log A} W_2=2W_2+W_3$, Eq. (1) gives
$$
 F_\epsilon\big|_0=-\frac1{4V_d}\int d^dr\,
 \left[(2W_2+W_3)\log q+\frac{W_1W_2}q\right].
$$
For a nondegenerate interior maximizing scale and a simple threshold crossing,
$$
 \left.\frac{dh_d}{d\epsilon}\right|_0
 =-\frac{h_G F_\epsilon|_0}{\partial_h(h F_G)}
 \quad\text{at the Gaussian peak and threshold}.
$$
The derivative of the optimizing scale cancels by stationarity. The density derivative **includes** the change of HNC structure with $h$, exactly the same liquid prescription on both sides.

| $d$ | $F_\epsilon$ | $\partial_h(hF_G)$ | $dh_d/d\epsilon$ |
|---:|---:|---:|---:|
| 8 | −0.02247 | 0.85903 | +0.05846 |
| 9 | −0.02082 | 0.74060 | +0.06757 |
| 11 | −0.01828 | 0.57910 | +0.08612 |

Thus positive kurtosis along this particular fourth-order perturbation raises the threshold locally. At $b=0.01$ finite differences from I and N give $F_\epsilon$ within $2\times10^{-5}$ of the analytic derivative on the fine grid. No extrapolation of the linear formula to large $\epsilon$ was used.

## 5. Numerical method and checks

Run **python -I -B -X utf8 check.py** with NumPy and SciPy installed. No external data files are required. The script prints library versions, roots, maximizing widths, closure residuals and refinement checks.

**Liquid.** With total correlation $H=g_h-1$, direct correlation $c$ and indirect correlation $\gamma=H-c$, solve
$$
 H=\mathbf 1_{r>1}e^\gamma-1,\qquad
 \widehat\gamma=\rho\widehat c^2/(1-\rho\widehat c).
$$
I use the radial Fourier convention of [Mangeat and Zamponi, Eq. (16) and Sec. V](https://arxiv.org/pdf/1510.03808), with Bessel-zero quadrature. For $\nu=d/2-1$, let $\lambda_i$ be the positive zeros of $J_\nu$, $z=\lambda_{N+1}$, $w_i=|J_{\nu+1}(\lambda_i)|$, $r_i=R\lambda_i/z$, $k_i=\lambda_i/R$. Choose $R$ to put contact halfway between nodes $n$ and $n+1$. The approximate involution in scaled variables is
$$
 T_{ij}=\frac{2 J_\nu(\lambda_i\lambda_j/z)}{z w_i w_j},
 \qquad W_{r,i}=r_i^\nu/w_i,\qquad
 W_{k,i}=(2\pi)^{d/2}(R^2/z)\,w_i/k_i^\nu .
$$
The forward transform is $W_k T W_r$ with diagonal weights and the inverse is approximated by $W_r^{-1} T W_k^{-1}$. The radial measure $r^{d-1}dr$ has weights $2R^2 W_r^2/z^2$. The iteration accelerates the residual of $\gamma$ with a least-squares history and reuses the previous converged solution. The stopping criterion is $\|W_r(\gamma_{\rm new}-\gamma)\|_2/\max(1,\|W_r\gamma\|_2)<10^{-10}$ before mixing. A nonpositive Ornstein–Zernike denominator aborts the run.

**Smoothing.** Work on $H$ and restore the constant background after transforming back. For Gaussian scale $t$, multiply by $e^{-tk^2}$ and by $-tk^2e^{-tk^2}$ for its log derivative. For N, put $y=Ak^2$, $x=\sqrt{db y}$ and
$$
 \Psi_d(x)=\Gamma(d/2)(2/x)^\nu J_\nu(x).
$$
This is the spherical average of a plane wave, obtained by integrating the direction cosine with weight $(1-u^2)^{(d-3)/2}$. The pair multiplier is $e^{-(1-b)y}\Psi_d(x)^2$. Differentiating using $\Psi_d'(x)=-x\Psi_{d+2}(x)/d$ gives the second row in the code. Clip $q$ from below at $10^{-14}$ only for taking its logarithm. In the shape derivative omit $q<10^{-10}$ where division is numerically unstable.

**Root search.** For each trial $h$ solve HNC and maximize (1) in $\log(d^2 A)$ with $0.01\le d^2 A\le2$. Bracket the density root in $[h_{\rm fit},h_{\rm fit}+0.5]$. At each fine-grid root a separate 49-point geometric scan brackets the same peak. For the central-fit Gaussian score I also sampled $0.002\le d^2 A\le4$ on 101 log-spaced points. I interpret the located branch as the continuation of the Gaussian cage spinodal. These checks cannot certify global uniqueness of the maximum or density root.

**Resolution.** For $N=6n$ compare $n=96,144,192$ and at $n=144$ compare $N=6n$ against $8n$. Maximum changes over the eight shapes are:

| $d$ | Roots 96→144 | Roots 144→192 | Shifts 144→192 | Roots from box change | Shifts from box change |
|---:|---:|---:|---:|---:|---:|
| 8 | 0.00302 | 0.00108 | 0.000268 | 0.000043 | 0.000028 |
| 9 | 0.00366 | 0.00130 | 0.000333 | 0.000012 | 0.0000033 |
| 11 | 0.00506 | 0.00181 | 0.000513 | 0.0000005 | 0.0000005 |

**Independent smoothing check.** At each central fit and its Gaussian maximizing $A$, I also spline-interpolate $g_h$ outside contact and integrate the radial Gaussian kernel
$$
 q_t(r)=\int_1^\infty du\,g_h(u)\frac{u}{2t}
 \left(\frac ur\right)^\nu e^{-(u-r)^2/(4t)} e^{-x}I_\nu(x),
 \qquad x=\frac{ur}{2t}.
$$
For $\partial_r q_t$, replace $I_\nu$ by $(uI_{\nu+1}-r I_\nu)/(2t)$. Evaluate the gradient formulas in Section 3 for G, I and S at $b=0.8$ where applicable. Using 384 Simpson panels on each of $1\le u\le4.55$ and $0.05\le r\le3.55$, the largest absolute difference from the spectral $F$ is 0.00034. This cross-check uses the same HNC solution and is independent only at the convolution and differentiation stages.

## 6. What the comparison excludes

The shared-tag obstruction (2) and bounded-mixture inequality (3) are analytic. The signs and magnitudes for the selected shapes use the numerical HNC branch. Together they disfavor a simple width-mixture explanation of the excess. Even knowing the entire scaled self-displacement density leaves the choice between I and M open. Conditional cage measurements could constrain that choice.

A free variation over the shape would require the shape-dependent ideal replica entropy and a stationarity test in the new direction. Cage shape could also correlate with local structure. Neither effect is included. The results leave open whether a different non-Gaussian ansatz, corrections to the pair approximation or systematic shifts in the liquid-side dynamical fit account for the remaining difference.
