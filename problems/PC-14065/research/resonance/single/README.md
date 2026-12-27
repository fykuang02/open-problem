# A single-scale reduction to circular polarization and separated internal momenta

[Two-input witness](../../deeper/charge/README.md) · [Box estimates](../../further/bound.md) · [Joint spectral notation](../../advance/band.md)

Consider one time scale $s$ of the two-box argument for the infinite, tracial spin-half XXX chain. We prove two restrictions without a mixing hypothesis. The part of the input multiplier that cancels by exchange at opposite frequencies has a small output spectrum. Also the entire contribution from correlations with nearby **internal** momenta is small, including the diagonal of a smooth momentum partition. Both bounds apply before summing in $s$. A coherent contribution from many separated momenta remains possible.

## 1. Fields and conventions

Write $S_i^a=\sigma_i^a/2$, $H=\sum S_i\cdot S_{i+1}$, $U_v$ for evolution, $\tau_n$ for spatial translation and $B_i(s)=\int_0^s U_v(S_i\times S_{i+1})\,dv$. Cross products are formed with Jordan multiplication $X\circ Y=(XY+YX)/2$. In particular $X\times Y=-Y\times X$, also for complex fields. Let
$$
 C_i=u^{-2}\sum_{a,b=0}^{u-1} B_{i+1+a+b}(s),\qquad
 E=(U_sC)\times B+(U_sB)\times C-(U_sC)\times C.
$$
Work at site zero unless indicated. Use joint spectral variables $z=(q,\omega)$ with multipliers $e^{inq+iv\omega}$ for $\tau_n U_v$, and $Z=(k,\xi)$ for the output. Fix two smooth real even input filters $f_1,f_2$ as in the [two-input argument](../../deeper/charge/README.md), at comparable scales for the two legs.
$$
 |q|\asymp 1/r,\qquad |\omega|\asymp 1/h .
$$
Here $r,h\gg1$ and the rescaled filters have uniform smooth bounds. Write $D$ for the $z$ spin component of $E$ after applying $f_1$ to each first leg and $f_2$ to each second leg. Thus $D$ keeps the three terms together. Use an output band $\mathcal O$ contained in
$$
 |k|\le\kappa,\quad |\xi|\le 4/t,\qquad \kappa r\ll1,\quad h/t\ll1.
$$
Let $\Pi$ be the projection onto $\mathcal O$. Put $\Phi_L=L^{-1}|\sum_{j=0}^{L-1}e^{ijk}|^2\le L$. For fields $X,Y$ write $\Sigma_{X,Y}$ for the joint cross spectral measure, $\Sigma_X=\Sigma_{X,X}$. Define the pair measure of any such quadratic field by replacing the underlying linear spins with a real centered Gaussian family having identical two-point covariances and extending the filters complex linearly. Define the connected measure as full minus pair. This agrees with subtraction of the two-point products in each ordered trace since two-factor traces of the original Hermitian spins are real symmetric. Cross-axis covariances vanish by rotations. All fields below have zero mean in both models.

## 2. The exchange estimate at one time scale

On the input support continuity gives the exact transfer multiplier on the spin field
$$
 a_s(z)=\frac{e^{is\omega}-1}{e^{-iq}-1},\qquad
 c(q)=u^{-2}\sum_{a,b=0}^{u-1}e^{i(1+a+b)q}.
$$
Here $c$ is the smoothing multiplier applied to the transfer. With $z'=(q',\omega')$, the input symbol of $D$ on a Jordan spin cross product is
$$
 M(z,z')=e^{is\omega}f_1(z)a_s(z) f_2(z')a_s(z')
 \big[c(q)+c(q')-c(q)c(q')\big].
$$
By exchange only $M_{\rm a}(z,z')=(M(z,z')-M(z',z))/2$ contributes. Exactly at opposite inputs
$$
 M_{\rm a}(z,-z)=i r^2 m(z),\qquad
 m(z)=\sin(s\omega)\,f_1(z)f_2(z)
       \frac{|a_s(z)|^2}{r^2}\big[2\operatorname{Re}c(q)-|c(q)|^2\big].        \tag{1}
$$
Thus the spatial phase of a single shifted leg cannot give a separate leading term. The factor in brackets is real and even in $q$. Here the input filters are separately even in $q,\omega$.

Choose a real smooth bump $\chi(z)$ equal to one on both input supports and supported on a slightly enlarged pair of annuli with the same uniform smooth bounds. Write $\chi_+=1_{\omega>0}\chi$, $m_+=1_{\omega>0}m$, and define two complex vector fields by applying the following joint multipliers to $S$.
$$
 P_\pm=(\chi_+\pm m_+)(\tau,U)S,\qquad
 H_\pm=i r^2(P_\pm\times P_\pm^\dagger)^z,\qquad H_*=(H_+-H_-)/2 .
$$
The dagger acts componentwise. For $P=P_\pm$, the operator $i(P\times P^\dagger)^z$ is half the difference of two positive circular intensities,
$$
 \tfrac12\big[P^-\circ(P^-)^\dagger-P^+\circ(P^+)^\dagger\big],
 \qquad P^\pm=P^x\pm iP^y .
$$
The subscripts specify filters, and the superscripts specify spin polarizations. Polarizing the quadratic expression shows that the antisymmetrized symbol of $H_*$ at $(z,-z)$ is $ir^2m(z)$, since only the positive-frequency first leg contributes before antisymmetrization for $\omega>0$.

Define $\varepsilon_*=(u+r)\kappa+(s+h)/t$. We have in both the spin and the Gaussian models
$$
 \|\Pi(D-H_*)\|_2\le C r\,\varepsilon_*,
 \qquad \|D\|_2+\|H_+\|_2+\|H_-\|_2\le C r.                    \tag{2}
$$
In particular
$$
 \int_{\mathcal O}\Phi_L\,d|\Sigma_{D-H_*}^{\rm conn}|
       \le C L r^2\varepsilon_*^2,\qquad
 \int_{\mathcal O}\Phi_L\,d|\Sigma_D^{\rm conn}-\Sigma_{H_*}^{\rm conn}|
       \le C L r^2\varepsilon_* .                              \tag{3}
$$
The distinction matters for a signed spectrum, since the second estimate includes cross terms. In particular if the antisymmetric symbol vanishes at $(z,-z)$ then the first bound applies with zero comparison field.

### Proof of (2)

A smooth momentum cutoff of width $w$ centered at any momentum, with fixed rescaled derivative bounds, applied to one spin component has tracial fourth norm $O(\sqrt w)$. Its spatial coefficients have squared sum $O(w)$ by Parseval. At fixed time these spins are independent commuting signs divided by two in the tracial distribution, so the fourth moment bound follows by expansion or by splitting complex coefficients into real and imaginary parts. The same bound holds for the Gaussian model. Further space-time convolution by a kernel of bounded total variation preserves the estimate up to a constant.

For clarity, take a larger bump equal to one on the supports used above, still on annuli of the same orders. Denote the resulting vector field by $Z_0$. Its fourth norm is $O(1/\sqrt r)$ per component, using a spatial cutoff first and a uniformly integrable convolution kernel for the rest. In $D-H_*$ we can work entirely on $Z_0$. Each antisymmetrized symbol is a sum of a fixed number of terms $r^2 F(z)G(z')$. Their kernels have total variation bounded by a constant, and the first absolute moments in space and time are at most $C(u+r)$ and $C(s+h)$ respectively. Indeed the smooth cutoff times $1/[r(e^{-iq}-1)]$ has uniformly bounded derivatives after rescaling. The time phases are shifts by integer multiples of $s$ with bounded multipliers. Each factor $c$ or its conjugate is a probability average of shifts by at most $2u$. Products of a bounded number of these factors have the asserted bounds by convolution. Positive-frequency cutoffs are smooth on these annuli. For the smooth rescaled multipliers the kernel estimates follow by integration by parts in $rq$ and $h\omega$.

The sum of $F(z)G(-z)$ vanishes identically for the difference of the two antisymmetric symbols. For each term write $G$ using its kernel $g(n,v)$ on space-time (using measure notation if necessary). Inside the projected product, replace the shift $(n,v)$ of the second leg by its opposite on the first leg. The error is the projection of
$$
 (\tau_nU_v-1)\big[(\tau_{-n}U_{-v} F Z_0)\times Z_0\big]^z .
$$
Its second norm is bounded by $C(|n|\kappa+4|v|/t)/r$ by spectral localization of the output and tracial Hölder. The replaced products sum to zero by the multiplier identity. Integrating the errors against $r^2|g|$ proves the first part of (2), and the direct fourth norm bound proves the second. All operations also hold in the Gaussian space. Finally, on any measurable set, the total variation of a cross spectral measure is at most the product of the projected norms there, by summing over partitions and using Cauchy–Schwarz. This and $\Phi_L\le L$ give (3).

## 3. Eliminating nearby internal momenta

Fix either $P=P_\pm$ and $H_P=i r^2(P\times P^\dagger)^z$. Split $P$ smoothly into momentum cells $P_j$ of width $\kappa$ centered at $q_j=j\kappa$ by rescaling a fixed smooth compactly supported partition on the line. There is no wraparound for these small input momenta. Retain cells meeting the chosen input annuli, with
$$
 N=(r\kappa)^{-1},\qquad \#\{j\}\le C N .
$$
Only $|j-b|\le C_0$ can contribute to the output of $P_j\times P_b^\dagger$ on $\mathcal O$. Indeed the dagger reverses the momentum, and products have output momentum in the sum of the two supports, by applying the shifts to each input. This support rule follows by taking the Fourier distribution of the product under two independent shifts and restricting to the diagonal. Define
$$
 H_j=\frac{i r^2}{2}\sum_{|j-b|\le C_0}
      (P_j\times P_b^\dagger+P_b\times P_j^\dagger)^z.
$$
Consequently $\Pi H_P=\sum_j\Pi H_j$. The same equality holds for the Gaussian quadratic fields. The narrow-cell spin bound from Section 2 gives
$$
 \|P_j^a\|_4\le C\sqrt{\kappa},\qquad
 \|H_j\|_2\le C r^2\kappa=C r/N.                               \tag{4}
$$
For the first estimate apply the narrow spatial cutoff to the original spin first, then apply the multiplier of $P$ whose kernel has bounded total variation.

For every $\Delta\ge\kappa$, summing total variations for *individual* pairs gives
$$
 \sum_{||q_j|-|q_b||\le\Delta}
 \int_{\mathcal O}\Phi_L\,d|\Sigma_{H_j,H_b}^{\rm conn}|
 \ \le C Lr^2 \min(1,r\Delta).                                 \tag{5}
$$
Indeed each term is at most $C Lr^2/N^2$ by (4), and each cell has $O(1+\Delta/\kappa)$ neighbors counting both signs. For $||q_j|-|q_b||>C_1\kappa$ all pair contributions vanish, since the two groups have disjoint spatial supports even up to reversal and hence zero cross covariances at every space-time separation. This also bounds the *total* Gaussian contribution by $C Lr^2/N$. In particular the loss from summing $O(N^2)$ pairs can only come from genuinely connected terms. At $\Delta=C_1\kappa$ the saving in (5) is $O(r\kappa)$, before taking advantage of any signed cancellation.

## 4. A necessary separated-momentum contribution in the XXX problem

We give the quantifiers because a small bound on the diagonal alone does not exclude the presently allowed width powers. Assume the box-width envelope $W(s)\le C s^\nu$ on dyadic times, $\nu_c\le\nu\le0.6575$, with $\nu_c=0.657113111778886\ldots$. Use the output band of the [two-input theorem](../../deeper/charge/README.md), with $\kappa=L^{-1+\epsilon}$ for $0<\epsilon<0.01$. At its witnesses write
$$
 L=t^\lambda,\quad s=t^\beta,\quad r=t^\rho,\quad h=t^\gamma,\quad
 u=t^{\delta+o(1)},\qquad p=\beta-\nu+\lambda/2 .
$$
At every sufficiently large dyadic outer horizon one can take the filtered witness in that proof to be the **sum** $D$ used here, so that
$$
 \|\Pi[D]^L\|_2\ge t^{p-o(1)},                                  \tag{6}
$$
where $[\,]^L$ averages over $L$ consecutive sites. To check this, in the time-cancellation step keep all three products of $E$ together at the same scale and translation. Use the same smooth partitions on both occurrences of each first leg and on both occurrences of each second leg. The pairing lower bound there follows by the triangle inequality over the filter indices alone. The upper bounds used to constrain $\lambda,\beta,\gamma,\rho$ hold term by term with a factor of three in their sum, since at least one leg has the two-box smoothing. Thus (2)–(3) there still apply. The spectrally supported test has bounded second norm, giving (6) from the clipped pairing. This regrouping is important for (1).

Here are elementary uniform consequences of those input estimates. Write $c=5\nu-3$, $z=\lambda-(6-8\nu)\ge-o(1)$, so $\nu-\lambda/2=c-z/2$. All powers below allow $o(1)$ errors.
$$
 \begin{gathered}
 0.75\le\beta\le c/(1-\nu)<0.84,\qquad \gamma\le0.84,\qquad
 \delta<0.548,\qquad \lambda\ge0.74,\\
 \rho\le c-z/4+(2\nu-1)\beta<0.553,\qquad
 \rho-p\le 2c-2(1-\nu)\beta\le0.06125 .
 \end{gathered}                                                  \tag{7}
$$
For $\gamma>\beta$ the first inequality of (3) there gives $\gamma\le(\beta+c)/(2-\nu)$. The bound on $\rho$ uses $\nu\gamma-(\gamma-\beta)_+\le\nu\beta$ in the second inequality. The strict numerical upper bounds follow by inserting the endpoints. In particular $r\varepsilon_*\le t^{p-0.09+o(1)}$. Since the spatial average contracts the projected norm, (2) and (6) force one choice of $H_P$ to satisfy
$$
 \int_{\mathcal O}\Phi_L\,d\Sigma_{H_P}\ge L t^{2p-o(1)}.
$$
Here we used $L\|\Pi[H_P]^L\|_2^2=\int_{\mathcal O}\Phi_L\,d\Sigma_{H_P}$. The Gaussian term is negligible since $N\ge t^{0.17-o(1)}$ and $2(\rho-p)\le0.1225+o(1)$.

For $\Delta=t^{-0.13}/r$ we have $\Delta/\kappa\to\infty$. By (5), even the total variation from nearby absolute momenta is negligible. We conclude that
$$
 \sum_{||q_j|-|q_b||>\Delta}
  \operatorname{Re}\int_{\mathcal O}\Phi_L\,d\Sigma_{H_j,H_b}^{\rm conn}
 \ \ge L t^{2p-o(1)}.                                           \tag{8}
$$
Thus the remaining region involves **two different nearly opposite pairs**, with separated absolute momenta between the two pairs. The contribution is signed and positive in aggregate. At least $N^2 t^{-2(\rho-p)-o(1)}$ ordered cell pairs must have positive real part by (4).

At the critical upper growth exponent $\nu_c$, the pinning in the [two-input theorem](../../deeper/charge/README.md) gives $\rho=p+o(1)=0.5472617340\ldots+o(1)$, $\lambda=0.7430951058\ldots+o(1)$ and $\gamma=\beta+o(1)=0.8328272929\ldots+o(1)$. Now $\Delta=t^{-\eta}/r$ works for any fixed sufficiently small $\eta>0$. At least $N^2 t^{-o(1)}$ cell pairs are needed. The exchange error in the first bound of (3) saves $(s/t)^{2+o(1)}$ relative to $Lr^2$, and the nearby contribution for $\Delta=C_1\kappa$ saves $r\kappa\le t^{-0.188+o(1)}$. The same conclusions hold for an upper exponent without a constant at the endpoint by taking $\nu\downarrow\nu_c$ in the diagonal sequence in that theorem.

## 5. A sufficient test of internal momentum coherence

An alternative sufficient condition to exclude such witnesses is a bound on the separated pairs alone.
$$
 \left|\int_{\mathcal O}\Phi_L\,d\Sigma_{H_j,H_b}^{\rm conn}\right|
 \le t^{o(1)}\,\frac{Lr^2}{N^2}
      \big(1+||j|-|b||\big)^{-\theta},\qquad 0<\theta<1 .          \tag{9}
$$
At the critical exponent any fixed positive $\theta$ suffices. Indeed summation gives at most $t^{o(1)}Lr^2 N^{-\theta}$, contradicting (8). At $\nu=0.6575$ one may take $\theta=3/5$. The exponent difference in this case is at most
$$
 2(\rho-p)-\theta(\lambda(1-\epsilon)-\rho)
 \le (2+\theta)(c+(2\nu-1)\beta)-2\beta+2c-\theta\cdot0.7326+o(1)
 \le -0.00281+o(1).
$$
The expression decreases in $\beta$, so use $\beta\ge0.75$. The [arithmetic check](check.py) verifies these endpoint comparisons. Bound (9) is an additional dynamical hypothesis. The estimates here prove decay of the exchange remainder and the diagonal and nearby parts at one time scale. They leave open the separated, circularly polarized contribution (8) and give no increase of the unconditional width exponent.

## 6. Excluding concentration on narrow dispersion curves

There is also a consequence for the **two-point** dynamics on the resonant inputs, independent of a bound such as (9). Suppose the width has upper growth exponent $\nu_c$. Use the critical witness sequence of Section 4, with fixed $\epsilon<0.01$. Let $\mu_S$ be the joint spectral measure of $S_0^z$, and let $\mathcal R$ be the union of the two input supports in the $(q,\omega)$ plane. Its momentum projection lies in $|q|\asymp1/r$, and its frequency projection lies in $|\omega|\asymp1/h$.

Consider any finite family of nonnegative functions $\Omega_j(x)$ on the enclosing interval of $x=|q|$. The number of functions may depend on the witness. Assume their mutual separation at each $x$ is at least $10/t$ and each has Lipschitz constant at most $t^{o(1)}r/h$, uniformly in $j$. Write
$$
 \mathcal T=\bigcup_j
 \{(q,\omega)\in\mathcal R:\big||\omega|-\Omega_j(|q|)\big|\le1/(100t)\}.
$$
Then
$$
 \mu_S(\mathcal R\setminus\mathcal T)\ \ge\ r^{-1} t^{-o(1)} .     \tag{10}
$$
The whole enclosing momentum annulus has mass at most $C/r$ since the static spectral density is $1/4$ with respect to $dq/(2\pi)$. Thus the fraction outside the curves cannot be power-small. This conclusion does not assert a density in frequency.

To prove it, observe that the critical exponents give
$$
 t\kappa r/h=t^{1-\lambda(1-\epsilon)+\rho-\gamma}
             \le t^{-0.02+o(1)} .
$$
If two inputs in $\mathcal T$ have $|q_1+q_2|\le\kappa$, their absolute momenta differ by at most $\kappa$. For output $|\omega_1+\omega_2|\le4/t$ they must have opposite frequency signs because $h\ll t$. On the same branch their summed frequency then has magnitude at most $(2/100+o(1))/t$, below $1/(8t)$. On different branches it has magnitude at least $(10-2/100-o(1))/t$, above $4/t$. The same argument holds with doubled tube radius and doubled momentum tolerance. Consequently any product of two tube-restricted legs has zero pairing with the output-band test.

For detail with sharp tube restrictions, approximate the tube indicator on the input supports by smooth multipliers converging pointwise, uniformly bounded by one, supported in arbitrarily small open enlargements. Such approximations follow by smoothing the indicator of a shrinking neighborhood of the closed tubes. Each approximate leg is bounded for fixed cutoffs by integrable convolution on spins, and the support rule applies to the approximants by compact spectral support. They converge in second norm by dominated convergence. Their products converge in first norm and the clipped test is bounded, so the pairing still vanishes in the limit.

Use the clipped test from [the two-input proof, (5)](../../deeper/charge/README.md) with the three terms kept together as in Section 4. At the critical exponent its operator norm is at most $t^{o(1)}$, and its pairing with $[D]^L$ has magnitude at least $r t^{-o(1)}$ since $p=\rho+o(1)$. Each linear input has second norm at most $C\sqrt r$ by the static spin estimate. Its component outside the tubes has second norm at most $Cr\sqrt{\mu_S(\mathcal R\setminus\mathcal T)}$ because $|a_s|\le Cr$ and the other multipliers are bounded. Rotations identify the spectral measures of the spin components. Since at least one factor in each remaining term is outside the tubes, tracial Hölder bounds the pairing by $t^{o(1)}r^{3/2}\sqrt{\mu_S(\mathcal R\setminus\mathcal T)}$. This proves (10).
