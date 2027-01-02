# A restriction on joint space and time scaling at a fluidized flow endpoint

The continuous-time scalar elastoplastic equations give a constraint that can be tested without fitting the shape of an autocorrelation function. It excludes a conventional interpretation of the reported space and time exponents. Critical slowing of the spatially averaged flow remains possible.

The inputs are the stress-controlled dynamics and Fig. 2(d), Table I and the supplement of [Le Goff, Bertin and Martens](https://arxiv.org/pdf/1904.01304), and the two activation rules of [Le Goff, Bertin and Martens, Sec. II](https://arxiv.org/pdf/1911.01259). See also the [mesoscale review](https://arxiv.org/abs/1708.09194). The importance of the null directions of the quadrupole in plastic flow was previously emphasized by [Tyukodi et al.](https://arxiv.org/abs/1502.07694). Here the additional steps are a uniform stress bound from the switching generator, a summable bound over disjoint wavevector shells, and quantitative angular restrictions on the **slow part** of the spectrum.

## Process

Take $N=L^2$ sites with unit spacing on the periodic square. In the dimensionless units of the papers let $\sigma=\Sigma{\bf1}+s$ be the stress, $n_i\in\{0,1\}$ the activity, and $y_i=n_i\sigma_i$ the local plastic strain rate. At constant imposed stress $\Sigma$,
$$
 \dot s=-Qy,\qquad Q(0)=0,\qquad
 Q(q)=4q_x^2 q_y^2/|q|^4=\sin^2(2\theta_q)\quad(q\ne0).
$$
Use the unitary discrete Fourier transform, wavevectors in the first Brillouin zone, and $s\in{\rm range}\ Q$ as obtained by applying the propagator to plastic strain. Sites switch from elastic to plastic at a nonnegative rate $a_i$, and back at rate $b_i\le b$. A switch leaves $\sigma$ continuous. Take locally bounded rates with well-defined continuous-time dynamics and assume
$$
 a_i\sigma_i^2 \ \ge\ k (\sigma_i^2-h^2) \quad\text{at inactive sites},\qquad k>0,\quad h\ge0. \tag{1}
$$
For a constant background rate one can take $k=k_{\rm vib}$ and $h=0$. For **either** noise law with an additional unit activation rate for $|\sigma_i|>1$, take $k=h=1$ regardless of the noise amplitude. The absolute-value rule is stated in the prose of the papers. If the threshold is implemented only on the positive side, (1) must be checked separately. In particular the signed Arrhenius factor alone does not give this bound at large negative stress. Here $b=1/10$ for the quoted restructuring time.

## Stress budget independent of the box

Use any stationary law supported as above. No assumption of independent activities, linear response or detailed balance is needed. Put
$$
 A=\sum_i n_i\sigma_i^2,\quad B=\sum_i(1-n_i)\sigma_i^2,\quad
 U=\tfrac12 s^T Q^+ s,\quad m=N^{-1}{\mathbb E}\sum_i y_i
$$
with $Q^+$ the inverse on the range, zero on the kernel. The generator satisfies
$$
 {\cal L} U=-A+\Sigma\sum_i y_i,\qquad
 {\cal L} A=-2y^TQy+\sum_{n_i=0}a_i\sigma_i^2-\sum_{n_i=1}b_i\sigma_i^2 .
$$
The first identity uses $\dot s=-Qy$ and the range condition. The second counts both the continuous evolution and the activity jumps.

These identities can be averaged even without assuming finite moments in advance. Since $0\le Q\le I$, for $0<e<1/[2(2+b)]$ the function $V=U-eA+eN\Sigma^2$ is bounded below by $(1/2-e)\|s\|^2$, and
$$
 {\cal L}V\le -[1/2-e(2+b)]A-ekB+N(\Sigma^2/2+ek h^2).
$$
Test with smooth increasing concave cutoffs of $V$ equal to $V$ up to $R$ and constant above $2R$. Their generators vanish outside a bounded stress region at each fixed $L,R$ by uniform coercivity over activity states. Concavity bounds the generator from above by the cutoff derivative times the displayed drift. Stationarity and Fatou as $R\to\infty$ give finite mean $A+B$. For $U$ the drift is now integrable. For $A$ both continuous variation and downward jumps have finite expected total variation over unit time. The upward jumps then have finite expected sum by the path identity and stationarity, justifying compensation even for unbounded activation rates.

Consequently
$$
 \tfrac1N{\mathbb E} A=\Sigma m,\qquad m^2\le\Sigma m\le\Sigma^2,\qquad
 k{\mathbb E} B\le kNh^2+(2+b){\mathbb E} A .
$$
In particular,
$$
 \tfrac1N{\mathbb E}\|s\|^2\le H:=h^2+(2+b)\Sigma^2/k. \tag{2}
$$
A smaller value can be measured directly. Small nonzero eigenvalues of $Q$ need no lower bound uniform in $L$.

## Test using time averages

For each of any disjoint wavevector sets $D_j$, choose its own duration $T_j>0$ and starting time $u_j$, fixed in advance. Denote the time average of $\widehat y(q,t)$ on this interval by $Y_j(q)$. Then
$$
 \sum_j \frac{T_j^2}{N}\sum_{q\in D_j} Q(q)^2 {\mathbb E}|Y_j(q)|^2
 \ \le\ 4H . \tag{3}
$$
Indeed $T_j Q(q)Y_j(q)$ is exactly the initial minus final stress mode. Each squared difference has expectation at most four times the stationary mode second moment. Disjointness and Parseval give (3). The same bound holds for the part of the plastic-rate variance at frequencies $|\omega|\le1/T_j$ in place of $\mathbb E |Y_j|^2$ with an extra factor $[2\sin(1/2)]^{-2}$ on the right, since the squared transfer function of the time average is $\mathrm{sinc}^2(\omega T_j/2)$ with $\mathrm{sinc}(x)=\sin(x)/x$. Equivalently, the latter assertion uses the spectral measure of the stationary covariance and does not presume a smooth density.

## Consequences for critical scaling

Let $D_j$ be annuli $r_j\le|q|<2r_j$ at dyadically spaced radii between the box cutoff and a fixed small wavevector. Assume a diverging number of such annuli as $L$ grows, bounded $H$, $T_j\asymp r_j^{-z}$, and
$$
 V_j=\frac1N\sum_{q\in D_j}{\mathbb E}|Y_j(q)|^2\ \ge\ c\,r_j^{2-\alpha},\qquad c>0 . \tag{4}
$$
This is a joint scaling hypothesis. It follows if a shell-averaged equal-time structure factor of order $r^{-\alpha}$ retains a fixed fraction of its power below frequency $O(r^z)$ with the window chosen accordingly and $Lr$ sufficiently large. It does **not** follow from an equal-time fit alone.

If a fixed fraction of (4) lies at angles separated from the axes on every scaling shell, then **$2z+\alpha<2$**. Each shell would cost at least a constant times $r_j^{2-\alpha-2z}$ in (3), so equality also fails over a diverging number of shells.

More generally, let $\vartheta$ be angular distance to the closest axis, in $[0,\pi/4]$. Since $Q^2\ge(4\vartheta/\pi)^4$, the fraction of $V_j$ outside $\vartheta<w$ is at most
$$
 C w^{-4}r_j^{\,2z+\alpha-2}.
$$
The fourth-root mean fourth power of $\vartheta$ under the time-averaged power weights is $O(r_j^{(2z+\alpha-2)/4})$. When $2z+\alpha>2$, placing a fixed fraction at distances at least $c' r_j^{(2z+\alpha-2)/4}$ on **every** scaling shell would again violate summability.

At the smallest nonzero wavevectors with $L r_j$ bounded, non-axial lattice directions have angles bounded away from zero. Thus for $2z+\alpha>2$ any such shell satisfying (4) must place asymptotically all of its slow weight on the exact null axes. No angular continuum approximation is required.

Inserting the illustrative values $\alpha=0.75$ and $z=\mu/\nu=1$ from the fits in the first paper gives an off-axis bound $z<5/8$ if the same spatial power persists at the corresponding slow frequencies over many shells. Retaining $z=1$ instead predicts confinement in fourth moment to angles of order $r^{3/16}$ or narrower, or failure of (4). A direct test is to bin the plastic rate by radius and angle, then compare equal-time power with power after averaging for a fixed multiple of $1/r$. The simplest isotropic relaxational Gaussian process with damping proportional to $|q|$ and constant white forcing, suggested as an analogy in the supplement, would have $\alpha=z=1$ and violates (3) as a model of this rate field.

The observed temporal exponent concerns the **global** logarithmic rate and $Q(0)=0$. Neither a divergent global correlation time nor a long envelope time of an oscillatory mode ensures large low-frequency weight at nonzero $q$. The findings restrict their interpretation. They do not determine the exponents, prove existence of a critical endpoint or establish universality in other driving protocols or materials.

## Research record

[PC-1863](https://openrsi.foundation/openrsi-physics/commons/p/PC-001863/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks both generator balances by solving conditional moment equations for a 2 by 2 array with constant switching rates. It tests the projected increment bound at exponential observation times and the angular inequality on a mesh. No critical exponents are estimated numerically.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
