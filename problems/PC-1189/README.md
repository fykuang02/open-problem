# Boundary-only Gibbs tomography with an absolute free-energy calibration

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [Physics Commons PC-1189](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1189). Consider an open XX chain with a **known** system Hamiltonian, one boundary hopping into an unknown reservoir, and a known upper bound on that hopping and on the global one-body norm. At fixed finite temperature we give a compact boundary correction with shot bounds independent of the system and reservoir lengths at fixed absolute accuracy. With extra equilibrium preparations in a local potential sweep we also calibrate the missing scalar on the system alone.

In a simulated 16-site system with eight reservoir sites, $\beta=3$ and boundary hopping four times the internal hopping, the data-dependent upper bound on squared-fidelity loss of the fit is below $0.000508$. The lower bound for the uncoupled prediction exceeds $0.000959$ in the same trials. Only five sites are measured. The fitted logarithm is modified on six sites.

[Qian, #6663](https://github.com/OpenRSI-Foundation/physics-commons/issues/6663) developed a banded fit across the system, benchmarked all distances on four sites and used external scalar calibrations. We use the same Gaussian identities and fidelity bound as the [earlier proof](https://github.com/QingyunQian/OpenProblemHunter/blob/4ae05bfbd8bb390181ddb518559d31ecd36eb33e/problems/PC-001189-result/proof.md). The changes concern the support and trace norm of the correction, the strict comparison with the zero-shot guess, and a second experiment that supplies the calibration. See also [entanglement Hamiltonian tomography](https://arxiv.org/abs/2009.09000), [mean-force structure](https://arxiv.org/abs/2311.10427) and [quench conventions](https://arxiv.org/abs/2502.19418).

## 1. Boundary resolvent bound

Use Jordan–Wigner fermions with global Hamiltonian $c^\dagger h c$, real symmetric tridiagonal $h$, no unknown scalar terms and $\|h\|\le J$. The system is the first $n$ sites, $b=n$ the last site and $t$ the hopping into the reservoir. Bounds using $|t|$ can use any upper bound. Set $A=\beta h$, $A_S=\beta h_S$,
$$
 W=[\tanh(A/2)]_S,\quad W_0=\tanh(A_S/2),\quad
 K=2\operatorname{atanh}W,\quad L(K)=\operatorname{Tr}\log(1+e^{-K}).
$$
Then $-\log\rho_S=c^\dagger K c+L(K)$. Indeed diagonal modes of the global Gibbs state are independent Bernoulli occupations and satisfy the determinant rule for normal-ordered correlations. Restriction keeps that rule with correlation matrix $(1-W)/2$. Diagonalizing this matrix gives a product of Bernoulli modes on the system, fixing the state since the fermion monomials span its algebra.

Let $P_r$ project onto the last $r$ system sites, $Q_r=1-P_r$, $\Delta=W-W_0$, $\omega_j=(2j+1)\pi$ for $j\ge0$, and $v_j=(A_S-i\omega_j)^{-1}|b\rangle$. Write $\|\cdot\|_1$ for the one-body nuclear norm. Then
$$
 \|\Delta-P_r\Delta P_r\|_1
 \le T_r:=8(\beta t)^2\sum_{j\ge0}
       \frac{\|v_j\|\,\|Q_r v_j\|}{\omega_j}.                 \tag{1}
$$
In particular this needs no reservoir spectrum. The scalar identity $\tanh(x/2)=4\sum_{j\ge0}x/(x^2+\omega_j^2)$ follows by logarithmic differentiation of the cosine product continued to $\cosh(x/2)$. Apply it by spectral calculus. For $R=(A-i\omega_j)^{-1}$ the twice-iterated resolvent identity about the cut chain gives
$$
 R_{SS}-(A_S-i\omega_j)^{-1}
   =(\beta t)^2 R_{b+1,b+1} v_j v_j^{\mathsf T}.
$$
The linear term changes sides and drops out. Bound the scalar by $1/\omega_j$, and use the two rank-one terms in $vv^{\mathsf T}-P_rvv^{\mathsf T}P_r$. Taking real parts does not increase the nuclear norm. This proves (1). After summing the first $M$ terms, the remaining sum before the prefactor is at most $1/[4\pi^3(2M-1)^2]$ by $\|v_j\|\le1/\omega_j$ and integral comparison.

For uniform exponential decay, conjugate $A_S$ by the diagonal weights $e^{\alpha(b-i)}$. Its change has norm at most $2\beta J(e^\alpha-1)$ by row and column sums. Choose $\alpha>0$ making this at most $\pi/2$. The conjugated resolvent norm is then at most $2/\omega_j$ by a geometric series. Thus $\|Q_r v_j\|\le2e^{-\alpha r}/\omega_j$. One may cap widths at $n$ with zero exact tail there.

## 2. Targeted readout and fidelity

Measure each of the $r(r+1)/2$ independent entries of the boundary block with $N$ fresh preparations. Use $Z_i$ on the diagonal. For $i<j$ randomly choose $X$ or $Y$ at both ends, measure $Z$ in between and negate the product. In the convention $Z=1-2c^\dagger c$, the two signed strings have equal expectations $-2\langle c_i^\dagger c_j\rangle=W_{ij}$ by reality and number conservation. These are targeted product measurements. No probability of matching a long independently randomized string enters.

Replace just the boundary block of $W_0$ by the symmetrized estimates, giving $Y$. With failure probability at most $\delta$ by Hoeffding and a union bound, the entry errors inside that block are at most
$$
 \epsilon=\sqrt{2\log(r(r+1)/\delta)/N},\qquad
 \|Y-W\|_F\le e_F=T_r+r\epsilon,\quad
 \|Y-W\|_1\le e_1=T_r+r^{3/2}\epsilon .
$$
The second bound uses rank at most $r$ for the noise. Put $u=\tanh(\beta J/2)$ and require $u+e_F<1$. Form $Z=2\operatorname{atanh}Y$ and output the compact fit
$$
 \widehat K=A_S+P_w(Z-A_S)P_w.
$$
For $p=F,1$ a computable bound on $\|\widehat K-K\|_p$ is
$$
 d_p=\frac{2e_p}{1-(u+e_F)^2}+\|\widehat K-Z\|_p .
 \tag{2}
$$
Telescope powers in the inverse series using the ideal property of both norms. The last term is measured by classical postprocessing, so one can enlarge $w$ without a new confidence penalty.

For clarity, a width $w=O(\log^2(1/\xi))$ suffices as the desired nuclear accuracy $\xi\downarrow0$ at fixed $\beta J$. Choose $r=O(\log(1/\xi))$ and polynomially many shots to make the first term in (2) at most $\xi/2$. To control the last term, set $D=Y-W_0=P_rDP_r$ and keep $\|Y\|,\|W_0\|\le q<1$ uniformly. Approximate $W_0$ by a bandwidth-$k$ polynomial $B$ in $A_S$ to norm $\eta$, where $k=O(\log(1/\eta))$. Indeed $\tanh(z/2)$ is analytic in a fixed ellipse around $[-\beta J,\beta J]$. Substituting $z=\beta J(s+s^{-1})/2$ and truncating the symmetric Laurent series gives exponentially small error by Cauchy's bound. Choose $\eta$ small so $B,B+D$ have norms at most $q'<1$.

In the inverse-series difference $Z-A_S$ each power difference $Y^j-W_0^j$ is a sum of $j$ products with one inserted $D$. Its nuclear norm is at most $j q^{j-1}\|D\|_1$. Replacing $W_0,Y$ by $B,B+D$ costs at most $j(j-1)(q')^{j-2}\eta\|D\|_1$ for $j\ge2$. Since $\|D\|_1\le2r$, truncation after order $l$ and replacement cost $O(r(q^l+\eta))$ in total. The resulting difference is entirely within width $r+kl$. Choose $\eta$ of order $\xi/r$ with sufficiently small constant and $l=O(\log(r/\xi))$. Projecting away the residual costs at most twice its nuclear norm, proving the assertion. Shot cost and unknown coefficient count are independent of length for fixed accuracy. Matrix postprocessing still depends on system size.

For squared fidelity the bounds used in the test are
$$
 1-F_{\rm sq}(\rho,\widehat\rho)\le1-e^{-d_F^2/16},\qquad
 1-F_{\rm sq}(\rho,\rho_0)\ge
 \frac{(\max_{ij}|Y_{ij}-(W_0)_{ij}|-\epsilon)_+^2}{4}.
 \tag{3}
$$
Here $\rho_0$ has one-body logarithm $A_S$. For the first inequality the second derivative of $L$ in direction $D'$ is bounded by $\|D'\|_F^2/4$ because the divided differences of the scalar first derivative are bounded by $1/4$. This follows by differentiating polynomials in an eigenbasis and taking a smooth approximation on the compact spectral interval. Golden–Thompson bounds the trace overlap of the two square roots from below by the midpoint partition function divided by the geometric mean. The midpoint gap is at most $d_F^2/32$, and squaring gives (3). For the second inequality use the measured Pauli witness, trace distance and $D_{\rm tr}\le\sqrt{1-F_{\rm sq}}$.

## 3. Recovering the scalar by varying one local potential

A single normalized marginal cannot fix the free energy. Assume additional equilibrium preparations are possible after adding $\lambda n_b$ with $n_b=c_b^\dagger c_b$, and at nearby inverse temperatures for the derivative. Write
$$
 g=\log Z_{SR}-\log Z_R,\qquad
 G=g-\log Z_{S\setminus b}.
$$
The last partition function is for the isolated known system with the last site deleted. Let $d=h_{bb}$ and $b_0^2=h_{b-1,b}^2+t^2$ (omit a missing neighbor). With $p(\lambda)=\langle n_b\rangle_\lambda$,
$$
 G=\beta\int_0^\infty p(\lambda)\,d\lambda,\qquad
 0\le G-\beta\int_0^T p(\lambda)\,d\lambda
 \le \frac{2\beta b_0^2}{T+d}+\log(1+e^{-\beta(T+d)/2}),\quad T+d>0.
 \tag{4}
$$
To prove this, the derivative of the log partition function is $-\beta p$. At the endpoint put $x=T+d$. The coupling is $c_b^\dagger B+B^\dagger c_b$ with $\|B\|\le b_0$. Completing a square bounds $x n_b$ plus this coupling below by $(x/2)n_b-2b_0^2/x$. The partition function is at most the deleted-site partition function times the exponential of the displayed allowance. It is at least the deleted-site partition function by the variational principle with site $b$ empty. Deletion separates the remaining system from the entire bath. This proves both the limit and the finite bound.

For reproducibility use $m$ cells with boundaries $q^i-1$, $q=(1+T)^{1/m}$, widths $a_i$ and midpoints $\lambda_i$. The midpoint sum with exact occupancies has error at most
$$
 \frac{q-1}{2}\{\beta+\log 2+\beta(|d|+b_0)\}.
$$
Indeed $p$ decreases by convexity of the log partition function. Bound each cell's error by half its width times the endpoint drop, then sum by parts, using $a_i-a_{i-1}=(q-1)a_{i-1}$ and the lower rectangle sum. Here $G\le\log2+\beta(|d|+b_0)$ by turning off the onsite term and both hoppings. The hopping operator has norm $b_0$ by combining the neighbors into one normalized mode.

With $B_s$ Bernoulli shots per midpoint the additional error at failure probability $\delta_s$ is at most
$$
 \sqrt{2l V}+2l\beta\max_i a_i/(3B_s),\quad
 l=\log(2/\delta_s),\quad V=\beta^2\sum_i a_i^2 p_i^+/B_s .
$$
This is Bernstein's inequality with $p_i^+=1$ for $x_i=d+\lambda_i\le0$ and otherwise $\min(1,4b_0^2/x_i^2+e^{-\beta x_i/2})$. In the local spectral measure of the shifted one-body Hamiltonian the mean is $x_i$ and variance $b_0^2$. Chebyshev bounds the weight below $x_i/2$, while higher energies have occupation at most $e^{-\beta x_i/2}$.

To estimate $U^*=-g'$, compute the known isolated contribution exactly and centrally difference only $G$ at $\beta\pm s$, $0<s<\beta$. The derivative bias is at most $s/(\beta-s)^2$. Indeed $G''(z)$ is the difference of traces of $f_z(E)=E^2/[4\cosh^2(zE/2)]$ on $h$ and its one-site principal minor. By interlacing the counting functions differ by at most one. Integration by parts bounds the trace difference by the total variation of $f_z$, at most $2/z^2$. Each side of zero has one hump by differentiation, of height at most $1/(2z^2)$ by $\cosh u\ge1+u^2/2$. Average the Lipschitz error over $[-s,s]$. Add both endpoint calibration errors divided by $2s$. All bounds remain independent of reservoir length. Choosing $T$ polynomial in inverse accuracy, then $m$ and $B_s$ polynomially large and $s$ proportional to the derivative tolerance suffices at fixed positive temperature.

With errors $e_g,e_U$ the thermodynamic entropy $g+\beta U^*$ costs $e_g+\beta e_U$. The mean-force operator $H^*=(-\log\rho_S-g)/\beta$ costs $(2d_1+e_g)/\beta$ in operator norm, since both second quantization and the log normalizer cost at most $d_1$ each. For an inclusive sudden change only in $H_S$, work $\operatorname{Tr}\rho_i\Delta H_S$ costs at most $2\|\Delta H_S\|\sqrt{1-e^{-d_{F,i}^2/16}}$. With heat defined as $\Delta U^*-W$ add both energy errors. These are specified conventions.

## 4. Simulated test and limitations

Run **python -B -I -X utf8 check.py** with NumPy. [Program](check.py) · [Full output](check_output.txt) · [Research record](log.md).

The onsite values alternate $+0.1,-0.1$, internal hoppings are $0.18$, boundary hopping $0.72$, $J=1$. At $\beta=3$, $r=5,w=6$, the fit measures 15 entries and modifies at most 21 of 136 real symmetric entries. It uses eight million shots per entry, simulated by exact binomial sampling. In 12 independent trials the largest actual loss was $0.000001411$ to displayed precision, against $0.002561998$ for the bare guess. The guaranteed comparison (3) is less sharp and still separates them. Exact losses use the Gaussian formula with $D=e^{-K/2}e^{-\widehat K}e^{-K/2}$,
$$
 F_{\rm sq}=\det(1+\sqrt D)^2 e^{-L(K)-L(\widehat K)}.
$$
This follows by multiplying on each exterior power and summing the traces.

The scalar experiment uses $T=512$, 4096 cells, 20000 shots per cell at three temperatures with $s=0.15$. Its internal-energy error was $0.00009407$ against an allowance $0.18392700$. The last fit's mean-force operator allowance was $0.14111380$. Failure budgets are 0.005 per state fit and 0.005 total for the three scalar experiments, giving 99% coverage for one prespecified fit together with the scalar experiment. This is not simultaneous 99% coverage for 12 fits. The simulated source and audit use the exact global spectrum. Reconstruction and error budgets use only the indicated data, system Hamiltonian and bounds.

These are large preparation counts and floating-point demonstrations of analytic estimates. Hardware bias, unknown system couplings, general interacting fermions and preparation cost at growing inverse temperature remain untreated. The scalar experiment needs local control and re-equilibration, beyond tomography at one unperturbed point.
