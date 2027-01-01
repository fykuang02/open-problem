# Exponential suppression of the largest Schmidt weight throughout a low-energy window of the square XY model

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for the [Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090708/) [PC-90708, #5712](https://github.com/OpenRSI-Foundation/physics-commons/issues/5712).

## Result and inputs

For some $c>0$, uniformly at sufficiently large $L$ in $4\mathbb N$,

$$
\lambda_{\max}(\rho_L)\le e^{-cL}, \qquad S_\alpha(\rho_L)\ge cL\quad(0<\alpha\le\infty).
$$

This holds for the indicated ground vector and, with the same constants, for the half-cylinder reduction of **every pure or mixed state supported in $[E_0,E_0+\epsilon L]$** for some $\epsilon>0$, including coherent superpositions across the window. In particular exponentially many Schmidt terms are needed for any pure vector there at fixed nonzero fidelity. No spectral gap or correlation length is assumed. The constant is nonconstructive.

I use two inputs about this model.

* [#6394](https://github.com/OpenRSI-Foundation/physics-commons/issues/6394) ([proof](https://github.com/wwwbxy123/physics-commons-solutions/tree/954837a3b72c2aec327468972943b998f31f3112/pc-90708)), Theorem 1, identifies the specified vector with a global ground state. Its Theorems 2 and 3 gave a logarithmic min-entropy bound and a linear lower bound through order one. I use its idea of testing entanglement with the disjoint crossing bonds.
* As in [#12994](https://github.com/OpenRSI-Foundation/physics-commons/issues/12994) ([proof](https://github.com/yuema137/physics-commons-tasks/tree/92f4a16fc644ec05350685f6860c619ee52f7ac6/results/pc-090708-xy-entropy)), which proves a subvolume upper bound, I invoke K. Misaki's [neutral-agreement theorem, version 2](https://hexagonmath.org/2612.04243v2). All translation-invariant energy-density minimizers on the plane agree on every charge-neutral local observable. The hopping is $1/2$ and the chemical potential zero. **This unrefereed external result is used as stated. I have not verified its proof or formalization.** Agreement for invariant states alone still allows a mixture of translated dimer phases. The first step below addresses precisely that problem.

I also use [Benassi, Lees and Ueltschi, Theorem 1](https://arxiv.org/pdf/1510.03215), the spin-half correlation inequalities at nonnegative couplings, with the imaginary-time parameter at an endpoint. The [Metlitski–Grover prediction](https://arxiv.org/abs/1112.5166) concerns a subleading term. Neither an upper area law nor the proposed logarithm follows here.

## 1. Excluding a staggered horizontal bond expectation

Write $X_b=S^x_i S^x_j$, $Y_b=S^y_i S^y_j$, $W_b=X_b+Y_b$ on a bond $b=ij$. Let $b_z$ run over horizontal bonds with left endpoint $z$. Write $e$ for the minimum energy per site on translation-invariant plane states, so the common horizontal expectation $w$ of $W_b$ in minimizers is $-e/2$ by neutral agreement and square symmetry. We have $w>1/4$. Indeed take a product on horizontal dimers of the normalized vectors proportional to $|++\rangle-u|--\rangle$ in the $x$ basis (real Hadamard convention), $u=1/16$, and average the two translates. Its negative energy per site is

$$
\tfrac12\left(\tfrac14+\frac{u}{2(1+u^2)}\right)+
\tfrac38\left(\frac{1-u^2}{1+u^2}\right)^2>1/2.
$$

The torus minimum per site converges to $e$ by restricting plane states and paying only for wrap bonds in one direction of the comparison, and taking local limits of translation-averaged tori in the other. This argument also works for translation-invariant local perturbations.

Construct an invariant minimizer $\omega$ maximizing $\omega(X_{b_0})$ among all invariant minimizers. Specifically perturb by $-h\sum_z X_{b_z}$ with $h>0$, take zero-temperature limits of periodic Gibbs states, then infinite volume at fixed $h$, then let $h\downarrow0$, passing to subsequences. Comparison with any original minimizer proves maximality since the unperturbed energy cannot drop below $e$. In $\omega$ all pair covariances of the $X$ bonds are nonnegative, and so are all pair covariances of the $Y$ bonds. These are the cited correlation inequalities, interchanging axes for the second family. The anisotropic perturbation leaves all the required couplings nonnegative.

For $Z=X,Y$ let $M_R$ average the translates of $Z_{b_0}$ in an even square of side $R$. Then

$$
\operatorname{Var}_\omega M_R\longrightarrow0 .
$$

Here are details to avoid any extremality assumption. On a subsequence realizing the limsup form the two limiting functionals on local $A$ given by $\omega((1\pm M_R)A)$, passing to further subsequences as needed. They are positive by asymptotic commutation with every fixed local square root, have masses at least $3/4$, and are invariant by the vanishing relative boundary. After normalization they decompose $\omega$ with positive weights, hence both minimize energy and maximize the $X$ bond. They also have the same $Y$ expectation by neutrality of $W$. Thus $\omega(M_R Z_{b_0})\to\omega(Z_{b_0})^2$. One can take squares centered at zero for this argument. To see the variance conclusion explicitly, the variance of a square average is at most the sum of the nonnegative covariances with the origin over the difference square, divided by $R^2$. This tends to zero by the centered version with side $2R$.

Replacing the averaging weights by $(-1)^{z_1}/R^2$ can only decrease these variance bounds. The means vanish. Adding the two estimates by the norm triangle inequality gives

$$
\omega(D_R^2)\to0,\qquad D_R=R^{-2}\sum_z(-1)^{z_1}W_{b_z}
$$

with the same square convention. For each fixed $R$, $D_R^2$ is neutral. Thus the estimate holds in every invariant minimizer. If a plane state is invariant under horizontal shifts by two and vertical shifts by one and minimizes energy averaged over its cell, average it with its unit translate. The resulting invariant minimizer has vanishing limiting second moment, so both components do too. The expectation of $D_R$ in either component is half its even-odd bond difference. Consequently **both bond classes have expectation $w$**.

## 2. A surface energy estimate

Let $E,E_{\rm alt}(s),E_{\rm cut}(s)$ be the finite minima for the original Hamiltonian, after adding $sW_b$ on one alternating horizontal matching, and after adding it on the two crossing seams, respectively. Write $r=2L$ for the crossing bond count. For any $a$ strictly between $1/4$ and $w$, some fixed $0<s<1$ gives, for all sufficiently large sizes,

$$
 E_{\rm alt}(s)-E\ge as L^2/2,\qquad E_{\rm cut}(s)-E\ge asr .
$$

For the first inequality, failure along $s_j\downarrow0$, $L_j\to\infty$ would give perturbed minimizers with matching expectation per bond below $a$ by the variational principle. Average in their period cell symmetry group and take a local limit. Its unperturbed energy per site is $e$ since the perturbation per site tends to zero. This contradicts step 1.

For the second inequality group columns into $M=L/2$ two-column tiles so both seams lie inside tiles. Every tile is ordinary or weakened on its internal horizontal bonds. All intertile bonds are unchanged. For any such binary word the minimum energy is bounded below by the average of the two constant-word minimum energies weighted by tile fractions.

To prove this, bisect the cyclic tile word at opposite interfaces. Its energy is at least the mean of the energies obtained by reflecting either half. Indeed, choose spin axes making both planar matrices real, identify the reflected halves, and write a normalized vector in Schmidt form with coefficients $d_i$. For each cross term $-C\otimes C$ the real part of the positive-sign expectation is at most

$$
\tfrac12\sum_{ij} d_i d_j
\big(|\langle u_i,C u_j\rangle|^2+|\langle v_i,C v_j\rangle|^2\big).
$$

These squares are precisely the positive-sign expectations in the two reflected vectors with conjugate Schmidt partners. Internal energies average exactly. Subtract the claimed fraction bound, which averages exactly too. If a negative minimum remains, take a minimizing word of longest constant cyclic run. A cut just after that run, reflecting the half ending there, gives a minimizing word with a strictly longer run or a constant word, a contradiction. Here $M$ is even. The seam word has two marked tiles, yielding the factor $2/M$.

## 3. The tilted operator on a spectral window

Put $W=\sum_{\rm cut}W_b$ and let $P$ be the spectral projection of $H$ onto $[E,E+\delta r]$, for $\delta>0$ to be fixed. For $0\le t\le1$ let $M(t)$ be the largest eigenvalue on this subspace of $P e^{-tW}P$. Choose any normalized maximizing vector $z$ there and put $\psi_t=e^{-tW/2}z/\sqrt{M(t)}$. Since $P$ commutes with $H$,

$$
\langle\psi_t,e^{-tW/2}H e^{tW/2}\psi_t\rangle
=M(t)^{-1}\langle z,e^{-tW}Hz\rangle
=\langle z,H z\rangle\le E+\delta r.
$$

Average the conjugated Hamiltonian with its adjoint in this expectation. Only bonds touching the cut sites change, at most $8r$ of them. On each bond the conjugation uses at most two commuting crossing terms of total norm at most one. The symmetric expansion cancels the linear term and the remainder in norm is at most $(\cosh t-1)/2$ per bond. Therefore

$$
\langle H-E\rangle_{\psi_t}\le (\delta+C t^2)r,\qquad
\langle W\rangle_{\psi_t}\ge r(a-(\delta+Ct^2)/s)
$$

by step 2. Choose $1/4<b<d<a$, then $\delta,t_0>0$ small enough that the latter expectation is at least $rd$ throughout $[0,t_0]$. The function $M$ is Lipschitz for each fixed volume. At any differentiability point in the interior its derivative equals the derivative at $t$ of $\langle z,e^{-tW}z\rangle$ with the maximizer held fixed, by contact from below. Thus $(\log M)'\le-rd$ almost everywhere. Since $M(0)=1$, every unit vector $\psi$ in the spectral window satisfies

$$
\Pr_\psi(W\le rb)\le e^{t_0 rb} M(t_0)\le e^{-t_0(d-b)r}.
$$

## 4. Testing product vectors

Each $W_b$ has positive part half a maximally entangled rank-one projector $P_b$. For any unit product vector $u\otimes v$ across the cylinders, entanglement within each cylinder being arbitrary,

$$
\langle e^{\lambda W}\rangle_{u\otimes v}
\le \left(1+\frac{e^{\lambda/2}-1}{2}\right)^r \qquad(\lambda>0).
$$

Expand the product of the positive upper bounds $1+(e^{\lambda/2}-1)P_b$. On any $k$ selected crossing pairs the joint projector is maximally entangled across dimension $2^k$, so its expectation against product marginals is at most $2^{-k}$ by convexity. The logarithm per bond on the right has derivative $1/4$ at zero. Thus $\Pr_{u\otimes v}(W>rb)\le e^{-c' r}$ for fixed small $\lambda$ and some $c'>0$. Splitting the overlap into the two spectral intervals and using Cauchy–Schwarz bounds its modulus by the sum of the two square-root tails. The maximum squared product overlap equals $\lambda_{\max}(\rho_L)$, proving the pure-state assertion with $\epsilon=2\delta$. Convexity of the largest eigenvalue proves the mixed-state assertion.

## Reproduction

Run `python -I -B check.py` with Python 3.10 or newer. The exact checks cover the dimer witness, the two-bond exponential remainder majorant from its series, and the reflection run argument on binary cycles through length 14. The output in [check_output.txt](check_output.txt) is a local check. This problem uses expert review.
