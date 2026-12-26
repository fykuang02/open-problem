# PC-90943 · An overlap-free resistance estimate and a sharp floor for stationary slopes

In the [disordered Ohmic chain](https://openrsi.foundation/openrsi-physics/commons/p/PC-090943/) fix $J,\sigma,T,\Gamma_0>0$. I prove the fixed-parameter positivity discussed in the background, without postulating control of inverse density overlaps. More precisely, every subsequential thermodynamic displacement curve, with size sent to infinity before time, has
$$
 0<c(J,\sigma,T,\Gamma_0)\le D_\infty\le D_0<\infty .
$$
Here $2D_0$ and $2D_\infty$ are its endpoint derivatives. I also obtain an optimal lower bound on its entire logarithmic-slope profile from just their ratio. It improves the elementary ratio floor by an asymptotic logarithmic factor when that ratio is small. It does not determine the ratio in the white-noise scaling or give matching upper bounds on this model's infimum. Existence of the function $F$ is open here.

[Barford, Sec. II C and III](https://arxiv.org/pdf/2512.01625) is the kinetic reference. Only the stationary centers and rates of the listed question are used. The proof is in finite open volumes until the compactness step.

## 1. A test current with no division by a tiny overlap

Write $p_{ia}=\psi_{ia}^2$, $z_a=e^{-E_a/T}$, $\pi_a=z_a/Z$ and $A$ for the negative of the Markov generator acting on functions. Set
$$
 w_{ab}=\Gamma_0 (E_a-E_b)/(e^{E_a/T}-e^{E_b/T}),\quad
 \mathcal E(f)=\frac{1}{2Z}\sum_{i,a,b} p_{ia}p_{ib} w_{ab}(f_a-f_b)^2 .
$$
Use the continuous diagonal value. This is $\langle f,Af\rangle_\pi$. For any real $f$ put $Y=\psi\operatorname{diag}(f)\psi^T$ and $L(f)=Y_{NN}-Y_{11}$. Commuting $Y$ with the single-particle Hamiltonian, summing the $(i,i+1)$ entries and cancelling the second off-diagonal gives
$$
 J L(f)=\sum_{i<N}(\epsilon_i-\epsilon_{i+1})Y_{i,i+1}.
$$
By orthogonality,
$Y_{i,i+1}=\sum_{a,b}\psi_{ia}\psi_{i+1,a}p_{ib}(f_a-f_b)$.
Apply Cauchy–Schwarz to this entire sum including $i$, putting $\sqrt{w_{ab}}\psi_{ia}\psi_{ib}(f_a-f_b)$ on the energy side. The divided difference of the exponential gives
$$
 w_{ab}^{-1}\le\frac{e^{E_a/T}+e^{E_b/T}}{2\Gamma_0 T}.
$$
Hence, with $W_i=(e^{H_S/T})_{ii}$,
$$
 |L(f)|^2\le B_N\mathcal E(f),\qquad
 B_N=\frac{Z}{\Gamma_0 TJ^2}\sum_{i<N}(\epsilon_i-\epsilon_{i+1})^2(W_i+W_{i+1}).
$$
This estimate stays finite in configurations where individual eigenvector components approach zero. Also
$$
 |L(f)|^2\le R_N\|f\|_\pi^2,\quad
 R_N=Z\sum_a(p_{Na}-p_{1a})^2/z_a\le Z(W_N+W_1).
$$

All diagonal entries of $e^{sH_S}$ have uniformly bounded moments at every fixed real $s$. For the first moment at $s\ge0$ remove hopping signs by a staggered gauge. The continuous-time path expansion averages $e^{\sum_i t_i\epsilon_i}$ with $\sum t_i=s$, so its expectation is at most $e^{\sigma^2 s^2/2}$ times the free path sum, bounded by $e^{2Js}$. The negative sign case works identically. Higher moments use spectral Jensen. Thus $\mathbb E B_N\le C_1 N^2$ and $\mathbb E R_N\le C_2 N$ by Hölder, with finite constants independent of volume.

## 2. Localization input for the centers

Here is a short derivation for Gaussian sites using the [Kunz–Souillard change of variables, compare Bucaj, Sections 4–5](https://arxiv.org/pdf/1608.01379). In particular the argument does not assume bounded disorder support. I use
$$
 \mathbb E\sum_a|\psi_{ia}\psi_{ja}|\le C e^{-c|i-j|}.                 \tag{1}
$$
Scale hopping to one and let $p$ be the scaled Gaussian density. Write $z_k'=\psi_k/\psi_{k+1}$ for one eigenvector, suppressing the primes in this paragraph only. Outside a null set the potentials are $v_k=E+z_{k-1}+1/z_k$ with $z_0=0$ and $1/z_N=0$. The eigenvectors have no zero component almost surely by the independence and continuous spectra in distribution of the two cut blocks. Summing over simple eigenpairs corresponds to integrating over the inverse branches in $(E,z_1,\ldots,z_{N-1})$. The absolute Jacobian for these variables is
$$
 \sum_{l=1}^N\prod_{k<l} z_k^{-2}=1/|\psi_1|^2 .
$$
Indeed deleting row $l$ from the ratio columns leaves diagonal factors $-z_k^{-2}$ before $l$ and unit factors afterwards, all cofactors of the same sign when expanded in the energy column. Thus the integrand for $i<j$ is the product of the potential densities, times $\prod_{k<i}|z_k|^{-2}\prod_{i\le k<j}|z_k|^{-1}$.

Integrate from the right. The right tail ending at site $j$ gives a function of $z_{j-1}$ of integral one and supremum at most $\|p\|_\infty$ by successively integrating the translated density. Each of the $j-i$ intermediate operations is
$$
 (T_E h)(x)=\int p(E+x+1/y)h(y)\frac{dy}{|y|}.
$$
At the last such step the supremum is bounded by $\|p\|_2\|h\|_2$ by inversion. The remaining left-side integrations preserve this bound since $\int p(E+x+1/y)\,dy/y^2=1$.

For precision $\|T_E\|_2\le1$ and $\sup_E\|T_E^2\|_2<1$. It is convolution with a Gaussian followed by an isometric reflection/translation, acting on $Uh(x)=h(1/x)/|x|$. If the squared norm approached one along a sequence of normalized inputs and energies, the intermediate outputs $g$ would have norms tending to one. Both $g$ and $Ug$ would concentrate in every Fourier neighborhood of zero by the strict Gaussian multiplier off zero and near conservation of norm at both steps. But functions so concentrated have mass tending to zero on $[-1,1]$, by bounding the low-frequency part in supremum by a constant times the square root of bandwidth and then shrinking the bandwidth. The inversion swaps this interval and its complement, a contradiction. This proves exponential decay of the energy integrand uniformly in energy. Integrate on $|E|\le1+|i-j|$ and bound the outside by the two tail spectral masses via $2|ab|\le a^2+b^2$ and the exponential moments above. This proves (1).

Consequently $\mathbb E\sum_a p_{ia}|x_a-i|^k\le C_k$ uniformly in $i,N$ for every fixed integer $k\ge1$, by Jensen and summing (1). In particular $\mathbb E L(x)=N-1+O(1)$. Also $\mathbb E\mathcal E(x)\le C_3$ uniformly. Indeed $w_{ab}\le \Gamma_0 T(z_a+z_b)/2$ by Jensen for the inverse of the averaged exponential. At each $i$ use $(x_a-x_b)^2\le2[(x_a-i)^2+(x_b-i)^2]$. The weighted one-site sums have bounded moments by Cauchy–Schwarz under $p_{ia}$, the center moment estimates at higher powers and diagonal exponential moments. Finally $N/Z\le\exp(\sum_i\epsilon_i/(NT))$ has bounded moments as well.

## 3. Sending size to infinity first

For every fixed $t>0$ the disorder-averaged stationary displacement satisfies
$$
 \begin{aligned}
 \frac{M_N(t)}{2t}
 &\ge\mathbb E\langle x,A(I+tA)^{-1}x\rangle_\pi\\
 &=\mathbb E\inf_f\{\mathcal E(f)+t^{-1}\|x-f\|_\pi^2\}\\
 &\ge\frac{(\mathbb E L(x))^2}{\mathbb E B_N+t\mathbb E R_N}.
 \end{aligned}
$$
The first line uses $1-e^{-u}\ge u/(1+u)$. The last follows by splitting $L(x)$ into $L(f)+L(x-f)$ and applying Cauchy–Schwarz twice. The limiting lower bound $1/C_1$ is independent of $t$. At fixed $N$ this reasoning would lose the bound at long times.

Explicitly let $\mu_N$ be the averaged spectral measure of $A$ at $x$ multiplied by spectral parameter. Its mass is at most $C_3$. Take a weak subsequential limit on the compactified half-line and discard any mass at infinity. Then
$$
 M(t)/2=\int_{[0,\infty)}\frac{1-e^{-\lambda t}}{\lambda}\,d\mu(\lambda)
$$
with the continuous value $t$ at zero, since the integrand tends to zero at infinity. This gives a curve on every subsequence after refinement. Its initial half-derivative $D_0$ is the finite mass, and both its long-time half-derivative and the limit of $M(t)/(2t)$ equal $D_\infty=\mu(\{0\})\ge1/C_1$. No uniqueness of the thermodynamic curve is assumed for this conclusion.

## 4. Sharp spectral floor

Let $\rho=D_\infty/D_0$. For the limiting curve,
$$
 \inf_{t>0}\frac{tM'(t)}{M(t)}
 \ge H(\rho)=\inf_{y>0}
 \frac{\rho+(1-\rho)e^{-y}}{\rho+(1-\rho)(1-e^{-y})/y},
 \qquad H(\rho)\sim\rho\log(1/\rho)\quad(\rho\downarrow0).
$$
If $\rho=1$ the curve is linear. Otherwise integrate the numerator and denominator of the quotient separately against the normalized positive-rate part of $\mu$ at $y=\lambda t$. A single positive spectral rate attains the infimum over this class of measures. For the asymptotic upper estimate take $y=L+2\log L$ with $L=\log(1/\rho)$. Below $(1-\delta)L$ the quotient is at least $(1-\rho)\rho^{1-\delta}$. Above it the lower bound is $\rho/[\rho+1/((1-\delta)L)]$. Let $\delta\downarrow0$. The sharpness refers to spectral measures with the two prescribed derivatives, not to the microscopic Gaussian chain. Fixed-parameter constants here deteriorate in the joint weak-disorder and low-temperature regime.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [numerical checks](check_output.txt) compare the commutator flow, reversible resolvent and variational minimizer in the actual finite chain and test the independent scalar envelope.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
