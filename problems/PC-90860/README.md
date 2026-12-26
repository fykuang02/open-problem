# PC-90860 · No charge plateau for the connected Gaussian rotor array

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090860/)

**Result.** For every fixed Gaussian mean $J_0$ (including zero) and every $\Delta>0$, the finite-torus unit-charge gap at zero chemical potential vanishes in probability as $L\to\infty$. Moreover, the zero-temperature pressure has **no flat interval about zero chemical potential**. The latter assertion is a bulk statement. It follows from a positive density of rare coherent squares, while retaining the original signed bonds to the exterior.

For $0<|\mu|\le1$ write $P_{L,T}(\mu)=TL^{-2}\log\operatorname{Tr}\exp[-(H-\mu N)/T]$, with the negative ground energy density at $T=0$. There are constants $c,C>0$ independent of $L$ and $\mu$ such that for $0\le T\le c|\mu|^4$,

$$
 \liminf_{L\to\infty}\mathbb E[P_{L,T}(\mu)-P_{L,T}(0)]
 \ge c|\mu|^2\exp(-C|\mu|^{-5}).
$$

The estimate also holds with high probability, reducing $c$ if necessary. It gives a response in every sufficiently cold finite chemical-potential window. It allows a vanishing compressibility **at** zero, and does not decide either conductivity or glass order.

### 1. Charging an isolated square

Consider an open square of side $\ell\ge2$, with $v=\ell^2$ sites. For this step require every internal coupling in $[M,2M]$, $M=100\ell^4$. Shift the Hamiltonian by the sum of those bonds so its potential is $\sum_e J_e(1-\cos(\theta_i-\theta_j))\ge0$. This leaves all charge differences unchanged.

On any finite graph with finite real couplings the bounded real potential and strictly positive heat kernel of the free rotor Laplacian give a positivity-improving heat semigroup by the Feynman-Kac formula. The ground function $\psi$ can be taken real, strictly positive and unique. Invariance under common phase rotations forces total charge zero. This applies equally to disconnected remnants with either sign of the couplings.

Use a product trial function with one-site factor proportional to $\cos(\pi\theta/(2d))$ on $[-d,d]$ and zero elsewhere, $d=M^{-1/4}$. Its charging cost per site is $\pi^2/(8d^2)$. Each potential term costs at most $4Md^2$, and there are fewer than $2v$ internal bonds. Thus the shifted energy is below $10v\sqrt M$ and

$$
 \sum_{\langle i,j\rangle}\langle |z_i-z_j|^2\rangle_\psi
 \le 20v/\sqrt M,\qquad z_i=e^{i\theta_i}.
$$

The open grid Laplacian has first nonzero eigenvalue $4\sin^2(\pi/(2\ell))\ge4/\ell^2$ by separation of the path eigenvectors. Apply the corresponding graph Poincaré inequality pointwise to $z$ and average. For $A=\sum_i z_i$,

$$
 v-\langle |A|^2\rangle_\psi/v
 \le 5v\ell^2/\sqrt M=v/2.
$$

The trial function $A\psi$ has charge one. Testing the ground equation against $|A|^2\psi$ and integrating by parts gives

$$
 \langle A\psi,(H-E_0)A\psi\rangle
 =\frac12\sum_i\langle |\partial_i A|^2\rangle_\psi=v/2 .
$$

Its squared norm is at least $v^2/2$. Therefore $E_1-E_0\le 1/v$ for this block. Conjugation gives the same bound for charge minus one.

### 2. Returning the random boundary bonds

Take $\mu>0$ by conjugation, $\ell=\lceil\sqrt{4/\mu}\rceil$. Call a square good if it meets the internal condition and each of its $4\ell$ external bonds has $|J|\le\mu/(32\ell)$. Denote its probability by $p_\ell$. For the Gaussian distribution in the question,

$$
 p_\ell\ \ge\
 \Pr(M\le J\le M+1)^{2\ell(\ell-1)}
 \Pr(|J|\le\mu/(32\ell))^{4\ell}
 \ge \exp(-C\mu^{-5}).
$$

Indeed the negative log of the first probability is $O_{J_0,\Delta}(M^2)$ by the minimum density on the interval. The second costs only $O_{J_0,\Delta}(\log(2\ell/\mu))$. Thus the dominant power comes from $vM^2=O(\mu^{-5})$. No optimization of that power is claimed.

Place $m_L=\lfloor L/(\ell+1)\rfloor^2$ squares with at least one intervening row or column around the torus. The events use disjoint edges. The number $k$ of good ones is binomial. Cut only the external bonds of these good squares, at total operator cost at most $k\mu/8$.

If there is even one good square, perform this cut for **one** of them. The decoupled ground state is neutral on both pieces. Charge the square and leave the other piece in its ground state. Restoring the bonds can shift either sector infimum by at most $\mu/8$. Therefore

$$
 \Pr\!\left(E_{1,L}-E_{0,L}>\mu/2\right)
 \le (1-p_\ell)^{m_L}.
$$

Here $1/v\le\mu/4$. This proves gaplessness in probability. In fact the right side is summable in $L$ at each fixed $\mu$, giving almost sure convergence along any common realization of the sequence by a countable sequence of $\mu$ values.

### 3. An extensive pressure gain

For the bulk comparison cut all $k$ good squares at once. Use unnormalized free energies $\mathcal F_T$ in this step. At zero temperature each isolated square gains at least $3\mu/4$ in $\mathcal F_0(0)-\mathcal F_0(\mu)$ by charging it. The remainder has nonnegative gain by charge symmetry and concavity of free energy. The same holds for the remainder at every positive temperature.

On a good block let $Z_*=\sum_{n\in\mathbb Z}\exp(-n^2/2)$. For $T\le1$ the shifted nonnegative potential, the min-max principle and the ground-energy estimate give

$$
 \log\operatorname{Tr}e^{-(H-E_0)/T}
 \le \log\operatorname{Tr}e^{-(H-E_0)}
 \le v(10\sqrt M+\log Z_*).
$$

Thus the gain on a good block at positive $T$ is at least

$$
 3\mu/4-Tv(10\sqrt M+\log Z_*),
$$

using the charged trial vector at $\mu$ and the partition-function bound at zero. For instance this is at least $\mu/2$ when $T\le\mu/[4v(10\sqrt M+\log Z_*)]$, which includes $T\le c\mu^4$ with an absolute sufficiently small $c$.

Free energy is Lipschitz in bounded perturbations with constant one by the variational principle. On restoring all boundaries, the total loss from both free energies is at most $k\mu/4$. Consequently

$$
 P_{L,T}(\mu)-P_{L,T}(0)\ge\frac{k\mu}{4L^2}.
$$

Taking the mean and using $m_L/L^2\to(\ell+1)^{-2}$ proves the claim. The high-probability statement follows from $k\ge m_Lp_\ell/2$ with probability tending to one. The finite-size bound does not require differentiating a thermodynamic limit.

At $T>0$ there is an equivalent lower bound on the **weighted integral** of compressibility,

$$
 P_{L,T}(\mu)-P_{L,T}(0)
 =\int_0^\mu(\mu-s)\frac{\operatorname{Var}_{s,T}(N)}{TL^2}\,ds .
$$

This follows from charge conservation and symmetry at zero. At zero temperature every positive-bias subgradient is at least the pressure gain divided by the bias, by convexity. Neither argument gives a uniform lower bound as $\mu\downarrow0$.

### Sources and verification

[Dalidovich and Phillips](https://arxiv.org/abs/cond-mat/0112151) and [Granato](https://arxiv.org/abs/2010.16072) motivate the competing transport scenarios. Rare regions in a related disordered boson setting are discussed by [Iyer et al.](https://arxiv.org/abs/1110.3338). [Prior submission #8096](https://github.com/OpenRSI-Foundation/physics-commons/issues/8096), [Theorems 2 and 4](https://github.com/DavetheSlayer/physics-commons-solutions/blob/0b316d4faa5c7a158d19a94d7e854ffc771f4dfc/pc-90860/proof.md), supplies charge lower bounds, a compressibility ceiling and an incompressibility result for a disconnected subcritical dilution. Here we instead obtain an upper bound on the unit-charge gap and a pressure lower bound for the connected Gaussian ensemble, with the cost of every temporarily removed edge included.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) · [Output](check_output.txt) · [Research log](log.md). The tests check the grid constant, evaluate conservative event probabilities without underflow and compare the charged trial quotient to a Fourier-space two-rotor calculation. The latter is a normalization check, not a finite charge cutoff in the proof.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
