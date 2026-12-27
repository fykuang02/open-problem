# PC-15675 · Uniform spin memory with far-detuned transverse modes

**Far-detuned transverse modes.** Both examples omit transverse resonant weight at the spin gap. Their trapping mechanism persists down to weak coupling. The zero-temperature lower bound actually improves to $0.9$ in the zero-coupling limit with the chosen penalty. These examples do not address intermediate coupling with resonant transverse reservoirs. The first has three zero-temperature continuous spectra. The positive-temperature example has just two transverse oscillators, together with a longitudinal reservoir under the stated limiting assumptions.

[Dam and Møller, Theorem 3.5(4)](https://arxiv.org/pdf/1803.05812) already use parity to obtain an excited bound state in the gapped, single-coupling spin-boson setting below the bath gap. [Trushechkin et al., Sec. III, discussion of Eq. (46)](https://arxiv.org/pdf/2110.01671) list the Fermi golden rule condition for weak-coupling return to equilibrium. The contribution here is a direct uniform-in-time separation estimate for reduced spin states from two product preparations with noncommuting spin couplings, including a finite-mode positive-temperature example. It requires no assumption of a stationary limit.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015675/) · [Hogg et al., Hamiltonian and mean-force comparison](https://arxiv.org/abs/2306.11036). We allow structured spectral densities as in the broader question. No rotating-wave approximation, kinetic equation or assumption of a stationary limit is used.

## 1. Model and a uniform-in-time test

Use units with $\hbar=k_B=1$. Absorb the factors of one half in the couplings and add a scalar to the spin energy. Let
$$
 H=\Delta |1\rangle\langle1|+\sum_{j=x,y,z}
 \{d\Gamma(\omega_j)+\sigma_j(a^\dagger(g_j)+a(g_j))\},\qquad
 \sigma_z|i\rangle=(-1)^i|i\rangle,\quad \Delta>0 .
$$
The fields are independent. Take square-integrable form factors with finite reorganization energies $\Lambda_j=\int |g_j|^2/\omega_j$. Use standard bosonic form sums, well-defined by the annihilation bound and infinitesimal relative form boundedness. The initial state is spin $i=0$ or $1$ times the free thermal baths. Suppose the transverse modes have frequencies at least $m>0$. Uncoupled modes can be omitted. Write $N=N_x+N_y$. Define
$$
 \Lambda(\mu)=\sum_{j=x,y}\int\frac{|g_j|^2}{\omega_j-\mu}+\Lambda_z,\qquad 0<\mu<m .
$$
The conserved parity $P=\sigma_z(-1)^N$ follows by conjugating each field and Pauli together. If $p_i(t)$ is the probability of finding spin $1-i$ and $p_{\rm odd}$ is the initial probability of odd transverse parity, then
$$
 p_i(t)\le p_{\rm odd}+\mathbb E_i N(t).
$$
Indeed the wrong spin with even final parity requires the other conserved sector. The odd final sector costs at least one transverse boson. Hence the trace distance (half the trace norm) of the two reduced states is at least $1-p_0(t)-p_1(t)$, witnessed by the same measurement at all times. A strictly positive uniform bound excludes convergence to any common spin state, in particular to the mean-force marginal, even if one takes separate Cesàro limits.

## 2. Infinite continuous baths at zero temperature

Completion of the square in each bath separately gives
$$
 H-\mu N\ \ge\ -\Lambda(\mu).
$$
For example the annihilation estimate in a normalized vector bounds the absolute linear expectation by $2\sqrt{\Lambda_j(\mu)}$ times the square root of the corresponding shifted bath energy. This avoids implementing an infrared-singular displacement. The lower bounds add even though the spin matrices do not commute. Energy conservation from the vacuum product gives
$$
 p_i(t)\le\frac{i\Delta+\Lambda(\mu)}{\mu}.
$$

As a concrete example set $\Delta=1$, take all three spectral weights $|g_j(\omega)|^2$ equal to the same smooth bump in $(16,19)$ normalized to $\int |g_j|^2/\omega=1/3$, and $\mu=10$. Then $\Lambda(10)\le16/6$ and the spin separation is at least $1-(1+2\cdot16/6)/10=11/30$. This is a continuum example with a common gap, identical baths and total reorganization energy equal to the spin gap. More generally the longitudinal bath may extend to zero. The protection uses the detuning of the transverse bands. It does not rely on sending the total coupling to zero, although it does impose a hierarchy relative to the band edge. The bare overlap with a discrete dressed eigenvector need not be calculated. Multiplying all form factors by $\epsilon$ scales $\Lambda(10)$ by $\epsilon^2$. The separation bound becomes $1-(1+2\epsilon^2\Lambda(10))/10$ with $\Lambda$ evaluated before rescaling. Its limit is $0.9$. The spin splitting is one while the transverse support starts above sixteen.

**Finite-time robustness to a soft transverse tail.** Split off extra transverse modes below $m$, initially in the vacuum, and apply the energy inequality with the penalty only on the hard transverse number. Add their reorganization energy $\Lambda_s$ to $\Lambda(\mu)$. The parity now counts both parts. The Heisenberg annihilation equation on the initial state gives
$$
 \mathbb E N_s(t)\le t^2\sum_{j=x,y}\|g_{j,s}\|^2.
$$
Indeed the free term kills the vacuum, and the forced integral contains unit-norm Heisenberg Pauli matrices times phases. This can first be tested on smeared annihilators and then integrated in the spectral variable. Add this last quantity and $\Lambda_s/\mu$ to each preceding error bound. The argument gives a memory window at small tail weight, without asserting perpetual trapping after filling the gap.

## 3. Strictly positive temperature with a finite transverse spectrum

Let each transverse bath have finitely many positive-frequency oscillators. First discretize the longitudinal bath as well. For $\beta>0$ set
$$
 R_\mu=\prod_{\ell\in x,y}\frac{1-e^{-\beta\omega_\ell}}
                                      {1-e^{-\beta(\omega_\ell-\mu)}} .
$$
Then
$$
 p_i(t)\le 1-\prod_{\ell\in x,y}(1-e^{-\beta\omega_\ell})
 +\frac{i\Delta+\Lambda(\mu)+\beta^{-1}\log(2R_\mu)}{\mu}.             \tag{1}
$$
The first term bounds the odd thermal probability by the probability of any transverse excitation. The second is an entropy bound independent of the number of longitudinal modes.

Here is a proof that accounts for the three incompatible coupling bases. For any evolved state $\rho$ the conditional entropy chain rule and strong subadditivity imply
$$
 S(\rho)\le\log 2+\sum_j S(B_j\mid S).
$$
For each term separately, dephase the spin in the eigenbasis of $\sigma_j$. This can only increase $S(B_j\mid S)$ by data processing on the conditioning system. It leaves the expectation of $K_j=d\Gamma(\omega'_j)+\sigma_j\varphi(g_j)$ unchanged, where $\omega'_j=\omega_j-\mu$ for $x,y$ and $\omega'_z=\omega_z$, and $\varphi=a^\dagger+a$. Within each classical spin label apply the Gibbs variational inequality to the oscillator state. Both displacements have the same partition function $Z'_j e^{\beta\Lambda_j(\mu)}$, where $Z'_j$ is the free shifted partition function. This proves
$$
 S(B_j\mid S)\le\beta\langle K_j\rangle+\log Z'_j+\beta\Lambda_j(\mu).
$$
Summing, dropping the nonnegative spin gap energy on the right after writing the sum via $H-\mu N$, and using conservation of entropy and energy gives
$$
 \beta E_B(0)+\log Z_B
 \le\log 2+\beta(i\Delta+E_B(0)-\mu\langle N\rangle_t)
       +\log(Z_B R_\mu)+\beta\Lambda(\mu).
$$
The possibly extensive free-bath terms cancel before any limit. Finiteness of energy and entropy at finite discretization follows from the oscillator form bounds and finite free partition functions. This proves (1).

For $\Delta=1$, $\beta=2$, transverse frequencies 16 and 19 with respective reorganization energies 0.4 and 0.4, $\Lambda_z=0.2$ and $\mu=10$, the two upper bounds are 0.245769 and 0.345769 to six places. Thus the two spin populations stay separated by more than 0.4084. The common bath temperature is half the spin gap. Longitudinal coupling is nonzero, and all three spin axes occur.

The same inequality holds in any fixed-time reduced-state limit of the longitudinal bath discretizations with converging $\Lambda_z$. For instance take a smooth compactly supported spectral weight inside $(1,3)$. Use Riemann weights for $|g_z|^2$ and free thermal states. To see convergence, expand a bounded spin observable on the forward and backward interaction contours. Gaussian Wick contractions have uniformly bounded kernels converging uniformly on compact time intervals by quadrature. At order $2k$ the two ordered simplices summed over splits give $(2t)^{2k}/(2k)!$, the number of pairings is $(2k-1)!!$, and spin products have norm at most one. Absorbing the axis sum into a uniform covariance bound $C$, the terms are dominated by $(2Ct^2)^k/k!$. Odd orders vanish. The expansion is justified at finite discretization, for example by expanding on the thermal purification: the squared norm of the order-$k$ vector term is bounded by $(Ct^2)^k(2k-1)!!/(k!)^2$, giving absolute norm convergence and the Dyson solution on finite time intervals. At fixed discretization, acting by one more field on the order-$k$ term gives a squared norm bounded by a constant times $(Ct^2)^k(2k+1)!!/(k!)^2$ by the same Wick count. This summable graph-norm control also justifies the termwise interaction-picture evolution. This yields the limiting reduced expectations term by term. Only after taking this limit do we use the same time-independent separation. With infinitely many thermally occupied transverse modes the factor $R_\mu$ need not stay finite. Formula (1) does not settle that case.

## Reproduction and limits

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [calculation](check.py) tests parity, the deformed partition-function upper bound and direct spin-flip probabilities at three number cutoffs. The [output](check_output.txt) concerns those checks. The preceding energy and entropy estimates hold without a number cutoff. [Work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
