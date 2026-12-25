# PC-1057 | A weighted detuning protocol for mismatched idle chains

**Prospective partial result.** I give an experiment for the splitting-fluctuation branch of the question. Program the same two-point onsite noise law at each length, but sample the sign patterns with a calculable change of probabilities. The number of independent **settings** needed for fixed relative precision on the ideal second moment is bounded independently of chain length, even when atypical patterns dominate the unweighted average. This does not eliminate the need for precision on small energies. I have no new device measurements.

[Issue 426](https://github.com/OpenRSI-Foundation/physics-commons/issues/426) treats real matched chains, sign reversals and Ramsey contrast. [Miles et al., Appendix C](https://arxiv.org/pdf/2610.17198) already derive the tridiagonal determinant recurrence, its second moment in a weak-disorder model and the distinction between typical and RMS scales. I use the determinant as a **sampling weight**, with nonasymptotic protection against estimator fluctuations for the actual lowest singular value, including fixed bond mismatch.

## 1. Model and a uniform bound

Use the real open spinless Hamiltonian $(i/2) a^T M b$ in Majorana coordinates with fixed superconducting phase. For a common calibrated energy $h>0$ put $M=hB$ with
$$
 B_{ii}=s_i a_i,\qquad B_{i,i+1}=1,\qquad B_{i+1,i}=g_i .
$$
Here the scalar $a_i>0$ denotes the programmed detuning magnitude in units of $h$, distinct from the Majorana operators. The hopping-plus-pairing link is $h$ and the difference is $hg_i$ in this convention. Use no longer-range or interacting terms. Target independent uniform signs $s_i=\pm1$. The mismatches $g_i$ can be spatially varying with either sign. Assume $a_i\le A$, $|g_i|\le B_0$ and $A+B_0<1$. Define $r$ by $r^2=Ar+B_0$, $0<r<1$. All but the smallest singular value of $B$ are at least $1-A-B_0$ by the shift matrix and the norm perturbation bound.

Orthogonal reduction to canonical Majorana pairs gives the signed odd-minus-even energy
$\epsilon=h\,{\rm sign}(\det B)\,\sigma_{\min}(B)$, zero at singularity. Indeed reversing one orthogonal frame's orientation reverses ground parity, fixed by the positive diagonal convention. Write $D_k$ for the leading $k$-site determinant. Expansion gives
$$
 D_0=1,\quad D_1=s_1a_1,\quad D_k=s_k a_k D_{k-1}-g_{k-1}D_{k-2}.
$$
Every consecutive principal determinant of length $m$ is bounded by $r^m$ by induction. I claim
$$
       (1-r^2)|D_n|\le|\epsilon|/h\le |D_n|.                     \tag{1}
$$
Indeed for $i\le j$ the $(i,j)$ entry of the adjugate is up to sign the product of the leading $i-1$ and trailing $n-j$ determinants, since the intervening cofactor block is triangular with unit-link diagonal. Below the diagonal one gets the leading $j-1$ and trailing $n-i$ determinants times $\prod_{k=j}^{i-1}g_k$, by transposition. Since $B_0\le r^2$, every entry has modulus at most $r^{i-1+n-j}$. The top right has modulus one. Thus the operator norm lies between one and the Frobenius bound $(1-r^2)^{-1}$. Invert the adjugate identity to get (1), also immediate for zero determinant.

## 2. Exact RMS exponent

Let $S_k=\mathbb E_{\rm fair} D_k^2$. Conditioning on the last sign eliminates the cross term and yields
$$
 S_0=1,\quad S_1=a_1^2,\qquad S_k=a_k^2 S_{k-1}+g_{k-1}^2 S_{k-2}.
$$
Consequently the physical second moment $V_n=\mathbb E_{\rm fair}\epsilon^2$ obeys
$$
       (1-r^2)^2 h^2 S_n\le V_n\le h^2 S_n.                    \tag{2}
$$
For uniform $a_i=a>0$ and $g_i=g$, $S_n=(\lambda_+^{n+1}-\lambda_-^{n+1})/(\lambda_+-\lambda_-)$ with
$\lambda_\pm=(a^2\pm\sqrt{a^4+4g^2})/2$. Thus
$$
          \lim_{n\to\infty}n^{-1}\log(\sqrt{V_n}/h)
                       =\tfrac12\log\lambda_+<0 .
$$
This is an exact exponent in the stated bounded detuning model. For odd $n$, reversing all detunings changes $B$ to $-PBP$ for an alternating diagonal sign matrix $P$. Thus the singular values are unchanged and $\epsilon$ changes sign. The moment $V_n$ is then the variance, with no symmetry assumption on the fixed $g_i$. At even lengths the same protocol targets the uncentered moment.

## 3. Sample the relevant settings directly

Use the proposal law
$$
         q(s)=2^{-n}D_n(s)^2/S_n .
$$
A zero determinant has zero probability and makes zero contribution to $V_n$. For a setting drawn from $q$ measure the signed splitting and form
$$
         X(s)=\frac{\epsilon(s)^2}{h^2D_n(s)^2}.
$$
The mean is $V_n/(h^2 S_n)$ exactly and (1) traps every sample in $[d,1]$, $d=(1-r^2)^2$. For $m$ independent settings, Hoeffding's inequality gives
$$
 \Pr\left(\left|\frac{h^2S_n\overline X}{V_n}-1\right|>\eta\right)
     \le 2\exp[-2m\eta^2 d^2/(1-d)^2] .                        \tag{3}
$$

Sampling requires linear arithmetic work per sign vector. Start with $v_0=(1,0)^T$, $g_0=0$, and define
$$
 T_j(s)=\begin{pmatrix}s a_j&-g_{j-1}\\1&0\end{pmatrix},
 \quad v_j=T_j(s_j)v_{j-1}=(D_j,D_{j-1})^T .
$$
Precompute $C_n={\rm diag}(1,0)$ and
$C_{j-1}=\tfrac12\sum_{s=\pm1}T_j(s)^T C_j T_j(s)$ backward. Given $v_{j-1}$, choose sign $s$ with probability
$$
 \frac{v_{j-1}^T T_j(s)^T C_j T_j(s)v_{j-1}}
 {2v_{j-1}^T C_{j-1}v_{j-1}} .
$$
These probabilities sum to one. The denominator is positive along every positive-probability branch, and the product telescopes to $q$ because $v_0^T C_0v_0=S_n$. In a device implementation renormalize the vectors and matrices as needed, retaining logarithmic scales for the measured ratio.

## 4. What to measure and what can fail

Use two chains of the same odd length, for example $3,5,7$, at fixed total parity with their rotation link off during the idle interval. In the decoupled model the signed difference of the two basis energies has form $b+\epsilon_L\pm\epsilon_R$, with a sign depending on total parity and basis convention. Allow an unknown additive offset $b$ constant during a matched pair. Hold the right controls fixed, draw a left sign vector from $q$ and compare **signed** frequencies with its global reversal. The half difference returns $\epsilon_L$. Repeat for the right chain. For independent target signs the variances add. Signed readout requires phase-referenced quadratures and calibrated parity labels. Magnitude-only spectroscopy does not generally implement the subtraction.

Plot $\log\sqrt{V_n}$ against $n$ and compare with the finite envelopes in (2). As an example take $a=0.18$, $g=0.04$. Then $r<0.31$ and $\lambda_+<0.060$, giving a strong odd-length suppression even with nonzero mismatch. Use the measured link values to compute $q$ and $S_n$ for each sample. A deterministic error in the extracted splitting at most $\delta h|D_n|$ changes $X$ by at most $2\delta+\delta^2$. This is a stringent resolution requirement at large $n$. With additive independent unbiased readout errors a product of two repeats removes the usual positive square bias, but its variance still requires separate control. The bound (3) counts programmed settings under ideal readout. It does not bound measurement time or the number of repeats needed to resolve a setting.

Random drift during a pair, detuning-dependent link shifts, phase errors and poisoning can invalidate this comparison. Interleave reversed settings, monitor link-off isolation and total parity, and report parity loss and acquisition delay separately. Unobserved parity changes cannot be removed by the sign algebra. This test concerns an imposed quasistatic onsite-noise law in the idle encoding, without predicting protection of rotations or an intrinsic Ramsey time.

[Minimal-chain oscillations](https://arxiv.org/abs/2607.09511) and the [three-site chain](https://arxiv.org/abs/2402.19382) give experimental context. Run `python -I -B check.py` with NumPy. The [output](output.txt) verifies (1), the sampler and its expectation by enumerating settings at four odd lengths.
