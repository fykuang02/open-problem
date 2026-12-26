# PC-4572 · An extensive count of exact states with enhanced spin-one orbit weight

**Partial result for fixed interaction range.** At $p=1/2$ consider the zero-energy-density orbit through $|0\rangle$ in the spin-inversion symmetric plane. Every fixed $R\ge1$ and every fixed contrast $K>0$ admit at least $cN$ exact eigenstates with enhanced orbit weight, for all sufficiently large $N$. The two references are the Haar mean in the symmetry sector and a family of equal-mean-energy coherent states arbitrarily close to the orbit. The constant $c>0$ can be very small. There is also a local thermalization alternative below.

The enhancement established here comes from the **energy envelope**. It does not establish a tower, an excess after dividing out that envelope, or unconditional eigenstate thermalization. The states have $E=O(\sqrt N)$ and $E/N\to0$. The proof does not put them in a fixed total-energy window about zero.

## Definition and statement

Use the periodic Hamiltonian and pair term of [Evrard et al., Eqs. (1)–(2)](https://arxiv.org/pdf/2401.06848) extended to the range in the question,

$$
H=\tfrac12\sum_i s_i^x+\frac1R\sum_{i=1}^N\sum_{r=1}^R h_{i,i+r},
\qquad N>2R.
$$

Use $b=(|+1\rangle+|-1\rangle)/\sqrt2$, $d=(|+1\rangle-|-1\rangle)/\sqrt2$. Spin inversion $F$ interchanges the two signed spin states and fixes $|0\rangle$. Work in the joint invariant sector of translations, lattice reflection and global spin inversion, of dimension $D_N$. Fix any orthonormal energy eigenbasis in this sector.

Write $u(t)$ for the one-site spinor of the stated TDVP orbit, with projective period $T$. Its spinor lies in the $0,b$ plane. It passes through $b$ since the rotating zero-energy pendulum of [Evrard et al., Sec. V A, Eq. (10)](https://arxiv.org/pdf/2401.06848) takes the zero-state fraction from 1 to 0. Take that crossing at $t=0$ and let $w(t)=u(t)^{\otimes N}$. For an eigenstate $n$ put

$$
Q_n=\frac1T\int_0^T|\langle n|w(t)\rangle|^2dt,\qquad
q_n=\frac1T\int_A|\langle n|w(t)\rangle|^2dt
$$

where $A$ is a short arc about the crossing, understood modulo the period. The Haar expectation of $Q_n$ is $1/D_N$.

Choose $0<\alpha_0<1/4$. At $\alpha\in[\alpha_0,2\alpha_0]$ let
$x_\alpha=\sqrt{1-\alpha}\,b+i\sqrt\alpha\,d$ and $X_\alpha=x_\alpha^{\otimes N}$. These spinors are off the orbit, with zero mean energy density and single-site infidelity $\alpha$ from $b$. For a fair symmetry comparison let $Y_\alpha$ be the normalized even projection of $X_\alpha$, and set

$$
B_n=\alpha_0^{-1}\int_{\alpha_0}^{2\alpha_0}
|\langle n|Y_\alpha\rangle|^2\,d\alpha .
$$

The comparison also works for the unprojected products, whose overlaps in this sector can only be smaller.

**Theorem.** For fixed $R,\alpha_0$ choose a sufficiently short nonzero arc $A$. For every fixed $K>0$ there is a finite $x>0$ such that, in the shell
$x\le E_n/\sqrt N\le x+1$, at least $cN$ basis states satisfy

$$
Q_n\ \ge\ q_n\ >\ K\,(D_N^{-1}+B_n). \tag{1}
$$

The total $q_n$ mass satisfying (1) is bounded below independently of $N$. Each normalized eigenstate has $q_n\le C/N$ while the total arc weight of an eigenspace is at most $C'/\sqrt N$. Thus at least order $\sqrt N$ distinct energies are required even allowing degeneracy. The constants can depend on $R$ and $\alpha_0$.

**Thermalization alternative.** Fix a block length $\ell$ and trace-norm tolerance $\epsilon>0$. For each sufficiently large $N$ the following alternative holds, with the branch allowed to depend on $N$. Among states obeying (1), either at least $c'N$ have block reduction within $\epsilon$ of $I/3^\ell$, or at least $c'N$ violate that test and have $D_N q_n\ge e^{\eta N}$ for some $\eta>0$. The alternatives can coexist. Thus if exponential concentration relative to Haar is absent in the shells used here, one can select a sequence with increasing contrast and convergence to the thermal state on every fixed block. Absence of exponential concentration is an additional hypothesis.

## 1. Three energy distributions

The spin operators $s^x,s^z$ exchange $0,b$ and $b,d$, respectively, annihilating the unused basis state. The hopping part of $h$ exchanges $0$ with $b$ or $d$ on a bond, with amplitude $1/2$. Every $x_\alpha$ has zero $s^z$ expectation. Acting on its product, the field creates orthogonal single-site deviations, the exchange with $0$ vanishes, and the diagonal interaction in the original spin basis creates orthogonal two-site deviations. Distinct bonds have orthogonal outputs, even when they share a site. Thus the mean energy vanishes and the energy variance per site is

$$
v_\alpha=\frac{1-\alpha}{4}+\frac1{4R},\qquad
v_b=\frac14+\frac1{4R}. \tag{2}
$$

The unrestricted trace state has zero mean and variance per site

$$
v_{\rm tr}=\frac16+\frac{2}{9R}. \tag{3}
$$

Here $\operatorname{Tr}((s^x)^2)=2$, $\operatorname{Tr}(h^2)=2$, and each partial trace of $h$ vanishes. In particular $v_b-v_{\rm tr}=1/12+1/(36R)$. On the whole orbit the mean is zero by TDVP energy conservation. The variance per site $v(t)$ is a smooth function independent of large enough $N$ since only intersecting local terms contribute to the covariance. Shrink $A$ so

$$
\min_A v(t)>\max\{v_{\rm tr},v_{\alpha_0}\}.
\tag{4}
$$

For clarity, the spectral laws of $H/\sqrt N$ in each fixed product or product trace state here converge to centered Gaussians with the indicated variances. Center the local terms and expand a fixed moment of order $k$. Connect occurrences whose supports intersect. A singleton component gives zero, disjoint components factor, and words with $j$ components have count $O_{k,R}(N^j)$ by bounded degree. Only pair components survive the scaling. For each pairing the unrestricted pair sums give the variance factors in their original operator order. Intersections between distinct pairs cost a power of $N$. These are Gaussian moments and determine the law.

The two symmetry restrictions do not change these limiting laws.

- For $Y_\alpha$, the cross terms in each fixed moment have a polynomial prefactor times at most $|1-2\alpha|^{N-2k}$ from untouched sites. The squared norm of the even projection is $(1+(1-2\alpha)^N)/2$.
- The sector projector is the average of $4N$ symmetries. A nonidentity dihedral permutation has at most $N/2+1$ cycles. Its trace against a word of fixed length, with or without spin inversion, is $O_{k,R}(3^{N/2+1})$. To see this expand the word into boundedly many simple tensors and contract a trace around each cycle. For pure spin inversion alone untouched sites give $\operatorname{Tr} F=1$ for the one-site inversion. Thus $D_N\sim3^N/(4N)$ and only the identity affects the limiting moments.

Write $g_v(x)$ for the probability of $[x,x+1]$ under the centered Gaussian with variance $v$. In the specified shell the sums of $q_n$, $1/D_N$ and $B_n$ converge respectively to

$$
M(x)=T^{-1}\int_A g_{v(t)}(x)\,dt,\qquad
g_{v_{\rm tr}}(x),\qquad
\alpha_0^{-1}\int_{\alpha_0}^{2\alpha_0}g_{v_\alpha}(x)\,d\alpha .
$$

Integration follows by bounded convergence. By (4), the ratio of the first limit to the sum of the other two diverges as $x\to+\infty$. Indeed compare the minimum density over the arc at $x+1$ to the maximum control density at $x$. First choose a fixed $x$ with ratio exceeding $4K$, then take $N$ large. Removing states that fail (1) leaves at least $M(x)/2>0$ total $q_n$ mass. This step explains precisely which envelope effect the enhancement detects.

## 2. Why the mass needs many exact states

This step uses the mismatch of the exact and variational velocities. Define the orbit frame $W=T^{-1}\int_A |w(t)\rangle\langle w(t)|dt$ and its exact short-time average

$$
\bar W=\frac1{2s_0}\int_{-s_0}^{s_0} e^{-isH} W e^{isH}ds.
$$

The compression of $\bar W$ to any one eigenspace equals that of $W$. For **individual** $q_n$ an operator norm bound suffices. The total over a degenerate eigenspace needs a separate spectral measure argument.

At the bright crossing choose the parallel phase. The variational velocity of $w$ is the field contribution to $-iHw$ because the pair term contributes only two-site deviations. Their real Gram matrix per site on the projective tangent space is

$$
\begin{pmatrix}
1/4&1/4\\
1/4&1/4+1/(4R)
\end{pmatrix},\qquad \det=1/(16R).
$$

The two velocities stay independent on a sufficiently short arc for fixed $R$. For small enough $A,s_0$ there is consequently a $c_0>0$ such that

$$
|\langle w(t)|e^{-isH}|w(t+h)\rangle|
\le e^{-c_0 N(h^2+s^2)}
\quad (t,t+h\in A,\ |s|\le2s_0). \tag{5}
$$

Here are the uniform remainder details. Divide the matrix element by $\langle u(t)|u(t+h)\rangle^N$. This evaluates the exponential in a normalized product functional whose one-site norm is at most two. Expand $e^{zH}$ in words of bounded local terms with labels linked when their supports meet. Group by connected components of the distinct labels. The functional factors on disjoint supports and the interleaving multinomials cancel the exponential factorials. The normalized sum is over mutually nonadjacent connected sets $S$ with absolute activities bounded by $(e^{4J|z|}-1)^{|S|}$, where $J$ bounds each term norm. This follows by summing each positive multiplicity and using at most two sites per occurrence.

If the label graph has maximum degree $\Delta$, the number of size $k$ sets through a specified vertex is at most $(1+\Delta)^{2k}$ by tracing a spanning tree. In the sum on any induced graph the ratio to the sum deleting a vertex differs from one by at most

$$
\sum_{k\ge1}(1+\Delta)^{2k}(e^{4J|z|}-1)^k 2^{(1+\Delta)k}.
$$

Induct on the number of vertices. A chosen component through the vertex deletes at most $(1+\Delta)k$ vertices, each smaller inverse deletion ratio bounded by two. Choose the disk so the sum is below $1/2$, closing the induction. Summing analytic logarithms gives a bound $O_R(N)$ on that disk. This extends the short-time expansion used in [PC-3548](https://github.com/OpenRSI-Foundation/physics-commons/issues/5623) to off-diagonal product functionals.

Cauchy bounds now give a uniform $O_R(N|s|^3)$ remainder after the second order in $s$. The coefficients per site are the local mean and the intersecting-term covariance sum in the product functional, smooth in $h$ with bounded derivatives. The factored single-site overlap is smooth and stays away from zero. Consequently the logarithm of the modulus divided by $N$ has uniform third-order remainder in $(h,s)$. Its quadratic part is minus one half the projective velocity Gram form per site, by differentiating the overlap of normalized vectors at coincidence. Positivity at the crossing and continuity prove (5).

The synthesis operator with columns $e^{-isH}w(t)$ and measure $dt\,ds/(2s_0T)$ has product with its adjoint equal to $\bar W$. Its Gram kernel is bounded by (5) on differences of the coordinates. Integrating this Gaussian in either variable pair costs $O(1/N)$. The elementary integral norm bound from Cauchy–Schwarz therefore gives $\|\bar W\|\le C/N$, and $q_n\le C/N$. Together with the positive mass in Section 1 this proves the extensive count of orthogonal eigenstates.

For a distinct-energy count, fix $t$ and write $\mu_t$ for the spectral probability of $w(t)$. Equation (5) at $h=0$ and the nonnegative triangular Fourier kernel imply

$$
\mu_t(\{a\})\le \int \operatorname{sinc}^2(s_0(E-a)/2)\,d\mu_t(E)
\le\frac1{s_0}\int_{-s_0}^{s_0}e^{-c_0Ns^2}ds=O(N^{-1/2}).
$$

Here $\operatorname{sinc} y=\sin(y)/y$. Integrating over $A$ gives this bound on the **total** $q_n$ in a single eigenspace, regardless of degeneracy. This implies at least order $\sqrt N$ distinct energies.

## 3. Local test

For fixed $\ell,\epsilon$, at most $D_N e^{-\gamma N}$ basis states in the sector can fail the local test, for some $\gamma>0$ and large $N$. A finite Hermitian basis on the block converts trace-norm failure to deviation by a fixed amount in some traceless observable. Include both signs. All translations have the same expectation in a momentum-zero state, so average over $\lfloor N/\ell\rfloor$ disjoint blocks. For a fixed centered observable $O$, spectral Jensen gives

$$
e^{t\langle n|\sum_j O_j|n\rangle}\le
\langle n|e^{t\sum_j O_j}|n\rangle .
$$

Summing over the deviating states and bounding by the full trace costs $3^N(\operatorname{Tr}(e^{tO})/3^\ell)^{\lfloor N/\ell\rfloor}$. The centered log moment is $O(t^2)$, so a sufficiently small fixed $t>0$ proves exponential rarity after the threshold factor, since $3^N/D_N$ is polynomial. In particular the shell microcanonical local limit is also the infinite-temperature state.

Bad states with $D_N q_n<e^{\gamma N/2}$ carry at most $e^{-\gamma N/2}$ total arc mass. After discarding them, a positive mass in (1) remains. Either the good states or the exponentially enhanced bad states carry at least half of it. The individual bound $C/N$ proves the alternative with $\eta=\gamma/2$. If the second possibility is excluded by a subexponential upper bound on $D_N q_n$ in each such shell, take successively larger fixed $K,\ell$ and smaller $\epsilon$, raising the size thresholds so $E_n/N\to0$. This proves the conditional sequence assertion. Counting rarity alone does not supply that extra upper bound.

## Reproduction and scope

Run `python -B -I -X utf8 check.py` with NumPy. The [output](check_output.txt) verifies (2) and the Gram determinant by applying the unprojected ring Hamiltonian at five ranges, checks the pair and field traces and displays the parity-projected control correction. The listed Gaussian masses use the single bright spinor and a single off-orbit spinor to illustrate how small the shell probabilities can be. They are not a finite-size count estimate.

The proof uses the stipulated trajectory, without computing a Lyapunov exponent. The mechanism needs two independent velocities at the selected crossing and a variance gap. Neither property by itself diagnoses chaotic scarring. The exact status of local ETH for the enhanced states, beyond the alternative above, remains open.
