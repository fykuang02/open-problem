# PC-90773 · An inverse-length bound in the excited singlet sector

**Partial theorem.** For every sufficiently large $N$ divisible by four in the [spin-3/2 problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090773/),
$$
 0<E_s(N)-E_0(N)\le C/N .                                        \tag{1}
$$
This is specifically a second **singlet**. The proof does not postulate dimerization, a low triplet, or a nonzero weight in the singlet sector of a single twist. It extends to each fixed half-odd-integer spin. I also obtain $Q(N)\ge0$ by a transfer argument. These results do not distinguish the two proposed limits of the quotient.

The physical comparison is [Hallberg et al., Eqs. (1), (6)–(8)](https://arxiv.org/pdf/cond-mat/9603082). The construction starts with a [local Lieb–Schultz–Mattis twist](https://arxiv.org/abs/1708.05186). The additional issue is how to force that cheap excitation into the desired spin sector. A mirror pair has a positive singlet fraction. A relative rotation bound prevents its singlet part from being exhausted by the ground state unless one twist already works. The bond-field estimate used below is also used for single-spin correlations in the earlier PC-14055 note.

## A finite-ring rotation bound

Here are details of the reflection input, in the spirit of [Lieb and Schupp](https://arxiv.org/abs/math-ph/9910037). Let $Z_j=S^z_j$, $E_0$ be the ground energy, and $K$ bound the norm of a single transverse exchange $S^xS^x+S^yS^y$ across a bond. On an even ring, for all real bond fields,
$$
 H-\sum_j h_j(Z_j+Z_{j+1})+\tfrac12\sum_j h_j^2\ \ge E_0.
$$
To see this, minimize the ground energy of the left side over fields and choose a minimizer with as many zero bonds as possible. Coercivity ensures existence. If a field is nonzero, bisect across that bond and its opposite. Use a left basis and its reflected time reversal on the right, so that a state is a coefficient matrix $C$ with Hilbert-Schmidt norm one. Up to constants each cut bond contributes half the sum of squared norms $\|XC-CX-u C\|_2^2$, with $X$ an end spin component and $u$ the cut field for the $z$ component only. If $C=UDV^*$ is a singular value decomposition then
$$
 \|XC-CX-u C\|_2^2\ge\tfrac12\|[X,UDU^*]\|_2^2+\tfrac12\|[X,VDV^*]\|_2^2 .
$$
Indeed in the bases of $U,V$ the diagonal terms cost nonnegative squares, and the excess for each pair $i<j$ is $2D_iD_j|(U^*XU-V^*XV)_{ij}|^2$. Reflect one internal half to the other with reversed field signs and both cut fields zero, using $UDU^*$ for the left choice and $VDV^*$ for the right. The average of the two internal energies equals the old one by the reduced density matrices. Thus both choices still minimize, and at least one has more zero bonds, a contradiction. At zero field the same comparison and ground-state uniqueness allow a choice $C\ge0$ for every cut separately. In particular
$$
 \langle A\otimes\Theta A\Theta^{-1}\rangle=\operatorname{Tr}(C A C A^*)\ge |\langle A\rangle|^2                       \tag{R}
$$
where $\Theta$ includes reflection. The inequality follows by Cauchy-Schwarz applied to $C^{1/2}AC^{1/2}$ and $C$.

Put $f_j=(g_j+g_{j-1})/2$ for real piecewise smooth bond profiles $g_j(s)$ in imaginary time, and $F(s)=\sum f_j(s)Z_j$. For $s\ge t$ the log norm of $e^{F(s)}e^{-(s-t)(H-E_0)}e^{-F(t)}$ is at most
$$
 \int_t^s\left\{\tfrac18\sum_j \dot g_j^2+
 K\sum_j [\cosh(f_j-f_{j+1})-1]\right\}du.                       \tag{A}
$$
The Hermitian part of the left generator is bounded by the integrand. Indeed apply the field bound with $h_j=\dot g_j/2$ and note that the two transverse hopping factors average to a hyperbolic cosine in that part. Differentiation of squared norms proves (A). Rotation invariance allows any common axis.

Two consequences will be useful. Write $Z(f)=\sum f_j Z_j$. Use the negative-time ramp $g_j(s)=u(1+s/T)_+g_j$ for $s\le0$ in (A) acting on the ground state $\Omega$. Since $\langle Z(f)\rangle=0$, comparing second derivatives of the exponential bound at $u=0$ gives
$$
 \langle Z(f)^2\rangle\le \frac{\sum g_j^2}{4T}+\frac{KT}{3}\sum_j(f_j-f_{j+1})^2.              \tag{2}
$$
For a block of $m$ spins, the variance of its total $z$ spin is $O(m)$ by taking $g=1$ on internal bonds, zero elsewhere, $T=1$, and correcting two half-weight endpoints by bounded operators. For a bounded function $p$ supported there with global Lipschitz constant $O(1/m)$, the variance of $Z(p)$ is $O(1)$. Indeed take $g_j=p_j$ and $T=m$. The error in replacing $p$ by the resulting $f$ has bounded $\ell^1$ norm. All constants are independent of the rest of the ring.

The second consequence concerns **arbitrary** operators $A,B$ of norm at most one in two intervals of length $m$, related in location by reflection across opposite bonds. Place their centers near the quarter points of the ring, separated by $N/2+O(1)$. For every $\varepsilon>0$ there is a fixed $D$ such that when $N\ge Dm$,
$$
 |\langle A B\rangle-\langle\mathcal P(A)B\rangle|\le\varepsilon,   \tag{3}
$$
where $\mathcal P$ is the invariant part under common spin rotations. This is not a clustering assertion for scalar observables.

To prove (3) choose any rotation axis. Write $A=\sum_q A_q$ as the Fourier components under rotation about that axis, so that $q$ is integral and $\|A_q\|\le1$. Take $g_j(s)$ constant $\pm a$ in the disk of radius $2m$ about the first center in space and imaginary time, zero outside radius $R=\lfloor N/8\rfloor$ and proportional in the annulus to $\ln(R/r)$ with $r$ radial distance. Use bond midpoints for its spatial coordinate. For fixed $a$ the action (A) over the entire time axis is at most $C_a/\ln(R/(2m))$ for $R\ge 8m$. Indeed the spatial increments and time derivative are bounded by $C a/[r\ln(R/(2m))]$ away from the disk, with $r$ replaced by $\max(2m,r)$ near its edge. The number of bonds times time measure up to radius $r$ is $O(r^2)$. Summing the quadratic cost over doubling annuli gives the estimate, since increments are bounded for fixed $a$ and cosh minus one is then at most a constant times the square.

Insert $A_q B$ between ground-state propagators at time zero, with the outer times beyond the profile support. Applying (A) to the two sides and conjugating the insertion by $e^{F(0)}$ with the appropriate sign gives
$$
 |\langle A_q B\rangle|\le e^{-a|q|+C_a/\ln(R/(2m))}.
$$
Hence rotating $A$ changes the expectation by at most $4e^{C_a/\ln(R/(2m))}/(e^a-1)$. Choose $a$ large, then $D$ large. Every rotation has an axis, so averaging proves (3).

## A singlet trial vector

On the first interval take $U=\prod_{j=1}^m e^{2\pi i j Z_j/m}$, numbered from its left end. Put $U'=\Theta U\Theta^{-1}$ on its mirror. For $W=U$ or $UU'$ the energy excess of $W\Omega$ is at most $C/m$. Indeed each twisted bond changes relative angle by $O(1/m)$ modulo $2\pi$, the term linear in the sine has zero expectation by the singlet symmetry, and the remaining terms are quadratic. Also $|\langle U\rangle|=O(m^{-1/2})$. Translation by one site multiplies $U$ by $-\exp[-2\pi i\sum_{j=1}^m Z_j/m]$, using $e^{2\pi i Z_{m+1}}=-1$. Apply translation invariance, $|1-e^{ix}|\le|x|$ and (2). This minus sign is the parity input.

Let $P$ denote the total singlet projection. Uniformly in $m$,
$$
 \langle U\Omega,\mathbf S_{\rm tot}^2 U\Omega\rangle\le C .
$$
In fact conjugating any component of $\mathbf S_{\rm tot}$ by $U$ and subtracting the original gives spin sums with the profiles $\cos(2\pi j/m)-1$ and $\sin(2\pi j/m)$, extended by zero. Apply (2) to them. Thus the overlap $\langle U\Omega,G U\Omega\rangle$ has modulus at least $1/2$ for rotations $G$ in a fixed neighborhood of the identity, by integrating the infinitesimal generator along the rotation.

For the mirror pair, use the normalized Haar projection and (R) with $A=U^*GUG^{-1}$. Time reversal commutes with spin rotations. Hence
$$
 \|P UU'\Omega\|^2
 =\int\langle A\otimes\Theta A\Theta^{-1}\rangle\,dG
 \ \ge\ \int |\langle U\Omega,G U\Omega\rangle|^2\,dG\ \ge\ p>0 .  \tag{4}
$$
This uses positivity separately at every rotation, so large angles cannot cancel the small-angle contribution.

Choose (3) with $\varepsilon=\sqrt p/4$, fix its $D$ and take $m=\lfloor N/D\rfloor$. If $\|P U\Omega\|\ge\sqrt p/4$, the first trial already has excited singlet weight bounded below for large $m$ by its small vacuum overlap. Otherwise $\mathcal P(U)\Omega=P U\Omega$ and (3) implies
$$
 |\langle UU'\rangle|\le \sqrt p/4+|\langle U'\mathcal P(U)\rangle|\le\sqrt p/2 .
$$
By (4) the second trial then has excited singlet weight at least $3p/4$. The singlet projection with the ground state removed commutes with $H$, and $H-E_0$ is nonnegative, so the Rayleigh bound proves (1).

## Sign of the quotient and limits

At fixed inverse temperature $\beta$, stagger the on-site time-reversal basis change (use the time-reversed local basis on odd sites). In matrix entries the Hamiltonian has bonds $-\sum_a S^a\otimes\overline{S^a}$ with the first factor on an even site. In the time-ordered expansion of the trace, label each bond by a finite ordered list of insertion times in $[0,\beta]$ and spin axes. Integrate with ordered Lebesgue measure and sum over axes, including the empty list. The even-site tensor $T(x,y)$ is the trace of the time-ordered product of matrices on the merged two lists. It is symmetric in the list arguments. Odd sites give its complex conjugate. The kernel is Hilbert-Schmidt by the bound $(2S+1)S^{|x|+|y|}$ and factorial simplex volumes. Contraction therefore gives
$$
 Z_N=\operatorname{Tr}(TT^*)^{N/2},\qquad Z_{2N}\le Z_N^2 .
$$
Taking $\beta\to\infty$ yields $E_0(2N)\ge 2E_0(N)$. This gives the stated sign. In the exact quotient $Q(N)=4[E_0(2N)-2E_0(N)]/\Delta_{\rm comb}(N)$ neither a matching lower bound for the denominator nor the requisite sharp comparison with the numerator follows. In particular a singlet upper bound cannot prove $\limsup Q<3$.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Checks](check.py) evaluate both singlet projections and the group integral on small rings. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
