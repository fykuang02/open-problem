# PC-15729 · Common soft-phonon asymptotics of a hybrid atom–dimer–trimer ground state

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015729/) · [Code](check.py) · [Output](check_output.txt) · [Research log](log.md)

Equation (1) describes the **whole hybrid ground state** in an effective model. Conditioning on any occupied internal component leaves the leading soft coefficient unchanged. The split between cluster-forming bosons and the extra Fock space is a model assumption. This result cannot tell whether a trimer itself binds a cloud or determine its strength.

[Christianen, Cirac and Schmidt, p. 21](https://arxiv.org/pdf/2306.09075#page=21) distinguish the dressing of the molecule from using two excitations to form it. The [later three-level study](https://arxiv.org/pdf/2606.20440#page=3) treats atom–dimer–trimer mixing and notes the missing gapless scattering continuum. I retain an independent Fock space for that continuum. This effective-model result does not derive the cluster parameters from finite-range potentials or count atoms in the condensate deformation.

## 1. Hamiltonian and result

Use $\hbar=1$, momentum measure $dk=d^3k/(2\pi)^3$ and the associated delta normalization. Write $K=d\Gamma(k)$ for phonon momentum and $H_f=d\Gamma(\omega)$ for their energy. With $m$ the bath atom mass, $c>0$ the sound speed and $n_0$ the condensate density, put

$$
e_k=\frac{|k|^2}{2m},\qquad
\omega_k=\sqrt{c^2|k|^2+e_k^2},\qquad
f(k)=\chi(k)\sqrt{n_0 e_k/\omega_k}.
$$

The real even cutoff $\chi$ is bounded, compactly supported and continuous at zero with value one. In the total momentum fiber $P$ consider

$$
H(P)=h+\tfrac12\mathcal M^{-1}|P-K|^2+H_f+
G\int f(k)(a_k^\dagger+a_k)\,dk .
$$

Here $h$ is a finite Hermitian cluster mixing matrix, $\mathcal M>0$ a positive mass matrix, for example $\mathrm{diag}(M,M+m,M+2m)$, and $G$ the Hermitian linear coupling to a bath density fluctuation. They need not commute. Energies in $h$ include removal of bound bath particles from the condensate. This model treats the density vertex exactly but omits other vertices, notably two-phonon scattering, changes of cluster form factors and phase-dependent conversion terms. [Lampart and Triay](https://arxiv.org/abs/2411.11655) obtain a Fröhlich regime under different repulsive hypotheses. That limit does not justify the present model at attractive unitarity.

Assume $H(0)$ has a unique normalized ground vector $\psi$ up to phase, with energy $E$ equal to the infimum over all fibers. Let $T$ be any internal orthogonal projector, for instance onto the atom, dimer or trimer state, and set

$$
w_T=\|T\psi\|^2,\quad \gamma=\langle\psi,G\psi\rangle,\quad
N_\Lambda=d\Gamma(\mathbf 1_{0<|k|<\Lambda}),\qquad
A=\frac{n_0|\gamma|^2}{8\pi^2 m c^3}.
$$

For every fixed positive integer $s$ I obtain

$$
\Pr(T,N_\Lambda=s)=w_T\frac{(A\Lambda^2)^s}{s!}+o(\Lambda^{2s}),
\quad
\Pr(T,N_\Lambda=0)=w_T(1-A\Lambda^2)+o(\Lambda^2).
\tag{1}
$$

In particular the conditional mean is $A\Lambda^2+o(\Lambda^2)$ when $w_T>0$. The coefficient uses the **fully dressed** vertex. It equals a constant times the squared derivative of the ground energy with respect to an auxiliary static addition $uG$ to $h$, if that derivative exists. Indeed testing with $\psi$ for both signs of $u$ proves the derivative equals $\gamma$. If $G$ is strictly positive or negative then $\gamma\ne0$. Cancellation is possible for indefinite vertices. Equation (1) does not imply a Poisson law at fixed finite cutoff.

## 2. Many-phonon identity and domains

For a nonempty list $I$ of momenta write $k_I=\sum_{i\in I} k_i$, $\Omega_I=\sum_{i\in I}\omega_{k_i}$ and $v_I=(\prod_{i\in I}a_{k_i})\psi$, with $v_\varnothing=\psi$. Commuting these annihilators through the eigenvalue equation gives

$$
v_I=-[H(-k_I)-E+\Omega_I]^{-1}
 \sum_{i\in I} f(k_i)Gv_{I\setminus i}.
\tag{2}
$$

Moving $a_k$ through the recoil replaces $K$ by $K+k$. The field commutator removes one momentum label. Every resolvent has norm at most $1/\Omega_I$. Induction thus yields

$$
\|v_I\|\le\prod_{i\in I}\frac{\|G\|\,|f(k_i)|}{\omega_{k_i}},
\tag{3}
$$

since $\sum_{i\in I}\omega_{k_i}/\Omega_I=1$. Pull-through identities are standard in translation-invariant field models, see e.g. [Dam and Hinrichs](https://arxiv.org/abs/1909.07661) for a different infrared setting.

Equation (2) can be obtained on annuli away from $k=0$ without assuming finite phonon moments. The field is bounded relative to $(1+H_f)^{1/2}$ since $f,f/\sqrt\omega$ are square integrable. Thus the operator domain is the free one, $D(K^2)\cap D(H_f)$. The same creation and annihilation estimates with energy weights give

$$
\|(1+H_f)^r \phi(f)\xi\|
\le C_r\|(1+H_f)^{r+1/2}\xi\|,\qquad r\ge0,
$$

where $\phi(f)$ denotes the field integral. Indeed adding a momentum in the support of $f$ increases the energy by a bounded amount, and removing one decreases it. Apply the ordinary field bounds to the absolute sector wave functions weighted before the operation. The free part without $h$ commutes with $H_f$ and dominates it. Solving the eigenvalue equation using its shifted inverse therefore bootstraps $\psi$ from one energy power to arbitrarily many by half steps. On a fixed annulus the integrated squared norm of $v_I$ is bounded by the corresponding energy moment divided by the annular minimum energy to power $|I|$. Testing first against finite smooth compactly supported sector vectors gives (2) weakly almost everywhere by the commutations above. Those vectors are a common core, so the bounded resolvent gives the stated identity. Finally exhaust the punctured space by annuli and apply (3).

## 3. Factorization without an isolated pole

For bounded vectors $a_\epsilon\to a$ and positive $b_\epsilon\to b>0$ set

$$
R_\epsilon=[H(-\epsilon a_\epsilon)-E+\epsilon b_\epsilon]^{-1}.
$$

Then $\epsilon R_\epsilon\to|\psi\rangle\langle\psi|/b$ strongly. The rescaled norm is uniformly bounded. On vectors $(H(0)-E)\xi$ from the free domain the result follows by inserting $R_\epsilon^{-1}$, since the difference of the two operators on $\xi$ is $O(\epsilon)$. Such vectors are dense in $\psi^\perp$. On $\psi$ itself use

$$
\psi=\epsilon R_\epsilon
  (b_\epsilon+\mathcal M^{-1}a_\epsilon\cdot K+
        \epsilon \mathcal M^{-1}|a_\epsilon|^2/2)\psi .
$$

The expectation of $\mathcal M^{-1}K$ vanishes since the trial energy of $\psi$ in any other fiber cannot decrease. Thus the velocity term tends to zero after applying the rescaled resolvent. This proves the limit even though the orthogonal continuum may reach the same energy.

Put $k_i=\epsilon q_i$ with fixed nonzero $q_i$. From (2), recursively choosing its measurable resolvent representative,

$$
\epsilon^{|I|/2}v_I\ \longrightarrow\
\psi\prod_{i\in I}
\left[-\gamma\sqrt{\frac{n_0}{2m c^3 |q_i|}}\right].
$$

Indeed $\Omega_I/\epsilon\to c\sum |q_i|$, while $f(\epsilon q_i)/\sqrt\epsilon\to\sqrt{n_0|q_i|/(2mc)}$. Projecting $G\psi$ onto $\psi$ produces $\gamma$. Summing over the removed momentum cancels $\sum |q_i|$ exactly. Strong convergence applies to the varying vectors by (3) and the inductive norm limit.

## 4. Probabilities and finite-cutoff bounds

The integral of $\|T v_I\|^2$ over the soft ball in every momentum is the projector-weighted falling factorial moment of order $s=|I|$. Rescaling with $\epsilon=\Lambda$ gives the factor $\Lambda^{2s}$. The majorant after scaling is a constant times $\prod_i |q_i|^{-1}$ on unit balls by (3), so dominated convergence gives $w_T(A\Lambda^2)^s+o(\Lambda^{2s})$. Terms above occupation $s$ contribute at most the next factorial moment to the current one. This proves (1). Taking $T=I$ gives the unconditional result. For each fixed $s$ the corresponding probability is strictly positive for some small cutoff if $w_T A>0$, ruling out any finite total phonon truncation in the selected component.

For a region $B$ define

$$
U_B=\int_B \|G\|^2|f(k)|^2/\omega_k^2\,dk .
$$

All unconditional factorial moments there are bounded by $U_B^s$. The total mean is finite even with no infrared cutoff. Specialize now to the trimer projector. In particular the **bare trimer and no additional phonons** weight $Z_T$ obeys

$$
\max(0,w_T-U_{\mathbb R^3})\le Z_T
\le w_T-\Pr(T,N_\Lambda\ge1).
$$

The deficit on the right is at least $w_T A\Lambda^2+o(\Lambda^2)$ in the small-ball limit. A finite-window lower bound can also be written using $B_k=H(-k)-E+\omega_k$. Taking the inner product of (2) for one momentum with $B_k\psi$, and splitting the result with $T$ and $1-T$, yields

$$
\|T a_k\psi\|\ge
\frac{|f(k)|}{\|T B_k\psi\|}
\left[|\gamma|-\frac{\|(1-T)B_k\psi\|\,\|G\|}{\omega_k}\right]_+ .
$$

Use zero if the denominator vanishes. The vector $B_k\psi$ here involves only recoil and $\omega_k$. Integrating the squared bound over a region and subtracting $U_B^2/2$ bounds $\Pr(T,N_B\ge1)$ from below by the first two factorial moments. The bound can become vacuous. Neither $w_T$ nor $Z_T$ equals the radio-frequency injection residue without specifying the source operator.

## What conditioning can identify

In Section 3 the vector limit is a scalar times $\psi$ **before** applying any projector. Therefore even for $T G=G T=0$, the conditional coefficient for $w_T>0$ is the same as in every other occupied component. For example set $G=g(1-T)$ with $g>0$ and allow off-diagonal mixing in $h$. Whenever the assumed ground state exists with $0<w_T<1$, $\gamma=g(1-w_T)>0$ despite zero trimer coupling. Equivalently $\Pr(T\mid N_\Lambda=s)\to w_T$ for each fixed $s$ when $A>0$. Attribution to a particular cluster would require independent microscopic information or a different diagnostic.

## Checks and limits

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. A three-level, four-mode recoil Hamiltonian with noncommuting $h,G$ tests conditional one-, two- and three-phonon probabilities as two test cells shrink. The occupation cutoff is increased independently. A radial integral checks the continuum normalization. As suggested in the review, the code also sets the trimer row and column of $G$ to zero. At test momentum 0.003 with occupation cap four, the one-phonon probabilities divided by the corresponding leading predictions are 1.0304, 1.0217 and 0.9858 in the atom, dimer and trimer channels respectively, with common $\gamma\simeq0.23523$. This is a finite-cell control for the interpretation. The parameters are illustrative. Microscopic matching, hard-momentum cloud size and the full spectroscopy of the strongly attractive system remain open.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
