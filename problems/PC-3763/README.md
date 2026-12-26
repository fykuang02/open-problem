# PC-3763 · An isolated Floquet scar without a finite-range parent via local phase splitting and continuous-time dressing

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003763/) · Local mathematical research note

## Claim and precise setting

There is an example under the stated allowance of a local constraint. It uses an inhomogeneous open chain, a fixed right boundary condition, bounded nearest-neighbor interactions and a period independent of size. On its **physical** Hilbert space the spectrum is simple. Apart from at most \(1+n^5\) states, the eigenstates approach the normalized trace uniformly on each fixed interval length, where \(L/4\le n\le L\) counts active qubits. One distinguished eigenstate has a one-site polarization at least \(3/4\) and, for all sufficiently large \(L\), no nonscalar parent even of range \(\lfloor n/32\rfloor\).

Two qualifications matter. A constrained suffix is inert and its length varies with the cut, although the local rules never change. Without that constraint the same construction gives ordinary qubits along the subsequence \(L=4^j\). The dressing is a finite-time Hamiltonian evolution whose tails matter even when they are tiny. There is no claim of a uniform lower bound on the smallest covariance eigenvalue, no exclusion of quasi-local parents, and no claim of spatial translation invariance.

## 1. A fixed chain of binary gates

Use the established maximal-register construction of [Ippoliti and Long, Appendix on linear feedback shift registers](https://arxiv.org/pdf/2509.04410), including their nested-size observation from [Cohen, Theorem 1](https://doi.org/10.1007/978-3-540-24633-6_16). In particular one can fix a single binary sequence \(b_i\) such that for \(n=1,4,16,\ldots\)

\[
p_n(z)=z^n+b_1 z^{n-1}+\cdots+b_{n-1}z+1
\]

is primitive over \(\mathbb F_2\). To pass from \(n\) to \(4n\), prescribe the first \(n-1\) nonleading coefficients already used and fix one allowed extension forever. Only these nested sizes need maximal registers. The constant coefficient is always one.

On computational basis bits put the reversible two-site gate with matrix
\(B_i=\left(\begin{smallmatrix}b_i&1\\1&0\end{smallmatrix}\right)\) at bond \(i\). Run all odd bonds then all even bonds. The induced binary linear map \(A\) has characteristic polynomial \(p_n\). Indeed \(B_1\cdots B_{n-1}\) in the full chain has first row \((b_1,\ldots,b_{n-1},1)\) and unit subdiagonal. Every ordering has the same characteristic polynomial. Disjoint gates commute and a cyclic move of the first factor to the end is a similarity. To sort, take the largest \(i\) with \(B_{i+1}\) before \(B_i\). Its other neighbor \(B_{i+2}\), if present, is also later. Commute \(B_{i+1}\) to the front and move it to the end. This moves that inversion one bond to the right or removes it at the endpoint. Repeat until sorted. The one-bit case is the identity.

Thus in field coordinates \(A\) multiplies by a generator of \(\mathbb F_{2^n}^{*}\), with a fixed zero and a single orbit of length \(N=2^n-1\). All gates are local unitaries, realizable by Hermitian logarithms of norm at most \(\pi\) for unit time in each layer.

## 2. Splitting the two unit eigenvalues without assuming chaos

Use the same one-site phase before the two layers at every size,

\[
V|x\rangle=e^{i\alpha x_1}|Ax\rangle,\qquad \alpha/(2\pi)=\sqrt{2}-1 .
\]

Zero remains at eigenvalue one. On the nonzero orbit \(V^N=e^{i\alpha 2^{n-1}} I\). Its \(N\) roots are all simple and none equals one. In particular the zero state is an exact isolated eigenvector in the sense of nondegeneracy, without a size-independent spectral gap requirement.

A mean-square argument works even for arbitrary phases on the orbit. Index its points by \(x_t=A^t x_0\) modulo \(N\), for a nonzero seed \(x_0\). Normalized orbit eigenvectors have amplitudes \(N^{-1/2}h_t e^{-2\pi i kt/N}\) with the same unimodular \(h_t\) for all \(k\). A nonidentity diagonal Pauli has expectation \(-1/N\). For a Pauli \(P=X^v Z^w\) up to phase with \(v\ne0\), set \(a_k=\langle P\rangle_k\). Each pair \(x_{t+d}=x_t+v\) contributes a Fourier term of modulus \(1/N\) at frequency \(d\). For every \(d\ne0\) there is exactly one such pair, since \(A^d-I\) is invertible and its solution is nonzero. Frequency zero is absent. Plancherel gives

\[
\sum_{k=0}^{N-1}|a_k|^2=(N-1)/N.
\]

At most \(n^2\) orbit states exceed \(1/n\) for any given Pauli. All intervals of length \(\lfloor\log_2 n\rfloor\) together use at most \(n^3\) strings and cover all shorter supports. Exclude their union of bad states and the computational basis state labeled by zero. For each fixed length \(s\), all remaining states differ from the normalized trace on every norm-one operator of that length by at most \(4^s/n\) for large \(n\), by Pauli expansion. This argument permits a polynomial exceptional set, precisely the tolerance in the question.

## 3. Destroying all exact finite-range parents simultaneously

Write \(W\) for time-one evolution by bounded continuous one-site and nearest-neighbor Hamiltonian terms \(K_j(u),K_{j,j+1}(u)\), \(0\le u\le1\), on a half-line truncated to the active chain. Require each term to have sup norm at most \(\eta=1/16\). These controls are chosen once. The physical drive in time order implements \(W^\dagger,V,W\), with the first evolution obtained by reversing the sign and time of the last. The distinguished state is \(W|0^n\rangle\). Its \(Z_1\) expectation differs from one by at most \(4\eta\), by integrating the commutator with the two terms meeting site one.

Thermality on the same good set survives. At any fixed support size the conjugated observable can be approximated in norm, uniformly in size and position, by evolving in a collar of \(d\) additional sites on each side. The error tends to zero as \(d\to\infty\) by the [Lieb–Robinson estimate for bounded time-dependent interactions](https://arxiv.org/abs/1810.02428). Apply the preceding Pauli bound at fixed enlarged support, then send \(d\) to infinity. The trace itself is unchanged by conjugation.

Here is the existence proof for the controls. Put \(r=\lfloor n/32\rfloor\). Include \(I\) and every distinct nonidentity Pauli on intervals of length at most \(r\), only once each. For \(\psi=W|0^n\rangle\) let \(D_n\) be the determinant of the Gram matrix of the vectors \(P\psi\) on this list. If \(D_n>0\) then even a complex linear combination of those Paulis with \(\psi\) as eigenvector must be scalar, by subtracting its eigenvalue. Equivalently the centered Gram matrix without \(I\) is positive definite by the Schur complement.

* **A witness at each fixed large size.** For a random graph with independent unbiased edges, let \(\Gamma\) be its binary adjacency matrix. The graph state prepared by controlled signs on \(|+\rangle^{\otimes n}\) has stabilizers labeled by \((u,\Gamma u)\), as follows by conjugating the individual \(X\)'s. For a prescribed set \(S\) of \(2r\) sites and a nonzero \(u\) supported there, the coordinates of \(\Gamma u\) off \(S\) are independent fair bits. The probability of any nonidentity stabilizer of weight at most \(2r\) is at most
\[
{n\choose 2r}\,2^{4r-n}\le 2^{n[H_2(1/16)+1/8-1]}<1 ,
\]
where \(H_2\) is binary entropy in bits. For a graph avoiding these stabilizers, any two distinct listed Paulis have product of zero expectation, since the graph-state projector is the normalized stabilizer sum. Thus \(D_n=1\). This graph state can be prepared with nearest-neighbor swaps, controlled signs and single-site rotations. At this witness stage only, arbitrarily large **finite** strengths are allowed to fit the sequence into unit time, using disjoint smooth pulses with prescribed integrals.
* **Returning to uniformly weak controls.** Use the countable product of the closed sup-norm balls of continuous Hermitian controls, a completely metrizable space. For fixed \(n\), \(D_n\) depends on finitely many controls and is continuous. Along any real affine line of controls it is real analytic by the norm-convergent finite-dimensional Dyson series on compact parameter sets. Every nonempty relatively open set contains a point with its finitely many relevant controls strictly inside their balls, by contracting them slightly. Interpolate from there toward the finite-size witness, leaving the other terms unchanged. Small positive parameters stay in the open set. The determinant cannot vanish on that entire interval since it equals one at the witness parameter. Thus \(D_n>0\) is open dense, even in the weak balls.
* **One choice for the infinite family.** Baire's theorem intersects these open dense sets over all sufficiently large \(n\). Fix one such sequence. This does not require a size-dependent mixing angle. The same proof explains why the covariance can be extremely ill-conditioned without ever being singular.

The argument needs continuous-time tails. A bounded-depth replacement of \(W\) acting on a product state would conjugate a one-site parent into another strictly local parent.

## 4. All integer lengths with one fixed local constraint

Give every site three states \(0,1,\perp\) and let \(a_i=1\) on \(0,1\), zero on \(\perp\). The following fixed diagonal rules are local, with the same open boundary convention for every cut.

* At positions \(i=4^j\), \(j=0,1,\ldots\), impose \(a_i=1\).
* At every other site impose \(a_i=a_{i+1}\). The exterior right neighbor has fixed value zero.

These are one-site or nearest-neighbor projector constraints. Reading from right to left proves that exactly the first \(n=\max\{4^j:4^j\le L\}\) sites are active and all others are forced to \(\perp\). Thus the physical dimension is \(2^n\), exponential in \(L\). The normalized trace in the question is the normalized trace on this space. Extend each Hamiltonian term by zero whenever any site of its support is inactive, so the unitary there acts trivially. This preserves the constraint, and truncation to any length uses precisely the same local terms. The boundary condition is part of the constraint, with no time-dependent intervention.

On the physical space any local operator supported on an interval compresses to an operator on its active intersection, tensored with the identity elsewhere. In particular an inactive-site projector either vanishes or is scalar there. Consequently neither the thermal estimate nor the absence of a parent is weakened by boundary-crossing intervals. There is only one allowed flag configuration at each length. The polarized qubit is in the active region, where its infinite-temperature polarization is zero.

## Relation to earlier results and limits

The register and nested sizes are prior input. The phase split, the phase-independent mean-square estimate, the weak-control simultaneous parent exclusion and the constrained all-length realization are the steps used here to address the [static-parent question](https://doi.org/10.1103/PhysRevX.14.041069). The construction does not infer exact nondegeneracy or absence of parents from [periodic-orbit signatures](https://arxiv.org/abs/2604.13164) or [protected zero modes](https://arxiv.org/abs/2606.15605). [Tsuji's Singer-cycle circuits](https://arxiv.org/abs/2611.22391) target thermalization without exceptions. Here the exceptional state is essential.

The all-length result depends on allowing a fixed inhomogeneous constraint with an inert suffix and a fixed boundary value. If every site must carry an unconstrained qubit for every integer length, Section 4 does not answer that strengthened version. The dressing does have a quasi-local parent by conjugating a product parent. The result concerns exact, strictly bounded range as specified.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
