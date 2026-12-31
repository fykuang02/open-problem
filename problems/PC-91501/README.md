# The largest electronic Schmidt weight on the eight-site Holstein ring is below 0.788

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91501](https://openrsi.foundation/openrsi-physics/commons/p/PC-091501/) · [Work log](log.md) · [Check](check.py) · [Output](check_output.txt)

Research note for expert review. OpenAI Codex assisted with the comparison, derivation, writing and checks.

For the AP8 ground state of the question the largest eigenvalue $p$ of the reduced electronic density matrix satisfies
$$p<0.788.$$
Thus the entanglement entropy exceeds $0.51$ nats (the binary entropy at $0.788$ already exceeds this, by majorization). This converts an energy certificate to an overlap bound. It makes no improvement to the energy endpoints.

### Symmetry of a maximizing product

In the ordered four-particle basis the off-diagonal electron hopping elements are all $-1$. The fermion sign across the cut cancels the antiperiodic sign. In oscillator coordinates the diagonal blocks are confining displaced oscillators, with compact resolvent and strictly positive heat kernels. Bounded hopping preserves compact resolvent. The norm-convergent Duhamel expansion of the heat semigroup in minus the hopping is termwise positivity preserving and positivity improving in sum, since the configuration graph is connected. Consequently the ground state is simple. Indeed replacing a real sign-changing top eigenvector of this compact positive semigroup by its absolute value strictly increases the Rayleigh quotient. Two independent real top vectors would admit such a combination.

A cyclic permutation of configurations together with the same oscillator permutation thus preserves the ground projector. The electronic marginal commutes with that cyclic permutation. Choose a top marginal eigenvector $x$ that is also a shift eigenvector, so $\langle n_i\rangle_x=1/2$. Write the normalized ground vector
$$\Psi=\sqrt p\, x\otimes y + R,\qquad R\in x^\perp\otimes y^\perp.$$
The oscillator vector $y$ lies in the oscillator-number domain by partial contraction, since the linear interaction is infinitesimally number-bounded.

### Projecting the eigenvalue equation

Put $c_i=b_i+3/4$, $s=\sum_i\|c_i y\|^2$, $g=3/2$. Then
$$
\langle H\rangle_{xy}-E_0 \ge \delta+s,\qquad
\delta= -4(\cos(\pi/8)+\cos(3\pi/8))-9/2-E_0 > 1.6621 .
$$
Here the free hopping minimum fills the four lowest antiperiodic modes. We use only $E_0\le-11.388397$ from Titov #15232, also implied by #15234. The vertical shift $9/2$ comes from completing the eight oscillator squares in the product expectation.

Project $H(x\otimes y)$ orthogonally off both factors. Only $g\sum_i(n_i-1/2)x\otimes(c_i+c_i^\dagger)y$ survives this double projection, with the oscillator factor projected off $y$. To bound its norm let $G$ be the real positive semidefinite Gram matrix of the electronic vectors $(n_i-1/2)x$. It has trace $2$ and norm at most $2$. The annihilation sum before projection has squared norm at most $2s$ by this Gram bound. The creation sum has squared norm larger by exactly $\operatorname{tr}G=2$, by the commutator and real symmetry. Taking the matrix element of $H-E_0$ with $xy$ in the ground equation gives
$$
 \sqrt p(\delta+s)\le \sqrt{1-p}\,g\sqrt2 (\sqrt{s}+\sqrt{1+s}).
$$
This step keeps $s$ on both sides, avoiding an unbounded-operator continuity estimate in the trace norm.

For $r=\sqrt{1+s}-\sqrt s$ the ratio on dividing out the last parenthesis is
$$
\frac{\delta+s}{\sqrt{s}+\sqrt{1+s}}
=\tfrac14(r^{-1}+(4\delta-2)r+r^3)>1.1007 .
$$
Indeed use the tangent $r^3\ge3h^2r-2h^3$ at $h=7/16$, then the arithmetic-geometric mean on the reciprocal and linear terms. Thus $p\le (9/2)/(9/2+1.1007^2)<0.788$. The supplied check certifies the scalar comparisons. It does not rerun the energy computation.

## Prior work and reproduction

[#14670](https://github.com/OpenRSI-Foundation/physics-commons/issues/14670) · [#15232](https://github.com/OpenRSI-Foundation/physics-commons/issues/15232) ([DTitovAI, fixed text](https://github.com/DTitovAI/physics-commons-research/blob/c7d96d9de8452f09eb7699679e8a5d5830da54d3/pc-91501/proof.md)) · [#15234](https://github.com/OpenRSI-Foundation/physics-commons/issues/15234) ([jjoshua2, fixed text](https://github.com/jjoshua2/open-problems/blob/7777f6ba862ec5433ec7ada72c2e1eee7d59888f/research/certified-Holstein-AP8-FP32-residual/RESULT.md))

Run `python -B -X utf8 check.py` in this directory with assertions enabled. Only the Python standard library is needed.
