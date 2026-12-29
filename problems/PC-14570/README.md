# A sharp entropy window and a flux-sector test for the unit-filling hole plateau

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-14570](https://openrsi.foundation/openrsi-physics/commons/p/PC-014570/) · partial result · prepared with OpenAI GPT-6 in Codex.

## Test proposed for the holes

At $n_\phi=1/6$ and particle density $5/6$, take the pumped particle number to be $-1$ in the orientation assigning the particle plateau $+1$. Assume this survives as a bulk Hall conductance in units $e^2/h$. Assume a gapped two-dimensional bosonic phase, unbroken on-site $U(1)$, and a unitary modular description of its intrinsic sectors. Separate any symmetry-breaking degeneracy first. For a cylinder in a definite simple sector $x$, use the positive intercept $\gamma_x$ in the entropy law $S_x=\alpha L-\gamma_x+o(1)$, so $\gamma_x=\log(\mathcal D/d_x)$.

One can **avoid a prior count of all sectors**. If
$$
\gamma_{\mathbf 1}<\tfrac12\log 8,\qquad
\text{one simple sector returns to itself after one }2\pi\text{ flux insertion},
$$
then the sector dimensions are exactly $1,1,\sqrt 2$, with Ising fusion and a charge-$1/2$ sector modulo integral particles. Conversely the proposed Ising order with odd integer Hall response passes both tests. The first condition can be checked with the larger of the intercepts if an Abelian sector is known to be sampled. The second needs a definite sector, not a coherent eigenvector of a permutation. Pumped integer charge is to be factored out when tracking topological labels.

## Proof

The $2\pi$ flux is represented by an invertible anyon $v$. Its twist is $\theta_v=\exp(i\pi\sigma_{xy})=-1$, and its monodromy with $x$ is $M_{vx}=\exp(2\pi i Q_x)$ in a consistent orientation. In particular $M_{vv}=1$ since the transported charge is integral. Threading acts by fusion with $v$ or its inverse. These are the standard flux inputs, not a property proved here for a microscopic eigenstate.

Let $s$ be the fusion order of $v$. All powers of $v$ centralize each other and $\theta_{v^j}=(-1)^j$, so $s$ is even. Unitarity of the modular $S$ matrix and its entries for invertible rows give
$$
\sum_x d_x^2 M_{vx}^j=\mathcal D^2\,{\bf1}_{s\mid j}.
$$
Discrete Fourier inversion shows that the sum of squared dimensions in each monodromy class is $\mathcal D^2/s$. The trivial class contains the $s$ powers, whence $\mathcal D^2\ge s^2$. Under the stated entropy bound $s=2$.

In the trivial class $v$ acts freely: a fixed object there would have twist equal to its negative by balancing. Besides $\mathbf1,v$, any further orbit would contribute at least two, contradicting $\mathcal D^2/2<4$. Thus the trivial class is exactly this pair, $\mathcal D^2=4$ and the negative class has squared dimension two. A fixed simple object $x$ in this latter class has both $\mathbf1$ and $v$ in $x\bar x$ by rigidity. Therefore $d_x^2=2$, there is no other object in that class, $\bar x=x$ and $x^2=\mathbf1+v$. The negative monodromy determines its half charge. The other case has two interchanged invertibles. Conversely the unique nontrivial invertible in an Ising phase must be the odd-Hall flux and fixes the unique non-Abelian object.

## How to discriminate the alternatives

* In a torus ground space a flux holonomy represented by this permutation up to phases has absolute trace 1 in the Ising case and 0 in the Abelian case. A certified trace error below $1/2$ permits a threshold at $1/2$ in the entropy window. This requires the full ground space and adiabatic transport with other dynamical effects removed. On a cylinder the fixed simple sector instead has $\gamma_x=\log(2)/2$, distinct from the exchanging pair's $\log 2$.
* An Abelian response theory with $K=-\operatorname{diag}(2,2)$ and charge vector $(1,1)$ has Hall number $-1$, $\mathcal D=2$, and $v=(1,1)$ modulo two. The flux translates all four labels freely. This also has the compatible filling residue $5/6-(-1)/6=1$. The Hall measurement plus a vacuum intercept of $\log 2$ would therefore still be insufficient.
* At equality $\mathcal D^2=8$ stack the candidate with a neutral semion layer. The flux still has fixed sectors but there are six labels. This shows sharpness for the existence-of-a-fixed-sector test. These are response-theory comparisons, with no claim that either competitor is realized by the specified Hamiltonian.

Gauss–Milgram in the three-sector case gives $\exp(2\pi i c_-/8)=\theta_x$. A reversed bosonic Moore–Read state with $c_-=-3/2$ should therefore have $\theta_x=e^{-3\pi i/8}$. Resolving this twist separately would test the chirality that fusion alone cannot settle.

## Context and scope

No earlier same-problem submission was found for PC-14570.

[Boesl et al.](https://arxiv.org/abs/2111.11446) motivate the hole plateau. [The particle Pfaffian study](https://arxiv.org/abs/2011.02477) concerns another regime. I use the flux rules of [Cheng and Jian](https://arxiv.org/abs/2201.07239). For low-rank classifications see [Rowell, Stong and Wang](https://arxiv.org/abs/0712.1377). I derive the diagnostic without assuming the torus rank.

This is a criterion on bulk data. It does not establish the gap, the entropy or the fixed sector at U/t = 20. Identifying the specific Moore–Read chirality requires further information such as the topological twist.

## Reproduction

Run `python -B -X utf8 check.py` from this folder. Python 3 (standard library only). See [output](check_output.txt) and [research notes](log.md). Checks the fusion permutations, charge signs and global dimensions in the model examples. No many-body state is simulated.
