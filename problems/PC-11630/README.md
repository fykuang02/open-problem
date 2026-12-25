# PC-11630 · A sharp separable-relay region and a chain test with constant noise tolerance

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011630/). Allow each internal station to choose between a central four-outcome setting and wing settings on either incoming qubit. I use overlapping triples in different trials of the same chain experiment. There is no communication, heralding, or conditioning on a successful swap. The witness uses every source and can certify **each** relay. It does not assert end-to-end entanglement at constant noise.

## Experiment

For each internal station $j$ keep the marginal on $j-1,j,j+1$ with the middle station on its central setting, its left neighbor on the settings facing right and its right neighbor on those facing left. Marginalize the other outcomes. The outer stations have binary settings and signs $A_x,C_z$. The central output is a pair of signs $B_0,B_1$ from **one** measurement. All source states are independent and the settings independent of them. No common random seed is supplied to the devices. Write $A_\pm=(A_0\pm A_1)/2$ and likewise $C_\pm$, as shorthand for linear combinations of correlators. Set
$$
 I_j=\langle A_+ B_0 C_+\rangle,\qquad
 J_j=\langle A_- B_1 C_-\rangle,\qquad
 F_j=|I_j|^{2/3}+|J_j|^{2/3}.
$$
The network inequality is $\min_{1\le j<m} F_j\le1$ with sites numbered $0,\ldots,m$. It holds if **even one** central measurement is separable across its two incoming systems. The alternative linear average of the $F_j$ also obeys the bound when every central measurement is separable. The minimum demands successful certification of all the stations. One can collect the required settings in a constant number of configurations by grouping centers by index modulo three and cycling through the four wing choices. This scheduling does not relax the independent-source assumption.

## Proof and sharpness

Consider one marginal. The external links of its wings act as independent ancillas after discarding the outside results. For a separable central POVM, refine each effect into positive product terms. Conditioning on the refined outcome $h$ leaves a product state on the two wings with probability $p_h$. This follows by taking the two partial traces separately on the independent sources. The unconditional state is the original product of the wing marginals. An instrument on the relay affects these remote states only through its effects. This reasoning also covers higher-dimensional independent sources and classical independent hidden variables in finite dimensions. Limits of product decompositions follow by continuity.

Dilate each binary wing observable $A_x$ to a reflection on the same doubled space, using the original state in the first summand and the block matrix with diagonal $A_x,-A_x$ and both off-diagonals $\sqrt{1-A_x^2}$. The two half-combinations anticommute and their squares sum to identity. Resolve $A_+^2$ into spectral blocks $u$ of eigenvalue $a_u\in[0,1]$. Both $A_+$ and $A_-$ preserve them. Do the same on the right with $v,b_v$. Consequently the refined ensemble can also be resolved by $u,v$ without changing either score. Upon forgetting $h$, the probability of $(u,v)$ is the product of the two block probabilities. This is where independent sources enter.

Within one such block the two expectations are $\sqrt{a_u}r_+$ and $\sqrt{1-a_u}r_-$ with $r_+^2+r_-^2\le1$. Indeed after division by the square roots the two operators anticommute and square to identity, so any real linear combination has norm equal to its Euclidean coefficient norm. Use zero for an absent coordinate. Define $s_\pm$ analogously for the right. The variables depend on the refined ensemble element. With $P=|r_+s_+|$ and $Q=|r_-s_-|$, we have $P+Q\le1$ pointwise. Write $a=\mathbb E a_u$, $b=\mathbb E b_v$. Then
$$
 |I_j|^2\le\left(\mathbb E\sqrt{a_u b_v}P\right)^2
 \le ab\,\mathbb E P,\qquad
 |J_j|^2\le (1-a)(1-b)\,\mathbb E Q.
$$
Here $P^2\le P$ and the squared-angle averages factor even though the conditioned flags do not. Taking cube roots and applying three-factor Hölder to the sum proves $F_j\le1$. For arbitrary classical alphabets the same calculation uses deterministic binary responses after adding independent local coins, or finite approximations. In particular the witness is valid for network-local models. Dropping independence would allow a shared fair flag to select either both constant wing responses or both alternating responses. This gives $I=J=1/2$ using no entangled effect.

Every boundary point is attained with independent two-qubit sources in the larger class allowing arbitrary states. Put a Bell pair on the left and a shared classical bit of bias $p$ on the right. Charlie uses $C_0=1,C_1=Z$. Alice uses $A_{0,1}=\sqrt p Z\pm\sqrt{1-p} X$. Bob reads the right bit and measures $Z$ on the left when it is zero (probability $p$), otherwise $X$, returning that outcome for both signs. All effects are separable and $I=p^{3/2}$, $J=(1-p)^{3/2}$. Local sign randomization fills the region. The symmetric value $\sqrt{|I|}+\sqrt{|J|}=2^{1/4}$ is thus a sharp separable maximum. The flag example at symmetry is already present up to relabeling in [Kam, near Eq. (84)](https://arxiv.org/pdf/2609.05322). The point of the proof is the matching general bound and the whole tradeoff.

## Noisy quantum strategy

For the test use independent $\Phi^+$ pairs mixed with white noise at visibility $v$. In each wing setting ignore the untested input and use $(Z\pm X)/\sqrt2$. A joint Bell measurement returns the eigenvalues of the commuting $Z\otimes Z$ and $X\otimes X$. Each contributing Pauli correlation per edge is $v$. Thus $I_j=J_j=v^2/2$ and $F_j=2^{1/3}v^{4/3}$ for every $j$. Violation requires only $v>2^{-1/4}$ for **every chain length** $m\ge2$. For unequal visibilities it suffices that every adjacent product exceed $1/\sqrt2$. The source-independence requirement is operationally relevant: the correlated-flag model above reproduces the two ideal scores outside the independent model.

The question allows relay inputs. The stricter scenario in which the relays have a single permanent setting, or the task of certifying an actual swap along the whole path in one trial, remains outside this result. The local correlators come from [Branciard et al.](https://arxiv.org/abs/1112.4502). See the chain discussion in [Tavakoli et al.](https://borowiecki.dev/pdf/2104.10700) and the distinction between network nonlocality and measurement entanglement in [Polino et al.](https://arxiv.org/abs/2604.11910).

Run python -I -B check.py with NumPy. [Output](output.txt) includes both the noisy quantum strategy and the separable equality case.
