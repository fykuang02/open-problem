# Measuring the Hamiltonian variance, including nodes

Use the same configurations as for the expensive off-diagonal estimators in the fixed and relaxed samples. There are 80 per chain. The additional analysis was designed after observing the fixed-state energy results. It neither selects the configurations nor changes the optimizer. Let $R=-0.7V$, $H'=H-R$, $\pi(x)=|\psi(x)|^2/\|\psi\|^2$ and $\Omega$ the support. All trial states in this part are real.

The conditional local energy is $E_x=(H'\psi)(x)/\psi(x)$ on $\Omega$. If there are nodes, its variance can fall short of $\operatorname{Var}(H)$ by exactly $\sum_{x\notin\Omega}|(H'\psi)(x)|^2/\|\psi\|^2$. Instead use $B_x=(H'^2\psi)(x)/\psi(x)$. Its expectation under $\pi$ is the exact second moment of $H'$ even at nodes, because the bra is zero there. The computation cannot divide by an intermediate amplitude. Subtract an independent-chain estimate of $(\mathbb E_\pi E_x)^2$ and divide by $V$. For this subtraction use all energy measurements and the order-two cross-chain statistic in [the analysis](square_analysis.py). For an estimate of the missing term with less sampling noise, average $(B_x-E_x^2)/V$ on the same thinned configurations. The estimate can be negative in finite data. These are equilibrium identities. Burn-in and mixing remain sampling assumptions.

## Direct two-hop evaluation

Use $v_x=8D_x-R$, where $D_x$ counts doubles. List all allowed directed hops $h$ from $x$ and keep orbital labels attached to the moved electrons. In that convention reordering signs are included by determinant antisymmetry. Write $r_h$ for the signed wave function ratio and $r_{hk}$ for the two-hop ratio, relative to the original determinant. Then
$$
 B_x=v_x^2-\sum_h(v_x+v_{x_h})r_h+\sum_h\sum_{k\text{ legal at }x_h}r_{hk}.
$$
All determinant ratios get the full exponential of the change in the Jastrow exponent. The algorithm in [squared.py](squared.py) partitions the ordered pairs as follows.

1. The same electron moves again, including back to the origin. Use its final destination in the single replacement.
2. A second electron of that spin fills its vacated site. Use the second origin and the first destination as a single replacement, with a minus sign for the interchange of the two carried labels.
3. Two distinct moves of the same spin were already legal with different destinations. Use the two-by-two determinant of the single-replacement matrix.
4. Opposite spins move. Denote the occupied matrix by $A=F[U,D]$, with row $a$ and column $b$ moving to $j,l$. The determinant ratio is
$$
 (F[j,D]A^{-1})_a(A^{-1}F[U,l])_b+
 (A^{-1})_{ba}(F[j,l]-F[j,D]A^{-1}F[U,l]).
$$
This follows from the bordered minor or a row update followed by a column update and polynomial continuation. It holds if the intermediate determinant vanishes. The last two cases count each unordered pair twice. When the four endpoints are distinct the log change is the sum of the two single changes plus the four cross terms. Shared endpoints use the combined occupation changes.

[check_squared.py](check_squared.py) applies the hopping operators twice by explicit occupation-bit signs on a periodic 3 by 3 system with two electrons of each spin. One run uses a dense real matrix and one has 301 nodes among 1296 configurations. See [the output](square_test.txt). The nodal run misses a nonzero contribution if the squared local energy is used alone. The direct estimator agrees in both runs. This is a numerical cross-check on finite examples, not a proof of arithmetic accuracy on all 16 by 16 measurements.
