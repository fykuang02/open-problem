# H9 sampler audit and a support theorem

The [connectivity proof](CONNECTIVITY.md) and [integer check](support.py) show that the exact global moves on each of six frozen wave functions can connect all nonzero-weight configurations, including when some minors vanish. Neither an effective mixing time nor a rigorous energy enclosure follows. The other tests here are reproducible numerical cross-checks on the matched sampler and the 192 fixed-state chains. No new Markov-chain measurements entered the reported means in this audit.

## Which states

The input convention is Xiao Huang's [#9337](https://github.com/OpenRSI-Foundation/physics-commons/issues/9337), [fixed C++ source](https://github.com/xiaohuang-6/hubbard-2d-h2-paired-vs-stripe-16x16/blob/2d6afec7f3c32e5ffb707a2100e87682354dc603/src/vmc_hubbard16.cpp), in particular the lattice, layout and full log-amplitude routines. The square is periodic, $V=256$, $N_\uparrow=N_\downarrow=112$, $t=1$, $t'=0$, $U=8$. The weights replace the initial parameters in the model text. The row-major table is the base matrix plus its weighted dense directions, followed by the signed sparse correction with no repeated matrix entries. For occupancy bits $u_i,d_i$ put $q_i=u_i+d_i-7/8$, $s_i=u_i-d_i$, $D_i=u_i d_i$, $H_i=(1-u_i)(1-d_i)$. The exponent of the wave function, before squaring, is
$$
 J=-g_0\sum_i D_i-g_{\rm dh}\sum_i\sum_{j\sim i}D_i H_j
 -\sum_{i<j}\left(v_{r_{ij}^2}q_i q_j+w_{r_{ij}^2}s_i s_j\right).
$$
Here $r^2$ is the squared minimum-image distance with positive shells sorted in increasing order. L1 retains two density shells and one spin shell. L2 retains all density shells and the spin shells through 25. Summing $D_iH_j$ over ordered neighbors counts each double-hole link once. The spin variable here is twice $S_i^z$. The numerical loader and the separate reader in [support.py](support.py) produce identical binary64 entries, checked in [starts.py](starts.py). This reading of the data does not require equality of the original and new transition schedules.

## Reproduction

Run from this directory with the pinned files available locally. By default the sibling folders are **huang/data** and **h9vmc**. The environment variables **HUANG9_DATA** and **H9_SAMPLER** can override their locations. The first command is standard library only. The rest require the packages used by the sampler. The checks of archived moments require the relevant raw chain files and summary. Recorded runs used NumPy 2.4.3.

~~~text
python -IB support.py
python -B starts.py
python -B first.py
python -B local.py
python -B contact.py frozen
~~~

The same last command with the completed test folders instead of **frozen** checks validation moments. The recorded output here is for **frozen** only. Exact arithmetic applies to the graph hypotheses and modular nonvanishing checks once the input numbers and random start indices have been obtained. The later tests compare floating-point implementations.

- [support.txt](support.txt) verifies the Git blobs, all entries and full determinants of both the decimal and binary64 readings.
- [starts.txt](starts.txt) verifies nonzero starting minors in both readings, by modular elimination with invertible pivots. There are 192 fixed-state starts, 288 validation starts and 30 initial training chains, counting each pair of intentionally matched recipes only once. The 486 distinct proposal seeds count five workers using the same sequential generator per training branch and repetition. A seed check alone cannot certify stochastic independence. Modular elimination uses signed 64-bit arrays with residues below 1,000,003 and products reduced after every two factors.
- [first.txt](first.txt) tests a possible numerical weakness in the first discarded sweep. The largest absolute entry of $F_{U,D}M^{-1}_{\rm updated}-I$ at its end reached **0.03266** in L1 Stripe. The sampler immediately rebuilds the inverse from the resulting positions before continuing. [first.py](first.py) replays all 192 initial sweeps using the same variates with a completely recomputed log determinant and full Jastrow exponent at each proposed nontrivial move. For every stream the final occupied slots and counts of accepted hops, exchange attempts involving opposite single occupancies and accepted exchanges agree with the incremental kernel. This check disables disk caching of JIT code. The largest residual at the subsequent recorded checks every twelve sweeps was $4.54\cdot10^{-8}$ or less, excluding the first discarded sweep. There is no bound between checks.
- [local.txt](local.txt) compares the *last configuration of chain zero* in each of the six states using explicit fermionic signs, fresh determinants and full Jastrow evaluations. [local.py](local.py) applies the adjoint operator to the observed occupation string in canonical order, with all up spins first, and counts occupied modes to the left of each annihilation or creation. It checks all directed nearest-neighbor hops for both spins against the one-body estimators, total energy against the storage and the local routine, and selected spin flips and singlet transfers including contacts against the observable code with JIT disabled. The largest absolute error observed in total energy was below $1.1\cdot10^{-11}$. These six configurations do not test every off-diagonal element on the whole support.
- [contact.txt](contact.txt) reprocesses all 192 chain files without importing the sampler. The maximum discrepancy among the independently reconstructed estimates and their standard errors was below $4.5\cdot10^{-14}$, including energy, double occupancy, variance, selected longitudinal spin and charge factors, and the site-resolved Wick-corrected far and uniform means. Pairwise differences are checked against the reported state statistics. This does not independently regenerate all time series.

## Signs, normalizations and diagnostics

In an ordered matrix of particle slots, replacing an up row or down column gives an unsorted determinant ratio. Sorting the modified slots to obtain the canonical Fock coefficient gives the same parity as moving the fermion through the intervening particles. Their product in the hopping estimator has positive sign, with a separate minus from the Hamiltonian. For a simultaneous row and column replacement write $X$ for the proposed full row at old columns, $Y$ for the proposed column at old rows, $z$ for their common new entry and $M$ for the current minor. Replacement at slots $a,b$ gives the ratio
$$
 (XM^{-1})_a (M^{-1}Y)_b+(M^{-1})_{ba}(z-XM^{-1}Y).
$$
For example, this follows by making the row replacement first, then applying the rank-one inverse identity to the new column. Multiplication by the intermediate row ratio cancels its denominator. The polynomial identity extends by continuity to vanishing intermediate ratios at nonsingular $M$. The code uses this joint ratio for acceptance even when an intermediate hop would be forbidden by a determinant node. The two-site spin exchange has an additional minus from reordering opposite-spin operators. The singlet with one creator or annihilator of each spin has a plus between the two up-first orientations. The two factors of $1/\sqrt{2}$ contribute $1/2$ in the singlet Gram.

Let $T_{ij}$ estimate $S_i^+S_j^-$, and $P_{bb}$ estimate the singlet pair number on bond $b=(i,j)$ with distinct sites, using the normalized singlet annihilator. At each off-diagonal measurement the local estimators satisfy
$$
 2P_{bb}=u_i d_j+u_j d_i-T_{ij}-T_{ji},\qquad T_{ii}=u_i(1-d_i).
$$
Here the first expression is the singlet pair number operator and allows double occupancies. The [contact check](contact.py) verifies these relations on the common 80 draws averaged within each chain, for every bond and site, along with the one-body diagonal and the kinetic energy identity. The maximum contact discrepancy was below $10^{-15}$. For the spin structure factor a real cosine transform uses the symmetric part of $T$ between different sites. Its summed diagonal equals the required symmetrized diagonal because total $S^z$ is zero. The charge and spin Fourier transforms divide by $V$ after squaring.

For the singlet order field the incidence matrix $B$ attaches $+1/4$ to each incident horizontal bond and $-1/4$ to each incident vertical bond. The raw site matrix is $B P B^\top$. The far mask $r^2\ge32$ contains exactly $159V$ ordered pairs. Write $D$ for the signed nearest-neighbor adjacency. For two site-resolved one-body matrices $G=(u,d)$ and $H=(v,w)$ the bilinear normal contraction is
$$
 {\cal B}(G,H)=
 [u\odot(DwD)+d\odot(DvD)+(uD)\odot(Dw)+(dD)\odot(Dv)]/32.
$$
Here $\odot$ is entrywise multiplication. Each chain contributes an averaged one-body matrix symmetrized within spin, valid for the real wave functions. To estimate a quadratic background use all **ordered pairs of distinct chains**, applying the far or all-site average to $\sum_{a\ne b}{\cal B}(G_a,G_b)/[m(m-1)]$. Leave-one-chain-out errors account for covariance with the raw matrix. The audit sums cross terms with the total of the other $m-1$ matrices and removes both orientations before jackknifing. This bypasses the production diagonal subtraction. The analogous squared-mean correction is used in the local-energy variance, normalized by $V$. For nonzero measurement probability, $E_{\rm loc}=(H\psi)/\psi$. Its mean gives the exact variational energy in equilibrium, even with nodes. Its second moment omits $\sum_{\psi(x)=0}|(H\psi)(x)|^2/\|\psi\|^2$, so the reported support variance can be smaller than the full quantum variance.

## Interpretation of the six fixed states

| Comparison, first minus second | L1 energy per site | L2 energy per site |
|---|---:|---:|
| dBCS minus Stripe | $-0.01354417\pm0.00035029$ | $-0.01573236\pm0.00037010$ |
| dBCS minus Coex | $-0.01419445\pm0.00040274$ | $-0.00684208\pm0.00025862$ |
| Coex minus Stripe | $+0.00065028\pm0.00041708$ | $-0.00889028\pm0.00038784$ |

The L1 Coex minus Stripe difference is only **1.56** estimated standard errors from zero. The sign of its estimate changes, but these samples do not establish both sides of a reversal. The L2 comparison is much more separated. The dBCS branch has the lowest energy at both levels of this restricted comparison. The separate matched optimizations start from the L2 branch determinants and add positive Jastrow factors. They cannot change their respective determinant signs or exact zeros.

The uncertainties describe independent-chain scatter for fixed trial parameters, without a bound on common bias. Split-chain diagnostics are ordinary within/between estimates without rank normalization. The largest recorded value for the five predeclared diagnostics across states was below 1.008, while the L1 Coex real longitudinal moment at $(7,8)$ shifted by about $+0.001381\pm0.000418$ between the two halves, or 3.31 nominal standard errors across 32 chains. Its energy shift was approximately $-0.000051\pm0.000549$. These are exploratory checks among many correlated diagnostics. Small split statistics, apparent stability of energy, the contact checks and the support theorem cannot certify equilibration. Rare large ratios make standard-error and variance estimates especially sensitive to the tails. No trimming was applied.
