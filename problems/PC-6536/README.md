# A strict disorder-averaged reduction of the window for kicked Ising spin memory

**PC-6536, partial result.** In the model of the question use $g=J=\arctan(1/4)=1/W$, $s=\sin(2g)=8/17$, $c=\cos(2g)=15/17$. Let $C_n^{\rm op}(t)$ be the disorder-averaged infinite-temperature return at the center of an odd open chain of width $n=2r+1$. For $L\ge n$, $t\ge n$, $0<u\le1/4$ I obtain
$$
 |C_L(t)-C_n^{\rm op}(t)|
 \le 16t^2\exp\left[2u(st-n-r\bar\delta)+41tu^2\right],\qquad
 \bar\delta=\frac{c^2}{13}\left(\frac12-\frac{s(1+c)}{\pi}\right).
 \tag{1}
$$
For $t\le n$ the error is zero. Consequently at fixed positive absolute tolerance the sufficient asymptotic width has linear coefficient
$$
 v=\frac{s}{1+\bar\delta/2}=0.46753573\ldots <0.4676,
$$
strictly below $8/17=0.47058823\ldots$ in [#3817](https://github.com/OpenRSI-Foundation/physics-commons/issues/3817). This is a reduction in an upper bound for the large-ring benchmark. It does not locate a physical front, prove localization, or give a lower bound on classical runtime.

I use the Pauli endpoint weights and two encounters with the boundary from [the earlier proof](https://github.com/hmyuuu/OP/tree/1e464c01a90fd61f06d74ccd30e8e8d5e2bb01c1/problems/PC-006536-kicked-ising-correlations-bond-rank). The change is to keep the transverse polarization lost in a scalar norm estimate. A longitudinal field rotates the direction of maximal amplification away from the next usable direction. I convert this into an additional site-dependent weight, with no independent-in-time field assumption. The prefactor and subleading term in (1) are conservative. The earlier bound can be considerably better at accessible times.

## 1. The weighted layers

Use Hilbert–Schmidt inner product with trace divided by Hilbert-space dimension, so Pauli strings are orthonormal. In the Heisenberg picture apply first the on-site $X$ kick $A$ then the diagonal Ising and field layer $D$. On the open interval label sites $-r,\ldots,r$. A nonidentity string is classified by its rightmost nonidentity site $j$ and there by $Z$ or the transverse pair $T=(X,Y)$. Set
$$
 \delta_j=\frac{c^2}{13}\min_{a=0,\pm1}\sin^2(2h_j+2aJ),\qquad
 w_Z(0)=0,\quad w_T(j)=w_Z(j)+1,\quad
 w_Z(j+1)=w_Z(j)+2+\delta_j .
$$
Use the diagonal weight $V=e^{uw}$ and write $\widehat A=VAV^{-1}$, and similarly for $D$. Let $P$ be a second diagonal multiplier equal to $e^{-su/2}$ on strings whose right endpoint is $X$, one otherwise. Put both weights equal to one on the identity. I claim
$$
 \|P^{-1}\widehat A P^{-1}\|,\quad
 \|P\widehat D P\|\le e^{su+20u^2}=\Lambda . \tag{2}
$$
The same bounds hold for layers run backwards, with the *same* weights. Spatial reflection defines an identical argument for the left endpoint.

For $A$, the endpoint $X$ is fixed and the $Z,Y$ pair rotates with sine of modulus $s$, with weight ratio $e^u$. Its largest singular value is $\exp(\operatorname{arsinh}(s\sinh u))$, from determinant one and the sum of squared singular values. This is at most $\exp(su+u^2)$ on the stated interval. Other sites give a unitary factor.

For $D$, the set of sites bearing $X$ or $Y$ is preserved. Group strings with endpoint $T_j$ together with those ending in a $Z$ at $j+1$ and transverse at $j$. The toggling of $I,Z$ at $j+1$ on this group comes only from bond $(j,j+1)$. All remaining unpaired strings leave the endpoint class unchanged, and give norm at most one after the two $P$ factors. Within a group the interior diagonal gates strictly to the left of site $j$ commute with the two weights and may be removed as a unitary factor. The field on $j$ and the bond to $j-1$ rotate the transverse pair by an angle $\theta$ of the form $\pm(2h_j+2aJ)$, $a=0,\pm1$. Indeed if $j-1$ is transverse the bond commutes with the string. Otherwise diagonalize multiplication by $Z_{j-1}$ on the span of $I,Z$ to obtain the two signs. A missing neighbor gives $a=0$.

In detail, the right bond mixes the two copies of $T$ by $cI$ on the diagonal and the same signed $s$ times a ninety-degree rotation on both off-diagonal blocks. This follows by conjugating a transverse Pauli matrix by $\exp(iJ Z_j Z_{j+1})$. Rotate the basis on the second copy by this signed ninety-degree rotation. Its $P$ multiplier is one, and the field rotations commute with this change. Thus, in the order $T_j$ then $Z_{j+1}$, the unweighted block is
$$
 D_0=\begin{pmatrix}c&-s\\s&c\end{pmatrix}\otimes R_\theta ,
$$
with $R_\theta$ a real planar rotation. Changing the sign of the bond in the inverse layer only changes the basis choice. Let $E=\operatorname{diag}(1,0)$, $X_*=E\otimes E$ and $Z_*=(I-E)\otimes I$. Up to the irrelevant common weight, the block to bound is
$$
 F(u)=e^{-su X_*/2}\, e^{(1+\delta_j)u Z_*}D_0
 e^{-(1+\delta_j)u Z_*}\,e^{-su X_*/2}.
$$

## 2. Why a strictly larger weight works

Write $\delta=\delta_j$. Differentiating at zero gives
$$
 \frac{(F^\dagger F)'(0)}{2s}
 =(1+\delta)S-B,\quad
 S=\begin{pmatrix}s&c\\ c&-s\end{pmatrix}\otimes I,\quad
 B=\frac{X_*+D_0^\dagger X_*D_0}{2}.
$$
We have $0\le B\le I$ and $S^2=I$. On the $+1$ eigenspace the compression of $B$ is
$$
 \tfrac12[p E+(1-p)R_\theta^t E R_\theta],\qquad p=(1+s)/2,
$$
because the squared first component of the positive eigenvector changes from $p$ to $1-p$ under the first rotation in $D_0$. Its smaller eigenvalue is $(1-\sqrt{1-c^2\sin^2\theta})/4\ge c^2\sin^2\theta/8$. Decompose an arbitrary vector into $v_++v_-$ according to $S$. The squared norm of $B^{1/2}(v_++v_-)$ is at least
$$
 \frac23\|B^{1/2}v_+\|^2-2\|B^{1/2}v_-\|^2
 \ge \frac{c^2\sin^2\theta}{12}\|v_+\|^2-2\|v_-\|^2 .
$$
This follows from the scalar cross-term inequality. Since $\delta\le c^2\sin^2\theta/13$, the derivative is bounded above by $2s I$.

For completeness, $F^\dagger F$ is a product of constant unitaries and exponentials with sum of generator norms $2(s+2(1+\delta))<5.3$. Only the two positive $Z_*$ exponentials can increase the norm of the undifferentiated factors. Twice differentiating gives norm at most $5.3^2 e^{2(1+\delta)u}<80$ throughout the interval. Taylor's inequality and $1+x\le e^x$ now give (2). In products the $P$ factors cancel between successive layers. Diagonal projections inserted between layers commute with them.

## 3. From propagation to a return

Match the fields inside the interval on the ring and the open chain. Disorder averaging identifies the desired site average with the central return. Use the projection $Q$ onto strings inside the interval with either boundary site transverse. At each input to a diagonal layer, remove $Q$ and continue the remainder. Before first removal the two dynamics agree, since the external bonds act trivially. Denote the removed piece at the $j$th test by $f_j$. Starting from the final central $Z$, apply the inverse layers and perform the same removals at the outputs of diagonal layers. The first inverse diagonal fixes $Z$, after which write $b_k$ for the removal after $k$ inverse kicks. Both $f_j$ and $b_j$ have traversed $2j-1$ nontrivial half-layers starting and ending with a kick. They vanish for $j<r+1$ by nearest-neighbor propagation with a transverse endpoint required.

For clarity, a first removal at the input of diagonal layer $j$ and a last encounter at the output of diagonal layer $t-k$ contribute
$$
 (b_k,\,[D(AD)^{t-k-j}-D_{\rm op}(AD_{\rm op})^{t-k-j}]f_j),\qquad j+k\le t .
$$
Embed the cut chain with decoupled exterior. This expansion follows by first splitting off the forward removed pieces, then each suffix backwards. The subspace supported inside with neither boundary transverse is invariant under either diagonal and its inverse, with the same action there. Thus a backward remainder in that subspace immediately after the first encounter pairs to zero with the forward removed piece. The no-encounter term cancels. This also proves exactness through $t=n$.

Let $W_b=n+\min(S_+,S_-)$ where $S_\pm$ sum the $\delta_j$ over the $r$ outward steps from the center in each orientation, including the first site of each step. On each removed string at least one of the two oriented weights is at least $e^{uW_b}$. By (2) the weighted norm in either orientation is at most $\Lambda^{2j-1}$, since the remaining outer factors $P$ are contractions and projections commute with them. Thus $\|f_j\|,\|b_j\|\le 2e^{-uW_b}\Lambda^{2j-1}$. The middle difference has norm at most two. Summing gives a realization-wise error at most $8t^2 e^{-2uW_b}\Lambda^{2t-2}$.

The phase $2h$ is uniform modulo $\pi$. The three zeros of the sine factors divide the circle into gaps $2J,2J,\pi-4J$. In a gap of length $a$ the integral of the squared nearest sine is $(a-\sin a)/2$. This gives $\mathbb E\delta_j=\bar\delta$. Each directional sum uses independent sites, although the two sums can overlap. Bound the maximum of the two exponentials by their sum. Hoeffding's exponential bound for independent variables in $[0,1]$ gives
$$
 \mathbb E e^{-2u\min(S_+,S_-)}
 \le 2e^{-2ur\bar\delta+ru^2/2}.
$$
Substitution proves (1). This only integrates static disorder once.

## 4. Benchmark implications and limits

For tolerance $\epsilon_b$ take $\ell=\log(16t^2/\epsilon_b)$, $u=\sqrt{\ell/(41t)}$ when this is at most $1/4$, and round upward to the next odd width with
$$
 n(1+\bar\delta/2)\ge st+\bar\delta/2+\sqrt{41t\ell}.
$$
One may always use the exact odd width at least $t$ or simulate the full ring when smaller. The thermodynamic limit at fixed $t$ follows from exact locality. At fixed $\epsilon_b$ the new sufficient width is $vt+O(\sqrt{t\log t})$.

For a concrete resource upper bound, sample fresh independent fields and a uniform computational basis state per shot. Prepare the sampled bit string, execute $t$ periods reusing those fields, read the center, and multiply the signs at input and output. Averaging over input strings implements the normalized trace. The classical alternative evolves this same input exactly up to rounding and uses the conditional expected final sign. Both variables lie in $[-1,1]$, so $\lceil2\log(2/\alpha)/\epsilon_s^2\rceil$ independent shots suffice for sampling error $\epsilon_s$ at failure probability $\alpha$. Field averaging is exact on a uniform grid $h=\pi k/(2t+1)$ with $0\le k\le2t$, since paired paths have Fourier index at most $t$ in each $2h$. Thus no continuum random oracle is required.

Per shot the quantum circuit needs $O(n)$ preparation operations, $O(nt)$ local gates and one readout. If the summed diamond deviations of preparation, gates and measurement are at most $\epsilon_e$, trace-norm telescoping bounds the additional sign bias by $\epsilon_e$. Actual implementation times and this error budget must be established independently. The state-vector comparator uses $O(nt\,2^n)$ arithmetic and $O(2^n)$ amplitudes per sample. For example, with $G=O(nt)$ gates, absolute per-component rounding $O(\epsilon_e/(G2^{n/2}))$ after each local gate and operator error $O(\epsilon_e/G)$ suffice with small constants by norm telescoping. This costs polynomial bit overhead. Total error is at most $\epsilon_b+\epsilon_s+\epsilon_e$ under the respective assumptions.

[Sonner, Lerose and Abanin](https://arxiv.org/abs/2012.00777) motivate a different classical comparator using disorder-averaged influence matrices. The reduction above supplies no lower bound for that method or any optimal simulator. I retain the test point of #3817 near the finite-size crossover discussed in [Zakrzewski](https://arxiv.org/abs/2604.12464). The [magic study](https://arxiv.org/abs/2503.07468) concerns a different diagnostic. Long transients versus a strictly positive late-time limit and end-to-end advantage remain unresolved here.

Run `python -I -B -X utf8 check.py` with NumPy. It tests the polarization matrices, the rational coefficient comparison and direct finite-chain returns. Sampling the angular grid checks conventions only. The inequalities above cover all angles.
