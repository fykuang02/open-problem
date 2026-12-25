# A controlled two-cycle window for the bulk PXP quench

For [PC-10961](https://openrsi.foundation/openrsi-physics/commons/p/PC-010961/) I bound early damping in the actual bulk Hamiltonian and bracket a fixed-threshold departure time from $h=-0.02$. No integrability assumption is needed. I use the normalization of the question, motivated by [Khemani, Laumann and Chandran](https://arxiv.org/abs/1807.02108). [Pandey and Bar Lev](https://arxiv.org/abs/2611.36263) study the forward-scattering approximation. Here the only state-space restriction within a simulation window is the exact blockade.

Write $C_h(t)$ for the thermodynamic bulk bond signal. Reflection about an initially excited site equates the two bond orientations in the bulk. My bounds include
$$
 \max_{0\le t\le2.375}C_0(t)>0.354,\qquad
 0.217<\max_{2.375\le t\le4.75} C_0(t)<0.300,\qquad
 -0.95430<C_0(2.375)<-0.95428.
$$
Thus there is a loss of more than 0.054 in peak height already by the second window, independent of the unknown late-time regime. For $\delta=0.02$ define
$$
 t_\delta=\inf\{t>0:|C_{-0.02}(t)-C_0(t)|\ge\delta\}.
$$
I get $0.08<t_\delta<0.50$. This is departure at equal clock times, including the initial rate difference. A shape comparison at matched initial rate is given below.

## Boundary estimate for a product quench

Use the full spin space for norm bounds and let $A=Z_0Z_1$. Write $h_j^0=-P_{j-1}X_jP_{j+1}$. Fix the left cutoff for now. Let $A_b(t)$ denote Heisenberg evolution with all centers through $b$ and put $\Delta_b=A_b-A_{b-1}$. The Duhamel comparison for $b\ge1$ is
$$
 \|\Delta_b(t)\|\le \int_0^t\|[h_b^0,A_{b-1}(s)]\|\,ds .
$$
The first difference costs at most $2t$. For $b\ge2$, $h_b^0$ commutes with the probe and all centers through $b-2$, so only $\Delta_{b-1}$ is needed inside the commutator. This difference is $P_bY$ with $Y$ supported strictly to the left of $b$. Indeed the two evolutions are identical in the sector $P_b=0$ and both are diagonal at $b$. In the block basis at $b$, commuting $P_bY$ with $P_{b-1}X_bP_{b+1}$ gives two off-diagonal blocks, bounded separately by $\|Y\|$. Their combined operator norm is the maximum. Thus every outward step after the first costs **one** under integration.

The difference to the full right half-line beyond $b$ obeys the same next-step bound, since in Duhamel's formula only the first omitted center fails to commute with $A_b(s)$. Reflect for the other end and add the errors. For retained centers $-m,\ldots,m$ around site zero the total bound is
$$
 R_0(t)=2\frac{t^{m+1}}{(m+1)!}\left(1+\frac{t}{m+2}\right).
$$
The estimates hold uniformly in larger chains once the retained neighborhood is interior. The omitted centers leave exterior spins diagonal and fixed in their initial states. The calculation retains 27 sites with both endpoints excited, so exterior projectors on the first omitted spins equal one. The orientation of the central bond may be reflected as indicated above. Odd auxiliary windows are allowed for the bulk limit of even open chains.

For $h=-0.02$ use 23 centers with the exterior $Z$ factors **frozen to their Néel values** through distance two. Centers more than two apart commute. Group adjacent centers in pairs growing outward. Their sum has norm at most $\sqrt2(1+2|h|)$, since fixing all other sites gives a weighted star from $00$ to $10$ and $01$ with isolated $11$. The commutator bound per pair is $a=2\sqrt2(1+2|h|)$. For the right-hand comparison start the six groups at $(0,1)$ followed by $(2,3),\ldots,(10,11)$, keeping the centers strictly to their left fixed. On the left start with $(0,-1)$ and finish with $(-10,-11)$. Only the first omitted pair on each side can couple to the retained region. A new pair commutes with the probe if it excludes both probe centers, and with all centers before the preceding pair. The same integrated estimate with cost $a$ and six retained groups per side yields
$$
 R_h(t)\le 2(at)^7/7!.
$$
All comparisons can first be made on finite rings or long open chains. They justify the bulk limit at fixed time by taking cutoffs to infinity.

## Computation and error control

Use **python -I -B -X utf8 check.py** with NumPy and SciPy. The script lists the allowed independent sets, and removes the phase $\mathrm i^{N-N_{\rm initial}}$ from amplitudes, where $N$ counts excitations. The real generator has opposite signs on reversed flips. The bare calculation has 514229 amplitudes. At intervals of $1/4$ apply the degree-46 Taylor polynomial of the real generator times this step. Intermediate samples at half a step use the same powers. No time-ordering approximation is involved.

Here is a numerical error allowance under ordinary IEEE binary64 round-to-nearest operations with gradual underflow. A row and a column contain at most 27 entries of magnitude at most 1.04. The absolute generator times the step has spectral norm at most $b=7.1$ by row and column sums. The exact Taylor remainder per step is at most $b^{47}/47!<4.0\,10^{-20}$ from the integral remainder and orthogonal evolution. For clarity, a sparse product and division by $4k$ have a componentwise perturbation bounded by $10^{-14}$ times the absolute product divided by $4k$. This covers the stored weights (relative error below $4u$), multiplication, at most 27 summands and division with $u=2^{-53}$, using $(1+u)^{35}-1<10^{-14}$. The corresponding norm error at term $k$ is at most
$$
 ((1+10^{-14})^k-1)b^k\|x\|/k!
$$
by induction on the recurrence with step input $x$. Summation contributes at most another $10^{-14}\exp((1+10^{-14})b)\|x\|$ for 47 terms, covering the exact power-of-two rescalings. Absolute underflow contributions below $10^{-320}$ per operation remain negligible even with the dimension and the sum of propagated bounds. Thus $7\,10^{-10}\|x\|$ per step suffices, using the crude maximum $k=46$. Exact-step stability over 19 steps bounds accumulated state error by $1.4\,10^{-8}$. The bounded observable costs at most twice this plus its square. Final summation of squared amplitudes costs below $10^{-9}$ even with serial summation. The script adds $2\,10^{-7}$ to each radius. In reading its seven-place rounded table, add $2\,10^{-7}$ more for the two printed roundings.

Selected entries, rounding the total errors up, are

| $h$ | $t$ | center | bulk error at most |
|---|---|---|---|
| 0 | 0.5 | −0.5445073 | 0.0000005 |
| −0.02 | 0.5 | −0.5728714 | 0.005909 |
| 0 | 1.25 | 0.3543709 | 0.0000005 |
| 0 | 2.375 | −0.9542917 | 0.0000053 |
| 0 | 3.625 | 0.2193336 | 0.001928 |
| 0 | 4.75 | −0.8783865 | 0.089911 |

For a peak bound between samples use $|C_0''|\le10$. Only centers $-1,0,1,2$ contribute to the double commutator and its six-site integer matrix has maximum absolute row sum 10, checked in the script. Linear interpolation on spacing at most $1/4$ costs at most $10(1/4)^2/8=0.078125$. In the full output the largest upper endpoint on the second window is below 0.221262. This yields the claimed maximum bound, while the lower bounds use single samples. The endpoint values ensure both maxima are interior.

## Perturbation and rate matching

For a short-time lower bound on $t_\delta$, write $H(h)=H_0+h\sum V_j$ with $V_j=h_j^0(Z_{j-2}+Z_{j+2})$. The Duhamel integrand for comparing evolutions, divided by $|h|$, is bounded by $\sum_j\|[V_j,A_0(s)]\|$ where here $A_0(s)$ denotes the full bare evolution. The two probe centers cost 8 together. The nearest external center on each side commutes with $A$, so costs at most $4\|A_0(s)-A\|\le16s$. A center at distance $d\ge2$ from the nearer probe site commutes with the evolution truncated three centers before it, along that direction. For $d=2$ the first missing center is the nearer probe itself. The one-sided boundary estimate therefore gives $8s^{d-1}/(d-1)!$ per side. Integrating gives
$$
 |C_h(t)-C_0(t)|\le |h|\left[8t+16t^2+16(e^t-1-t)\right].
$$
At $t=0.08$ this is below 0.016. At $t=0.5$ the table gives a discrepancy exceeding 0.022. Continuity proves the bracket.

Put $\alpha=1+2h$. The first two even orders give
$$
 C_h(t)=-1+2\alpha^2 t^2+\frac23\alpha^2(2-3\alpha^2)t^4+O(t^6),\qquad
 C_h(t)-C_0(\alpha t)=\tfrac43\alpha^2(1-\alpha^2)t^4+O(t^6).
$$
To see this, on a large even ring let $M$ be the initial excitation count. The bond observable is $-1+2$ times the probability of an empty bond. Through fourth order that probability comes from removing the initially occupied bond site $i$, either alone or along with one other initial excitation. Creating a new excitation requires at least three flips. Removing a second excitation after $i$ has rate 1 on its two distance-two neighbors and $\alpha$ on the other $M-3$ sites. Write $D=2+(M-3)\alpha^2$. The three-flip return amplitude coefficient in the positive flip matrix cubed from the initial state to hole $i$ is $M\alpha^3+2\alpha D$ via the vacuum of holes and the two-hole states. The single-hole probability thus contributes $\alpha^2 t^2-(M\alpha^4+2\alpha^2 D)t^4/3$ and the two-hole probabilities contribute $\alpha^2 D t^4$. Odd powers vanish by reality, and fixed-order nested commutators are local, giving a uniform Taylor remainder. Rate matching removes the quadratic discrepancy but leaves a waveform difference.

The fixed threshold above is not a thermalization time. These estimates neither establish integrability of the deformation nor determine the chain length for a late-time thermal crossover. A fixed-time boundary estimate cannot be extrapolated through a long-time average.
