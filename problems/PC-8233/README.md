# A cubic bound on Schmidt rank in the circulating qutrit sector

**[2027-01-02 · Figure 4 gate checks](review-18477/README.md)** · [Reproduction record](review-18477/log.md)

The original illustration used generic rotations. The new calculation uses both gate settings in Tan and Prosen, Figure 4, including two full turns at L = 50. Only the analytic upper bound is claimed.

[PC-8233](https://openrsi.foundation/openrsi-physics/commons/p/PC-008233/). Write $N=L/2$, $t=mN+r$ in single layers, $0\le r<N$. For the moving block in the question,
$$
 S_A(t)\ \le\ \log\left(\max\{d_{m+1},3d_m\}\right)
            \ \le\ 3\log(1+m)+\log 10,\qquad
 d_s={2s+3\choose 3}.
$$
This proves the requested logarithmic upper bound, uniformly in block size, coupling and rotation angles. It applies also to the logarithm of the Schmidt rank. At integer windings the sharper bound $\log d_m$ suffices.

## Where the polynomial comes from

I use the scattering representation of [Tan and Prosen, in particular the product in Eq. (22)](https://arxiv.org/abs/2603.19363). The degree argument below concerns the full wavefunction. The autocorrelation alone would give insufficient information about its entropy.

In the Hadamard labels the initial qubits give a product of uniform superpositions. The qutrit starts as the unit vector $v$ for Pauli $x$. Fix a time and order the label carriers in collision order, starting at the cut between the last collision and the next. This only fixes a naming convention for the moving carriers. The chronological list of encounters up to that time is the last $r$ members of that order followed by $m$ complete copies. In particular, one should put the incomplete turn **first** with this choice of cut.

The exterior carriers occupy a single interval in this order, since the retained block surrounds the qutrit. Denote the retained labels by $\alpha$ and the exterior ones by $\beta$. The matrix of one complete turn is
$$
             V(\alpha,\beta)=C(\alpha)B(\beta)D(\alpha).
$$
Here $D$ acts first and $C$ last. The exterior rotation $B$ is one ordered product of the $A_{\nu}$, repeated identically on every turn for fixed labels. All three matrices are rotations. No reordering of noncommuting collisions is used. The qutrit coefficient vector of the wavefunction, apart from the common normalization $2^{-N/2}$, is $V^m$ applied to the vector after the initial incomplete turn. The Hadamard changes of basis and relabelings inside the two parts preserve the Schmidt rank. One can also obtain this representation by following each controlled collision in a fixed label configuration.

Use a unit quaternion $b=(b_0,b_1,b_2,b_3)$ lifting $B(\beta)$, with either sign. Indeed conjugating a purely imaginary quaternion by $b$ gives the rotation about the vector part through twice the half-angle represented by $b$. Its entries are homogeneous quadratics in $b$ by quaternion multiplication. Every product containing exactly $s$ copies of $B$, interleaved with matrices depending on $\alpha$, therefore has entries homogeneous of degree $2s$ in these four numbers. There are $d_s$ such monomials. The sign choice disappears in every term.

A sum of $d$ functions of $\beta$ times vectors depending on $\alpha$ and the final qutrit index has Schmidt rank at most $d$. Apply this observation in three cases.

* If the initial suffix misses the exterior interval, the exterior enters exactly $m$ times, giving at most $d_m$.
* If it includes the full exterior interval, there are $m+1$ copies, giving at most $d_{m+1}$.
* If it cuts the exterior interval, the first collisions form a terminal part of that interval, applied directly to the fixed vector $v$. This leaves a three-component vector depending only on $\beta$. The rest of this incomplete turn uses only $\alpha$. Multiplying each of the $d_m$ monomials by one of those three components yields at most $3d_m$ functions. Independence of these functions or of the two exterior products is unnecessary.

An empty exterior gives rank one directly. Entropy is bounded by log rank. The displayed bound follows from the binomial formula. For a suffix before the first full winding, rank at most three is guaranteed while the suffix has not extended past the exterior into the initial retained segment. Once it has, retained carriers may already have interacted before and after the exterior, and the rank-three argument no longer applies.

## Consequences and scope

The slow growth follows from reuse of the same conserved labels. Large numbers of different rotations over the exterior configurations are compatible with a polynomial-dimensional span of the functions just constructed. Nothing in this mechanism needs a Haar limit for products or fast decay of the autocorrelation.

The ordinary dimension bound $\log\min(3\cdot 2^{l_A},2^{N-l_A})$ also applies. To reach within a fixed entropy deficit $\delta$ of $\log(3\cdot 2^{l_A})$ one must have
$$
     1+\lfloor t/N\rfloor\ \ge\
         (3 e^{-\delta}/10)^{1/3}\,2^{l_A/3}.
$$
This is a necessary winding count, even if the outside dimension is large enough. There is no claim of a matching lower bound or eventual saturation for every rotation pair.

## Numerical consistency check

Run `python -I -B -X utf8 check.py` with NumPy. The [output](output.txt) uses two explicitly noncommuting test rotations, 11 carriers and four retained carriers. Direct multiplication for every sign configuration gives the Schmidt spectrum of the moving cut. These rotations test the scattering argument generally. They are not a fit to the angle choices of Tan and Prosen. The proof is independent of numerical rank thresholds.
