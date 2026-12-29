# A sublinear commutator tail for random product quenches

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [Physics Commons PC-11318](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11318). At infinite temperature, for independent uniformly distributed basis labels followed by a fixed shallow preparation circuit, the distance-weighted tail of squared commutators need only be **sublinear** along a sequence of times. We bound the probability of a large entropy at each time uniformly in the interval length. This yields a bound on any existing velocity for almost every individual draw, even without a self-averaging hypothesis.

## Statement

Let the site dimension be $d\ge2$, the time-independent Hamiltonian translation invariant with uniformly bounded finite-range interactions on the line, $U=e^{-itH}$ and $\tau$ the normalized trace state. Take a unitary Weyl basis of size $d^2$ per site. With $\|D\|_2^2=\tau(D^\dagger D)$ put
$$
 C_\pm(m,t)=\sum_{P,Q}\|[P_0,U^\dagger Q_{\pm m}U]\|_2^2,\qquad
 D(r,t)=\sum_{m>r}(m-r)(C_++C_-)(m,t).
$$
Use the thermodynamic limit at fixed time and fixed interval. Both directions enter, as motivated by [#4563](https://github.com/OpenRSI-Foundation/physics-commons/issues/4563). Any fixed spanning family gives the same small-order criterion by linear expansion.

Choose independently at each site a uniform letter from an orthonormal basis, which can vary by site. Apply a fixed unitary circuit $V$ of bounded depth and bounded range, independent of the letters. Equivalently it suffices here that the dressed letter projections have support in a fixed radius $b$. Independent Haar product states are included by conditioning first on random bases. For any interval $A$ let $S_t(A)$ be the entropy after $UV$, in nats. If
$$
 D(\lceil vt\rceil,t)=o(t)\quad\text{along a sequence }t\to\infty,
 \tag{1}
$$
then along that sequence, for every $\eta>0$,
$$
 \sup_A\Pr\{ S_t(A)>2(v+\eta)t\log d\}\longrightarrow0,\qquad
 \sup_A\mathbb E S_t(A)\le2vt\log d+o(t).
 \tag{2}
$$
This is a supremum of probabilities, not a probability of a spatial supremum. For any prescribed deterministic intervals $A_t$ (in particular $|A_t|/t\to\infty$), the event that the limit $S_t(A_t)/(2t\log d)$ exists and exceeds $v$ has probability zero. Indeed a limit above $v+\eta$ implies eventual exceedance along the sequence, and one can take a countable sequence of $\eta$ tending to zero. The same conclusion applies when the interval limit exists almost surely at each sampled time and the resulting speed exists, by applying the uniform estimate with a slightly smaller threshold before that limit. No assertion is made about exceptional draws.

The entropy density of equilibrium here is $\log d$. The mean input is tracial, and typical draws have the tracial energy density on growing centered intervals. Local energy expectations are bounded functions of letters in a fixed radius, so splitting into finitely many independent sublattices gives this law of large numbers. This preparation represents macroscopic uniformity, and permits microscopic fluctuations. All implications for the stated chaotic thermalizing setting concern draws satisfying its remaining assumptions.

[Titov, #3925](https://github.com/OpenRSI-Foundation/physics-commons/issues/3925) proves a $D=o(1)$ condition for more general individual thermalizing quenches, including finite temperatures. See the [proof](https://github.com/DTitovAI/physics-commons-research/blob/a69467c6aad49d8ba4f3d824e530bd85f4d3d44a/pc-11318-thermal-front/proof.md). Equation (1) trades restrictions on preparations for a weaker tail requirement. For example a uniform $o(t^{-1})$ bound on the squared commutators outside any cone faster than $v_B$ suffices. A larger Lieb–Robinson cone contains only $O(t^2)$ weighted terms and its exterior is exponentially summable. Thus $v_E\le v_B$ almost surely under this extra tail condition. An order-one contour alone supplies no such rate.

## 1. An individual letter decoder

Use a large finite chain for the trace calculations, then take the thermodynamic limit. For a letter $a$ at $i$ write $P_{ia}$ for the bare projection and
$$
 F_{ia}=V P_{ia}V^\dagger,\qquad B_{ia}=U F_{ia}U^\dagger .
$$
Let $\mathcal E_A$ trace out the exterior with normalized trace and extend by identity. The effects $\mathcal E_A B_{ia}$ are a POVM on $A$. Averaged over all input letters its error in guessing site $i$ is exactly
$$
 e_i=1-\sum_a\tau(B_{ia}\mathcal E_A B_{ia})
     =\sum_a\|B_{ia}-\mathcal E_A B_{ia}\|_2^2.
 \tag{3}
$$
The first equality uses the unnormalized prior-weighted state $B_{ia}/\dim\mathcal H$. The second uses the orthogonal projection property of the tracial expectation. Different sites may require incompatible measurements.

For any region $K$ and operator $Z$,
$$
 \|Z-\mathcal E_K Z\|_2^2\le
 (2d^2)^{-1}\sum_{j\notin K,Q}\|[Z,Q_j]\|_2^2 .
 \tag{4}
$$
Indeed averaging conjugation by $Q_j$ depolarizes site $j$. The corresponding squared distances count the weights of basis strings nontrivial at that site. Their sum bounds the weight of strings nontrivial anywhere outside $K$.

Apply (4) in (3). For $Z=U^\dagger Q_j U$ and $K_i=[i-b,i+b]$, $F_{ia}$ commutes with $\mathcal E_{K_i^c} Z$. Thus
$$
 \|[B_{ia},Q_j]\|_2^2\le4\|Z-\mathcal E_{K_i^c}Z\|_2^2.
$$
Use (4) again. Let $I$ be the part of $A$ remaining after removing $r+b$ letters at both edges, possibly empty. Each site in $\bigcup_{i\in I}K_i$ occurs at most $2b+1$ times. At distance $m$ in a specified direction there are at most $(m-r)_+$ pairs from this union to the exterior. Consequently
$$
 \sum_{i\in I}e_i\le \frac{2b+1}{d^3}D(r,t).
 \tag{5}
$$
All inequalities pass to the infinite chain. Finite-time evolution of finitely supported operators has a norm limit, and the [finite-range Lieb–Robinson bound](https://arxiv.org/abs/math-ph/0506030) supplies uniformly summable exponential tails for each fixed $A,t$. In particular at depth $k$ from the nearer end of $A$ one has $e_i\le C\exp[-\mu(k-v_*t)]$ with fixed constants, enlarging $C$ for the preparation radius.

## 2. Conditioning on large entropy

Fix any event of input letters of probability $p>0$. Write $J$ for the string in $I$, and use the conditional ensemble throughout this paragraph. Because each prior string probability is $d^{-|I|}$, its conditional probability is at most $d^{-|I|}/p$. Thus $H(J)\ge |I|\log d+\log p$. Data processing, the chain rule, strong subadditivity, and the classical error bound give
$$
 H(J|A)\le\sum_{i\in I} H(J_i|A)
 \le\sum_{i\in I} f(e_i/p),\qquad
 f(u)=h_2(z)+z\log(d-1),\quad z=\min(u,1-1/d).
$$
Here $h_2$ is binary entropy in nats. Indeed each separate decoder errs with conditional probability at most $e_i/p$. Conditioning on the error bit bounds the residual letter entropy by at most $\log(d-1)$ on failure. The cap makes $f$ nondecreasing and concave. The argument never assumes simultaneous access to all guesses.

On the other hand $I(J:A)\le |A|\log d-\mathbb E[S_t(A)\mid\text{event}]$ by entropy concavity within each string class. Combining,
$$
 \mathbb E[S_t(A)\mid\text{event}]
 \le 2(r+b)\log d+\log(1/p)+\sum_{i\in I} f(e_i/p).
 \tag{6}
$$
For $p\ge p_0>0$ and $r=\lceil vt\rceil$ the sum is uniformly $o(t)$ under (1). To see this, within depth $(v_*+1)t$ there are at most $C't$ indices. Pad with zeros and apply Jensen and (5) to obtain at most $\lceil C't\rceil f(o(1))$. Deeper inside, use $f(u)\le C_d\sqrt{u}$ and sum the exponential tail over depths, with at most two sites per depth. This last step avoids any upper constraint on $|A|$.

Take $p=1$ for the mean in (2). If the probability assertion failed, some sequence of intervals would have a high-entropy event of probability at least a fixed $p_0$. Conditioning on that very event contradicts (6). This postselection step is needed because an average slope bound alone would leave open a positive fraction of faster draws.

## Scope and checks

The result does not prove the contour-to-tail implication or thermalization. General deterministic initial states and finite-temperature extensions of this weaker tail test remain open. For background see [Mezei and Stanford](https://arxiv.org/abs/1608.05101).

Run **python -B -I -X utf8 check.py** with NumPy. The [finite test](check.py) checks the trace decoder identity, the pair count and the conditional bound using an event selected from high-entropy outputs. [Output](check_output.txt) · [Research record](log.md).
