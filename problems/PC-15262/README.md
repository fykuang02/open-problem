# Finite-traversal gaps and a quantitative word criterion for boundary chaos

For [PC-15262](https://openrsi.foundation/openrsi-physics/commons/p/PC-015262/), take $q=2,3,4$. With probability one a **single fixed gate** satisfies all the inequalities in its row simultaneously at all $\tau\ge1$, for a finite gate-dependent $C>0$.

| Ensemble | Lower bound for $1-r_\tau$ |
|---|---|
| T-dual, as in the question | $\exp(-C\tau^2)$ |
| Haar | $\exp(-C\tau^2 q^{2\tau}\log(2\tau))$ |

For the first ensemble I also give a deterministic bound requiring only $q\times q$ ancilla words and a one-site test. It handles the repeated eigenvalue of the diagonal coupling for $q>2$. In particular arbitrarily late *exact closure* of the gap at finite $\tau$ is almost surely excluded. The bounds decay with $\tau$. They leave open both eventual constancy and positivity of the **limiting** gap. If eventual constancy holds, simultaneous finite-time strictness proves the latter. [Fritzsch and Prosen, Boundary Chaos](https://arxiv.org/pdf/2112.05093), Fig. 3 and the discussion of the leading nontrivial eigenvalue, motivate the distinction.

## 1. T-dual collisions reduce to a word Gram matrix

Use the Hilbert–Schmidt norm. Put $d=\sqrt{2/(q(q-1))}$, $D=\operatorname{diag}(d,\ldots,d,-(q-1)d)$, and
$$
 D_0=e^{-idD/2},\qquad D_1=e^{i(q-1)dD/2}.
$$
The register controls $D_0$ in its first $q-1$ basis states and $D_1$ in its last. In the collision by $U^\dagger$, the rotations on each register before and after the diagonal interaction combine, by a similarity on the whole register channel, into one rotation $R$ afterwards. The ancilla rotations internal to its path combine into a single $A$ between successive interactions. Its initial and final rotations are immaterial by the maximally mixed input and trace, so include $A$ also before the first collision. Thus $R,A$ are independent Haar one-site unitaries. For example with register as the first factor, these products are $u_+^\dagger v_+^\dagger,u_-^\dagger v_-^\dagger$ in the question's notation.

For a binary word $w$ of length $\tau$ put
$$
 V_w=D_{w_\tau}A\cdots D_{w_1}A,\qquad
 C_{wv}=q^{-1}\operatorname{Tr}(V_w V_v^\dagger),\qquad
 a_\tau=\min_{w\ne v}(1-|C_{wv}|^2).
$$
The channel is $\mathcal T=\mathcal R\mathcal S$ where $\mathcal R=\operatorname{Ad}_{R^{\otimes\tau}}$ and $\mathcal S$ multiplies a register matrix unit by $C_{wv}$, using the two corresponding binary control words. This follows by propagating the ket and bra ancilla paths until the final trace.

Let $Q$ be the one-site orthogonal projection onto the block-diagonal algebra for the split $(q-1)+1$, and $\Pi=Q^{\otimes\tau}$. Define
$$
 Q_j=\operatorname{Ad}_{R}^{-j} Q\operatorname{Ad}_{R}^j,\qquad
 \kappa=\lambda_{\min}\left(\left.\sum_{j=0}^{q-1}(I-Q_j)\right|_{\operatorname{Tr}=0}\right).
$$
Then
$$
  1-r_\tau\ \ge\ \frac{\kappa\, a_\tau}{2\sum_{j=0}^{q-1}(1+2j)^2}.        \tag{1}
$$

Indeed, if $\mathcal T X=\lambda X$ for a normalized traceless operator, let $u=\|(I-\Pi)X\|$. The Schur multiplication gives $1-|\lambda|^2\ge a_\tau u^2$ and $\|\mathcal R X-\lambda X\|\le2u$. Therefore
$$
 \|(I-Q_j^{\otimes\tau})X\|
 =\|(I-\Pi)\mathcal R^j X\|\le(1+2j)u.
$$
The sum over $j$ of the squared left sides is at least $\kappa$. To see this, split every factor into identity and traceless spaces. Each tensor pattern is preserved by all $Q_j^{\otimes\tau}$. On any pattern with at least one traceless site, $I-Q_j^{\otimes\tau}$ dominates $I-Q_j$ on that site tensored with identities. This proves (1).

Almost surely $\kappa>0$. The vectors $R^{-j}e_q$, $0\le j<q$, span and have pairwise nonzero overlaps for generic $R$. The spanning determinant is nonzero at a cyclic shift. Each overlap is nonzero at the identity. The zero sets have Haar measure zero by real analyticity on the connected unitary group, or by the polynomial argument below. An operator commuting with the projections onto all these lines must be scalar, since applying the commutation relation to two nonorthogonal lines equates their eigenvalues.

## 2. A polynomial small-value estimate

Here is an elementary estimate used twice. For a polynomial $P$ in $m$ real coordinates, with complex coefficients and degree at most $d_0\ge1$ in each variable, suppose $|P(z_*)|\ge b>0$ at a fixed possibly complex point. On a fixed real box the fraction of volume with $|P|\le\eta$ is at most
$$
                      C_* (\eta/b)^{1/(m d_0)}.                        \tag{2}
$$
The constant depends on the box, point and $m$, independently of degree. Rescale to the unit cube. In one variable, from a set of length $s$ one can select $d_0+1$ points in its closure with successive gaps at least $s/d_0$, by quantiles of its restricted Lebesgue measure. Lagrange interpolation at the desired point bounds the value by
$$
 \eta\left(\frac{(1+|z_*|)d_0}{s}\right)^{d_0}
      \sum_{j=0}^{d_0}\frac1{j!(d_0-j)!}
 \le \eta\left(\frac{2e(1+|z_*|)}s\right)^{d_0}.
$$
For $m$ variables and sublevel fraction $s$, a set of first $m-1$ coordinates of measure at least $s/2$ has last-coordinate slices of measure at least $s/2$. Interpolate on these slices, then continue in the first $m-1$ coordinates. This gives (2).

For Haar measure on $\mathrm U(k)$ use the Cayley chart
$$
                 A=(I+iH)(I-iH)^{-1}.
$$
Coordinates of the Hermitian $H$ in a fixed real basis vary freely. The omitted set has measure zero by first multiplying by a uniform scalar phase. On every compact coordinate box the pullback of Haar measure has bounded density by smoothness of the chart and the invariant volume form. The determinant denominator and its reciprocal are bounded there. We use increasingly large integer boxes, applying the summability argument separately on each. After complexifying the real coordinates, $H$ ranges over **all** complex matrices.

## 3. Projective separation of all words

It suffices to bound one polynomial in $A$ for every distinct pair. Let $P_{wv}$ be the two-row minor of the two first columns $V_we_1,V_ve_1$ in rows $1,q$. At unitary $A$, the squared exterior product of the two vectorized matrices is $q^2(1-|C_{wv}|^2)$. This is a sum of squared absolute minors including $|P_{wv}|^2$.

A single auxiliary **nonunitary** test point certifies these polynomials quantitatively. Take $A_*$ equal to identity except on $e_1,e_q$ where it is
$$
 \begin{pmatrix}1&0\\1&\varepsilon\end{pmatrix},\qquad\varepsilon=1/20.
$$
It has no eigenvalue $-1$, hence comes from a fixed complex chart point. On the ratio $z$ of last to first entries, $D_a A_*$ acts by
$$
              z\longmapsto r_a(1+\varepsilon z),\quad
              r_a=(D_a)_{qq}/(D_a)_{11}.
$$
Starting at zero, all ratios have modulus at most two and the first entry always has modulus one. At the last differing symbol the outputs are separated by at least
$$
 |r_0-r_1|-4\varepsilon
 =2\sin\left(\frac{q}{2(q-1)}\right)-4\varepsilon >1
$$
for all three $q$. Each later common symbol scales the distance by exactly $\varepsilon$. Thus $|P_{wv}(A_*)|\ge\varepsilon^{\tau-1}$.

Clearing $\det(I-iH)^{2\tau}$ gives a polynomial of degree at most $2q\tau$, whose absolute value at that fixed point is at least $e^{-C_0\tau}$ for a constant $C_0$. On a compact real box, $|P_{wv}(A)|\le e^{-B\tau^2}$ implies the cleared polynomial is at most $e^{-B\tau^2+O(\tau)}$. By (2) with $m=q^2$, the probability restricted to the box is at most a constant times $e^{-B\tau/(2q^3)}$. There are at most $4^\tau$ ordered pairs. Taking $B>2q^3\log4$ gives a summable bound. The first Borel–Cantelli lemma, countably many boxes, and the nullity of each exact zero set show that almost surely **every** pair at **every** length satisfies $|P_{wv}|\ge e^{-C(A)\tau^2}$ for some finite $C(A)$. No independence across lengths is used. The exterior-product inequality and (1) prove the first row.

## 4. Generic Haar gates

Write $S_\tau$ for the restriction of the register channel to its traceless subspace of dimension $n=q^{2\tau}-1$. It is a Hilbert–Schmidt contraction by the unital Schwarz inequality and trace preservation. Consider
$$
             f_\tau=\det(I-(S_\tau^\tau)^\dagger S_\tau^\tau).
$$
At a swap gate multiplied by $i$, each sweep shifts the registers and replaces one by a maximally mixed state. After $\tau$ sweeps no input remains, so $f_\tau=1$ there. The phase keeps this witness in the Cayley chart. The factors of the determinant are in $[0,1]$ and the smallest one bounds their product above, whence
$$
                     1-r_\tau\ge f_\tau/(2\tau).
$$
Indeed $f_\tau\le1-\|S_\tau^\tau\|^2\le1-r_\tau^{2\tau}$.

Each channel entry has degree at most $\tau$ each in gate entries and conjugates, by ordered collisions. Use the chart on $\mathrm U(q^2)$ with $m=q^4$ real coordinates. After multiplying $f_\tau$ by $|\det(I-iH)|^{4\tau^2 n}$ one obtains a real-coordinate polynomial of degree at most $4q^2\tau^2 n$. This follows by using the common denominator $|\det(I-iH)|^{2\tau}$ for one sweep and raising through the powers and determinant. Its value at the witness is at least $e^{-C_1\tau^2 n}$ and the clearing factor is at most $e^{C_2\tau^2 n}$ on a fixed box. Apply (2) with threshold $f_\tau\le e^{-B\tau^2 n\log(2\tau)}$. The box probability is $O((2\tau)^{-B/(4q^6)})$, summable for sufficiently large $B$. As before, every finite exceptional zero has probability zero and a gate-dependent constant covers the finitely many early lengths. This proves the second row.

## Numerical diagnostics

Run **python -I -B -X utf8 check.py** with NumPy, SciPy and threadpoolctl. At each on-site dimension the script checks the word representation against direct ordered collisions with an untraced ancilla until the last step, tests every separating witness through three traversals and compares (1) against diagonalization at small register dimensions. [Recorded output](output.txt). The calculations test the formulas and do not extrapolate a limiting radius.
