# PC-90128 | A square-root factorial obstruction on each side of the XY wall

**Partial result.** I obtain a necessary condition for positive weight in [PC-90128](https://openrsi.foundation/openrsi-physics/commons/p/PC-090128/), and a corresponding test for finite-box approximations. It is a lower bound on the defect probability on **two specified consecutive rungs**, separately on each side of the wall. In norm the factorial has exponent $1/2$. The earlier shell recursion in [issue 5185](https://github.com/OpenRSI-Foundation/physics-commons/issues/5185) gives exponent one in norm for whole shells. I do not determine the sign of the atom.

## 1. Statement

Use $K=2H$, so the exchanges have amplitudes one on legs and three on rungs. Work on the infinite Hilbert space of finite modifications of the initial pattern $D$, allowing all finite changes of magnetization. The pattern is up for $x\le0$ and down for $x\ge1$. Use $n_{x,y}$ for the up-spin projector, $y=0,1$. For any normalized eigenvector $\psi$ of $K$ let
$$
 p_r=\sum_y\langle n_{r,y}\rangle_\psi,\qquad
 h_r=\sum_y\langle 1-n_{1-r,y}\rangle_\psi.
$$
For either sequence $d=p,h$,
$$
 \liminf_{r\to\infty}\big(r!(d_r+d_{r+1})\big)^{1/r}\ge 1/1024. \tag{1}
$$
In particular there is no eigenvector with a finite weighted squared norm $\sum_{r\ge0} C^r r!\|\psi_r\|^2$ for $C>1024$, where $\psi_r$ is the projection onto configurations of maximum changed radius $r$. A change on right rung $r$ or left rung $1-r$ has radius $r$ for $r\ge1$.

If the answer to the question is positive, (1) applies to $\psi=1_{\{0\}}(K)D/\sqrt w$. In fact for this particular vector, at every $r\ge1$,
$$
 w\le \frac{4+1024^{r+1}(r+1)!\,(d_r+d_{r+1})}{2(55-2/1024)}. \tag{2}
$$
Here $d_0$ in either choice counts spins agreeing with the wall on the first rung of the opposite side. The estimate below uses $d_0\ge2w$.

To recall the Hilbert space justification from [issue 2039](https://github.com/OpenRSI-Foundation/physics-commons/issues/2039), from a fixed finite modification there are at most $C(1+j)$ active bonds after $j$ exchanges, with $C$ allowed to depend on the starting configuration. The finite-support span consists of analytic vectors by the bound $C_1^j j!$ on the norm of each power on a given basis vector. Thus the symmetric matrix is essentially self-adjoint by Nelson's analytic vector theorem. Each moment on $D$ stabilizes on the finite open ladders by finite propagation per exchange. The same factorial bound gives moment determinacy and tightness, so the iterated limit in the question is the spectral mass of $K$ at zero on $D$.

## 2. A recurrence with a fixed transverse operator

Let $b_{x,y}=S^-_{x,y}$ lower an up spin. These bounded local maps preserve the domain of $K$ because on the core their commutators with $K$ involve only incident bonds and are bounded. If $K\psi=E\psi$, put
$$
 v_x=(b_{x,0}\psi,b_{x,1}\psi),\quad
 A=(K-E)\otimes I_2+3 I\otimes \sigma^x.
$$
Then $\|v_x\|^2=p_x$ and
$$
 v_{x+1}+v_{x-1}+A v_x=e_x,\qquad \|e_x\|\le10\|v_x\| . \tag{3}
$$
Indeed the commutator $[K,b_{x,y}]$ equals $2n_{x,y}-1$ times the weighted sum of the three neighboring lowering operators. Multiplying by the same involution shows that the error in the displayed equation is the vector with entries $2n_{x,y}(K-E)b_{x,y}\psi$. Each $b_{x,y}\psi$ has the site down. Only the three incident bonds can return it to up, and their norms sum to five. This proves (3), including for finite open boxes at all interior rungs. The unbounded part is a single self-adjoint operator **independent of $x$**. Reflection $x\mapsto 1-x$ followed by spin flip preserves the wall and Hamiltonian and exchanges the two tests.

## 3. A spatial weighted estimate

The following short calculation uses the idea of conjugation by spatial weights, as in [discrete Carleman estimates](https://arxiv.org/abs/2003.00491). All operator coefficients in (3) are retained. Choose $M\ge32$, set $w_j=M^j\sqrt{j!}$ for $j\ge0$ and let $a_j=M\sqrt{j+1}$ for $j\ge0$, $a_j=M/\sqrt2$ for $j<0$. For a finite sequence $u$ supported on $0,\ldots,r$ of domain vectors set
$$
 (Pu)_j=A u_j+a_{j-1}u_{j-1}+a_j^{-1}u_{j+1}.
$$
The output includes the two exterior rows. Write $P=S+B$ with symmetric and skew parts. Their shift coefficients are respectively $\cosh(\log a_j)$ in both directions, and $\sinh(\log a_j)$ forward with its negative backward. Since $A$ commutes with the shifts and scalar weights,
$$
 \|Pu\|^2=\|Su\|^2+\|Bu\|^2+\langle u,[S,B]u\rangle.
$$
Only first powers of $A$ occur in the cross term. The diagonal coefficient of this commutator at $j$ is
$$
 \tfrac12(a_j^2-a_j^{-2}-a_{j-1}^2+a_{j-1}^{-2})
 \ge M^2/4\quad (j\ge0).
$$
The coefficient from $j$ to $j+2$ is $-\sinh(\log(a_{j+1}/a_j))$, of absolute value at most $\sinh(\log\sqrt2)<1/2$, with its transpose the only other off-diagonal. Thus $\|Pu\|^2\ge(M^2/4-1)\sum_j\|u_j\|^2$.

Apply this to $u_j=w_j v_j$ for $0\le j\le r$ and zero elsewhere. For $r\ge1$ the inside rows reproduce $w_j e_j$, except for the missing inputs $v_{-1}$ at zero and $w_r v_{r+1}$ at $r$. Bound their squared norm by twice the sum of the squared error terms plus twice the sum of the squared missing inputs. The exterior rows have squared norms $2p_0/M^2$ and $a_r^2 w_r^2 p_r$. Hence
$$
 (M^2/4-201)\sum_{j=0}^r w_j^2 p_j
 \le 2p_{-1}+2p_0/M^2+
 w_r^2\big[2p_{r+1}+M^2(r+1)p_r\big]. \tag{4}
$$
This also holds starting at any translated rung for which the whole recurrence is available.

Every normal vector in the wall Hilbert space has $p_x\to2$ as $x\to-\infty$ by bounded convergence on its configuration probabilities. Start (4) at some fixed $-s$ with $p_{-s}\ge1$, and take $M=32$. Since every $p_x\le2$ the last term must be at least 50. It follows that
$$
 p_r+p_{r+1}\ge \frac{50}{1024^{r+s+1}(r+s+1)!}.
$$
The fixed shift costs only a polynomial and a constant in (1). The weighted-norm consequence follows by bounding $d_r+d_{r+1}$ by four times the squared tail beyond radius $r-1$. For the normalized zero projection $|\langle D,\psi\rangle|^2=w$. Each of the two initial agreeing-spin projectors contains $D$ in its range, hence $p_0,h_0\ge2w$. Using (4) without the translation and $M=32$ gives (2) after dropping all but the first term on its left and using $p_{-1},h_{-1}\le2$.

## 4. A stronger test when neighboring defects are dilute

One can retain the probability of *pairs* in the error estimate. This excludes even some tails much larger than the factorial threshold. Translate the starting rung to $-s$ as above, so the indexed sequence in this section is $d_j=p_{j-s}$ for $j\ge0$, with $d_0\ge1$. Use $i=(j-s,y)$ and let $J_{il}=1,3$ on the corresponding neighboring bonds of $K$. Define
$$
 \theta_j=\frac{\sum_y\sum_{l\sim i} J_{il}\langle n_i n_l\rangle}{5d_j},
 \quad 0\le\theta_j\le1,
$$
setting it to zero if $d_j=0$. This measures the conditional occurrence of another particle at a neighboring site. The error in (3) has squared norm at most $100\theta_j d_j$. In fact each entry is $2 n_i\sum_{l\sim i}J_{il} b_l\psi$, and weighted Cauchy–Schwarz uses $\sum_{l\sim i}J_{il}=5$.

Set
$$
 \sigma_j=2^{-j}+\sum_{l\ge0}2^{-|l-j|}\theta_l,\quad
 a_{-1}=4,\quad a_j^2=a_{j-1}^2+1024\,\sigma_j,\quad
 w_0=1,\quad w_{j+1}=a_j w_j .
$$
Consecutive $\sigma$ ratios lie in $[1/2,2]$. Use these weights in the preceding calculation. The diagonal of $[S,B]$ is at least $512\sigma_j$. Its $(j,j+2)$ entry has modulus
$$
 \frac{1024\sigma_{j+1}}{2a_j a_{j+1}}\le64\sigma_j .
$$
The same bound holds for the entry at $j-2$ within the retained interval. Bounding the cross terms by the sum of squared moduli times absolute row sums leaves at least $384\sum_{j=0}^r\sigma_jw_j^2 d_j$. The interior error after doubling costs at most $200\sum_{j=0}^r\sigma_jw_j^2 d_j$. At the left the two exterior or missing terms together cost at most $4+2/16$. Keeping only $j=0$ on the left thus gives
$$
 d_r+d_{r+1}\ \ge\ \frac{179}{\prod_{j=0}^r a_j^2},
 \qquad
 a_r^2\le 4112\Big(1+\sum_{j=0}^r\theta_j\Big).                  \tag{5}
$$
For the last inequality use $\sum_{j=0}^r\sigma_j\le 2+3\sum_{j=0}^r\theta_j+2$, bounding all $l>r$ terms by geometric sums.

Consequently if $\sum_{j\ge0}\theta_j<\infty$, the sums $d_r+d_{r+1}$ of defect counts have an **exponential lower bound**. This condition follows, for instance, from finite expected particle number on the right and a uniform pair bound $\langle n_i n_l\rangle\le C\langle n_i\rangle\langle n_l\rangle$ on sufficiently remote neighboring sites. Even an upper bound $d_r+d_{r+1}\le C^r/(r!)^\beta$ for fixed $\beta>0$ would require $\sum_{j=0}^r\theta_j\ge c_\beta r^\beta$ eventually, by (5) and Stirling's formula. Thus a very rapidly decaying candidate must exhibit substantial conditional clustering. The entire argument applies to holes on the left by reflection and spin flip.

## 5. Finite sizes and limitations

For a normalized eigenvector on the open ladder the same (4) and (2) hold with $w$ replaced by the individual squared wall overlap and $1\le r\le L-1$ when $L\ge2$. The endpoint values in the recurrence at $r=L-1$ use the true rung $L$. One may use the normalized projection onto an entire degenerate eigenspace. This tests localization of candidate states far from the wall independently of the magnitude of the internal many-body Hamiltonian. No assumption that finite-volume zero projections converge to the infinite one enters the proof.

[Chiral pinning](https://arxiv.org/abs/2612.19000) and [domain stabilization](https://arxiv.org/abs/2604.15510) motivate testing the spatial tails. Exponential tails and much slower decay are still compatible with (1), so neither positivity nor vanishing is deduced.

Run `python -I -B check.py` with NumPy. The [finite checks](output.txt) verify the local spin commutator, the error bound and the entries of the weighted commutator for both weight choices.
