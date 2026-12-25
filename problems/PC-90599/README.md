# PC-90599. A uniform entanglement certificate for every even ring at inverse temperature 0.698627 and above

For the [stated Heisenberg Hamiltonian](https://openrsi.foundation/openrsi-physics/commons/p/PC-090599/) I obtain
$$
 \boxed{\quad L\ge4\text{ even},\qquad \beta\ge 698627/10^6
       \quad\Longrightarrow\quad \rho_\beta\text{ is entangled}.\quad}
$$
This reaches the entangled-side success criterion. [Qian and Yu, #5154](https://github.com/QingyunQian/OpenProblemHunter/tree/d944feea2b6918c0c53f33fc622a5a08a0b26050/problems/PC-090599-heisenberg-renewal-witness) obtain 0.69865 for all sufficiently large even rings. I use their loop and renewal setup. The new ingredients are an explicit renewal error from removing a boundary edge, an integer diagram recursion, and separate small-ring certificates. [Review #5298](https://github.com/OpenRSI-Foundation/physics-commons/issues/5298) gives numerical landmarks. I do not determine the sharp endpoint or improve the [separable-side result #5212](https://github.com/OpenRSI-Foundation/physics-commons/issues/5212).

## 1. The witness

Write $M=\sum_i \sigma_i^z$. In a product state the sum of the three spin variances in Pauli units is at least $2L$ by the Bloch ball inequality. Concavity of variance gives the same for fully separable states. Rotation symmetry and zero field therefore make $3\langle M^2\rangle<2L$ sufficient for entanglement. See also [spin squeezing](https://arxiv.org/abs/0806.1048). For $\beta>3/2$ use $\langle M^2\rangle/L\le 1/\beta$ as in #5154, from [Björnberg and Ueltschi, Prop. 2.4 and Lemma 4.1](https://arxiv.org/pdf/2204.12896). After the alternating rotation the staggered third component corresponds to the conserved uniform one, so the Duhamel moment equals the ordinary moment. In the ordered-pair convention the nearest-neighbor coupling is $1/2$ and the Fourier energy at $\pi$ is 2. Below we cover the remaining closed interval through $3/2$ directly.

## 2. Open words and an edge ratio

Up to an irrelevant scalar the operator is $\exp(\beta\sum P_i)$ for singlet projectors on the bonds. Rotating alternating spins makes each projector the projection onto $(|00\rangle+|11\rangle)/\sqrt2$ and changes $M$ to the alternating sum. Use normalized trace. For an open $n$-site interval let $a_n$ be the Taylor weight of words using every bond, $v_n$ the same with insertion of the squared magnetization. Set $a_1=v_1=1$.

In the closed time diagram each projector connects its lower legs and its upper legs horizontally with factor $1/2$. Each resulting loop gives two choices of spin label. The insertion is the sum over loops of their squared alternating counts on the time slice. Following the loop, every horizontal arc changes sublattice and time direction. Thus a signed count is up to sign the winding of a simple loop on a cylinder, of absolute value at most one. Consequently $0\le v_n\le n a_n$. On a periodic spatial ring one can always use the crude insertion bound $L^2$. See [loop background](https://arxiv.org/abs/1211.4141).

Put $t=(e^\beta-1)/4$. The sharper useful inequality is
$$
 a_{n+1}\le t a_n. \tag{1}
$$
Delete all occurrences of the last edge, leaving the last site isolated. When reinserting them, the first one merges two different loops and multiplies the normalized weight by $1/4$. Any later insertion can increase the loop count by at most one and multiplies by at most one. The shuffle count for $j$ insertions cancels the change of factorial except for $1/j!$. Sum over $j\ge1$. The same argument on a spanning path of the ring and one extra edge shows that the fully occupied normalized ring weight is at most $4t^L$.

## 3. Explicit finite-size error

Let $r\in(0,1)$ solve $\sum a_n r^n=1$. This exists uniquely since $a_1=1$, $a_2=t>0$ and $t<1$. Write
$$
 p_n=a_n r^n,\quad c_n=(3v_n-2n a_n)r^n,\quad
 q=tr,\quad \mu=\sum n p_n,\qquad D=\sum c_n .
$$
We have $p_{n+1}\le q p_n$, $|c_n|\le2n p_n$, and $\mu\le1/(1-q)$. Let $u_j$ be the coefficient of $z^j$ in $(1-\sum p_n z^n)^{-1}$. For words omitting at least one ring bond the unnormalized witness trace multiplied by $r^L/L$ (using normalized trace throughout) is
$$
 \sum_{n=1}^L c_n u_{L-n}.
$$
Indeed missing bonds separate ordered open components and the shuffle weights factor. Linear magnetizations vanish in each component. Mark the component carrying the additive witness and choose its start in $L$ ways, leaving an arbitrary ordered list of other components. On the spatial torus the planar winding bound need not apply. Using $3M^2-2L\le 3L^2$ and the fully occupied weight estimate, we use the bound $12Lq^L$ below.

Here is a uniform renewal estimate. Write $b_j=\sum_{n>j}p_n$ and $B(z)=\sum b_jz^j$. Then $b_0=1$, $b_{j+1}\le q b_j$ and
$$
 (1-qz)B(z)=1-\sum_{j\ge1}(q b_{j-1}-b_j)z^j=1-C(z).
$$
The nonnegative coefficients of $C$ satisfy $C(1/q)\le1$ by telescoping partial sums. If $h_j=[z^j]\,(1-C)^{-1}$, induction in the renewal recurrence gives $0\le h_j\le q^j$. From $1-\sum p_n z^n=(1-z)B(z)$,
$$
 u_j-\mu^{-1}=q h_j-(1-q)\sum_{i>j}h_i,\qquad
 |u_j-\mu^{-1}|\le q^{j+1}.
$$
The convolution error for $n\le L$ is bounded by $L(L+1)q^L$ using $p_n\le q^{n-1}$. For $n>L$ the missing absolute tail is at most $2(L+1/(1-q))q^L$ by the geometric bound on $b_j$. In total the required upper bound on the scaled trace, whenever $D<0$, is
$$
 (1-q)D+\big[L(L+1)+14L+2/(1-q)\big]q^L. \tag{2}
$$

## 4. Reproducing the rational certificate

Run `python -IB check.py` with Python 3.10 or later and assertions enabled. It uses unbounded integers only. The file `output.txt` records the run. The following details specify the finite checks.

* For $n\le11$ propagate planar pairings from the vertical diagram by $2\sum P_i$ for orders 0 through 68. Joining top neighbors already paired creates a closed circle of factor two. Otherwise join those neighbors and splice their old partners. The reachable count is checked against the Catalan number. Trace by identifying top and bottom in each column. Each circle contributes a factor two and the sum of the squared alternating counts gives the variance insertion. This computes integer **unnormalized** traces. To extract the all-bonds words subtract each possible first connected component of size $i<n$ and an unrestricted remainder with binomial shuffles. The inserted square may be on either side. The physical coefficient divides by $2^{n+k} k!$ at order $k$.
* All bounds use grid $1/S=10^{-28}$. Each nonnegative polynomial term is rounded down, and adding 69 grid units encloses all term errors. Positive and negative terms of the witness are evaluated separately. At argument $y=(n-1)\beta$, the order remainder for $a_n$ is bounded by $y^{69}/69!$ divided by $1-y/70$ from the operator norm and nonnegative diagram weights. Multiply this by $n$ for the upper tail of $3v_n-2n a_n$. Use the same exponential estimate with $y=\beta$ for $t$.
* Bisection of the lower and upper mass sums encloses $r$, including the omitted-size upper tail $a_{11}r^{11}q/(1-q)$. The root is decreasing in $\beta$. On each parameter subinterval the upper bound uses the largest endpoint values of $\beta,r$ for positive terms and the smallest for subtracted terms. For the upper tail of $D$ beyond 11 use $a_{11}r^{11}\sum_{j\ge1}(11+j)q^j$. All divisions are rounded outwards. With the resulting upper $q$, the program checks $(L_0+2)q<L_0$ so each error term decreases from $L_0$ onward. It requires strict negativity of (2) at that size. Intervals are bisected until certified, with an assertion preventing zero-length subdivision.
* For the remaining small even rings use the diagonal entries of powers of $2\sum P_i$ in the original magnetic basis after changing signs on one sublattice, preserving $M$. Each unlike bond contributes the word and its swap. Rotation, reflection and complementation reduce the number of initial words. Sum each return weight over its orbit with factor $3M^2-2L$. The same degree and grid work with $y=L\beta$ and the upper tail multiplier $3L^2$.

The arithmetic certificates concern the witness, without any monotonicity hypothesis for its Gibbs expectation.
