# A static entropy bound from ferromagnetic energy and a spatial moment

Consider any state $\rho$ on sites $1,\ldots,n$ of a spin-$1/2$ chain. It may be pure, mixed, or the restriction of a larger system. Let $n_x=|\uparrow\rangle\langle\uparrow|_x$, let $p_{ij}$ swap sites $i,j$, and write $h_{ij}=(1-p_{ij})/2$. With natural logarithms set
$$
 S=-\operatorname{Tr}\rho\log\rho,\qquad
 E=\sum_{x=1}^{n-1}\langle h_{x,x+1}\rangle,\qquad
 B=\sum_{x=1}^n x^2\langle n_x\rangle .
$$
Only internal bonds enter $E$. There is a universal constant $C$ such that
$$
 \boxed{\displaystyle S\le \tfrac13\log(1+B)+C\big[1+(EB)^{1/4}\big].} \tag{D1}
$$
In particular $E\le E_0$ implies $S\le C'(1+E_0^{1/4})(1+B)^{1/4}$ uniformly in $n$. We do not assume symmetry, a fixed magnetization, or a particular dynamics. For a pure state of two halves the entropy in (D1) measures their entanglement when $\rho$ is the right marginal. The proof also works with holes as the counted species by flipping every spin.

## 1. An entropy estimate for integer labels

Measure a complete orthonormal basis labeled by a tuple of nonnegative integers. The entropy of the state is at most the sum of the Shannon entropies of the individual labels. Indeed the diagonal in that basis is a doubly stochastic mixture of the eigenvalues, so concavity of $-u\log u$ bounds $S$ by the joint Shannon entropy. Subtracting the latter from the sum of marginal entropies gives the relative entropy against the product of the marginals, nonnegative by the logarithm inequality.

For a label of mean $\mu$ and any $a>0$, comparison with the geometric distribution $(1-e^{-a})e^{-aj}$ on $j\ge0$ gives
$$
 H_{\rm label}\le a\mu+f(a),\qquad f(a)=-\log(1-e^{-a}).
 \tag{D2}
$$
Optimizing gives $g(\mu)=(1+\mu)\log(1+\mu)-\mu\log\mu$, continued by $g(0)=0$. We use $g(\mu)\le 1+\log(1+\mu)$ and $g(\mu)\le C\sqrt\mu$. The first follows from $\mu\log(1+1/\mu)\le1$, the second by integrating $g'(u)=\log(1+1/u)\le 2/\sqrt u$.

## 2. A spin basis on a forest of intervals

Put $b=\max(1,B)$ and choose a power of two $R$ with $R\le\sqrt b<2R$. Use the intervals
$$
 [1,R],\quad [R+1,2R],\quad [2R+1,4R],\quad [4R+1,8R],\ldots
$$
ending at the first interval covering site $n$. Each is a separate root. Divide into equal halves recursively until reaching individual sites. Positions beyond $n$ are empty placeholders carrying the one-dimensional spin-zero representation. They add no bonds or degrees of freedom.

For each interval $I$ let $s_I$ be its total spin and $d_I=s_{I_l}+s_{I_r}-s_I$ at each merge of its two children. These $d_I$ are nonnegative integers. The $d_I$ together with the total particle count of each root give complete basis labels. In detail, the leaves have known spins. Coupling spins $a,b'$ produces each spin $|a-b'|,|a-b'|+1,\ldots,a+b'$ exactly once. This follows by multiplying the two magnetic weight sums $\chi_s(z)=\sum_{m=-s}^s z^m$ and counting coefficients to obtain $\chi_a\chi_{b'}=\sum_{s=|a-b'|}^{a+b'}\chi_s$. The weight sums distinguish the components by their highest powers. Equivalently, each highest weight generates its full spin multiplet by successive lowering, and its orthogonal complement is invariant since raising and lowering are adjoints. Thus $d_I$ fixes the choice at each merge and the root count fixes the remaining magnetic label. Different roots use the tensor product basis.

Let $Q_{\rm all}=\sum_x n_x$. On every occupation string $\sum x^2n_x\ge\sum_{j=1}^{Q_{\rm all}} j^2\ge Q_{\rm all}^3/3$. Hence $\langle Q_{\rm all}\rangle\le(3B)^{1/3}$. The first root costs at most $\tfrac13\log(1+B)+O(1)$ in entropy. A root starting at $2^j R+1$, $j\ge0$, has mean count at most $B/(2^jR)^2\le4\cdot4^{-j}$. The square-root bound on $g$ gives total entropy $O(1)$ for all these other roots.

## 3. Two bounds on each level

At a given nominal length $\ell\ge2$, all merging intervals are disjoint and have the form $[k\ell+1,(k+1)\ell]$, possibly with missing indices or a shortened last interval. Write $\mu_k=\langle d_I\rangle$ and use zero for absent intervals. Then
$$
 \sum_k\mu_k\le 4\ell^2 E,\qquad
 \sum_k(k\ell)^2\mu_k\le B.                                  \tag{D3}
$$

To prove this, let $a$ be the number of actual spins in $I$ and skip empty intervals. We have
$$
 0\le d_I\le a/2-s_I\le\sum_{j\in I}n_j .
$$
The last inequality follows from the magnetic weights $-s_I,\ldots,s_I$. These inequalities hold for operators within the block. In particular they can be averaged in the original state even if a block count fails to commute with a larger block's total spin. This gives the second estimate in (D3).

Using $h_{ij}=1/4-\mathbf S_i\cdot\mathbf S_j$, the sum over all unordered pairs in the block is
$$
 \sum_{i<j\ \text{in }I} h_{ij}
 =\tfrac12(a/2-s_I)(a/2+s_I+1)
 \ \ge\ \tfrac a4(a/2-s_I).
$$
To compare a distant swap with bonds, write $p_{ij}$ as a product of $2(j-i)-1$ adjacent swaps, using each intervening bond at most twice. Expanding $1-U_1\cdots U_m=\sum_{l=1}^m U_1\cdots U_{l-1}(1-U_l)$, then using the triangle and Cauchy–Schwarz inequalities on a vector and $\|(1-p)v\|^2=4\langle v,hv\rangle$, gives
$$
 \langle h_{ij}\rangle\le4a\sum_{x=i}^{j-1}\langle h_{x,x+1}\rangle
$$
also for mixtures. At most $a^2/4$ pairs cross any one bond. Hence $\mu_k\le4a^2\sum_{x,x+1\in I}\langle h_{x,x+1}\rangle$. Sum over disjoint blocks and use $a\le\ell$.

## 4. Summation over dyadic lengths

Define
$$
 e=\max(E,1/b),\qquad X=(eb)^{1/4}\ge1,\qquad \ell_*=(b/e^3)^{1/8}.
$$
Thus $e\ell_*^2=X$ and $\sqrt b/\ell_*=X^{3/2}$. We show that all merges together cost $O(X)$.

**Lengths $\ell\le\ell_*$.** Set $K=\sqrt{b/e}/\ell^2$, $A=e\ell^2$ and $\alpha=1+\log(K/A)=1+4\log(\ell_*/\ell)$. Here $K\ge X\ge1$. In (D2) take $a_k=\alpha+(k/K)^2$. The mean contribution summed over the level is at most
$$
 4\alpha A+b/(\ell^2 K^2)=(4\alpha+1)A.
$$
For $a\ge1$, $f(a)\le C e^{-a}$. Thus the sum of the other terms is at most $C e^{-\alpha}(1+K)\le C' A$ by comparison with the Gaussian integral. The resulting bound $C e\ell^2[1+\log(\ell_*/\ell)]$ sums to $O(X)$ since $\sum_{j\ge0}(1+j)4^{-j}<\infty$.

**Lengths $\ell>\ell_*$ and $k\ge1$.** Take $K=(b/\ell^2)^{1/3}$ and $a_k=(k/K)^2$. The mean contribution is at most $b/(\ell^2 K^2)=K$. By monotonicity,
$$
 \sum_{k\ge1}f((k/K)^2)\le K\int_0^\infty f(u^2)\,du\le C K .
$$
The logarithmic singularity at zero is integrable and the tail is Gaussian. Summing these bounds over lengths gives $O((b/\ell_*^2)^{1/3})=O(X)$, even if $\ell_*<2$.

**Lengths $\ell>\ell_*$ and $k=0$.** Only the first root can have such nodes, so $\ell\le R$. There are at most $1+\log_2(\sqrt b/\ell_*)$ such levels. At each one the entropy is at most $1+\log(1+4e\ell^2)\le 1+\log(1+4X^4)$ by (D3). Their total is $O((1+\log X)^2)=O(X)$.

Finally $X=\max(1,(EB)^{1/4})$ when $B\ge1$. When $B<1$ we have $E\le2B$ because $h_{x,x+1}\le n_x+n_{x+1}$ on each bond. This gives (D1) in all cases.

## 5. What the two static inputs can imply

The fourth-root power cannot be decreased for fixed $E_0>0$ using only these two inputs. Take $N$ consecutive blocks of length $l=\lceil K\sqrt N\rceil$, with $K$ a fixed positive constant. On each block put the equal mixture of the vacuum and the normalized one-particle wave with amplitudes
$$
 u_j=\sqrt{2/(l+1)}\sin(\pi j/(l+1)),\qquad 1\le j\le l .
$$
Use a product of these block states, so $S=N\log2$. The internal energy on each block is $\tfrac14\sum_{j=1}^{l-1}|u_{j+1}-u_j|^2$. Across a block boundary the two sites have independent diagonal marginals, so the energy is at most the sum of their occupations divided by two. With $u_0=u_{l+1}=0$, these terms are covered by the missing endpoint differences. Thus
$$
 E\le \tfrac N4\sum_{j=0}^l |u_{j+1}-u_j|^2
   =\tfrac N2(1-\cos(\pi/(l+1)))\le \frac{\pi^2 N}{4(l+1)^2}.
$$
Choose $K$ large enough for $E\le E_0$. The total $B$ is of order $N^3l^2$, by counting half a particle per block and using just the last half of the blocks for the lower estimate. Therefore $S$ is of order $B^{1/4}$. One can purify each block pair with a corresponding one-hole wave on the other side, superposing the two vacua with a matched particle and hole. This keeps the total spin projection fixed. These examples make no claim about reachability by the domain-wall evolution.

Even when $E=0$ there is a logarithmic contribution. The maximally mixed state on the totally symmetric spin-$n/2$ subspace has $S=\log(n+1)$, zero internal energy and $B=\tfrac12\sum_{x=1}^n x^2$. This accounts for the coefficient $1/3$ of the separate logarithm in (D1).
