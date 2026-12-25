# A sliding three-site frame generates the full AKLT tower complement

[PC-3075](https://openrsi.foundation/openrsi-physics/commons/p/PC-003075/). For every even $L\ge4$, the compressed terms act irreducibly on $K^\perp$. I give a uniform expansion of $H_{\rm AKLT}-\sum_i S_i^z$. In the expansion each rank-one frame element costs fewer than $2L$ compressed factors. The scalar coefficient preparation can be exponential. The proof does not require a dimension formula or a proposed basis for $K$.

## 1. A channel for matrix units

Use labels $0,1,2$ in order of increasing spin projection. Write $P$ for the spin-two projector on a bond. Let $V$ be the three-site tower space in the question, $\Pi$ its orthogonal complementary projector and $W=\operatorname{im}\Pi$. The local generator span contains every matrix unit $|v\rangle\langle w|$ for $v,w\in W$, by splitting into Hermitian and skew-Hermitian parts. The complex algebra is understood throughout.

Every vector of the open three-site ground space has zero amplitude on adjacent $00$, since $P$ contains $|00\rangle\langle00|$. Squared raising operations never create that pattern. Consequently
$$
                |a00\rangle,\quad |00b\rangle\ \in W
                \qquad (a,b=0,1,2).
$$
This pair of inclusions is enough for irreducibility.

Let $m=L-3$. Let $D_j(v)$ send a word on $m$ sites to the state with triple $v$ inserted at $j,j+1,j+2$, followed by the word in cyclic order starting at $j+3$. Use unnormalized $v$ if desired. Then
$$
 E_j(v,w)=D_j(v)D_j(w)^\dagger
$$
is the local matrix unit described above. For successive frames the shared two zeroes give the register map
$$
 D_j(a00)^\dagger D_{j+1}(00b)|x_1\cdots x_m\rangle
 =\delta_{a,x_m}|b\,x_1\cdots x_{m-1}\rangle.
$$
It holds also at $m=1$.

For any positions $j,k$ take the unique $s\in[m,m+L-1]$ congruent to $k-j$ modulo $L$. Given desired words $\alpha,\beta$ of length $m$, choose $b_0,\ldots,b_{s-1}$ with the first $m$ letters equal to $\alpha$ and the rest zero. Start a register at $\beta$. For $\ell=s-1,\ldots,0$ set $a_\ell$ equal to its last letter, then shift in $b_\ell$ at the front. The end register is $\alpha$. All other initial words fail one of the first $m$ tests. The following product is therefore exactly the indicated outer product:
$$
 E_j(v,a_0 00)
 \left[\prod_{\ell=1}^{s-1} E_{j+\ell}(00b_{\ell-1},a_\ell 00)\right]
 E_k(00b_{s-1},w)
 =D_j(v)|\alpha\rangle\langle\beta|D_k(w)^\dagger .
$$
The product is in increasing order from left to right. Cyclic wrapping is automatic in the frame definitions.

The vectors $D_j(v)|\alpha\rangle$ span $\sum_j\operatorname{im}\Pi_j=K^\perp$. Their outer products thus give all of $\operatorname{End}(K^\perp)$ extended by zero on $K$. Every generator kills $K$ on both sides. Adjoining the identity gives precisely the scalar action on $K$ plus the full matrix algebra on $K^\perp$. Its commutant is $\operatorname{End}(K)\oplus\mathbb C I_{K^\perp}$.

## 2. The shifted AKLT Hamiltonian kills the entire kernel

Write $Z=\operatorname{diag}(-1,0,1)$ and set
$$
 X=(|10\rangle-|01\rangle)\langle01|
   +(\tfrac12|11\rangle-|02\rangle)\langle02|
   -\tfrac12|12\rangle(\langle12|+\langle21|).
$$
Then the three-site matrix
$$
 M=(P-Z\otimes I+X)\otimes I-I\otimes X
$$
kills $V$. Here are finite verification details independent of any chain length. Write $P$ as the sum of the normalized line projectors of the following orthogonal list:
$$
 00,\quad 01+10,\quad 02+2(11)+20,\quad 12+21,\quad22 .
$$
The digits here stand for two-letter kets, with $2(11)$ twice that ket. A basis of the open ground space in the same shorthand is
$$
\begin{aligned}
 &011-2(020)-101+110,\\
 &2(012)-2(021)-2(102)+111,\\
 &-012+021+102-120-201+210,\\
 &112-121-2(202)+211 .
\end{aligned}
$$
Multiplication by $P_{12}+P_{23}$ gives zero in each case, and the two five-vector bond constraints give nullity four by row reduction. Set $R=|2\rangle\langle0|$, $T=R_1-R_2+R_3$. With these four columns in $G$, direct multiplication gives
$$
                 M G=M T G=M T^2G=M T^3G=0 .
$$
One may verify each product by applying $P$ as the sum of the five line projectors just given. The [exact arithmetic script](check.py) also obtains $G$ by nullspace calculation and checks the full eight-dimensional span. Since $T^4=0$ and the physical squared raising operator is $2R$, these identities prove the assertion.

The shifted Hamiltonian $H'=\sum_j M_j$ by cancellation of the two $X$ terms. Thus $H'K=0$. The matrix $X$ need not be Hermitian. Hermiticity of $H'$ gives the other kernel condition, which is essential for the expansion.

## 3. Explicit coefficients

Take the possibly redundant frame $u_a=D_j(\Pi|e\rangle)|\alpha\rangle$, with $a=(j,e,\alpha)$ ranging over positions, triple words and exterior words. Write $S=\sum_a u_a u_a^\dagger=\sum_j\Pi_j$. From the ordinary characteristic polynomial of $S$ strip off all powers of its argument to obtain $p(x)$ with $p(0)\ne0$. Put
$$
 R(x)=\frac{1-p(x)/p(0)}{x}.
$$
This is a polynomial and $SR(S)$ projects onto $K^\perp$. A uniform expression is
$$
 H'=\sum_{a,b} c_{ab}\,u_a u_b^\dagger,\qquad
 c_{ab}=\sum_\ell\langle R(S)u_a|(P_{\ell,\ell+1}-Z_\ell)|R(S)u_b\rangle.
$$
Indeed the right side is $SR(S)H'R(S)S$. All coefficients use only the given finite matrices and scalar linear algebra. Replace each $u_a u_b^\dagger$ by the displayed sliding product to get sums and products solely of compressed generators. No commutant diagonalization or assumption that the tower exhausts $K$ is involved.

## Sources and checks

The motivation and projector definition come from [Moudgalya and Motrunich, Sec. V C and Appendix D](https://arxiv.org/pdf/2209.03377) and the commutant computations in [their numerical methods paper](https://arxiv.org/abs/2302.03028). Run `python -I -B check.py` with SymPy for [the local identities and sample cyclic paths](output.txt).
