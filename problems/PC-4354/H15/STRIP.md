# H15 · Two open strips with integer energy certificates

In hopping units take $U=8$ and $t'=-1/5$. Each oriented hop of either spin has coefficient $-1$ along the axes and $+1/5$ on the diagonals. We obtain the strict variational bound

$$
 e(7/8)<-0.66260 .
$$

For comparison, [H15 #9270](https://github.com/OpenRSI-Foundation/physics-commons/issues/9270) reports $-0.658714$ as an upper bound. The calculation here inserts the diagonal hops directly into an open strip and uses no seam gates.

## 1. Input and replication

For the $7/8$ trial the only external numerical input is Jiewen Wang's [integer strip file](https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H13-energy-bounds/upper/x324_C600_int.npz) from the zero-diagonal problem. Git blob 136619f365ce9d22605488a9b5a1e53f530ce009 is identical in the [v1 material](https://github.com/wjw12/hubbard-2d-certificates/blob/20f150f347130113fe495fe29c929d278977f607/H13-energy-bounds/upper/x324_C600_int.npz) attached to [H13 #5660](https://github.com/OpenRSI-Foundation/physics-commons/issues/5660). The issue includes the author's archival and redistribution consent to OpenRSI. The data are obtained directly from the author's repository and are not bundled or relicensed here.

The block expansion follows [Wang's integer conventions](https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H03-pair-order-ceiling/energy/check_upper_exact.py). The contraction adapts the open-strip method of [H3 #6760](https://github.com/OpenRSI-Foundation/physics-commons/issues/6760) to a new dyadic trial with controlled integer truncation. No energy or error estimate from the source calculation is used. The file has 7,541,407 bytes and SHA-256

~~~text
35f19ed177f2c44cbe21c47e81b0d25dc371d05c65f2ba64d00a35dbb2af7266
~~~

Use Python 3.10 or later with NumPy. In this directory run

~~~text
python -IB fetch_strip.py --fetch
python -IBO verify_strip.py
~~~

[fetch_strip.py](fetch_strip.py) is optional if source.npz is already present. The [verifier](verify_strip.py) checks the byte hash before reading numerical data with pickle disabled. It uses a numerical QR step only to propose integer tensors. All estimates on the resulting trial use integer and rational arithmetic. Reported last digits may depend on the QR implementation. The acceptance threshold is fixed.

## 2. Trial and thermodynamic limit

Order the $M=128$ sites by $i=4x+y$ with $0\le x<32$, $0\le y<4$, then by up and down. The four single-site states are the vacuum, up, down and $c^\dagger_\uparrow c^\dagger_\downarrow|0\rangle$. Their count pairs $d_s$ are $(0,0),(1,0),(0,1),(1,1)$. For $Q=2^{20}$ and integer matrices $B_i^s$ put $A_i^s=B_i^s/Q$ and take the unnormalized vector

$$
 \psi(s_0,\ldots,s_{M-1})=A_0^{s_0}\cdots A_{M-1}^{s_{M-1}}.
$$

Columns with count label $\tau$ in $A_i^s$ only have entries in rows with count label $\tau-d_s$. The checker constructs these blocks separately. The initial and final bonds are one-dimensional at $(0,0)$ and $(56,56)$, respectively. Hence every supported configuration has the required counts.

To generate the trial, the input labels $(n,j)$ give one copy of the indicated multiplicity for each $m=-j,-j+2,\ldots,j$ at $\tau=((n+m)/2,(n-m)/2)$. For a single electron and $j$ decreasing, the input block factor is $-(j-m)/2$ for up and $(j+m)/2$ for down, using the left $j,m$. Other factors are one. For a fixed right count stack the blocks over $s$ and the left multiplicities, after absorbing the previous numerical triangular factors and dividing by 4096. A reduced QR produces candidate columns. Rounding those columns after multiplication by $Q$ gives $B_i^s$. Any integers satisfying the verified labels, bounds and final energy comparison work. There is no assumption that the proposal equals a gauge transform of the source.

On a large torus of side $L$ divisible by four, tile $32\lfloor L/32\rfloor$ columns by these open strips. Fill the rest with an occupation vector containing exactly $7/16$ of the remaining site count per spin. This is possible since that count is divisible by 16. Use a product in a fermionic mode ordering by region. Hops between regions have zero expectation by the sharp regional counts. The remainder has $O(L)$ sites and contributes at most $O(L)$ in energy. Thus

$$
 \limsup_{4\mid L,\ L\to\infty}\frac{E_L}{L^2}
 \le \frac{\langle\psi,H_{\rm strip}\psi\rangle}{M\langle\psi,\psi\rangle}.
$$

This works in the balanced sector and after minimization over spin. Open boundaries give the same limit bound by the boundary norm estimate.

## 3. Exact maps before integer truncation

Let $V_i$ be the column stack of the four $A_i^s$, mapping the right bond to physical times left bond. Each charge block has at most 192 columns. For every stacked sector the largest absolute row sum of the integer Gram matrix is checked to be at most $gQ^2$, where $g=10001/10000$. Different right sectors have orthogonal output spaces. Thus $\|V_i\|^2\le g$ in operator norm.

For a left environment $X$ and physical matrix $O$ define

$$
 T_O(X)=V_i^\ast(O\otimes X)V_i
 =\sum_{\ell,r}O_{\ell r}(A_i^\ell)^T X A_i^r .
$$

Then $\|T_O(X)\|\le g\|O\|\|X\|$, also for nonsymmetric $X$. A matrix with fixed bra-minus-ket count shift is a direct sum of rectangular blocks indexed by the ket count. Its norm is the maximum block norm. The script looks up the input at ket label $\tau-d_r$ and the left tensor for the bra at right label $\tau+\Delta_{\rm out}$. Since $\Delta_{\rm out}=\Delta_{\rm in}+d_\ell-d_r$ the input of that tensor has the required bra label.

Let $a_\sigma$ be the single-site annihilator and $P=\operatorname{diag}(1,-1,-1,1)$. In the given basis

$$
 a_\uparrow=|0\rangle\langle1|+|2\rangle\langle3|,\qquad
 a_\downarrow=|0\rangle\langle2|-|1\rangle\langle3| .
$$

For $j<i$ the matrix of $c_{j\sigma}^\dagger c_{i\sigma}$ has factors $a_\sigma^\dagger P$ at $j$, $P$ strictly between, and $a_\sigma$ at $i$. This follows by cancellation of all occupation signs before $j$. The $P$ at the starting site changes the sign precisely when the initial state there is singly occupied. Both diagonal directions use this rule.

The norm environment starts at one and propagates by $T_I$. Open hop environments start from the prior norm by $T_{a_\sigma^\dagger P}$ and propagate by $T_P$, carrying the shift corresponding to the inserted spin. At site $i$ close every eligible earlier start $j$ by $T_{a_\sigma}$ and add its transpose for the reverse hop. Use weight $-5$ on each axial bond and $+1$ on each diagonal. The maximum difference of indices is five, and in the last column only a hop of length one can start. The script counts $31\cdot4+32\cdot3=220$ axial and $31\cdot3\cdot2=186$ diagonal bonds.

The running energy starts at zero. Advance it by $T_I$, then add the closed hops and $40T_{|3\rangle\langle3|}$ of the prior norm, dividing these additions by $C=2^{12}$. By induction the terminal norm and energy are exactly

$$
 n_*=\langle\psi,\psi\rangle,\qquad
 h_*=\frac5C\langle\psi,H_{\rm strip}\psi\rangle .
$$

## 4. Integer rounding bounds

Set $D=2^{45}$. Environments are stored as signed integers divided by $D$. Both multiplications in a sandwich are rounded separately to this grid. Each resulting block is at most 192 by 192 and the per-entry error at most $1/(2D)$. The operator error is bounded by the Frobenius estimate $96/D$. The second factor has norm at most $\sqrt g$, so the error for a single $(\ell,r)$ sandwich relative to acting on the stored input is at most

$$
 \frac{96(1+\sqrt g)}D < \varepsilon=\frac{193}D .
$$

This maximum over blocks holds since the shift is fixed. Each identity, parity or creation transfer contains at most four sandwiches. Let $u_i$ bound the operator errors on the norm and every open string after $i$ sites. Each full propagation on input errors costs a factor at most $g$ since the local matrices have norm at most one. This also holds for starting a new string. Thus $u_0=0$ and $u_{i+1}=gu_i+4\varepsilon$ suffice.

Let $v_i$ bound the running energy error. There are at most two preceding axial bonds and two preceding diagonal bonds per site. Counting both directions, both spins and the two annihilator entries per spin, the absolute weight of all new local sandwiches is at most

$$
 40+2\cdot2\cdot2(2\cdot5+2\cdot1)=136.
$$

The transpose preserves norm. Rounding the combined addition after division by $C$ costs at most $96/D$ once. Hence take $v_0=0$ and

$$
 v_{i+1}=gv_i+4\varepsilon+\frac{136}{C}(gu_i+\varepsilon)+96/D.
$$

All integer products in the contraction fit signed 64-bit arithmetic. Each stored input $X$ to a multiplication is checked against $8D$ entrywise. Write $X=QX_1+X_0$ by arithmetic shift, with $|X_1|\le2^{28}$ and $0\le X_0<Q$. Tensor entries have modulus at most $Q$. The partial dot products have at most 192 terms each with absolute sums at most $192\cdot2^{28}Q$ and $192Q^2$ respectively. The first is kept intact. The second adds $Q/2$ and shifts right by 20, giving nearest rounding when added to the first, including for negative numbers. Each completed sandwich is checked against $8D$. The additions, even with weight 136 and the four propagated terms, stay below $140\cdot8D+C$. The Gram test uses at most 2048 rows and 192 columns, giving the safe absolute row bound $192\cdot2048Q^2$. These checks apply to the proposed integer tensors, independently of the numerical accuracy of their generation.

For the computed terminal integers $n,h$ the checker proves $n/D>u_M$ and $h/D+v_M<0$. The numerator is negative, so the upper estimate uses the **upper** endpoint of the denominator. Exact rational arithmetic gives

$$
 \frac{C h_*}{5M n_*}
 \le \frac{C(h/D+v_M)}{5M(n/D+u_M)}
 <-\frac{66260}{100000}.
$$

The upper estimate rounded up to a multiple of $10^{-12}$ in the recorded run was $-0.662601009030$. The certificate requires no assumption on pair order in the trial or in the ground state.

## 5. A second density for the supporting line

The [stationarity proof](STATION.md) needs an upper bound at $n=3/4$ with the same $U=8,t'=-1/5$. Use the $16\times4$ **open** strip with terminal counts $(24,24)$. The [input](https://github.com/wjw12/hubbard-2d-certificates/blob/e58b8c471eb6e72095ffb4347e4a41e1d5254143/H13-energy-bounds/density/strip16x4_n3-4.npz) by Jiewen Wang is 1,502,063 bytes with SHA-256

~~~text
073065e4fbbc8778f7c2a3a43f68763392807d4db84fdc4f06c1989ae6a74842
~~~

[verify_dilute.py](verify_dilute.py) reads this file with pickle disabled. It incorporates the [H3 integer conversion](../H3/submission/wang/prepare34.py), replacing escape values and applying column exponents before rounding. The bisection tests $4x^2$ against $d(2v-1)^2$ for rounding $|x|/\sqrt d$ to a candidate $v$, with ties to even. Here $|x|<2^{26}$, $1\le d\le65$, and $v<2^{15}$, so the squared comparisons fit signed 64-bit integers. The script checks both resulting array hashes. This supplies input to the same count-block construction and dyadic QR proposal. The entire energy comparison is performed afresh, including the $+1/5$ diagonal terms. The H3 energy at zero diagonal hopping would not justify the bound here.

With $M=64$ the open strip has $4\cdot15+3\cdot16=108$ axial and $2\cdot3\cdot15=90$ diagonal bonds. All index ranges, signs and per-step bounds of Sections 2–4 apply with this shorter length, including the conservative width 192. The observed maximum block width was 121. At 64 steps $u_{64}<1.409\cdot10^{-9}$ and $v_{64}<3.071\cdot10^{-9}$. Tiling by these fixed-count strips gives the bound at density $3/4$ in the two-dimensional limit. For example, take squares of side a multiple of 16 and use Section 1 of [STATION](STATION.md) for the common mean-density limit. The upward-rounded energy per site was $-0.798629858805$, with the exact acceptance condition $e(3/4)<-0.798620$.

~~~text
python -IBO verify_dilute.py --input strip16x4_n3-4.npz
~~~

The optional input helper now retrieves both source files. The new trial makes no claim for fixed circumference four.
