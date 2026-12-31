# A quadratic kinetic lower bound at every density

Use the notation of [the transport inequality](TRANSPORT.md). For any sequence of states with $h/V\to d\in[0,1]$, we prove
$$
 \liminf_{L\to\infty}\frac{\langle F\rangle}{V}\ \ge\ c\,d^2,\qquad
 c=\begin{cases}
 9\pi/(8M),\quad M=29+82/\pi &\text{unit links},\\
 9/1372 &\text{arbitrary scalar link phases}.
 \end{cases} \tag{5}
$$
At $d=0$ use bond positivity. We fix $d>0$ before choosing any grid chart. Density enters the finite-volume lower bounds continuously after the choice is made. No rate for convergence of the particle count is needed.

## 1. Zero flux, small densities

Use two independent random endpoints $A,B$ of opposite colors. Take the probabilities on each color times $1/2$ as weights in (3), so $4ab=1$. For opposite colors the [route length](ROUTE.md) is at most $N(A-B)-2$, where
$$
 N(v)=7\max(|v_1|,|v_2|)+3\min(|v_1|,|v_2|).
$$
This is the norm $4\|v\|_\infty+3\|v\|_1$. It lies between $7|v|$ and $\sqrt{58}|v|$ in the Euclidean norm. Indeed for $u\ge v\ge0$, $(7u+3v)^2-49(u^2+v^2)=2v(21u-20v)\ge0$. The link condition holds trivially on unit links. It also holds on any flat chart.

For $d\le1/1250$ let
$$
 R^2=\frac{8(1+d)}{3\pi d},\qquad
 f(x)=\frac{2}{\pi R^4}(R^2-|x|^2)_+ .
$$
Here $R\ge32$. Draw $X,Y$ independently with density $f$. Round $X$ to its nearest even site $A$ and $Y$ to its nearest odd site $B$. Ties have measure zero. Both Voronoi cells about their respective centers are copies of $D=\{\|\delta\|_1\le1\}$, with area 2, radius 1 and $\int_D\delta\delta^T\,d\delta=I/3$. Each color separately tiles the plane. By Cauchy on each cell,
$$
 Z=\sum_i p_i^2\le\int f^2=\frac4{3\pi R^2},\qquad (1+d)Z\le d/2. \tag{6}
$$

Here are details controlling the **squared length** without a leading rounding loss. The angular mean of $N^2$ on the Euclidean unit circle is
$$
 \frac4\pi\int_0^{\pi/4}(7\cos t+3\sin t)^2\,dt=29+82/\pi=M.
$$
The difference $X-Y$ is radial and $\mathbb E|X|^2=R^2/3$. Consequently $\mathbb E N(X-Y)^2=2MR^2/3$.

For either color and any cell center $z$ put $b_z=\int_D\delta f(z+\delta)\,d\delta$. Pair $\delta$ with $-\delta$. Since the positive part is 1-Lipschitz, for each Euclidean unit $v$,
$$
 |v\cdot b_z|
 \le \frac4{\pi R^4}\int_D |v\cdot\delta|\,|z\cdot\delta|\,d\delta
 \le\frac{4|z|}{3\pi R^4}.
$$
Use only centers within radius $R+1$. Jensen on each cell gives $\sum_z |z|\le\tfrac12\int_{|x|\le R+2}|x|\,dx=\pi(R+2)^3/3$ for that color. Hence
$$
 \sum_z |b_z|\le\frac{4(R+2)^3}{9R^4}
 \le \frac2{3R}(1+1/R)^3 .
$$
The last inequality follows from $2(34/33)^3<3$. At $A-B$ a subgradient of the convex function $N^2$ has norm at most $116|A-B|\le232(R+1)$, by the Lipschitz constant of $N$. Apply the supporting-plane inequality to $X-Y$ conditional on $A,B$. By independence the expected magnitude of the conditional mean displacement is at most the sum of the two color bounds. Thus
$$
 \mathbb E N(A-B)^2\le\frac{2MR^2}3+\frac{928}3(1+1/R)^4 .
$$
Also $\mathbb E N(A-B)\ge7\mathbb E|X-Y|-2\sqrt{58}\ge56R/15-2\sqrt{58}$ by conditioning on $X$ and integrating $|X|$. The two-step saving in the route length now gives
$$
 \mathbb E m^2\le\frac{2MR^2}3+
 \frac{928}3(1+1/R)^4-\frac{224R}{15}+8\sqrt{58}+4
 \le\frac{2MR^2}3-\frac{16M}{9\pi}=\frac{2}{cd}.
$$
The correction decreases with $R$, and the strict test at 32 is in [check_bound.py](check_bound.py). Equations (3) and (6) prove (5) on this range.

## 2. Zero flux, remaining densities

For $1/1250\le d\le1/40$ use the integer weights $w_z=(s-|z|^2)_+$ directly on both colors, with color totals $a,b$. Put
$$
 H_0=4ab,\quad Z=\sum_z w_z^2,\quad
 J=4\sum_{x\ {\rm even},\,y\ {\rm odd}} w_x w_y m(x-y)^2,
$$
where $m(r)=7u+3v-2-4\mathbf1_{\{u-v=1\}}$ for $u,v$ the larger and smaller absolute coordinates of $r$. Then $\mathcal M=J/H_0$. Formula (3) reduces the test on each interval to
$$
 4[H_0 d-Z(1+d)]> (64141584/10^9)\,Jd^2. \tag{7}
$$
The coefficient on the right exceeds $c$. The difference is concave in $d$, so checking the two endpoints suffices. The [integer table](check_output.txt) gives the 16 contiguous intervals, their squared radii $s$ and all three coefficients. Start with left endpoint 800 in millionths, set the next endpoint to $\min(25000,\lfloor5x/4\rfloor)$ for current endpoint $x$, and stop at 25000. Use the nearest integer to $1+0.85/d_{\rm mid}$, with ties to even, for $s$.

[check_bound.py](check_bound.py) uses inversion symmetry to replace differences by sums in the convolution. If the support fits $[-r,r]^2$, add $r$ to the coordinates and encode the pair in base $4r+1$. Sums have no carry. Store each polynomial coefficient in a byte block whose radix exceeds the total squared mass $(a+b)^2$. Squaring the packed integer produces the convolution without carries. Odd output parity selects the two ordered cross terms. [paircheck.py](paircheck.py) instead sums the even-odd pairs directly, with its own length formula. [offset_check.py](offset_check.py) takes the first program's table on standard input. It reconstructs the permutations from the detour words and sums shifted overlaps by displacement up to square symmetry. Its range through coordinate 64 covers every displacement in the table. All three use integer comparisons. For $d\ge1/40$, (4) gives the asserted bound directly.

## 3. Arbitrary scalar phases

For $d\ge1/400$ use (4), since $1/150>9/1372$. Otherwise put $r^2=(1+d)/(3d)$ and choose the nearest integer $n$ to $r$, so $n\ge12$. In an integer chart take uniformly weighted endpoints
$$
 A=(-a,2i),\qquad B=(c',2j+1),
$$
where $a,c'$ are independent uniform odd integers from 1 through $2n-1$ and $i,j$ are independent uniform integers from 0 through $3n-1$. All four choices are independent. There are $3n^2$ sites on each side. Assign half the mass to each side. Then $Z=1/(6n^2)$ and $4ab=1$ in the notation of (3), where the latter $a,b$ denote total weights.

The [two-bend construction](COMB.md) gives a route of length at most $7D_1-6$ for $D_1=a+c'+|2i-2j-1|$. Its link product factors through a fixed point on the same vertical line. This uses scalar links only. It works for each translate and orientation separately, even for spatially varying flux.

For $i,j$ uniform on $0,\ldots,q-1$, the absolute difference $|2i-2j-1|$ has mean $(2q^2+1)/(3q)$ and second moment $(2q^2+1)/3$, by summing the triangular law of $i-j$. Each horizontal length has mean $n$ and variance $(n^2-1)/3$. Setting $q=3n$ gives
$$
 \mathbb E D_1=4n+1/(9n),\qquad
 \mathbb E D_1^2=(56/3)n^2+1/9 .
$$
Thus the mean square route length is bounded by
$$
 \mathcal M=(2744/3)n^2-336n+42
 \le (2744/3)n^2(1-4/n^2).
$$
For the last step use $n\ge12$. Also $|r^2/n^2-1|\le 1/n+1/(4n^2)\le5/(4n)$ and $1/(1+d)=1-1/(3r^2)\ge1-2/n^2$. Consequently
$$
 \frac{1-(1-r^2/n^2)^2}{1+d}\ge1-4/n^2.
$$
Inserting these two inequalities into (3) proves (5), since
$$
 \frac{4[d-(1+d)/(6n^2)]}{(2744/3)n^2\,d^2}
 =\frac9{1372}\,\frac{1-(1-r^2/n^2)^2}{1+d}.
$$
The charts can be taken at any sufficiently large even side. No flux regularity or periodicity beyond that of the individual tori enters this kinetic estimate.
