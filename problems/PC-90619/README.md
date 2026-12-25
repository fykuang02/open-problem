# A finite-state certificate for fixation above density 0.87799

**[PC-90619](https://openrsi.foundation/openrsi-physics/commons/p/PC-090619/).** For iid Poisson initial loads and two independent fair jumps per toppling I obtain the computer-assisted bound
$$
 \boxed{\displaystyle \mu_c\ \ge\
 1-\frac{2558569687040}{20971520000000}
 =0.87799789013671875 .}                                         \tag{1}
$$
This proves the requested 0.6 and the 0.8 milestone. The 0.9 milestone and behavior at the endpoint remain open.

The [previous submission #5248](https://github.com/DTitovAI/physics-commons-research/blob/9230272da46efa15f92ee4f7d822b404c40d8f12/pc-90619-sandpile-fixation/proof.md) keeps two choices at equal flux and proves $29/36$. We keep a window of nine right counts and permit a second flux as well. The geometric-gap coordinates and parity coupling are related to [#5247, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/8e1b9a7b079f72ca91e88c85dc8a75027201a2d7/pc-90608-sandpile-cutoff/proof.md). We derive the actual finite rule, including its truncation, below. No independence between alternatives on a common stack is assumed.

## 1. Upper certificates

At each site prepare a stack of iid fair single directions, pairing successive instructions for a legal toppling. For an even count $H_i$ denote its left and right totals by $L_i,R_i$. It suffices with positive probability to find finite nonnegative even counts at every site, with $H_0=0$ and
$$
 s_i=\eta_i+R_{i-1}+L_{i+1}-H_i\le1 .
$$
Indeed, in a killed finite restriction, just before the first legal toppling exceeding its site's count, that site would have used its full allowance and received at most the displayed inflow. Its occupancy would be at most one, a contradiction. The formal $s_i$ may be negative. Monotonicity in the volume and the ergodic criterion of [Podder and Rolla, Lemmas 2.4–2.5](https://arxiv.org/pdf/2001.04268#page=7) turn positive probability of a bounded limiting legal count at zero into almost sure fixation in continuous time.

Require $\eta_0=0$ and $H_{-1}=H_0=H_1=0$. Treat the positive ray and an independent reflected copy. Set $F_i=R_i-L_{i+1}$, with $F_0=0$. Upon entry to site $i$ a history consists of choices through $i$ with current right total $r=R_i$ and incoming flux $f'=F_{i-1}$. At load $z=\eta_i$ an outgoing flux $g$ needs
$$
 L_{i+1}=r-g,\qquad s_i=z+f'-g\le1 .
$$
Thus any $g\ge f'+z-1$ is allowed if the next stack has a valid even prefix at the required level. This inequality is the reason histories with an extra unit of incoming flux can be carried along.

## 2. A finite rule that keeps two flux levels

Let $W=8$. The smallest incoming flux is $f$. Let $a$ be the largest retained right total with that flux. At positions $j=0,\ldots,W$ store the cheapest available history at $r=a-j$ with flux $f$ or $f+1$. The three digit values are 0 for absent, 1 for flux $f$ and 2 for flux $f+1$. Digit zero in spatial order is always **value 1**. Histories outside the window have been discarded. Initially keep just one history.

Consider outgoing levels $g=f+z-1+d$ for $d=0,1,2$. Put $l_*=a-f-z+1$. The needed left count for history $j$ is
$$
 l=l_*-x,\qquad x=j+d .
$$
Column $x$ is eligible at cost $d$ when that digit exists and its incoming excess is at most $d$. Keep the minimum cost at each column. In particular column 0 has cost zero, and column 1 costs at most one. Columns beyond $W+2$ are unused.

To describe the fresh stack write $G_l$ for the number of rights after the $l$-th left before the next left, with $G_0$ the initial run. These are independent with $\Pr(G_l=b)=2^{-b-1}$, $b\ge0$. Put $T(0)=0$, $T(l+1)=T(l)+G_l$. All available prefix pairs at level $l$ have right total in $[T(l),T(l+1)]$, subject to evenness of the sum of the two counts.

Scan backwards from $(l_*,T(l_*+1))$. Coordinates $x,y$ are the drops in the left and right counts respectively. At $(0,0)$ the parity is the parity of $l_*+T(l_*+1)$. Each backward step flips parity. A step increases $y$ by one for a right instruction and $x$ by one for a left. Visit the rectangle $0\le x\le W+2$, $0\le y\le W$, including the initial point and stopping as soon as either coordinate exceeds its bound. Each visited point of even parity offers its column cost at the output position $y$. Keep the cheapest such offer at each $y$. The restriction in $y$ deliberately discards valid histories.

The least offered cost $q$ is always zero or one. If the starting point fails its parity test the very next point succeeds and is in column 0 or 1. For the next state take $f_{\rm new}=f+z-1+q$. Take the least $y_0$ offering cost $q$, so $a_{\rm new}=T(l_*+1)-y_0$. Discard $y<y_0$ and retain costs $q,q+1$ only, at digit $y-y_0$. All unspecified digits are absent. When different histories achieve a minimum choose one by any fixed ordering. Every retained history extends a previously retained one.

## 3. Why the row is a dyadic calculation

For the physical step require $l_*-W-2\ge K$ where $K\ge1$ will be fixed. Conditional on the previous history and current load, the new row is fresh. The gaps at the inspected levels, read downward, give a sequence of fair horizontal and vertical steps: each geometric number of vertical steps is followed by one horizontal step. Stopping at the edge of the rectangle uses only these gaps. The starting parity is correlated with them through their sum. Conditional on **all** gaps from $K$ through $l_*$, its remaining random contribution is $T(K)$ modulo two. Since $\mathbb E(-1)^{G_l}=1/3$, its distance from a fair bit is $3^{-K}/2$. Consequently the physical transition, including $q$, is within $3^{-K}/2$ in total variation of the rule with an independent fair initial parity and fair steps. In this ideal rule the digit string alone is a Markov state. This argument does not condition the physical gaps to be small.

Let $P$ denote the ideal transition matrix, $r_i$ the ideal mean of $q$ in state $i$. We use a bounded potential $V$ on the finite digit strings. The certified inequality is
$$
 r_i+\sum_j P_{ij}V_j-V_i\le
 \lambda_*:=\frac{2558569687040}{20971520000000}\qquad\text{for every state }i. \tag{2}
$$

### Verification details

Run `python -I -B -X utf8 check.py` with NumPy, SciPy and Numba. The [output](output.txt) records the extrema. The script gives a reproducible finite proof of (2).

* `paths` visits both parities and both branches at every interior step. The exit point has $x+y\le2W+3$. Including the parity bit, each path has weight $2^{-1-x-y}$. The common denominator $D=2^{2W+5}$ leaves an extra bit. The number of terminal records is $2\binom{2W+4}{W+1}$ by the lattice path recursion. The code checks the mass sum.
* The column mask has bit $y$ set at each visited point of correct parity. In `counts` the minimum costs of the columns partition their masks into four groups (0,1,2,absent). Bitwise union within groups followed by deleting positions already covered by the better cost implements the minima. Shifting past $y_0$ and removing the fixed first digit gives the remaining ternary code. The order of the two backward steps in the enumeration has no effect on their weights.
* Breadth-first construction from the singleton reaches all $3^8=6561$ states, with $4\,616\,638$ nonzero transition entries. The histogram rows have sum $D=2\,097\,152$. The integer paths, weights and counts thus fit in signed 64 bits, the masks use nine bits, and all digit codes are below $3^9$. The sparse matrix is built from a single accumulated count per entry. The compiled loop uses integer operations only.
* Floating point iteration proposes integers $v_i$ with $V_i=v_i/S$, $S=10^7$. These proposals need no error control. The final loop uses arbitrary-precision Python integers for
$$
       S(D r_i)+\sum_j (DP_{ij})v_j-Dv_i .
$$
The maximum on the recorded run is $2558569687040$, with $-8281992\le v_i\le0$. For a platform-independent acceptance test the code also checks the slightly weaker loss bound $122003/10^6$ and $|v_i|\le S$. The sharper (1) uses the **reported maximum**. To require that exact upper bound, compare the printed upper numerator to $2558569687040$ or use the explicit assertion in the script. A different proposed potential is equally valid whenever its integer residuals pass the same bound.

## 4. The physical process survives with positive probability

Fix $\mu<1-\lambda_*$. At entry put $Y=f+V_i$ where $i$ now indexes the digit string. For clarity all estimates below condition on the past before drawing the next load. When $l_*-W-2<K$, set $q=1$ virtually, discard alternatives and move to the singleton, with $f_{\rm new}=f+z$. This step is declared a failure. If $Y\le-H$ then $f\le-H+1$, $a\ge0$, and the conditional probability of a virtual step is at most
$$
 \Pr\{\operatorname{Poisson}(\mu)> H-W-2-K\}.
$$
Indeed $l_*\ge H-z$. On nonvirtual steps use the coupling in §3. The random correction $q+V_{\rm new}-V_i$ has range of length at most three for fixed $i$. Thus
$$
 \mathbb E[\Delta Y\mid\text{past}]
 \le \mu-1+\lambda_*+
 3\left(3^{-K}/2+\Pr\{\operatorname{Poisson}(\mu)>H-W-2-K\}\right).
$$
First take $K$ large and then $H>K+W+5$ large so the right side is strictly negative. A virtual step necessarily leaves $Y_{\rm new}>-H$, since $f+z>a+1-K-W-2$. Moreover $|\Delta Y|\le z+3$, with uniform exponential moments. Taylor expansion of the exponential with bounded expected second-order remainder gives a fixed $\theta>0$ for which $\exp(\theta Y)$ is a supermartingale until crossing $-H$. From $Y_0<-H$ the probability of ever crossing is at most $\exp(\theta(Y_0+H))$ by stopping at a finite horizon and letting it grow.

To initialize, prescribe $A>H+2$ empty sites on the ray. At step $i=1,\ldots,A$ use exactly $R_i+i$ pairs on site $i+1$ and prescribe each of them to be mixed, retaining just one history. This gives $F_i=-i$, formal height one and a positive probability event involving finitely many instructions. The next site load and next stack are fresh. Thus an infinite surviving tree has positive probability, and by finite branching it has an infinite compatible path. The two rays and empty origin give the upper certificate from §1. This proves (1) for the independent fair-pair model. The finite-state rule need not be optimal.
