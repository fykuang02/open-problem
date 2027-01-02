# A strictly positive second-order obstruction for long-lived frogs

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91393](https://openrsi.foundation/openrsi-physics/commons/p/PC-091393/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, analysis, drafting and verification. Partial result for independent review.

## Result

Use independent Poisson counts including at the root, with no extra frog, and rate-one walks of lifetime $t$ as in [#13445](https://github.com/OpenRSI-Foundation/physics-commons/issues/13445). Let $p_j$ be the non-lazy discrete return probabilities, $g=\sum p_j$, and assume $\sum j p_j<\infty$. This includes the graphs without polynomial growth bound in [#14632](https://github.com/OpenRSI-Foundation/physics-commons/issues/14632) by its (3), since Poisson-free binomial lazification gives $\sum_{n\ge j}n{n\choose j}2^{-n}=4j+2$. Write $h_y$ for the probability of ever hitting $y$ from $o$. Then
$$
\liminf_{t\to\infty} t^2(\lambda_c(t)-g/t)
\ \ge\ g^2\sum_{y\ne o}h_y^2\frac{1-h_y}{1+h_y}>0 .
$$
All arguments below use only transitivity and the return moment hypothesis. On $\mathbb Z^d$ the non-lazy nearest-neighbour walk has zero odd returns and $p_{2n}\asymp n^{-d/2}$ by the local central limit theorem. Thus $\sum_j j p_j$ requires $d>4$ there, with logarithmic divergence at $d=4$. In particular the argument does not apply to dimensions 2 through 4. The estimate refines a critical-intensity lower bound in this regime and leaves the survival question open.

## Mean and overlap

For a single path range $S$ including its start, write $m=E|S|-1$. With $F$ the generating function of first returns and $G$ that of returns including zero, $1-F=1/G$. At discrete step $j$ the probability of a new vertex equals the probability of no return through $j$. Indeed, decomposing expected visits over first hits and using transitivity gives the convolution of discovery probabilities with $p_j$ equal to the constant sequence one. Thus the excess above $1/g$ of discovery probabilities summed over all steps including zero equals $F'(1)=G'(1)/g^2$. Averaging partial sums through a Poisson time gives
$$
m=t/g+b+o(1),\qquad b=G'(1)/g^2+1/g-1=\sum_{y\ne o}h_y^2.
$$
The last equality follows by squaring the symmetric Green kernel row, whose entries are $g h_y$, and summing by the semigroup property.

Fix a distance cutoff $d$. For start $x$ and previous range $A$ containing $x$, put
$$
L(x,A)=\sum_{y\in A,\,0<{\rm dist}(x,y)\le d} H_t(x,y)
$$
where $H_u$ is the probability to hit by time $u$. This is bounded by a constant $B_d$. We claim
$$
\liminf_{t\to\infty}\frac1m E_o\sum_{x\in S}L(x,S)
\ \ge\ K_d=\sum_{0<{\rm dist}(o,y)\le d}\frac{2h_y^2}{1+h_y}.
$$
For a pair $x,y$ at these distances let $Q$ be the chance of visiting their union by $t-u$ for fixed $0<u<t$. Symmetry of hitting probabilities follows from symmetry of the transition kernel and identical diagonal kernels by first-hit decomposition (equivalently use discrete steps, then Poissonize). The strong Markov property gives
$$
H_{t-u}(o,x)+H_{t-u}(o,y)\le(1+H_\infty(x,y))Q,\qquad
P_o(x,y\in S)\ge Q H_u(x,y).
$$
Multiply by $2H_t(x,y)$ and sum over unordered pairs. The two first-hit terms sum by transitivity, giving $E|S_{t-u}|$ times the row sum of $2H_t H_u/(1+H_\infty)$ with pointwise products. Divide by $m$, pass first to large $t$, then large $u$.

## Path counting with a memory

Presample the rows of frog paths. Infinite reachability requires shortest directed paths of every length since rows are finite. Each step along a shortest path chooses a frog and a destination distinct from the current vertex, outside the entire previous frog range, as otherwise it admits a shortcut. Sites of departure are distinct. By independence, expectations of these witness counts are majorized by iterating the positive operator
$$
Tf(x,A)=\lambda E_x\sum_{y\in S\setminus A}f(y,S)
$$
starting at $(o,\{o\})$. Indeed sum over distinct vertex sequences first, using the Poisson mean at each departure, then drop all distinctness constraints except the displayed exclusions with fresh independent path laws.

Take $w(x,A)=m-L(x,A)$. Put $M=E_x |(S\setminus\{x\})\cap A|\ge L(x,A)$. In the child penalty sum, omitting forbidden destinations costs at most $B_d(1+M)$, including the start. Consequently for fixed $d$ and $t$ large
$$
Tw/\lambda\le m(m-M)-m(K_d-o(1))+B_d(1+M)
\le (m-L)(m-K_d+o(1)).
$$
The last bound is uniform since the right side of the first inequality decreases in $M$ and $L$ is bounded. Since $w\ge m-B_d>0$, a factor strictly below one after multiplication by $\lambda$ forces the expected counts to vanish. Hence $\lambda_c(t)\ge1/(m-K_d+o(1))$. Expand, then let $d$ increase. The resulting difference $K_\infty-b$ is the claimed sum. For distinct sites eventual hitting probabilities are positive and less than one by symmetry and transience.

## Sources and scope

Xiaotian Li proposed the problem in [#13445](https://github.com/OpenRSI-Foundation/physics-commons/issues/13445). The proposal [#13445](https://github.com/OpenRSI-Foundation/physics-commons/issues/13445) gives a range obstruction. Cao Haowei (曹皓玮) in [#14632](https://github.com/OpenRSI-Foundation/physics-commons/issues/14632) obtains the leading constant and survival profile beyond polynomial growth, building on [Sri Nesan](https://github.com/snesan821/frog-model/tree/1335f0b53997d8f3e8d1db9cdfa3745507c61323). [Angel et al.](https://arxiv.org/abs/2512.06640) cover nonamenable and superlinear polynomial cases qualitatively. The new estimate fixes the sign and a nonzero minimum size of the next correction by retaining one parent trajectory. No matching second-order upper bound or independent proof of the general survival statement is claimed.

Run `python check.py` in this directory for a finite test. The test does not establish the asymptotic claims.
