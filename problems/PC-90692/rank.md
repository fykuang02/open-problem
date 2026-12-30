# Completeness of the even translation constraints on the radius-two ball

Let $V_z(A)$ be the function of the 18 shell spins obtained by inserting $\sigma_A$ in the core average $L$, then averaging the result over the 48 signed coordinate permutations. Here $z=e^{2K}>0$. Consider all even masks $A,A'$ in the 25-site ball $B$ related by a translation and a signed permutation. Let $\mathcal R_z$ be the linear span, over the reals, of $V_z(A)-V_z(A')$.

**Proposition.** For all $z>0$, $\dim\mathcal R_z\le91$. Equality holds except possibly at finitely many $z$, and in particular holds at $z=1703502150000/2^{40}$. At the latter value, the 91 nonzero entries in [candidate-193.json](candidate-193.json) select a basis. Consequently additional even congruences on this same ball cannot enlarge the space available to a linear optimization with unrestricted real coefficients. This result concerns equality constraints on this one ball only.

## Counting the formal differences

Two congruent masks can be rotated independently to differ only by translation. A common rotation puts the displacement in the form $\delta=(i,j,k)$ with $i\ge j\ge k\ge0$, $1\le i+j+k\le4$. The original mask then lies inside $B\cap(B-\delta)$. The intersections, in increasing lexicographic order of displacement, have sizes
$$
 12,12,6,7,4,4,3,2,2,1 .
$$
For each displacement enumerate every nonempty even subset and its translate, reduce the endpoints separately to minimal masks under the group, and join the two in a disjoint set union. Use a star of differences, from the smallest mask in each component to every other mask of that component. [congruences.py](congruences.py) returns 435 such formal differences. Their counts at degrees $2,4,6,8,10$ are respectively $10,92,201,115,17$. The empty mask and larger even masks contribute no differences.

## Relations from the local conditional law

For the shifted pair $(A,A+\delta)$, take $i\in A$ with both $i,i+\delta$ in the core $C$. All six neighbours of $i$ lie in $B\cap(B-\delta)$. At fixed values of all other spins, the mean of $\sigma_i$ is $\tanh(K\sum_{j\sim i}\sigma_j)$. Its spin expansion uses coefficients $f_1,f_3,f_5$ given, for $k=1,3,5$, by
$$
 f_k=2^{-6}\sum_{s\subseteq\{1,\ldots,6\}}
 (-1)^{|s\cap\{1,\ldots,k\}|}\,
 \frac{z^{6-|s|}-z^{|s|}}{z^{6-|s|}+z^{|s|}}.
$$
Thus writing $\Delta(A)=V_z(A)-V_z(A+\delta)$, one has
$$
 \Delta(A)=\sum_{\substack{T\subset N(i)\\|T|\ {\rm odd}}}
 f_{|T|}\ \Delta\big((A\setminus\{i\})\triangle T\big).
$$
This identity holds first with the shell fixed, then after rotation averaging. Every term on the right is still an even difference within the enumeration above. Express all differences in the 435 formal coordinates.

## Two finite-rank checks

Use the prime 65537, checked by trial division. At the stated rational $z$ all denominators in the three $f_k$ are units modulo this prime. Their residues are $5359,49633,44874$. In [rank.py](rank.py) row elimination over this field finds 344 independent such relations. Any corresponding nonzero minor in the field certifies a nonzero minor over the rationals. Therefore $\dim\mathcal R_z\le435-344=91$ at the tested value.

For the reverse bound, evaluate the 91 selected differences at the shell words $(98761n)\bmod 2^{18}$, $0\le n<256$. Multiply by the common factor $48\cdot128(PU)^{18}$ before reduction. For each central spin value sum independently over each of the six arm spins using the same two integer powers as in [proof.md](proof.md). Sum all 48 rotated masks with the corresponding shell characters. Field elimination finds rank 91, which is sufficient for linear independence of the functions over the rationals and the reals. Integer operations in the field use Python integers or signed 64-bit arrays. Products in the arm recurrence are below $2p^2$, the 96 signed evaluations have total absolute value below $192p$, and each modular elimination factor is below $p=65537$.

Finally the first nonzero minor is a rational function in $z$, hence nonzero except for a finite set. Thus the dimension bound holds generically. Each entry of the restored table becomes polynomial after multiplication by $48\cdot128 z^{18}$. Every minor of size 92 vanishes identically because it vanishes generically. This proves the upper bound even at exceptional positive values. The second nonzero minor similarly implies generic equality. Use python -I -B rank.py to reproduce both computations.
