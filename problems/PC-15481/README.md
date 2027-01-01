# PC-15481 · A conditional overlap-gap barrier under uniform bounds on Born readout influences

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015481/). **Conditional partial result.** I assume uniform bounds on the dependence of each conditional Born probability on individual prefix spins and a weighted one-clause moment bound (1). This is a restriction on the readout law. It can rule out strongly correlated entangled or postselected readouts from the class to which the proof applies. Some entangled readouts do qualify, as shown in §1. There is no conclusion for unrestricted quantum algorithms at arbitrary depth. The claim is that a qualifying algorithm cannot beat
$$
 1/2+(\mathrm{ALG}_{\xi}+\eta)/\sqrt\alpha,\qquad \xi(x)=x^p/4 ,
$$
with nonvanishing probability for fixed $\eta>0$ and sufficiently large fixed $\alpha$. The external input is the branching overlap-gap theorem, [Definitions 6.1–6.2 and Corollary 6.10](https://arxiv.org/abs/2210.03006). The threshold normalization is also stated in [Theorem 5 of the 2026 APPROX/RANDOM paper](https://doi.org/10.4230/LIPIcs.APPROX/RANDOM.2026.78). Compare [log-depth restrictions](https://arxiv.org/abs/2108.06049) and [decoded quantum interferometry](https://arxiv.org/abs/2509.14509).

The contribution here is an explicit single-clause test using directed response of the **conditional** spin probabilities, with a tape-fixing and Poisson transfer argument for a fixed number of interactions. It is sufficient only. Passing to arbitrary depth does not guarantee small influences.

## 1. Criterion

Use $m=\lfloor\alpha n\rfloor$ independent signed clauses, even $p\ge4$. The assignment law must be invariant under permutations of the list of clauses, as a function of the input. Equivalently take the law after a uniform input shuffle, included when computing probabilities. Set $b_i(I,x_{<i})$ equal to the probability that output spin $i$ is positive given that prefix, using a fixed clause-permutation-invariant extension to null prefixes. This is well defined from Born probabilities even when calculating them would be infeasible. Choose the spin order once.

Assume a nonnegative strictly lower triangular array $T$ bounds the change of $b_i$ when just prefix spin $j<i$ changes, by $T_{ij}$, uniformly in the input. Define
$$
 w=(I_n-T^t)^{-1}{\bf1},\qquad W=\max_i w_i .
$$
Replace a uniformly chosen clause in $I$ by an independent copy, obtaining $I'$. Draw $X$ from the original output law. Define
$$
 A=\sum_i w_i |b_i(I,X_{<i})-b_i(I',X_{<i})| .
$$
The test is
$$
 \mathbb E A^2+W^2\,\mathbb E A=o(n). \tag{1}
$$
For example bounded column sums strictly below one and a direct absolute response summed over spins of $o(\sqrt n)$ in root mean square suffice. The inverse also permits column sums above one at some steps. A fully connected prefix dependence bounded by $T_{ij}=c/n$ for fixed $c$ has $W\le e^c$, even for $c>1$. Thus the criterion can tolerate dense weak feedback and long computation.

### Relation to quantum stability

[Anschuetz, Gamarnik and Lu, arXiv:2509.14509v2](https://arxiv.org/pdf/2509.14509v2#page=3) introduce a stability condition on the prepared states and a corresponding overlap-gap obstruction (informal Definition I.3 and Theorem I.4 in the introduction). Their [Poisson formulation](https://arxiv.org/pdf/2509.14509v2#page=52) controls a quantum Wasserstein distance between states on pairs of instances, allowing specified slack and failure probability. Proposition I.5 gives an overlap concentration consequence under its stated parameters.

Condition (1) instead tests the computational-basis probabilities for one random clause replacement. It requires a uniform prefix influence bound and an averaged, weighted response. The proof uses a particular sequential coupling of those probabilities. For instance, multiplying the final state by any input-dependent diagonal unitary leaves all readout probabilities unchanged. With the same extension on null prefixes, $T,w,A$ and the outcome of (1) are unchanged too. The test gives no control of the phases altered in this operation. I claim neither an implication between the criteria nor a larger class of algorithms.

### A constructed non-product quantum readout satisfying (1)

For $n\ge2$ let $s_i(I)$ be the sum of the signs of clauses containing site $i$, counting clauses with multiplicity. Put $d_i(I)=\operatorname{sgn}(s_i(I))/8$, with $\operatorname{sgn}(0)=0$. Use the conditional probabilities
$$
 b_1=\tfrac12+d_1,\qquad
 b_i(I,x_{<i})=\tfrac12+d_i(I)+x_{i-1}/8\quad(i>1),
 \qquad x_j\in\{-1,+1\}.
$$
Start from all zero qubits. Rotate the first to positive real amplitudes $\sqrt{1-b_1},\sqrt{b_1}$, with bit one denoting spin $+1$. For $i>1$ use the corresponding real rotation of qubit $i$ controlled by the preceding qubit in the computational basis, with the two angles $2\arcsin\sqrt{b_i}$ selected by its bit. There are no intermediate measurements. Induction gives final amplitudes equal to square roots of the chain probabilities. All histories have positive probability since $1/4\le b_i\le3/4$. Flipping the preceding spin changes the next probability by $1/4$, so the measured law is non-product and the prepared pure state is entangled.

The array with $T_{i,i-1}=1/4$ and all other entries zero gives $W\le4/3$ by a geometric series. A clause replacement affects at most $2p$ of the $d_i$, by at most $1/4$ each. At the same prefix the neighbor term cancels. Thus $A\le2p/3$ pointwise and (1) holds for fixed $p$. This synthetic controlled-rotation chain illustrates feasibility of the readout condition. I have not verified (1) for DQI or QAOA, and I make no claim about the score of the example.

## 2. Why the second moment controls common-tape disagreements

Realize both assignments with identical independent uniform thresholds, one per spin, using the respective conditional probabilities. Write $D_i$ for the mismatch indicator, $D=\sum D_i$, and $a_i$ for the unweighted absolute difference appearing in $A$. Given both inputs and all thresholds strictly before $i$, the mismatch probability obeys
$$
 P_i\le a_i+\sum_{j<i}T_{ij}D_j .
$$
Since $w_j=1+\sum_i w_i T_{ij}$, summing gives $D\le A+M$ for the martingale sum $M=\sum_i w_i(D_i-P_i)$. It follows that $\mathbb E D\le\mathbb E A$ and
$$
 \mathbb E D^2\le 2\mathbb E A^2+2\sum_i w_i^2\mathbb E[P_i(1-P_i)]
 \le 2\mathbb E A^2+2W^2\mathbb E A .
$$
Here $\sum_i\mathbb E P_i=\mathbb E D$. We obtain $\mathbb E D^2=o(n)$ for a one-clause replacement. This is a property of a simultaneous realization of all inputs, stronger than optimizing a transport distance separately for each pair.

## 3. From a fixed count to overlap concentration

### Lemma. Exact add-one transfer

Write $\nu$ for the source clause law, $\lambda=\alpha n$, and $\Pi$ for the vector of independent Poisson counts with means $\lambda\nu(c)$. Thus $N=|\Pi|\sim\mathrm{Pois}(\lambda)$. Let $\mu$ be the target law of one signed clause. If necessary, transform each source occurrence independently to $\mu$ by taking the product of literal signs and redrawing a tuple with repeated indices conditional on distinctness. This works because the original tuple given validity is uniform on distinct tuples. Drop ordering of sites if appropriate. Use the identity transformation when the conventions agree.

A tape $u$ consists of independent continuous uniform priorities and independent transformation marks for each possible occurrence $(c,j)$ of source type $c$ and multiplicity index $j\ge1$, an independent iid list of fillers of law $\mu$, and independent spin thresholds $v$. Given count $k_c$ use the first $k_c$ marks of that type. Retain the $\min(N,m)$ lowest priorities, transform the retained clauses, and append the first $(m-N)_+$ fillers. Call the resulting multiset $L_u(\Pi)$. Write $F_v$ for the deterministic threshold recursion of §2. It is a function of the multiset because the conditional tables, including the extensions, have this invariance. Set $f_u=F_v\circ L_u$ and define for **fixed** $u$
$$
 J(u)=\mathbb E_{\Pi,C}\,d_H(f_u(\Pi),f_u(\Pi+\delta_C))^2,
 \qquad C\sim\nu\ \text{independent of }\Pi .
$$
For $m\ge1$ let $R_m=\mathbb E_{I,K,Y,v}d_H(F_v(I),F_v(I^{K\gets Y}))^2$, with $I\sim\mu^{\otimes m}$, $K$ uniform on the $m$ positions, $Y\sim\mu$, and $v$ mutually independent. Then, averaging over tapes, $L_u(\Pi)$ given $N$ has the iid target multiset law and
$$
 \mathbb E_u J(u)
 = \mathbb E_N\!\left[\min\!\left(1,\frac{m}{N+1}\right)\right]R_m
 \le R_m\le 2\mathbb E A^2+2W^2\mathbb E A=o(n). \tag{2}
$$

**Proof.** Condition on $N=k$ and temporarily label the original clauses $1,\ldots,k$ as iid draws of law $\nu$. For a given labeled sequence assign the $j$-th appearance of type $c$ its tape marks $(c,j)$. The added clause uses the next unused index of its type, even if that type already occurs. Conditional on **all** types, the assigned marks are iid with a law independent of those types. Therefore the priority permutation of the $k+1$ labels is uniform and independent of all transformed values, which are iid of law $\mu$. This labeling describes the joint law of both fixed-tape evaluations averaged over the same tape, since it leaves every old occurrence and its marks in place.

If $k<m$, the new clause replaces the last used filler. If $k\ge m$, the new rank is at most $m$ with probability $m/(k+1)$. Otherwise nothing changes. On admission it replaces the old rank-$m$ clause, the highest priority value among those previously retained. Conditional even on the entire priority permutation, this old rank picks a specified label independently of its value. Its transformed value therefore has law $\mu$ independently of the other retained values and of the new transformed clause. Equivalently, conditional on admission and before revealing the ordering among old labels, the displaced label is uniform among the old retained labels by permutation symmetry.

In either replacement case arrange the old retained values and fillers with the displaced one in slot $m$, and put the fresh value in slot $m$ of the new list. Conditional on the priority permutation these are $m$ iid old values and an independent replacement. Apply an independent uniform permutation to **both** lists. The image of slot $m$ is uniform and independent of the permuted iid old list, the fresh value and $v$. Neither threshold output changes under this permutation. Thus the conditional mean squared distance is exactly $R_m$, also when values coincide. This proves (2) by averaging, using §2 for the last bound. $\square$

### Score transfer and overlap concentration

The difference between satisfied-clause counts for the original Poisson instance and the retained list is bounded simultaneously for every assignment by $|N-m|$ plus the number of source clauses with repeated indices if these need correction. The latter has expectation at most $\lambda\binom p2/n=O(1)$. Dividing by $\alpha n$ makes the error $o_{\mathbb P}(1)$, and replacing $m$ by $\alpha n$ in the fixed-count normalization adds at most $1/(\alpha n)$.

For two $t$-correlated instances, split their randomness into three independent Poisson processes with intensities $\alpha n t$ shared and $\alpha n(1-t)$ private on each side, with the same normalized clause law. Let $Q$ be the normalized assignment dot product. A shared addition changes $Q$ by at most $2(D_1+D_2)/n$ and a private one by at most $2D_i/n$. Product Poisson Poincaré therefore gives
$$
 \operatorname{Var}(Q\mid u)\le
 (16t+8(1-t))\,\alpha J(u)/n .
$$
Here the scalar Poisson inequality follows by applying Efron–Stein to a binomial approximation with success probability $\lambda/N$ and taking $N\to\infty$ for bounded functions. Tensorize over clause types. Each marginal in the difference term is the original Poisson law. Hence the bound is uniform in $t$ even for the same fixed tape.

Suppose success at slack $\eta$ has probability at least $\epsilon>0$ on a subsequence. After score transfer the tape-averaged Poisson success probability at slack $\eta/2$ is at least $\epsilon-o(1)$. Put $h_n=\sqrt{\mathbb E_u J(u)/n}+1/n$. Markov bounds the tape mass with $J(u)>nh_n$ by $o(1)$. Deleting these tapes costs at most that much success probability. Choose a remaining deterministic tape with success at least $\epsilon/2$ on the subsequence, and any remaining tape elsewhere. The resulting deterministic maps have $J(u)/n\to0$, so Chebyshev gives overlap concentration uniformly in $t$. This contradicts Corollary 6.10 at slack $\eta/2$ for sufficiently large fixed $\alpha$ and the even parity predicate with Fourier weight $1/4$ at degree $p$. The tape method is only an existence argument for deterministic maps in that theorem. It does not simulate a quantum algorithm efficiently.

## 4. Limitations and test

For example, take a biased GHZ state supported on the two constant assignments with probability $b_1=1/2+\prod_{c\in I}\mathrm{sign}(c)/8$ of the positive string. For every $i>1$, the all-positive and all-negative prefixes force opposite next spins. Telescoping across prefix flips gives $\sum_{j<i}T_{ij}\ge1$ for every extension. Consequently $w_1\ge n$ by summing the weight recursion over columns. A replacement changes $b_1$ by $1/4$ with probability $1/2$ for independent fair signs. Thus $\mathbb E A^2\ge n^2/32$. Postselection can produce the same excluded law by retaining only constant strings from independent spins with the first bias $b_1$ and all other spins fair. Entanglement or postselection alone does not decide (1). I have no upper bound for all polynomial circuits.

The [check](check.py) exhausts the shared-threshold coupling on a small dense-feedback example and verifies the martingale inequality. See the [output](check_output.txt) and [record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
