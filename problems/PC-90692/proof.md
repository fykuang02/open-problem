# A signed source bound on the entire punctured shell

**Working result for PC-90692, block N8.** With the upstream inputs specified below, the critical coupling of the zero-field nearest-neighbour Ising ferromagnet on the simple cubic lattice, spins $\pm1$, with each unordered edge counted once, obeys

$$
 \beta_c>0.218910093640572576145 .
$$

The improvement over the proposed floor $0.2189100927886391$ of [He #13270](https://github.com/OpenRSI-Foundation/physics-commons/issues/13270) is $0.000000000851933476145$. It is small. The interest here is in a reusable way of treating the signed source, with no extra layer of tensor elimination. We do not alter the upper endpoint. The proof of the new step uses earlier computer-assisted inputs. A stronger integration and four-spin derivative bound appears in [endpoint.md](endpoint.md).

## 1. Inputs and finite-source inequality

Use [Hübner #398130](https://github.com/lefttosolve2/open-math-agents/pull/398130) as [pinned in He](https://github.com/Greyyy-HJC/ising-3d/tree/4e36f0ba0bacf6c1c0287b9d94e56119049c572d/N8/huebner21-7). Take
$$
 P=1703502150000,\quad U=2^{40},\quad a=\tfrac12\log(P/U),
 \qquad M=11039829634 .
$$
Let $C,S$ be the sets of vertices of one-norm at most one and exactly two respectively, of sizes seven and eighteen. Write $B=C\cup S$. Index $B$ starting at zero by one-norm, then lexicographically. Write $\sigma_A$ for the spin product indicated by the mask $A$. At $a$ let $g=\langle \sigma_0\sigma_{e_1}\rangle$ and $\chi=\sum_x\langle\sigma_0\sigma_x\rangle$. The finite field and susceptibility input from §§1–2 of the pinned witness is
$$
 M\chi\le\left\langle -F\sum_{i\in C}\sigma_i+D'/Z\right\rangle .
 \tag{1}
$$
Here $F$ is the signed odd witness with the 115 full-spin congruences minus the full-lattice terms from the 540 reflection rows. The term $D'$ is the uniform-core field derivative of the 228 stripped tests as in the witness. In particular the core fields must be included in this derivative. The [integer replay](https://github.com/Greyyy-HJC/ising-3d/tree/4e36f0ba0bacf6c1c0287b9d94e56119049c572d/N8/dyadic) of the signed comparison graphs is due to He. For the independent numerical audit see [AUDIT.md](AUDIT.md). Let $\nu$ be the punctured free law, deleting $C$ and its incident bonds. Put
$$
 L(Y)(s)=2^{-7}\sum_{\sigma_C}Y\,\exp(a H_C),\qquad Z=L(1),
$$
where $H_C$ is the sum of the 36 removed bond products and $s$ is the shell word. Restoration gives $\nu(L(Y))=\nu(Z)\langle Y\rangle$, using the uniqueness conclusion of the odd certificate. Both moments and $\chi$ in (1) are those of the restored system.

The second input is the two tables of [He, layer computation](https://github.com/Greyyy-HJC/ising-3d/blob/4e36f0ba0bacf6c1c0287b9d94e56119049c572d/N8/shell/layers-five.md) for the free shell system on one-norm layers 2 to 5, and the same system with the layer-6 sites fixed to plus. We use the directed integer enclosures for the shell weights in these two systems. The independent integer contraction in [recompute.py](recompute.py) reproduced both tables byte for byte. By the second Griffiths inequality the expectation of any shell monomial lies between the two expectations. Add exterior edges for the lower bound. Add fields on layer 6 tending to infinity, then use separation, for the upper bound. Work in finite free boxes first.

## 2. Direct signed comparison

Set $b=18514547$, $h=2865200$. Collect the 91 signed congruence terms from the upstream EVEN array with nonzero second mask into $Y_0=\sum w(\sigma_A-\sigma_{A'})$. Discard all 281 positive shell terms in that array. The [new witness](candidate-193.json) gives another 91 signed integer contributions $Y_1=\sum d(\sigma_A-\sigma_{A'})$. Each pair of full masks is congruent by a translation and a signed permutation. Thus $\langle Y_0+M Y_1\rangle=0$. The claim is
$$
 \chi\le h+bg. \tag{2}
$$
Indeed let $\mathcal S$ be averaging over the 48 signed permutations around the origin and define
$$
 X=\frac{1}{M}\mathcal S\left\{
 L\left(-F\sum_{i\in C}\sigma_i+Y_0+M Y_1
                  -M h-M b\sigma_0\sigma_{e_1}\right)+D'\right\}.
$$
Then (1) gives $\nu(Z)(\chi-h-bg)\le\nu(X)$. It suffices to prove $\nu(X)<0$. This uses the actual signed conditional numerator of (1). There is no comparison first against a maximum over independently varied exterior fields. The new congruence multipliers and $b$ were selected by a finite linear optimization on the moment constraints, so as to exploit cancellations before bounding the expectation. No optimizer output is trusted.

### Evaluating the function

In [verify.py](verify.py), restore $F$ as $-M\sigma_0+\sum w(\sigma_{A'}-\sigma_A)$ minus the signed reflection expansions. Only types $2,3,4$ act on the full lattice. Expand each inserted sign factor by toggling its moving pair and multiplying by the specified sign. Multiply $-F$ by the seven core spins in succession as a sum of terms, toggling one bit per term. After adding the congruences and subtracting the two affine terms, sum over the 48 rotations and reflections. Group by core mask. For each shell word evaluate the shell characters of these polynomials exactly. Coefficients are split by Euclidean division at $2^{32}$. For each batch the sum of absolute values in each limb is checked below $2^{63}$ before any signed fixed-width matrix product. Characters are $\pm1$. Larger operations use arbitrary-length integers.

For each central spin and each arm, with $p$ positive neighbours among the centre and the five adjacent shell sites, its weight summed over the two signs is
$$
 P^p U^{6-p}+(-1)^j P^{6-p} U^p,
$$
where $j$ records the arm insertion. The product over the arms with the central insertion and the sum over central spin values must be divided by $128(PU)^{18}$. This treats all 36 bonds exactly.

For $D'$ the verifier separately computes the field derivative on the 131,072 shell words with last bit zero. Global reversal gives the remaining values since $D'$ is even. For each stripped row, the signs prescribe each crossing core spin as a signed copy of a shell spin. Its insertion has the same sign. Keep the shell-to-shell relative-sign factors. For type 2 the remaining 21 edges join fixed and visible spins. Multiply by $2P/(P+U)$ on agreement or $2U/(P+U)$ on disagreement, then multiply the product by the sum of the fixed spins for its field derivative. For types 3 and 4 the unpaired arms meet the fixed central spin and five shell neighbours each. The arm factor is as above times $2^5/(P+U)^6$, and its derivative toggles $j$. Apply the product rule including the fixed central spin. Isolated core spins have vanishing first derivative. This gives a common denominator $(P+U)^{30}$. The 48 images are summed after evaluating these derivatives. The inhomogeneous field used for a restored arm is never inserted a second time.

### Bounding the expectation

Round $X$ **up** at spacing $2^{-24}$ separately on each of its 3,236 orbits under the cubic group and global reversal, obtaining $Y\ge X$. The pointwise error is less than $2^{-24}$. For a shell word $s$ write $W_A(s)=(-1)^{|A\cap s|}$ using negative spin bits. The coefficient of an orbit of shell masks is $y_o=\sum_{A\in o}2^{-18}\sum_s Y(s)W_A(s)$. These are signed coefficients.

The mass tables each have 6,456 rows indexed by cubic orbits of words without sign reversal. With weights enclosed by $[l_s,u_s]$ after conversion to a common integer scale, let $T_A=\sum_s W_A(s)(l_s+u_s)$ and $E=\sum_s(u_s-l_s)$. From the free table use $L_A=\max(0,(T_A-E)/(T_\varnothing+E))$, and from the pinned table $U_A=\min(1,(T_A+E)/(T_\varnothing-E))$. Set the empty moment to one in both. Every transformed denominator is positive. For one representative $A$ per orbit the exact computation yields
$$
 \nu(X)\le\nu(Y)\le\sum_o\max(y_o L_A,y_o U_A)
 \le -3.785113<0 .
$$
Only even masks are needed since the odd coefficients vanish. The test uses the entire error budget of the upstream intervals, including repetitions of words. This proves (2).

## 3. Endpoint and error

The last input is Hübner's Appendix E, also used in #13270,
$$
 1/\chi\ \le\ 3(1-e^{-2(\beta_c-a)})\frac{1-g}{1+g}.
$$
It follows by differentiating the duplicate-spin odds on a periodic torus and taking the susceptibility limits. With $q=10^{18}$ set
$$
 c=3b-h-\frac{\lfloor q\sqrt{8b(b-h)}\rfloor}{q}.
$$
Then $c>1$ and $(h+b+c)^2\le8bc$, so $(h+bx)(1-x)\le c(1+x)$ for every real $x$. By (2), $\chi(1-g)/(1+g)\le c$. Thus with $t=(P-U)/(P+U)$,
$$
 \beta_c\ge a-\tfrac12\log(1-1/(3c))
 >\sum_{j=1,3,\ldots,39} t^j/j +\frac{1}{6c}+\frac{1}{36c^2}.
$$
The omitted terms for $a$ are bounded by $t^{41}/[41(1-t^2)]<10^{-27}$. The remaining omitted logarithm terms are positive and bounded by $1/[162c^3(1-1/(3c))]$. The final floor to 21 places is downward. All optimizer choices disappear from the proof once the integer certificate is specified.

## 4. Reproduction

Use Python 3.11 or newer and NumPy 2. From the pinned [N8 directory](https://github.com/Greyyy-HJC/ising-3d/tree/4e36f0ba0bacf6c1c0287b9d94e56119049c572d/N8) obtain three numerical inputs. Save the file containing numeric payloads, huebner21-7/run.py, as he-huebner21-7-run.py.data. Save shell/mass0.txt and shell/mass1.txt as he-shell-mass0.txt.data and he-shell-mass1.txt.data. The verifier validates the three hashes before using the inputs and parses only the two compressed numeric strings in the first one. No external code runs. Use the filenames verbatim with unchanged line endings.

~~~text
python -I -B verify.py
python -I -B -OO verify.py
~~~

The printed margin and endpoint are integer floors or ceilings with specified scaling. Only this incremental verifier and the pinned upstream inputs are needed for the new finite comparison. The pre-existing susceptibility witness and the computation of the tables remain necessary mathematical dependencies.
