# When a maximum-entropy half-chain rules out a quantum disentangled liquid

[Physics Commons PC-8780](https://openrsi.foundation/openrsi-physics/commons/p/PC-008780/) · Feng-Yuan Kuang, Huazhong University of Science and Technology · Partial result

**Test.** Consider two species of hard-core particles on an even chain of $N=2m$ sites with separate occupation bits per site, allowing simultaneous occupancy by different species. At exact half filling of the heavy species, if the entropy of a complete spatial half is $N\log 2-o(\log N)$, then with Born probability tending to one, measuring every heavy position leaves at least $(1/2-o(1))\log N$ spatial entanglement in the light species. The coefficient is sharp using only these entropy and charge data, even imposing exact half filling of the light species and heavy entropy within a constant of its fixed-charge maximum.

This excludes a one-dimensional area law in this regime. It does not prove a volume law at equal filling. Below I also give a volume-law regime at unequal filling and a criterion using nonuniform probabilities. All logarithms are natural.

The test applies at any finite mass ratio and separately to each pure eigenstate. Its price is an assumption on the **deficit** of unmeasured spatial entropy. Volume-law entanglement of the heavy particles alone does not imply this. I do not establish the deficit assumption for a generic Hamiltonian.

## 1. Record probabilities and the lower tail

Let $A$ be the left spatial half including both species and $\bar A$ its complement. For now take arbitrary finite on-site dimensions. Let $D$ bound the dimension of the left space, $\Delta=\log D-S(A)$, and let $M$ bound the number of possible full heavy position records. Write a pure state as

$$
 |\Psi\rangle=\sum_h\sqrt{p_h}\,|h_A,h_{\bar A}\rangle_H|\psi_h\rangle_L,
 \qquad S_h=S(\operatorname{Tr}_{L_{\bar A}}|\psi_h\rangle\langle\psi_h|).
$$

Omit zero-probability records. Write $g=\log D-\log M$ and $[x]_+=\max(x,0)$. Then

$$
 \mathbb E [g-S_h]_+\le \Delta+\log 2,\qquad
 \Pr(S_h\le t)\le\frac{\Delta+\log 2}{g-t}\quad(t<g).            \tag{1}
$$

There is also the record-dependent bound

$$
 \mathbb E [\log D+\log p_h-S_h]_+\le\Delta+1/e .             \tag{2}
$$

**Proof.** Dephasing only the heavy variables in $A$ does not decrease $S(A)$, being a random phase mixture. The resulting left state is a mixture with probabilities $p_h$ and component states
$\sigma_h=|h_A\rangle\langle h_A|\otimes\operatorname{Tr}_{L_{\bar A}}|\psi_h\rangle\langle\psi_h|$.
For an arbitrary subset $B$ of records of probability $p>0$, group this mixture into $B$ and its complement. Use the entropy-of-mixing bound first on the two groups, then on $B$ alone. The complement costs at most $\log D$. Thus

$$
 S(A)\le H_2(p)+(1-p)\log D+p H(h\mid h\in B)+\sum_{h\in B}p_h S_h,       \tag{3}
$$

where $H_2$ is binary entropy. Use $H(h\mid h\in B)\le\log M$ and choose $B=\{S_h<g\}$ to get (1). Alternatively expand the conditional Shannon entropy exactly. The overhead $H_2(p)+p\log p=-(1-p)\log(1-p)$ is at most $1/e$. Choose $B=\{\log D+\log p_h>S_h\}$ to get (2). Empty events are immediate. The use of the dimension bound on the **complement as a whole** is important. An extensive entropy on rare high-entanglement records cannot pay for an arbitrarily large shortfall on the others.

For example, suppose a set of records has probability at least $1-\epsilon$ and cardinality at most $M_*$. Restrict $B$ in (3) to the low-entropy part of that set. The tail bound holds with $M_*$ in place of $M$ and $\epsilon$ added to its right side. One may use a typical record count or a symmetry constraint without postselecting the measured state in advance.

## 2. The balanced case and the cost to a putative phase

In the two-bit chain $D=4^m=2^N$. At exact heavy half filling $M=\binom{N}{N/2}$, so

$$
 g=\tfrac12\log(\pi N/2)+O(N^{-1}).
$$

If $\Delta=o(\log N)$, (1) implies that for each fixed $b<1/2$, $\Pr(S_h\le b\log N)=o(1)$. Equivalently the negative part of $S_h/\log N-1/2$ vanishes in probability. The same applies jointly over eigenstates sampled from a proposed phase and Born records when the mean deficit is $o(\log N)$. A high-probability deficit bound also suffices by discarding the exceptional eigenstates first.

Conversely if at least a fraction $p$ of the Born weight has $S_h\le C<g$, (3) implies

$$
 \Delta\ge p(g-C)-H_2(p).                                      \tag{4}
$$

For an area law with probability tending to one, the missing spatial entropy is at least $(1/2-o(1))\log N$. The exact charge matters. If the heavy measurement can have any particle number, the unrestricted count is $2^N$ and this argument loses the logarithm. Nor is a logarithm an obstruction to an ordinary area law in spatial dimension two or more.

## 3. Unequal fillings

Write $f_H,f_L\in(0,1)$ for fixed fillings and $s(f)=H_2(f)$. At light half filling and heavy filling different from $1/2$, $g$ itself is extensive. However the left space need not have near-maximal entropy in the unrestricted dimension. Here is a version adapted to the actual densities.

Let $\omega$ on the left be the product of independent occupation bits of biases $f_H,f_L$, and write $\Delta_\omega=D_{\rm rel}(\rho_A\Vert\omega)$. Suppose $\Delta_\omega=o(N)$. For a translation eigenstate at the two fixed charges this is exactly the assumption

$$
 S(A)=m[s(f_H)+s(f_L)]-o(N).
$$

Define $c_h=-\operatorname{Tr}\sigma_h\log\omega$. The argument of (3), applied to the relative entropy after heavy dephasing, gives

$$
 \mathbb E [c_h-\log M-S_h]_+\le\Delta_\omega+\log 2 .          \tag{5}
$$

Indeed dephasing leaves the cross entropy unchanged. The complement's cross entropy minus entropy is nonnegative. The marked group's entropy is bounded by the record entropy plus average component entropy, just as before.

In fact $c_h=m[s(f_H)+s(f_L)]+o(N)$ in probability. Measure all left occupation bits, with law $P_A$, and set $Z=-\log\omega(\text{string})$. Under the product reference the probability of any fixed extensive deviation of $Z$ from its reference mean is at most $2e^{-cN}$ by bounded independent summands. Binary data processing bounds its probability under $P_A$ by $(\Delta_\omega+\log 2)/(cN-\log 2)$. Since $Z/N$ is bounded, convergence holds also in mean absolute deviation. Conditioning this classical variable on the full heavy record gives $c_h$, and conditional expectation contracts that deviation.

Now take $M=\binom{N}{N f_H}$. For every fixed $\epsilon>0$, (5) implies with probability tending to one

$$
 S_h/N\ge \tfrac12[s(f_L)-s(f_H)]-\epsilon.
$$

For instance at light half filling and heavy filling $1/8$, this forces at least $0.1581$ nats per **total** site asymptotically. Only a leading entropy condition was needed in this case. At equal fillings the subleading term in Section 2 matters.

## 4. Sharpness of the logarithm

The following kinematic construction tests what could follow without using a Hamiltonian. Let $m$ be even, $t=\lfloor\sqrt m/2\rfloor$, $W=2t+1$, $M_0=\binom m{m/2+t}$. For each $a=0,\ldots,W-1$ choose $M_0$ distinct heavy strings of left charge $m/2-t+a$ and the same number of right strings of complementary charge. Do the same for light strings indexed by $b$. These choices exist by unimodality. Use the notation $|a,i\rangle$ for a left string, $|\bar a,j\rangle$ for a right one, similarly for $b$, with $1\le i,j\le M_0$. Form the state

$$
 \frac{1}{W M_0}\sum_{a,b,i,j} e^{2\pi i ab/W}
 |a,i\rangle_{H_A}|b,j\rangle_{L_A}
 |\bar a,j\rangle_{H_{\bar A}}|\bar b,i\rangle_{L_{\bar A}} .
$$

Both total charges are $m$. The displayed left and right tuples are in bijection, giving $S(A)=2\log(W M_0)$. A fixed heavy record $(a,i,j)$ leaves $W$ equal Schmidt weights, hence $S_h=\log W$ on **every** record. Distinct heavy records have orthogonal conditional light states, by $i,j$ or Fourier orthogonality in $a$. Thus heavy entropy is $\log(W M_0^2)$. Stirling gives $M_0=\Theta(2^m/\sqrt m)$ and $W=\Theta(\sqrt m)$. The spatial deficit and heavy entropy deficit relative to $\log\binom{2m}{m}$ are both bounded. Yet $S_h=\tfrac12\log N+O(1)$. Hence the logarithmic coefficient cannot be improved from those entropy bounds alone. No locality, translation symmetry or eigenstate realization is asserted for this construction.

## 5. Comparison and use

[Grover and Fisher](https://arxiv.org/abs/1307.2288) ask for typical conditioned wavefunctions. [Ben-Zion, McGreevy and Grover, Eq. (1.6)](https://arxiv.org/pdf/1912.01027) give a conditional-entropy lower bound on the **mean** after measurement. In the balanced construction above, the light half entropy is at most $m\log 2$ while the complete heavy entropy is $2m\log 2-O(\log m)$. For a globally pure state their conditional entropy of one light half given all heavy variables is therefore negative. Equations (1)–(4) instead use the unmeasured **spatial cut**, with both species, and constrain Born tail probabilities. The example distinguishes the two tests.

[Fixed-charge studies](https://arxiv.org/abs/1708.08453) illustrate that subleading half-chain corrections can be important. The [nonintegrable Hubbard-like results](https://arxiv.org/abs/1606.05650), [integrable Hubbard analysis](https://arxiv.org/abs/1611.02075), and [recent asymmetric ladder study](https://arxiv.org/abs/2602.19586) motivate testing individual sectors. Charge and spin measurements in a Hubbard description need their own record count and local Hilbert space. The two-independent-bit count cannot simply be used after a change of measurement. The conditions here do not imply that reported finite-size regimes ultimately thermalize.

[check.py](check.py) and [its output](check_output.txt) give finite-size thresholds, verify the dimensions and phases in small constructions and test the grouped entropy inequality on synthetic mixtures. The finite-size bound is loose. Even at $N=1024$, allowing deficit one nat only bounds the probability of $S_h\le\log 2$ by about 0.565. The next physical input needed is control of the full spatial entropy deficit in typical eigenstates of a specified finite-mass Hamiltonian. Neither a heavy-species volume law nor local thermal expectation values supply that input.
