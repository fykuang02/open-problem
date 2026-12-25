# Which measurement does the literature analyze?

The distinguishing feature of [PC-8353](https://openrsi.foundation/openrsi-physics/commons/p/PC-008353/) is the intermediate projective reading of the **total** left-half magnetization. The variance in the denominator uses the same runs as the covariance. In particular summing over the middle outcome retains the dephasing map
$$
                   P(X)=\sum_m P_m X P_m ,
$$
where each $P_m$ is a whole magnetization eigenspace. Discarding the outcome does not generally undo the operation. An intermediate readout of all local spins followed by classical addition would remove additional coherences within these eigenspaces.

## The two sources attached to the question

Takeuchi, Takasan, Busani, Ferrari, Vasseur and De Nardis, *Phys. Rev. Lett.* **134**, 097104 (2025), compare the stationary KPZ prediction with a classical temporal correlator and its quantum analogue. See [Eq. (7) and Figs. 2(b) and 3(d) in the published article](https://lab.kaztake.org/data/publ/img/49-1.pdf#page=3). The [published End Matter, Appendix A](https://lab.kaztake.org/data/publ/img/49-1.pdf#page=7) specifies how the quantum curves were obtained by computing current-current correlations and numerically integrating them.

The proposed measurement is especially explicit in [Supplemental Text 3, Eqs. (S41)–(S45)](https://arxiv.org/pdf/2406.07150#page=12), also available in [Ferrari's copy](https://www.iam.uni-bonn.de/fileadmin/WT/Inhalt/people/Patrik_Ferrari/download/P68_KPZisotropicSpinChains.pdf#page=12). Equation (S41) uses a trace of a product of integrated current operators. Equation (S42) reduces it to a double integral of ordinary current correlations. Equations (S43)–(S45) propose preparing a special two-site state at the cut, with the other sites maximally mixed. In their units the density matrix is $(I-2\widehat J_0)/2^L$ and the resulting single-current expectation is $-2$ times the desired equilibrium current correlation. These formulas have no intermediate magnetization projection.

In the notation of the three-reading calculation, the normalized temporal correlator from that operator prescription is exactly
$$
 \frac{\omega(D_tD_T)}{V(T)}
     =\frac12+\frac{V(t)-V(T-t)}{2V(T)} .
$$
This follows by polarization since $D_T-D_t$ has squared tracial Hilbert-space norm $V(T-t)$ in the Hilbert space of operators. Hence $2/3$ regular variation of $V$ suffices for that prediction. For the measured records $V(T)$ in the last fraction is replaced by $W(t,T-t)$, which contains the intermediate dephasing. The distinction exists even for the XXX chain at short times. With $j=i[H,A]$, $Pj=0$ and $\omega(j^2)=J^2/8$ by the cut-bond spin algebra. For $t,s>0$ tending to zero,
$$
 W(t,s)-V(t+s)=-\tfrac14 J^2 ts+O(ts(t+s)).
$$
Indeed $D_{-t}=-tj+O(t^2)$ and $D_s=sj+O(s^2)$, with uniform remainders from the bounded local $[H,j]$. This establishes a protocol difference at finite time. Its relative size in the required long-time limit is a separate question.

Valli et al., *Phys. Rev. Lett.* **135**, 100401 (2025), give a quantum generating-function method for a single interval. In [Eqs. (2)–(3) of the preprint](https://arxiv.org/pdf/2409.14442#page=2) the two projections are at the beginning and end. Cumulants for many choices of the interval length describe a family of endpoint distributions. They do not specify a joint three-reading law.

## Other nearby protocols and 2026 work

- [The digital Heisenberg experiment, Eq. (4)](https://arxiv.org/pdf/2306.09333#page=2) compares a prepared bit string with a final one after a chosen number of cycles. Displaying snapshots at several times need not entail a middle measurement in the same evolution. In [the quantum turnstile protocol, pp. 1–2](https://arxiv.org/pdf/2305.15464#page=1), repeated controlled operations instead accumulate a phase on an ancilla. A coherent counting field does not itself discard the off-diagonal half-charge sectors at an intermediate time.
- [Yadalam and Mitchison, arXiv:2603.28894, Eq. (4)](https://arxiv.org/pdf/2603.28894#page=3) define their transfer using exactly two measurements of the left-right imbalance in a circuit. The term *multi-time* also appears in [their process-tensor construction](https://arxiv.org/pdf/2603.28894#page=4). There it describes the capacity to contract sequences of operations on the central subsystem. Their reported transfer cumulants use the endpoint prescription. Such a method might be adapted to study other records.
- [Jiang et al., arXiv:2508.17535, published in 2026](https://arxiv.org/abs/2508.17535) study higher cumulants for helix and domain-wall preparations. [Kethepalli, Urilyon and De Nardis, arXiv:2611.33274](https://arxiv.org/abs/2611.33274) study a multispecies gas and distinguish dynamical two-point correlations from current counting statistics. Neither supplies the effect of a total half-chain projective reading on a later quantum transfer.

In a targeted search on 22 December 2026 we found no determination of the noncentral fixed-ratio limit for this precise protocol. The search covered the two listed sources, author-hosted copies and [Takeuchi's publication list](https://lab.kaztake.org/cgi-bin/publ/publ.cgi?lang=en&mode=tak), arXiv full-text and web searches for the problem title and number, and combinations of *spin transfer*, *temporal covariance*, *Heisenberg*, *KPZ*, *multi-time full counting statistics*, *intermediate measurement* and *measurement backaction*. This was a search for relevant prior results, with no claim of exhaustive coverage.
