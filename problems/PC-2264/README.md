# A protected chirality plateau in the perturbed spin chain

[Physics Commons PC-2264](https://openrsi.foundation/openrsi-physics/commons/p/PC-002264/) · Partial result for expert review

For a specified homogeneous mixture of trimer product states we obtain a lower bound of order $|J|^{-1}|\lambda|^{-7/3}$ on the half-gap time of a scalar-chirality signal. The initial bias is $|\lambda|^{7/6}$. The gap shrinks as the perturbation goes to zero. The actual lifetime and the late-time decay are undetermined.

* [Quench, reference values, time window and related work](solution.md)
* [Perturbed boost and dressed current](dressed.md)
* [Hilbert space, operator domains and low frequencies](boost.md)
* [Exact Pauli-word script](check_charges.py), [recorded output](check_output.txt) and [work log](log.md)

The method uses the weak deformation discussed by [Surace and Motrunich](https://arxiv.org/pdf/2302.12804) and a resolvent estimate for commutators of translation sums. The evidence for the time window is analytic. The optional finite check verifies the local identities only. It uses the Python 3 standard library.

~~~text
python -B -I check_charges.py
~~~

The problem has no official checking program. Developed with OpenAI Codex and parallel AI agents. No external review is implied.
