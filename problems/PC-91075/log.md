# PC-91075 verification record

I checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091075/), the all-state issue query, [proposal #9493](https://github.com/OpenRSI-Foundation/physics-commons/issues/9493) and its [proof](https://github.com/DelicateNorman/thermal-control-airy-time/blob/ecfd0ef4a0bb2adae22b88bce0ac87c5a39febc0/proof.tex). I compared the finite control formulation with the [thermal optimization paper](https://arxiv.org/abs/2205.01767v2) and [experimental work](https://arxiv.org/abs/2602.14707v1). I checked [Appendix A on the unitary determinant formula](https://arxiv.org/pdf/1610.08104) and [the Laguerre bound](https://dlmf.nist.gov/18.14).

The proposal's fixed-degree collapse uses a tailored sequence with arbitrarily small gaps and already supplies the universal Airy scale. I sought uniform order-one control in a prescribed packet width. The derivatives in switch coordinates lead to a product of two unitary integrals without inverse gaps. I checked the commutator sign, the scalar trace derivative term and the two occurrences of X in the cubic word. The extra integration variable is controlled by varying all interpolation nodes by dilation. The proof uses the proposal's polynomial edge estimate in Section 3.

Run `python -I -B -X utf8 check.py` with mpmath. The check expands the infinitesimal variation in (7) directly on six words and includes an asymmetric word to distinguish the order of the factors. At 56-digit working precision, direct interval integration of the expanded determinant terms verifies the cofactor ratios and the dilation derivative at orders two through four. See check_output.txt. These are consistency checks. The asymptotic bounds rely on the proof above. The existence of the constant term remains open even for the confluent polynomial sequence.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
