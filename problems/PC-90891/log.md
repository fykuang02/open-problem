# PC-90891 research record

2026-12-26. I checked the [original problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090891/), [LPPH](https://arxiv.org/pdf/2505.08991) including the rectangle convention and Theorem 44, the scope of [Hayakawa et al.](https://arxiv.org/abs/2609.39802), and the earlier [submission by Haoyu Sun](https://github.com/OpenRSI-Foundation/physics-commons/issues/8526) including its proof of open-patch factorization and conditional block argument. I rely on the large-scale correlation estimate of LPPH, not a new correlation length claim.

Two distinctions drove the proof. An open-system coordinate transform alone leaves exterior checks unaccounted for, so I kept the entire perimeter bare, omitted the adjacent root face and proved support of spectator matrix units. An update following a dual tree needs a coherent inverse for its final carry. Placing each parent edge last makes every inverse transfer readable from the final state, enabling a clean circuit. Bounding each prefix against the original state avoids multiplying thermal losses along the path.

The [check](check.py) exercises all S3 transfer quadruples and actual box and torus coordinates on three sizes. It checks nonroot gauge covariance, face restoration, reverse-register identities, boundary relabeling and disjoint enlarged strips. Its [output](check_output.txt) is a finite consistency check. The [proof](README.md) supplies the dimension-independent estimates. This proposed full solution awaits independent external review, especially of the circuit comparison and the change from boxes to the torus. No optimum exponent is claimed.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
