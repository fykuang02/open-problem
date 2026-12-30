# PC-12590 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology) with OpenAI Codex. Times include the UTC offset. This is a sanitized record of sources, derivations and checks.

- 2026-12-30T04:36:45+08:00 Compared the local Physics Commons question, accepted-contribution list, issue search across states and supporting proof of #7868. The A grade refers to that earlier work. Investigating critical dilution and the cardinality tie rule.
- 2026-12-30T04:42:49+08:00 Compared Jing–Lam–Sen and the sparse matching-number literature with #7868. Verified the transported-increment and simplicity requirements. Used extinction at critical dilution and isolated tied paths to obtain a nondegenerate three-coordinate statement.
- 2026-12-30T04:42:49+08:00 Executed python -B -X utf8 check.py and saved stdout. All finite assertions passed. The asymptotic statements rely on the proofs and their stated inputs.

## Continuous-law revision

- 2026-12-31T00:32:10+08:00 Checked the original problem, #15083 review, both same-problem issue records and the pinned theorem and proof of #7868. The previous ties theorem is outside the question. Directly removing atoms would destroy the original isolation and rank argument. A condition comparing one high central weight to the sum of two low neighboring weights would also fail for narrow support. Instead used alternating layers to reduce both endpoint prices to zero, leaving the central weight unexposed.
- 2026-12-31T00:32:10+08:00 Searched for local limit and total variation results for maximum matching on random graphs. Compared Jing, Lam and Sen (2609.39219), Penrose and Peres (1006.3523, Theorem 2.1) and the Prohorov criterion discussed by Nourdin and Poly (1310.4266). Used a Fourier argument normalized by the actual standard deviation to handle oscillating degree frequencies. Derived a small exceptional submeasure bound by removing tests that touch any fixed set of optimizer edges.
- 2026-12-31T00:35:07+08:00 Wrote the alternating tree proof, local limit, total variation dichotomy and density estimate. Tested the forced-edge identities and the exceptional-event bound with python -IB check.py. The counts were 1,875 single-center, 2,304 two-center and 15,744 shortened-test cases. Reordered enumeration by minimum degree and reproduced the same output. These tests do not verify an asymptotic theorem.
