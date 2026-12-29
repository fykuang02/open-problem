# PC-90743 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology) with OpenAI Codex. Times include the UTC offset. This is a sanitized record of sources, derivations and checks.

- 2026-12-30T04:36:45+08:00 Compared the local Physics Commons question, accepted-contribution list, issue search across states and supporting proof of #6881. The A grade refers to that earlier work. Investigating fractional LDOS moments.
- 2026-12-30T04:38:50+08:00 Read the mobility-edge preprint metadata and Tikhonov–Mirlin background. Checked the parameter convention in (10), the compactified moment (13) and the order of limits in section 6 of #6881. Derived the Gaussian root comparison and resonant interval lower bound.
- 2026-12-30T04:38:50+08:00 Executed python -B -X utf8 check.py and saved stdout. All finite assertions passed. The asymptotic statements rely on the proofs and their stated inputs.
- 2026-12-30T04:44:10+08:00 Extended to all real orders by bounding the inverse square root of the imaginary part using two generations. Compared Biroli–Hartmann–Tarzia and Gruzberg et al. Added the closed- and open-set bounds and reran the expanded check program. All assertions passed.
2026-12-30T04:47:25+08:00 · Clarified that interpolation alone gives the upper bound only through q=1. Higher positive orders use the subsequent inverse-moment argument.
