# PC-1345 research record

2026-12-26. I used [Jung et al., supplementary Section VI](https://arxiv.org/pdf/2507.03590#page=16) for assignment and kernel conventions. The calculation uses the continuously optimized definition. The finite search grid in the numerical procedure is outside its scope. I kept both species conventions explicit.

A test based on two targets sharing a reference might agree with a replica prediction. A disjoint pair supplies a second test because the sampling law is deterministic. I compared the two using [Panchenko's statement of the identities](https://arxiv.org/pdf/1112.1003#page=1). I then studied the tail at unit overlap separately. The quotient volume alone does not specify the law. Averaging the labeled Gibbs density and controlling near coincidences of orbit centers are both necessary. Testing pair differences avoids a union bound over all assignments. The numerical checks cover a sharp two-class example, the stated matching geometry and an exactly integrable labeled density. They give no evidence for a thermodynamic glass transition.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
