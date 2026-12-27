# PC-2086 research record

27 December 2026. I checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002086/), its status, the contributions index and all-state GitHub issue search by number. I reviewed the finite weak-disorder diffusion scope in arXiv:2506.06468 and arXiv:2511.04380 and searched for related rare-region transport bounds. I used a line defect of height growing with the target distance, verified the residual on both boundary layers and kept the exterior unrestricted. I checked the distinction between spatial translation and the required fixed-origin event. The numerical checks test the two clean ingredients.

The record summarizes the work and its checks. It does not contain a full session trace.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
