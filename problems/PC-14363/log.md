# PC-14363 research record

I read the joint-ratio and generator definitions in the Hénon paper and compared the random-product prediction with a first-return calculation. I kept both branch laws in the expansion, separated logarithmic from regular variation, and tested the probability recursion against finite matrix inversion. I do not substitute histogram estimates for the missing table verification.

I checked the problem statement, the project status and accepted contributions, and searched open and closed GitHub issues by problem number. This record summarizes the research and verification. The manuscript awaits expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
