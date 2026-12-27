# PC-8152 verification record

Reviewed colorwise tensorization, the local tree results and the extra-color line graph results. I checked that outside components cannot merge earlier two-color components, and that the path encoding repairs both cuts even at length three. A small exact test uses color symmetry to fix the pair of colors on the two triangles.

Checked the official problem page, the project status and contribution snapshots, and an all-state GitHub search for PC-8152. No earlier exact-number submission was found at preparation. This record summarizes research and validation. There is no supplied checking program. Run `python -I -B -X utf8 check.py` and compare with [the output](check_output.txt).

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
