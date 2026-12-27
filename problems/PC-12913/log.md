# PC-12913 verification record

Checked the official question, current contributions and project status, and the all-state issue search. No earlier same-number submission was found. I read the superlinear-growth argument in Section 7 of Chatterjee and Dey and checked the product-measure form of BK.

A time upper tail alone leaves possible collapse to zero. I used a crossing induction with many separate cheap witnesses, then closed a bound on expected occupied volume by choosing the summation radius in terms of that volume. The longest step of a geodesic provides an independent continuous offset after conditioning on all other edge times. Small longest steps require a separate summable estimate. I checked the condition alpha/2 greater than dimension before interpolating those tails. No uniqueness of the subsequential limit was obtained.

Running `python -I -B -X utf8 check.py` verified the exponent relations in five dimensions and 80 conditional offsets by enumerating simple paths on seven vertices. See [output](check_output.txt). No project checker is supplied.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
