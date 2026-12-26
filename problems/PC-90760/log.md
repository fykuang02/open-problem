# PC-90760 research record

I used the rates of [Benvegnen et al.](https://arxiv.org/abs/2306.01156) and the distinction between growth and stationary order emphasized by [Woo and Noh](https://arxiv.org/abs/2403.10106). Two problems with a direct independence argument are the unbounded number of local interactions and the fixed total particle count. The paired flip estimate removes the former. Conditioning on label membership and then using horizontal reflection removes the latter without replacing the ensemble by a Poisson law. I checked the first estimate over imbalanced records and the second with a full labeled generator. The result concerns polarization growth and gives a necessary time scale if stationary order exists. No stationarity assertion is inferred from a disordered start.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
