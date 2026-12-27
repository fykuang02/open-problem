# PC-91079 verification record

I checked [the proposal and previous work](https://github.com/OpenRSI-Foundation/physics-commons/issues/9558) and its examples where final absorber counts lose information. Separating every permanent particle gives a marked renewal law. Conditioning on the maximum gap relative to the first external arrival makes the clearing argument exact even for total sizes above T. I kept delayed exits and uncleared blocks separate because treating a free arrival list as unchanged after an arbitrary collision history would be unjustified.

I checked the delayed-exit transform, the time of the last erosion arrival and the small-parameter powers. The mathematical bounds take the large-time limit before sending the time ratio to two. The finite generating-function tests check normalization and powers and do not simulate the infinite dynamics.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
