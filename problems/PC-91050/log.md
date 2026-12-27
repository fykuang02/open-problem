# PC-91050 research record

I used the proposal for the reflected variables, critical direction and gap argument. I independently enumerated the critical word core with strictly signed minors. The main difficulty was nonuniform relative error near either zero and the growing negative eigendirection. I used absolute scaled errors instead and shot backward from a terminal plane. The test uses only integer rounding in the word exclusion and checks the characteristic polynomial symbolically. The phase and flight arguments require mathematical review. Before publication I compared the first draft against the newly visible #10134. The original asymptotic and its amplitude control overlap. I then extended the proof to variable inverse-square strengths, generalizing the phase count by a running maximum and testing a shifted logarithmic clock. The inverse shooting avoids propagating the unstable coordinate forward. The numerical zeros are checks of the ODE only.

I checked the problem statement, the project status and accepted contributions, and searched open and closed GitHub issues by problem number. This record summarizes the research and verification. The manuscript awaits expert review.

Reproduction command in the problem directory, with single-threaded numerical libraries

    python -B -I -X utf8 check.py

The isolated run matched the saved standard output after newline normalization. See [output](check_output.txt).
