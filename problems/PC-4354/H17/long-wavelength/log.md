# Research and verification log · H17

The first partition estimate controls a sum of excess counts. In the dilute limit the next step was to avoid a volume error for the large complementary region. A local energy comparison and an exponentially weighted occupation cutoff give the $h^{3/2}$ tail. The converse uses a square carrying the full deficit and a projection onto low energies.

For fixed positive density we studied how to select the highest Fourier phases while retaining exact counts. Exploratory checks considered 2,820 choices of phases and counts. The proof uses a two-copy fermionic exchange and a smooth energy filter. The later audit kept the full boundary and count errors to obtain explicit constants. It also checked small Fock spaces, angular selections, rounding at the ends of the interval and the amplification factors. No droplet hypothesis enters these results.

In a clean directory containing only the scripts, the output of `python -I -B -S verify_waves.py` agreed with `python -I -B -S -O verify_waves.py` after newline normalization. See [check_output.txt](check_output.txt).

The [timestamped excerpts](trace/session.jsonl) and [manifest](trace/manifest.json) are a partial record of the research, including intermediate fragments. The proof and programs in this directory supersede those fragments. User messages, private material and unrelated work are excluded. The work used OpenAI Codex with GPT-6 and parallel agents.
