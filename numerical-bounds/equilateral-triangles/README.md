# Replay instructions

See [proof.md](proof.md) for the conditional numerical refinement and the elementary rhombus argument. The finite input and radial calculations were checked in the research checkout; a full independent review of the analytic enclosures and a fresh replay from this clean export remain outstanding. The upper bound is a candidate, not an assertion that the conjecture is solved.

Obtain the two external inputs separately (not redistributed):

- cert.json.gz: https://raw.githubusercontent.com/theslyprofessor/planar-triangle-free-c100a/1b563af360e710635cf1f474f2b5e21d6bea6426/cert_c100a.json.gz
- patch.json: https://raw.githubusercontent.com/Foundation-0/math0/db92f404c697264ea192a74334d05b8296d43e06/teorth_c100a/patch.json

The required hashes are in finite.py. Use Python 3, assertions enabled, and an x86-64 GNU C++17 compiler supporting signed 128-bit integers. Run from this directory:

    python -I prepare_input.py
    python -I finite.py
    g++ -O3 -std=c++17 finite.cpp -o finite
    ./finite < finite.txt
    python -I make_input.py
    g++ -O3 -std=c++17 verify.cpp -o verify
    ./verify < spectral.txt

On PowerShell, pipe Get-Content finite.txt to .\finite.exe, and Get-Content spectral.txt to .\verify.exe. Expected radial run: 391 radii and 80,440 integer evaluations. The inputs from the two original projects are pinned and required; the new multipliers are in rows_final.json.
