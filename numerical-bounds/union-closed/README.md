# Replay instructions

This is a numerical refinement of the work of Shao and Zhou and Tiruviluamala. The proof note is [proof.md](proof.md). The exact arithmetic for the modified strips and 699 moment bands completed in the research checkout; the broader analytic argument has not been independently reviewed. A reproduction of this clean export from fetched inputs has not yet been run.

External files (not included here):

1. Download the verification attachment certificate.zip (not the generated Source ZIP) linked in the README at https://github.com/Puniru01/frankl-4042. Place it beside this README. Required SHA-256: d63b7a6ecab39c20d0a2e7b691bac3b1b0ffc04c6edf47bb51590fe44dc2116c.
2. Obtain verify_c6a_v2.py and duogain124_v2.json from https://github.com/theslyprofessor/opt-certs-2026-12/tree/059163751e408b5b9ebebb0ce750ddda023480d0/C_6a_v2. Place them beside this README. Their hashes are checked by tail_rates.py. Review those external scripts before running them.

Use Python 3.10+ and GNU C++17 with signed 128-bit and UBSan support, assertions enabled, and a writable temporary directory that permits execution.

    python -I expose.py
    python -B -S baseline.py
    python -B -S core_rates.py
    python -B -S check.py

The supplied rates.json is the computed comparison table; core_rates.py regenerates it from the pinned input. Expected output of the final replay: 16 price strips; 699 bands; 354,929 intervals; local refinement 2807169/6944881. The proof depends on the analytic reduction in the upstream papers as well as these checks.
