# PC-4904 (`PC-004904`) — Exact Heavy-Tailed Resolvent Theorems, Experimental $^{232}\mathrm{Th}^+$ Level Statistics, Literature Reconciliation, and Forensic Audit

This repository contains a **partial result** and forensic audit for Physics Commons problem **PC-4904** (`PC-004904`): *Accurate electronic-structure calculation of the electronic-bridge decay ratio in singly charged thorium-229m*.

`PC-004904` itself remains **open**: this work does not provide a first-principles relativistic many-body (`CI+SD`/coupled-cluster) absolute electronic-bridge rate or a unique spectroscopic identification of the $67{,}378.61(19)\ \mathrm{cm}^{-1}$ level.

## Contents

- [`proof.md`](proof.md): Complete statements, proofs, literature cross-audit, and 9-point forensic audit of `solve.py`.
- [`verify.py`](verify.py): Pure Python 3 standard-library verifier (`PYTHONDONTWRITEBYTECODE=1`, compatible with Python 3.6–3.13+, zero third-party imports) with 9 built-in tamper tests.
- [`verify.sh`](verify.sh): Reproducible wrapper invoking `verify.py` cleanly.
- [`check_output.txt`](check_output.txt): Byte-identical output produced by `./verify.sh`.
- [`candidate.json`](candidate.json): Structured summary of theorems, brackets, literature tables, and shard hashes.
- [`log.md`](log.md): Chronological work and verification log.
- [`solve.py`](solve.py): Unmodified archived synthetic ensemble script inspected in the forensic audit.
- [`data/`](data/):
  - `results_0.json.gz`–`results_3.json.gz`: All four production shards (`4,096` cells, `8,388,608` realizations; `2,536,356` B raw / `959,328` B deterministic GNU `gzip -9 -n`).
  - `meier2019_th2_levels.json`: All 209 even-parity $^{232}\mathrm{Th}^+$ levels from Meier et al. (2019) Table II (`166` new + `43` from Herrera-Sancho et al. 2013).
  - `literature_tables.json`: All 36 candidate rows of Dzuba & Flambaum (2025) Table 2, all 6 selected rows of Dzuba & Flambaum (2026) Table 1, and verified fundamental constants.
  - `audit_metrics.json`: Auxiliary external-library cross-checks (`sympy`, 80-digit `python-flint`, `scipy`, `numpy` PCG64 GOE/Poisson/picket-fence simulations and small-$u$ verification).

## Reproducing the Verification

```bash
./verify.sh
diff -u check_output.txt <(./verify.sh)
```
