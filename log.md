# Reproduction log · 2026-12-13

- CPython 3.13.13, standard library only. The generator searched the
  $w=0.01$, zero-Reynolds-penalty face for each of the five prior IDs.
  It compared adjacent penalty ticks by bisection and also checked both
  endpoints. The proof does not assume this search was exhaustive or
  that any objective was unimodal.
- The independent verifier reconstructed all four profiles and checked
  eight direct models. Positive Bernstein leaves for the nonwinning priors:
  `yao2023:1`, `mn2023_yao:1`, `luchini2024:1`, `zanoun2025:107`.
  For `mn2023_superpipe` it certified ten continuous boxes, eleven
  decimal-exclusion boxes, and the sign-reversed candidate point.
- The checker accepted `submission/slope.json` at L3. Its displayed
  upper bound is 0.0031593187214122268, against 0.0072604511836067.
  The exact grid optimum is unique; the displayed value need not be.

SHA-256 (the four profile digests are also pinned in `verify_optimality.py`):

```text
1dfb9bca0c043fe14cd0e1c83742673cae76865b021f50028ff7bd5533ad85fe  check.py
01b5371c3c4fb067f3312b714a85c5b737f2a9eb3c7338cb837d34b2738df85b  records.json
0d1903de246da35946ae8f74ce385c5fd93d72cb5c939500522181438188c494  submission/slope.json
```
