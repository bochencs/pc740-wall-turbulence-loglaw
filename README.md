# PC-000740 · Smooth-pipe logarithmic slope

The submitted calibration gives an official upper MSE of
**0.0031593187214122268**, about 56.49% below the cutoff. The exact
objective has a unique minimizer on the permitted decimal grid. Its gap
to the infimum over real-valued settings is below **1.44 × 10⁻³¹**.
Different decimal settings may tie after binary64 reporting.

## Reproduce

Use Python 3.10+ without optimization flags. Only the standard library
is needed. Run here with the original PC-000740 `tests/verifier` directory
and its `data/` and `records.json` intact.

```sh
VERIFIER=../../hf_pc_tasks/tasks/PC-000740/tests/verifier
python3 -B generate_certificate.py "$VERIFIER/check.py"
python3 -B verify_optimality.py "$VERIFIER"
python3 -B "$VERIFIER/check.py" submission | diff -u check_output.txt -
```

The first script uses the trusted checker's fit routines to search a
boundary face. The second uses no checker code: it validates file hashes,
interpolates the profiles, constructs determinant polynomials and proves
strict inequalities using rational Bernstein coefficients. The final
command checks `submission/slope.json` against the official implementation.

`Proof.md` gives the domain cover and certificate. `log.md` lists the run
counts and hashes. `check_output.txt` is the official stdout. The public F/G
cases informed hyperparameter selection, so the result is retrospective,
not independent validation on unseen data.
