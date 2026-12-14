## Summary

- **Issue(s) addressed:** Fixes #
- **Scope:** One issue / one subsystem per PR (keep `src/` diffs focused so they can be reviewed line-by-line).

## Root Cause & Fix

<!-- Briefly explain the bug or change and why this fix is safe. -->

## Verification Checklist

- [ ] Added or updated regression tests that **fail on `master`** and pass with this PR.
- [ ] All built-in C++ unit tests pass (`-test templateMolecule`, `system`, `mappingSet`, `reactionClass`, `energyPattern`, `reactantTree`, etc.).
- [ ] `python validate/regressions/check_xml_ports.py build/NFsim` passes.
- [ ] `python validate/regressions/check_mode_matrix.py build/NFsim` passes.
- [ ] Checked relevant secondary modes (`-connect`, `-no-bscb`, `-cb`, `-nocslf`, `-rm`, RNF `set`/`update`).
- [ ] If touching local functions / `DORreaction.cpp`: verified species-scope, molecule-scope, **and** `DOR2RxnClass` (`FunctionProduct`), and checked for `LocalFunctionException` fallbacks.
- [ ] If changing propensities, rate laws, or compartments: verified agreement with BioNetGen ODE/SSA (initial/final propensities and/or trajectory means).
