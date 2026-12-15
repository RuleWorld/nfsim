## Summary

- **Bug issue addressed:** Fixes #
- **Scope:** Bug fix only, one issue / one subsystem per PR (new feature development belongs in [RuleWorld/BNG3](https://github.com/RuleWorld/BNG3); keep `src/` diffs focused so they can be reviewed line-by-line).

## Root Cause & Fix

<!-- Briefly explain the bug or change and why this fix is safe. -->

## Verification Checklist

- [ ] This PR is strictly a bug fix (or test/maintenance fix) against existing NFsim functionality.
- [ ] Added or updated regression tests that **fail on `master`** and pass with this PR.
- [ ] All built-in C++ unit tests pass (`-test templateMolecule`, `system`, `mappingSet`, `reactionClass`, `energyPattern`, `reactantTree`, etc.).
- [ ] `python validate/regressions/check_xml_ports.py build/NFsim` passes.
- [ ] `python validate/regressions/check_mode_matrix.py build/NFsim` passes.
- [ ] Checked relevant secondary modes (`-connect`, `-no-bscb`, `-cb`, `-nocslf`, `-rm`, RNF `set`/`update`).
- [ ] If touching local functions / `DORreaction.cpp`: verified species-scope, molecule-scope, **and** `DOR2RxnClass` (`FunctionProduct`), and checked for `LocalFunctionException` fallbacks.
- [ ] If changing propensities, rate laws, or compartments: verified agreement with BioNetGen ODE/SSA (initial/final propensities and/or trajectory means).
