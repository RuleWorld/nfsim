# Contributing to NFsim

> [!NOTE]
> **Maintenance mode (bug fixes only):** Active feature development has moved to [BioNetGen 3 (`RuleWorld/BNG3`)](https://github.com/RuleWorld/BNG3). This repository accepts **bug reports and bug-fix pull requests only**. Please direct feature requests and new development proposals to [RuleWorld/BNG3](https://github.com/RuleWorld/BNG3/issues).

Thank you for helping keep NFsim reliable! To keep `master` stable and avoid introducing regressions while fixing bugs, please follow these guidelines.

## PR Scope & Workflow

1. **Bug fixes only.** `RuleWorld/nfsim` is in maintenance mode: keep PRs focused on verified bug fixes and regression test coverage for existing functionality. All new features and architectural changes belong in [RuleWorld/BNG3](https://github.com/RuleWorld/BNG3).
2. **One issue / one subsystem per PR.** Avoid bundling unrelated subsystems into large multi-issue PRs. Focused PRs review faster, bisect cleanly, and avoid cross-feature regressions and merge conflicts.
3. **Coordinate before coding.** Leave a short comment on an issue before starting a fix—and cross-check any linked `lanl/bngsim` patches or related `RuleWorld/bionetgen` issues to avoid duplicating work.
4. **Require review and green CI.** `master` is protected: all changes go through a PR with at least one approving review and passing required CI checks (including the Ubuntu ASan/UBSan sanitizer job and mode-matrix sweep).

## Testing Expectations

Every bug fix PR should include a minimal regression fixture (in `validate/regressions/` or `src/NFtest/`) that **fails on `master`** and passes with the fix.

### Local Verification Commands

```bash
# Build (Release)
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

# 1. Built-in C++ unit tests
for t in templateMolecule system mappingSet reactionClass energyPattern \
         reactantTree compartment molecule complex moleculeType observable \
         mapping util rng commandLineParser mathFuncParser; do
  ./build/NFsim -test "$t"
done

# 2. Focused XML regressions & cross-mode matrix
python3 validate/regressions/check_xml_ports.py build/NFsim
python3 validate/regressions/check_mode_matrix.py build/NFsim

# 3. Full validation suite (default and -connect)
python3 validate/validate.py validate/.
NFSIM_EXTRA_OPTIONS="-connect" python3 validate/validate.py validate/.
```

### Sanitizer Check (Recommended for C++ Changes)

```bash
cmake -B build-asan -DNFSIM_ENABLE_LTO=OFF \
  -DCMAKE_CXX_FLAGS="-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all" \
  -DCMAKE_C_FLAGS="-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=all" \
  -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"
cmake --build build-asan -j
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=print_stacktrace=1:halt_on_error=1 \
  python3 validate/regressions/check_xml_ports.py build-asan/NFsim
```

### Feature-Specific Checks

- **Secondary modes:** Whenever touching `ReactionClass::fire()`, `System`, observables, or complex bookkeeping, verify `-connect`, `-no-bscb`, `-cb`, and `-nocslf` as well as default mode.
- **Local functions & `DORreaction.cpp`:** Check both **species-scope** (`%x::`) and **molecule-scope** (`%x:`), **`DOR2RxnClass` (`FunctionProduct`)**, and **RNF `set`/`update`** refreshes.
- **Propensities, rates, and compartments:** Verify initial and final propensities (via `-v`) and/or multi-seed trajectory means against BioNetGen's ODE/SSA solver.
