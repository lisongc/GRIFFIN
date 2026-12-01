# Regression chronology — 17–30 November 2026

This record preserves the testing chronology previously included in the repository
README. Its interface descriptions, test counts and comparison results apply to
the dated implementation stages below. For current instructions and validation
scope, use the [repository README](../../README.md#testing).

After calculator removal, all **21 tests passed on 30 November 2026**, including
the fresh installed-package consumer, archived Jackson regression and upstream
SM comparison. The direct templates retain the numerical coverage with no
changes to golden fixtures or acceptance tolerances.

Before calculator removal, removing the setup wrapper and isolating the
legacy interface passed all **21 tests on 30 November 2026**. Both main SMEFT
examples built and ran using the direct object workflow. Current tests use
the direct input, form-factor and matrix classes against the retained
numerical references.

The unified input hierarchy passed all **21 tests on 29 November 2026**, including
the fresh installed-package consumer and numerical regressions. The
[input hierarchy test](../../tests/test_smeft_valg.cc) covers staged initialization,
mass/width conversion, setter and base-assignment recomputation, copies,
precision selection and failed-solve invalidation. At that stage the precision
example reported zero differences from `SMEFTCalculator` in both input schemes.
Current examples and regression runners use the direct object workflow;
the frozen numerical references retain the earlier results.

The template update passed all **19 tests on 24 November 2026**, including the
fresh installed-package consumer. The new
[template test](../../tests/test_smeft_templates.cc) checks frozen pre-change values,
selected SM classes, both input schemes, zero-Wilson limits, contacts, object
copying and input rebinding. A separate before/after run against the original
`8e2fddc` executable reproduced all 943 cases and 28,290 numerical values
exactly. Both then-current public examples ran successfully; the precision
example reported zero default-minus-calculator differences in both schemes.

The earlier ownership validation passed all 18 tests on 17 November 2026, including
[FV ownership](../../tests/test_fv_ownership.cc),
[matel ownership and allocation-failure cleanup](../../tests/test_matel_ownership.cc),
and [pole/running-width mass checks in both header orders](../../tests/test_typed_mass_indices.cc).
Those ownership tests also passed AddressSanitizer/UndefinedBehaviorSanitizer;
explicit allocation/deallocation counts verify cleanup. Installed-package checks
passed, and all seven then-existing example outputs matched their pre-repair outputs exactly. The earlier
[import audit](REGRESSION_REPORT_2026-11-16.md) retains numerical
differences, tolerances and validation scope. Regression agreement does not
establish complete NNLO coverage or precision lineshape accuracy.
