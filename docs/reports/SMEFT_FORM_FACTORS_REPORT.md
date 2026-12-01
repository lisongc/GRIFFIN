# SMEFT form factor example output

The [form factor example](../../examples/smeft_form_factors.cc) compares the
electron axial form factor `FA`, effective weak angle `SW = sin²(theta_eff)`,
and vector form factor `FV` at three SM precision selections. The SMEFT input
is held fixed: `CphiWB = 0.01`, all other Wilson coefficients zero, and
`Lambda = 1000 GeV`. The run on 1 December 2026 completed successfully;
all nine printed real parts were finite, and each form factor differed
between LO, NLO and NNLO.

## Captured output

The following is the complete standard output, including the example's
12 significant digit formatting. Standard error was empty and the exit
status was zero.

```text
Electron SM + SMEFT form factors: CphiWB = 0.01, Lambda = 1000 GeV
NNLO includes the selected higher-loop terms in SMNNLO.
SM precision        FA                  SW                  FV
LO                  0.0331555360509     0.222731593641      0.000394453261336
NLO                 0.0343496023867     0.231785987451      0.000182327828581
NNLO                0.0345765086119     0.230910610051      0.000206768785665
```

## Meaning of the precision selection

Each value is the requested **SM plus SMEFT prediction**, not the difference
from an SM baseline. The three columns are dimensionless. The example
prints their real parts.

| Row | Axial class | Weak angle class | Vector class |
|---|---|---|---|
| LO | `FA_smeft<FA_SMLO>` | `SW_smeft<SW_SMLO>` | `FV_smeft<FV_SMLO>` |
| NLO | `FA_smeft<FA_SMNLO>` | `SW_smeft<SW_SMNLO>` | `FV_smeft<FV_SMNLO>` |
| NNLO | `FA_smeft<FA_SMNNLO>` | `SW_smeft<SW_SMNNLO>` | `FV_smeft<FV_SMNNLO>` |

The template argument selects the SM contribution. The direct SMEFT vertex
correction stays at tree-level dimension six in every row. The classes
named `SMNNLO` include selected higher-loop SM terms, as indicated in the
output. `FV_smeft` uses SMEFT FA/SW helpers at its selected SM precision.
Changing a template argument does not add SMEFT loop corrections.

`SMval` first converts the supplied running-width W/Z masses and widths to
their pole values. `SMEFTInput` then copies those values and keeps them
fixed for every precision selection. This example does not solve a Gmu
W-mass equation. The displayed differences therefore compare form-factor
precision at one mass point.

## Complete input point

Masses and widths below are in GeV. The W/Z entries are the running-width
inputs before `SMval` conversion.

| Input | Value |
|---|---:|
| `al` (alpha) | `1 / 137.03599976` |
| `als` (alpha_s) | `0.1179` |
| `Delal` (DeltaAlpha) | `0.059` |
| `MW`, `GamW` | `80.377`, `2.085` |
| `MZ`, `GamZ` | `91.1876`, `2.4952` |
| `MH`, `MT` | `125.1`, `172.5` |
| `MB`, `MC` | `2.87`, `0.652` |
| `ML` (tau) | `1.777` |
| `ME`, `MM`, `MU`, `MD`, `MS` | `0` |
| External fermion | Electron, `Fermion::ELE` |
| `CphiWB` | `0.01` |
| All other Wilson coefficients | `0` |
| `Lambda` | `1000 GeV` |

## Reproduce the output

From the repository root:

```sh
cmake -S . -B build/release -DCMAKE_BUILD_TYPE=Release -DGRIFFIN_BUILD_EXAMPLES=ON
cmake --build build/release --target smeft_form_factors -j4
./build/release/examples/smeft_form_factors
```

The captured run used Apple Clang 16.0.0 on arm64 macOS and the Release
library in `build/integer-compat-check/build`. The raw stdout/stderr are
retained locally in `build/report-check/smeft_form_factors.stdout` and
`build/report-check/smeft_form_factors.stderr`; the complete output above
is included in the repository. Small final-digit differences may occur
with a different compiler or platform.

The example itself rejects nonfinite output and identical results between
precision selections at this point. It also runs as
`test_smeft_form_factors` when both `BUILD_TESTING` and
`GRIFFIN_BUILD_EXAMPLES` are enabled. The numerical prescription is detailed
in the [implementation guide](../SMEFT_IMPLEMENTATION.md#direct-z-fermion-shifts).
