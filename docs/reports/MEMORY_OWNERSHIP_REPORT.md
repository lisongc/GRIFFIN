# Memory ownership improvement report

Verified on 2026-12-01 against GRIFFIN v1.1.1 commit
[`a18f53830283a78155750a23a3594ada8de4c074`](https://github.com/lisongc/GRIFFIN/tree/a18f53830283a78155750a23a3594ada8de4c074).

The current implementation releases the helper objects owned by `FV_SMLO`,
`FV_SMNLO`, `FV_SMNNLO`, and numerically constructed `matel` objects. These
allocations remained unreleased in v1.1.1. Copies now have independent owned
state, moves transfer ownership, and externally supplied inputs and form
factors remain borrowed.

## What changed

In the original [classes.h](https://github.com/lisongc/GRIFFIN/blob/a18f53830283a78155750a23a3594ada8de4c074/classes.h),
`FV_SMLO` allocated two helpers with `new` and had no destructor to release
them. The NLO constructor overwrote those pointers with another pair; the
NNLO constructor repeated this step. One NNLO construction therefore left
six allocations unreleased. Implicit copies also shared these pointers.

The current [core classes](../../include/griffin/core/classes.h),
[NLO classes](../../include/griffin/sm/EWPOZ.h), and
[NNLO classes](../../include/griffin/sm/EWPOZ2.h) use `std::unique_ptr` and
construct only the pair required by the selected perturbative order. Virtual
`clone()` methods preserve that order when copying. Copy assignment completes
both allocations before replacing existing state; moves transfer the pair
without allocating.

The original numeric `matel` constructor allocated four `psobsfix` objects
without owning storage to release them. The current class owns these four
objects separately from its non-owning form-factor views. Numeric copies
duplicate the values and rebind the views. The constructor accepting existing
form factors still borrows them, and its copies preserve those external
bindings. Assignment handles changes between owned and borrowed modes.

`psobs` now has a virtual destructor, so deleting an observable through its
base pointer releases its owned helpers. `inval` also has a virtual destructor.
Inputs remain borrowed; they and any external form factors must outlive the
observables using them. Reassign moved-from observables before evaluating them.

## Measured allocation changes

A construction/destruction harness compiled with Apple Clang 16.0.0,
`-std=c++11 -O0`, on macOS arm64 counted requested C++ allocation payloads.
The original three class headers were verified byte-for-byte against the
commit above. Each measured interval constructed and destroyed one stack
object; input setup, numerical evaluation, and reporting were excluded.

| Object / construction mode | v1.1.1 allocated / released blocks | Current allocated / released blocks | v1.1.1 unreleased payload | Current unreleased payload |
| --- | ---: | ---: | ---: | ---: |
| `FV_SMLO` | 2 / 0 | 2 / 2 | 48 bytes | 0 bytes |
| `FV_SMNLO` | 4 / 0 | 2 / 2 | 96 bytes | 0 bytes |
| `FV_SMNNLO` | 6 / 0 | 2 / 2 | 144 bytes | 0 bytes |
| `matel`, numeric values | 4 / 0 | 4 / 4 | 96 bytes | 0 bytes |
| `matel`, borrowed form factors | 0 / 0 | 0 / 0 | 0 bytes | 0 bytes |

Repeating each case 10,000 times gave the same per-object counts. In particular,
10,000 NNLO vector form factors left 60,000 blocks, totaling 1,440,000 payload
bytes, unreleased in v1.1.1; the current implementation allocated and released
20,000 blocks with zero retained payload.

These are requested allocation sizes on this toolchain, excluding allocator
overhead and the harness bookkeeping. They are not resident-memory or timing
measurements, and do not establish that every library operation is leak-free.

## Regression and sanitizer checks

[test_fv_ownership.cc](../../tests/test_fv_ownership.cc) covers LO, NLO, and
NNLO destruction, independent copies, moves, setters, borrowed inputs,
polymorphic deletion, and allocation-failure cleanup. Its frozen pre-repair
predictions check that ownership changes preserve the tested numerical results
and error estimates.

[test_matel_ownership.cc](../../tests/test_matel_ownership.cc) covers `matel`,
`mat_SMNNLO`, `mat_SMaas`, and `mat_SMNNLO2`. It checks numeric and borrowed
construction, copying and moving, mode changes, external-object lifetimes,
polymorphic deletion, and failures at each of the four allocations. Existing
numerical expectations and tolerances were retained for this report. The test
documents that its NNLO2 reference was previously updated for a separate
upstream physics change; it is not evidence that all versions have identical
physics predictions.

A fresh Debug build using Apple Clang 16 on arm64 passed both ownership tests
with AddressSanitizer and UndefinedBehaviorSanitizer: **2/2 passed**, with no
sanitizer diagnostics in the captured log. LeakSanitizer was not run or claimed.
To reproduce these checks from the repository root:

```sh
cmake -S . -B build/report-check/sanitize -DCMAKE_BUILD_TYPE=Debug \
  -DBUILD_TESTING=ON -DGRIFFIN_BUILD_EXAMPLES=OFF \
  -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer" \
  -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined"
cmake --build build/report-check/sanitize --target test_fv_ownership test_matel_ownership
ctest --test-dir build/report-check/sanitize \
  -R '^test_(fv|matel)_ownership$' --output-on-failure
```

## Local evidence

The following artifacts are in the ignored `build/` directory and are not
included in a normal Git upload:

- Allocation harness: `build/report-check/ownership_allocations.cc`;
  v1.1.1 measurements: `build/report-check/ownership_old.csv`;
  current measurements: `build/report-check/ownership_current.csv`.
- Manifest: `build/report-check/ownership_manifest.json`, containing
  compiler details, header verification, and SHA-256 hashes of the measured
  sources, libraries, and results.
- Sanitizer configuration: `build/report-check/sanitize-configure.log`;
  build log: `build/report-check/sanitize-build.log`;
  test log: `build/report-check/sanitize-tests.log`.

The allocation comparison used the existing unmodified v1.1.1 archive in
`build/upload-check/v111-examples/original-build/` and the current archive in
`build/integer-compat-check/build/`. No production code, existing tests, or
original examples were changed to produce this report.
