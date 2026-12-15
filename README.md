<!--
File: README.md
Purpose: Introduce GRIFFIN, its build and its documentation.
Authors (merged-version documentation): Jackson Wallace and Lisong Chen
Last updated: 2026-12-15
-->

# GRIFFIN

GRIFFIN (Gauge-invariant Resonance In Four-Fermion INteractions) is a C++
library for electroweak observables and fermion scattering near and away
from the Z resonance. It calculates form factors, Z partial widths, the
W mass from $G_\mu$, complex scattering amplitudes and unpolarized
differential cross sections.

The Standard Model (SM) and Standard Model Effective Field Theory (SMEFT)
interfaces share the same workflow. Choose the electroweak inputs and the
SM precision, construct the observable, then call `result()`.

- The [user guide](docs/USER_GUIDE.md) covers inputs, worked examples,
  precision choices and the supported processes.
- The [SMEFT implementation](docs/SMEFT_IMPLEMENTATION.md) gives the Wilson
  coefficient conventions, mass equation, vertex shifts, four-fermion matching
  and [Bhabha amplitudes](docs/SMEFT_IMPLEMENTATION.md#charged-lepton-bhabha-matching)
  for electrons, muons and taus.

## Build the examples

With CMake 3.20 or later and a C++11 compiler, start at the repository root.

```sh
cd examples
cmake .
cmake --build .
```

This builds the library and all four examples. To build only `libgriffin.a`,
run the two CMake commands in the repository root.

| Example | What it calculates |
|---|---|
| [sm_ewpo](examples/sm_ewpo.cc) | $\Delta r$, electron form factors, 11 partial Z widths and their sum |
| [smeft_ewpo](examples/smeft_ewpo.cc) | The W mass at three SM orders of $\Delta r$ and electron form factors for supplied and predicted W masses, with seven nonzero Wilson coefficients |
| [sm_xsc](examples/sm_xsc.cc) | Muon-pair production from electron or up-quark beams and electron Bhabha scattering |
| [smeft_xsc](examples/smeft_xsc.cc) | Bottom-pair production, Bhabha scattering and partonic Drell–Yan production of muon pairs, each compared with the zero-coefficient result |

Both scattering programs print amplitudes in $\mathrm{GeV}^{-2}$ and
$d\sigma/d\cos\theta$ in pb at $\sqrt{s}=120$ GeV and $\cos\theta=0.2$.
Quark-beam results are partonic. Hadronic predictions require convolution
with parton distribution functions.

## Use from another project

Place the GRIFFIN source tree in a subdirectory named `griffin/` in your
project. Save this program as `main.cc` in your project root. It
prints the real part of the electron axial form factor at tree level with
one nonzero Wilson coefficient. Masses, widths and the EFT scale are in GeV.

```cpp
#include <SMEFT.h>
#include <iostream>

int main() {
    using namespace griffin;
    SMEFTval input;
    input.set(al, 1.0 / 137.03599976);
    input.set(MW, 80.377);
    input.set(GamW, 2.085);
    input.set(MZ, 91.1876);
    input.set(GamZ, 2.4952);
    input.setLambdaGeV(1000.0);
    input.set(CphiWB, 0.01);

    FA_smeft<FA_SMLO> axial(ELE, input);
    std::cout << axial.result().real() << '\n';
}
```

Use the following `CMakeLists.txt` alongside `main.cc`.

```cmake
cmake_minimum_required(VERSION 3.20)
project(my_analysis LANGUAGES CXX)
add_subdirectory(griffin)
add_executable(my_analysis main.cc)
target_link_libraries(my_analysis PRIVATE GRIFFIN::griffin)
```

From your project root, build and run the program. It should print
approximately `0.0331555`.

```sh
cmake .
cmake --build .
./my_analysis
```

## References, license and contacts

- Please cite the [GRIFFIN paper](https://arxiv.org/abs/2211.16272) in research.
- [GRIFFIN manual](https://github.com/lisongc/GRIFFIN_manual)
- [Upstream v1.2 SM implementation](https://github.com/lisongc/GRIFFIN/tree/56fc36fb6933f0002540a17f6be15c5b35fc3f00)

The authors consent to external users using, reproducing, forking and
distributing this repository's content with appropriate citation.

- Jackson Wallace: ejw108@pitt.edu
- Ayres Freitas: afreitas@pitt.edu
- Lisong Chen: lichen@uni-mainz.de
