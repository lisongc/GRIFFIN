# Purpose: build standalone headers and programs for external users against an installed
# GRIFFIN package, checking its public layout and private implementation boundary.
# Authors: Jackson Wallace and Lisong Chen.
# Last updated: 2026-11-16.

cmake_minimum_required(VERSION 3.20)
project(griffin_installed_api_smoke LANGUAGES CXX)

find_package(GRIFFIN 1.1 CONFIG REQUIRED)
if(TARGET GRIFFIN::legacy)
  message(FATAL_ERROR "Retired legacy target is still exported")
endif()

enable_testing()
function(add_installed_test target)
  add_executable(${target} ${ARGN})
  target_link_libraries(${target} PRIVATE GRIFFIN::griffin)
  set_target_properties(${target} PROPERTIES CXX_EXTENSIONS OFF)
  add_test(NAME ${target} COMMAND ${target})
endfunction()

add_installed_test(installed_smeft_example smeft_example.cc)
add_installed_test(installed_public_api test_public_api.cc)
add_installed_test(installed_partonic_amplitudes test_partonic_amplitudes.cc)
add_installed_test(installed_smeft_valg test_smeft_valg.cc)
add_installed_test(installed_smeft_templates test_smeft_templates.cc)

# An external user including tools.h must be able to use the amplitude-to-cross-section
# utility without including any SMEFT header or constructing a helper class.
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/tools_cross_section.cc" [=[
#include <griffin/core/tools.h>
#include <cmath>
// Instantiate the SM result object using only its own public header.
double squareMatrix(const griffin::matel& matrix)
{ return griffin::DifferentialCrossSection<griffin::matel>(matrix).result(); }
int main()
{
  const std::array<griffin::Cplx,4> amplitudes={{1.0,0.0,0.0,0.0}};
  const double result=griffin::differentialCrossSectionFromAmplitudes(
      amplitudes,griffin::Fermion::ELE,griffin::Fermion::MUO,
      32.0*Pi,0.0);
  return std::abs(result-1.0)<1.0e-14 ? 0 : 1;
}
]=])
add_installed_test(installed_tools_cross_section "${CMAKE_CURRENT_BINARY_DIR}/tools_cross_section.cc")

# The scheme belongs to the unified SMEFT input header and compiles on its own.
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/electroweak_scheme.cc" [=[
#include <griffin/smeft/SMEFTInput.h>
#include <griffin/smeft/SMEFTInput.h>
#include <cstring>
#include <type_traits>
int main()
{
  using griffin::EWInputScheme;
  static_assert(std::is_base_of<griffin::inval,griffin::SMEFTInput>::value,
                "SMEFT inputs must implement the ordinary input interface");
  return std::strcmp(griffin::ewInputSchemeName(EWInputScheme::AlphaMWMZ),"{alpha, MW, MZ}")
      || std::strcmp(griffin::ewInputSchemeName(EWInputScheme::GmuAlphaMZ),"{Gmu, alpha, MZ}");
}
]=])
add_installed_test(installed_electroweak_scheme "${CMAKE_CURRENT_BINARY_DIR}/electroweak_scheme.cc")

# Check the two physics headers independently of the umbrella header.
# Separate translation units catch dependencies hidden by the umbrella header.
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/ewpo_selection.cc" [=[
// Purpose: verify standalone electroweak precision templates.
// Authors: Jackson Wallace and Lisong Chen. Last updated: 2026-11-16.
#include <griffin/smeft/EWPO_smeft.h>
#ifdef GRIFFIN_SMEFT_CALCULATOR_H
#error electroweak templates must not include the retired calculator
#endif
// Instantiate the form factors without relying on the umbrella or xsc header.
griffin::Cplx selectedPole(const griffin::SMEFTInput& point)
{
  griffin::FA_smeft<griffin::FA_SMLO> fa(griffin::Fermion::MUO,point);
  griffin::SW_smeft<griffin::SW_SMNLO> sw(griffin::Fermion::MUO,point);
  griffin::FV_smeft<> fv(griffin::Fermion::MUO,point);
  return fa.result()+sw.result()+fv.result();
}

]=])
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/scattering_requests.cc" [=[
// Purpose: verify precision matrices and contacts from xsc_smeft.h alone.
// Authors: Jackson Wallace and Lisong Chen. Last updated: 2026-11-16.
#include <griffin/smeft/xsc_smeft.h>
#ifdef GRIFFIN_SMEFT_CALCULATOR_H
#error scattering templates must not include the retired calculator
#endif
#include <cmath>
griffin::Cplx selectedMatrix(const griffin::SMEFTInput& point,
                            const griffin::psobs& fa,const griffin::psobs& sw)
{
  const griffin::matsmeft<> matrix(
      griffin::Fermion::ELE,griffin::Fermion::MUO,
      griffin::Current::vector,griffin::Current::axial,
      fa,fa,sw,sw,10000.0,0.2,point);
  return matrix.result();
}
int main()
{
  using griffin::Fermion;
  using griffin::Current;
  griffin::SMEFTInput coefficients;
  coefficients.setLambdaGeV(1000.0);
  const auto one=griffin::Generation::first;
  const auto two=griffin::Generation::second;
  coefficients.setCee(one,one,two,two,0.2);
  const auto contact=griffin::fourFermionContactAmplitude(
      Fermion::ELE,Fermion::MUO,Current::vector,Current::vector,coefficients);
  return std::abs(contact-0.25*0.2/1.0e6)<1.0e-20 ? 0 : 1;
}
]=])
add_installed_test(installed_smeft_physics_headers
  "${CMAKE_CURRENT_BINARY_DIR}/ewpo_selection.cc"
  "${CMAKE_CURRENT_BINARY_DIR}/scattering_requests.cc")

# Every installed header must compile on its own and be safe to include twice.
# These translation units have access only to the package's installed include
# directory, never to the original source or private expression/grid paths.
get_target_property(public_include_dirs GRIFFIN::griffin INTERFACE_INCLUDE_DIRECTORIES)

# Verify ordinary enum labels, typed constructors and integer input access.
function(check_typed_labels)
  include(CheckCXXSourceCompiles)
  set(CMAKE_CXX_STANDARD 11)
  set(CMAKE_CXX_STANDARD_REQUIRED ON)
  set(CMAKE_CXX_EXTENSIONS OFF)
  set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
  set(CMAKE_REQUIRED_INCLUDES ${public_include_dirs})
  check_cxx_source_compiles([=[
    #include <griffin/sm/SMvalG.h>
    #include <griffin/sm/EWPOZ2.h>
    #include <griffin/sm/xscnnlo2.h>
    #include <type_traits>
    #include <vector>
    using namespace std;
    using namespace griffin;
    static_assert(std::is_same<decltype(static_cast<double (inval::*)(InputPar) const>(&inval::get)),
      double (inval::*)(InputPar) const>::value, "get retains InputPar");
    static_assert(std::is_same<decltype(static_cast<void (inval::*)(InputPar,double)>(&inval::set)),
      void (inval::*)(InputPar,double)>::value, "set retains InputPar");
    static_assert(std::is_same<decltype(static_cast<double (inval::*)(int) const>(&inval::get)),
      double (inval::*)(int) const>::value, "get accepts integers");
    static_assert(std::is_same<decltype(static_cast<void (inval::*)(int,double)>(&inval::set)),
      void (inval::*)(int,double)>::value, "set accepts integers");
    static_assert(std::is_convertible<InputPar,int>::value
      && std::is_convertible<Fermion,int>::value && std::is_convertible<Current,int>::value,
      "ordinary enum labels support existing integer declarations");
    vector<int> flavors={ELE,NUE,UQU,DQU,BQU};
    static_assert(std::is_same<decltype(MZ),const InputPar>::value,
      "MZ is a typed input constant");
    static_assert(std::is_same<decltype(ELE),const Fermion>::value,
      "ELE is a typed particle constant");
    static_assert(std::is_same<decltype(VEC),const Current>::value,
      "VEC is a typed current constant");
    static_assert(std::is_constructible<FA_SMNNLO,Fermion,const inval&>::value,
      "form factors accept Fermion");
    static_assert(!std::is_constructible<FA_SMNNLO,int,const inval&>::value,
      "form-factor constructors require Fermion labels");
    static_assert(std::is_constructible<mat_SMNNLO2,Fermion,Fermion,Current,Current,
      const psobs&,const psobs&,const psobs&,const psobs&,double,double,
      const inval&>::value, "matrix elements accept typed labels");
    static_assert(!std::is_constructible<mat_SMNNLO2,int,int,int,int,
      const psobs&,const psobs&,const psobs&,const psobs&,double,double,
      const inval&>::value, "matrix constructors reject integer labels");
    static_assert(!std::is_constructible<mat_SMNNLO2,Fermion,int,Current,int,
      const psobs&,const psobs&,const psobs&,const psobs&,double,double,
      const inval&>::value, "matrix constructors reject mixed integer and enum labels");
    #if defined(MW) || defined(MZ) || defined(MWc) || defined(MZc) \
        || defined(ELE) || defined(VEC)
    #error labels must not be preprocessor macros
    #endif
    ]=] GRIFFIN_TYPED_LABEL_API_COMPILES)
  if(NOT GRIFFIN_TYPED_LABEL_API_COMPILES)
    message(FATAL_ERROR "Installed typed-label API probe did not compile")
  endif()
endfunction()
check_typed_labels()

# The input header is installed, but its particle-to-coefficient lookup is
# not an API callable by external users. Compile-only probes distinguish access
# rejection from link errors. The public probe checks the same include
# environment before the three deliberately rejected private accesses.
function(check_private_input_lookup)
  include(CheckCXXSourceCompiles)
  set(CMAKE_CXX_STANDARD 11)
  set(CMAKE_CXX_STANDARD_REQUIRED ON)
  set(CMAKE_CXX_EXTENSIONS OFF)
  set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
  set(CMAKE_REQUIRED_INCLUDES ${public_include_dirs})
  check_cxx_source_compiles("#include <griffin/smeft/SMEFTInput.h>
    using Input = griffin::SMEFTInput;
    double (Input::*publicAccessor)() const = &Input::CphiD;
    " GRIFFIN_PUBLIC_INPUT_ACCESS_COMPILES)
  if(NOT GRIFFIN_PUBLIC_INPUT_ACCESS_COMPILES)
    message(FATAL_ERROR "Public input-access control probe did not compile")
  endif()
  check_cxx_source_compiles("#include <griffin/smeft/SMEFTInput.h>
    auto privateLookup = &griffin::SMEFTInput::lookupFermion;
    " GRIFFIN_PRIVATE_LOOKUP_ACCESS_COMPILES)
  check_cxx_source_compiles("#include <griffin/smeft/SMEFTInput.h>
    using PrivateInfo = griffin::SMEFTInput::FermionInfo;
    " GRIFFIN_PRIVATE_FERMION_INFO_ACCESS_COMPILES)
  check_cxx_source_compiles("#include <griffin/smeft/SMEFTInput.h>
    using PrivateCategory = griffin::SMEFTInput::FermionCategory;
    " GRIFFIN_PRIVATE_FERMION_CATEGORY_ACCESS_COMPILES)
  if(GRIFFIN_PRIVATE_LOOKUP_ACCESS_COMPILES
      OR GRIFFIN_PRIVATE_FERMION_INFO_ACCESS_COMPILES
      OR GRIFFIN_PRIVATE_FERMION_CATEGORY_ACCESS_COMPILES)
    message(FATAL_ERROR "The internal fermion lookup became public")
  endif()
endfunction()
check_private_input_lookup()

set(header_check_sources)
foreach(include_dir IN LISTS public_include_dirs)
  if(NOT IS_DIRECTORY "${include_dir}/griffin")
    continue()
  endif()
  if(EXISTS "${include_dir}/griffin/core/FermionPairCrossSection.h")
    message(FATAL_ERROR "Retired cross-section helper header is still installed")
  endif()
  # Check the exported layout as well as compilation. A successful build
  # must not conceal leftover copies at retired SMEFT paths.
  file(GLOB root_headers RELATIVE "${include_dir}/griffin"
    "${include_dir}/griffin/*.h")
  if(NOT "${root_headers}" STREQUAL "SMEFT.h")
    message(FATAL_ERROR "Expected only SMEFT.h at installed include root: ${root_headers}")
  endif()
  if(EXISTS "${include_dir}/griffin/legacy")
    message(FATAL_ERROR "Retired forwarding headers are still installed")
  endif()
  foreach(module_header SMEFTInput SMEFTvalG EWPO_smeft xsc_smeft)
    if(NOT EXISTS "${include_dir}/griffin/smeft/${module_header}.h")
      message(FATAL_ERROR "Missing installed SMEFT module header: ${module_header}.h")
    endif()
  endforeach()
  if(EXISTS "${include_dir}/griffin/smeft/SMEFTCalculator.h")
    message(FATAL_ERROR "Retired SMEFT calculator header is still installed")
  endif()
  if(EXISTS "${include_dir}/griffin/smeft/InputPoint.h")
    message(FATAL_ERROR "Separate InputPoint header is still installed")
  endif()
  if(EXISTS "${include_dir}/griffin/smeft/WMassSolution.h")
    message(FATAL_ERROR "Retired WMassSolution header is still installed")
  endif()
  if(EXISTS "${include_dir}/griffin/smeft/Observables.h")
    message(FATAL_ERROR "Old SMEFT observable header is still installed")
  endif()
  if(EXISTS "${include_dir}/griffin/sm/ElectroweakSetup.h")
    message(FATAL_ERROR "Retired electroweak setup header is still installed")
  endif()
  if(EXISTS "${include_dir}/griffin/smeft/ElectroweakSetup.h")
    message(FATAL_ERROR "Old SMEFT electroweak setup header is still installed")
  endif()
  file(GLOB_RECURSE retired_scheme_headers "${include_dir}/griffin/*EWInputScheme.h")
  if(retired_scheme_headers)
    message(FATAL_ERROR "Separate input-scheme header is still installed: ${retired_scheme_headers}")
  endif()
  file(GLOB_RECURSE public_headers "${include_dir}/griffin/*.h")
  foreach(header IN LISTS public_headers)
    file(RELATIVE_PATH relative_header "${include_dir}" "${header}")
    string(MAKE_C_IDENTIFIER "${relative_header}" identifier)
    set(source "${CMAKE_CURRENT_BINARY_DIR}/header_${identifier}.cc")
    file(WRITE "${source}" "#include <${relative_header}>\n#include <${relative_header}>\n")
    file(APPEND "${source}" "#ifdef GRIFFIN_SMEFT_CALCULATOR_H\n#error the retired calculator must not be exported\n#endif\n")
    list(APPEND header_check_sources "${source}")
  endforeach()
endforeach()
if(NOT header_check_sources)
  message(FATAL_ERROR "Installed package exports no public headers")
endif()
add_library(installed_header_checks OBJECT ${header_check_sources})
target_link_libraries(installed_header_checks PRIVATE GRIFFIN::griffin)
set_target_properties(installed_header_checks PROPERTIES CXX_EXTENSIONS OFF)
