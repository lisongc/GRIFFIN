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
add_installed_test(installed_bhabha_cross_section test_bhabha_cross_section.cc)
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
  const std::array<griffin::Cplx,6> amplitudes={{1.0,0.0,0.0,0.0,0.0,0.0}};
  const double result=griffin::differentialCrossSectionFromAmplitudes(
      amplitudes,griffin::Fermion::ELE,griffin::Fermion::MUO,
      32.0*Pi,0.0);
  return std::abs(result-1.0)<1.0e-14 ? 0 : 1;
}
]=])
add_installed_test(installed_tools_cross_section "${CMAKE_CURRENT_BINARY_DIR}/tools_cross_section.cc")

# Input classes select the electroweak inputs and compile without the umbrella.
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/electroweak_inputs.cc" [=[
#include <griffin/smeft/SMEFTval.h>
#include <griffin/smeft/SMEFTval.h>
#include <griffin/smeft/SMEFTvalG.h>
#include <griffin/sm/SMval.h>
#include <type_traits>
int main()
{
  using namespace griffin;
  static_assert(std::is_base_of<inval,SMEFTInput>::value,
                "SMEFT inputs must implement the ordinary input interface");
  static_assert(std::is_base_of<SMEFTInput,SMEFTval>::value,
                "direct-mass input must retain the SMEFT coefficients");
  static_assert(std::is_base_of<SMEFTInput,SMEFTvalGmu>::value,
                "Gmu input must retain the SMEFT coefficients");
  SMEFTval direct;
  SMval sm;
  for(inval* input : {static_cast<inval*>(&direct),static_cast<inval*>(&sm)})
  {
    input->set(MW,80.377); input->set(GamW,2.085);
    input->set(MZ,91.1876); input->set(GamZ,2.4952);
    input->set(MW,80.4);
  }
  direct.setLambdaGeV(1000.0);
  direct.set(SMEFTPar::CphiWB, 0.01);
  for(InputPar parameter : {MWc,GamWc,MZc,GamZc})
    if(direct.get(parameter)!=sm.get(parameter)) return 1;
  return 0;
}
]=])
add_installed_test(installed_electroweak_inputs "${CMAKE_CURRENT_BINARY_DIR}/electroweak_inputs.cc")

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
      griffin::Current::VEC,griffin::Current::AXV,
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
  coefficients.set(griffin::Wilson4::Cee, one,one,two,two,0.2);
  const auto contact=griffin::fourFermionContactAmplitude(
      Fermion::ELE,Fermion::MUO,Current::VEC,Current::VEC,coefficients);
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
    namespace label_adl {
    static_assert(std::is_same<decltype(index(griffin::MZ)),int>::value
      && std::is_same<decltype(index(griffin::ELE)),int>::value
      && std::is_same<decltype(index(griffin::VEC)),int>::value,
      "index is found through argument-dependent lookup for every label type");
    static_assert(std::is_same<decltype(isNeutrino(griffin::NUE)),bool>::value,
      "isNeutrino is found through argument-dependent lookup");
    }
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
    static_assert(std::is_same<decltype(MZ),InputPar>::value,
      "MZ is an input enumerator");
    static_assert(std::is_same<decltype(ELE),Fermion>::value,
      "ELE is a particle enumerator");
    static_assert(std::is_same<decltype(VEC),Current>::value,
      "VEC is a current enumerator");
    static_assert(MZ==InputPar::MZ && ELE==Fermion::ELE
      && VEC==Current::VEC && AXV==Current::AXV
      && SCA==Current::SCA && PSC==Current::PSC,
      "scoped and unscoped label names agree");
    static_assert(VEC==0 && AXV==1 && SCA==2 && PSC==3,
      "current codes retain their legacy values");
    static_assert(GWc==InputPar::GamWc && GZc==InputPar::GamZc,
      "alternate width aliases retain their values");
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

# Coefficient rank belongs to the selector type, and SM input access remains
# visible alongside all three Wilson overloads.
function(check_wilson_selectors)
  include(CheckCXXSourceCompiles)
  set(CMAKE_CXX_STANDARD 11)
  set(CMAKE_CXX_STANDARD_REQUIRED ON)
  set(CMAKE_CXX_EXTENSIONS OFF)
  set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
  set(CMAKE_REQUIRED_INCLUDES ${public_include_dirs})
  check_cxx_source_compiles([=[
    #include <griffin/smeft/SMEFTInput.h>
    #include <type_traits>
    using namespace griffin;
    static_assert(!std::is_convertible<SMEFTPar,int>::value
        && !std::is_convertible<Wilson2,int>::value
        && !std::is_convertible<Wilson4,int>::value,
        "Wilson selectors must not dispatch to integer SM inputs");
    double access(SMEFTInput& input) {
      const auto g=Generation::first;
      input.set(MZ,91.0); input.set(static_cast<int>(MW),80.0);
      input.set(SMEFTPar::CphiWB,.1);
      input.set(Wilson2::Cphil3,g,g,.2);
      input.set(Wilson4::Cll,g,g,g,g,.3);
      return input.get(MZ)+input.get(static_cast<int>(MW))
          +input.get(SMEFTPar::CphiWB)+input.get(Wilson2::Cphil3,g,g)
          +input.get(Wilson4::Cll,g,g,g,g);
    }
    ]=] GRIFFIN_WILSON_SELECTORS_COMPILE)
  if(NOT GRIFFIN_WILSON_SELECTORS_COMPILE)
    message(FATAL_ERROR "Installed generic Wilson API did not compile")
  endif()
  function(check_rejected_wilson_call name expression)
    check_cxx_source_compiles("#include <griffin/smeft/SMEFTInput.h>
      using namespace griffin;
      void rejected(SMEFTInput& input) {
        const auto g=Generation::first;
        ${expression};
      }" ${name})
    if(${name})
      message(FATAL_ERROR "Invalid Wilson access compiled: ${expression}")
    endif()
  endfunction()
  check_rejected_wilson_call(GRIFFIN_SCALAR_WITH_FLAVORS_COMPILES
    "input.get(SMEFTPar::CphiD,g,g)")
  check_rejected_wilson_call(GRIFFIN_MATRIX_WITHOUT_FLAVORS_COMPILES
    "input.set(Wilson2::Cphil3,.2)")
  check_rejected_wilson_call(GRIFFIN_MATRIX_WITH_FOUR_FLAVORS_COMPILES
    "input.set(Wilson2::Cphil3,g,g,g,g,.2)")
  check_rejected_wilson_call(GRIFFIN_TENSOR_WITH_TWO_FLAVORS_COMPILES
    "input.get(Wilson4::Cll,g,g)")
  check_rejected_wilson_call(GRIFFIN_NAMED_WILSON_SETTER_COMPILES
    "input.setCphiWB(.2)")
  check_rejected_wilson_call(GRIFFIN_NAMED_WILSON_GETTER_COMPILES
    "input.CphiD()")
endfunction()
check_wilson_selectors()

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
    double publicAccessor(const Input& input) { return input.get(griffin::SMEFTPar::CphiD); }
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
  foreach(module_header SMEFTInput SMEFTval SMEFTvalG EWPO_smeft xsc_smeft)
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
    file(READ "${header}" header_contents)
    if(header_contents MATCHES "EWInputScheme|ewInputSchemeName")
      message(FATAL_ERROR "Retired input-scheme selector is still installed: ${header}")
    endif()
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
