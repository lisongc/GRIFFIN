/*
  File: test_public_api.cc
  Purpose: Test the public entry header, scheme inputs, local contacts and
           amplitude-to-cross-section conversion, including rejected inputs.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-11-17
*/

// Public input/precision templates and full-square algebra tests.
#include "template_observables.h"
#include "gmu_equation_check.h"
#include "griffin/SMEFT.h"
#include "griffin/SMEFT.h" // the entry header must be safe to include twice
#include "griffin/sm/EWPOZ2.h"
#include "griffin/sm/deltar.h"
#include "griffin/core/tools.h"
#include "griffin/sm/xscnnlo.h"
#include "griffin/smeft/xsc_smeft.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

using namespace griffin;

namespace {

static_assert(std::is_base_of<inval,SMEFTInput>::value,
    "SMEFT inputs must support ordinary SM consumers");
static_assert(std::is_base_of<SMEFTInput,SMEFTvalGmu>::value,
    "derived Gmu input must keep one unified parameter point");
static_assert(std::is_constructible<FA_smeft<>,Fermion,const SMEFTInput&>::value,
    "SMEFT form factors accept the unified input directly");
static_assert(std::is_constructible<SW_smeft<>,Fermion,const SMEFTInput&>::value,
    "SMEFT weak angles accept the unified input directly");
static_assert(std::is_same<matsmeft<>,matsmeft<mat_SMNNLO> >::value,
    "the default SMEFT matrix selects mat_SMNNLO");

void require(bool condition, const std::string& message)
{ if(!condition) throw std::runtime_error(message); }

void close(Cplx actual, Cplx expected, const std::string& message)
{
  if(!std::isfinite(real(actual)) || !std::isfinite(imag(actual))
      || std::abs(actual-expected)
          > 1.0e-15+3.0e-12*std::max(std::abs(actual),std::abs(expected)))
    throw std::runtime_error(message);
}

template<typename Callable>
void rejects(const Callable& call, const std::string& message)
{
  try { call(); }
  catch(const std::exception&) { return; }
  throw std::runtime_error(message);
}

SMval makeInput()
{
  SMval input;
  input.set(InputPar::MZ,91.1876);
  input.set(InputPar::MW,80.377);
  input.set(InputPar::GamZ,2.4952);
  input.set(InputPar::GamW,2.085);
  input.set(InputPar::al,1.0/137.03599976);
  input.set(InputPar::als,0.1179);
  input.set(InputPar::MH,125.1);
  input.set(InputPar::MT,172.5);
  input.set(InputPar::MB,2.87);
  input.set(InputPar::MC,0.652);
  input.set(InputPar::ML,1.777);
  input.set(InputPar::MS,0.0);
  input.set(InputPar::MU,0.0);
  input.set(InputPar::MD,0.0);
  input.set(InputPar::MM,0.0);
  input.set(InputPar::ME,0.0);
  input.set(InputPar::Delal,0.059);
  input.set(InputPar::Gmu,1.166379e-5);
  return input;
}

void testInputsAndTemplates()
{
  const SMval direct=makeInput();
  const SMvalGmu derived(direct);
  SMEFTInput zero;
  zero.setLambdaGeV(1000.0);
  for(EWInputScheme scheme : {EWInputScheme::AlphaMWMZ,EWInputScheme::GmuAlphaMZ})
  {
    // Inline SM responses must keep their pole-mass slots even when the
    // umbrella also makes the running-width input classes available.
    const inval& input=scheme==EWInputScheme::AlphaMWMZ
        ? static_cast<const inval&>(direct) : derived;
    const double mw=input.get(InputPar::MWc);
    const double mz=input.get(InputPar::MZc);
    const double rho=delrho2a2(&input);
    close(SW_SMNNLO(Fermion::ELE,input).drho2a2(),
          (mw*mw)/(mz*mz)*rho,"umbrella changed SW pole-mass prefactor");
    close(dr_SMNNLO(input).drho2a2(),
          rho/(1.0-(mz*mz)/(mw*mw)),"umbrella changed Delta-r pole-mass prefactor");
    const SMEFTInput point=smeft_test::resolveInput<>(SMEFTInput(input,zero),scheme);
    FA_smeft<> fai(Fermion::ELE,point),faf(Fermion::MUO,point);
    SW_smeft<> swi(Fermion::ELE,point),swf(Fermion::MUO,point);
    FA_SMNNLO smFAi(Fermion::ELE,point),smFAf(Fermion::MUO,point);
    SW_SMNNLO smSWi(Fermion::ELE,point),smSWf(Fermion::MUO,point);
    matsmeft<> matrix(Fermion::ELE,Fermion::MUO,Current::vector,Current::vector,
                     fai,faf,swi,swf,8100.0,.5,point);
    mat_SMNNLO smMatrix(Fermion::ELE,Fermion::MUO,Current::vector,Current::vector,
                       smFAi,smFAf,smSWi,smSWf,8100.0,.5,point);
    for(Current initial : {Current::vector,Current::axial})
      for(Current final : {Current::vector,Current::axial})
      {
        matrix.setform(initial,final);
        smMatrix.setform(initial,final);
        close(matrix.result(),smMatrix.result(),"zero Wilson amplitude differs from SM");
      }
    const double sigma=DifferentialCrossSection<matsmeft<> >(matrix,0.38937966e9).result();
    require(sigma>0.0,"zero-coefficient cross section is not positive");
    close(sigma,DifferentialCrossSection<mat_SMNNLO>(smMatrix,0.38937966e9).result(),
          "zero Wilson cross section differs from SM");
    if(scheme==EWInputScheme::AlphaMWMZ)
      close(point.get(InputPar::MWc),mw,"direct-MW input changed mass");
    else
    {
      // Independent stopping points need only satisfy the same finite equation.
      smeft_test::checkGmuEquation(point,"zero Wilson Gmu mass equation");
      const SMEFTInput smPoint(input,zero);
      smeft_test::checkGmuEquation(smPoint,"SM Gmu mass equation");
      close(point.get(InputPar::GamWc),
            smeft_test::gmuPoleWidth(point,point.get(InputPar::MWc)),
            "zero Wilson Gmu width formula");
      close(input.get(InputPar::GamWc),smeft_test::gmuPoleWidth(input,mw),
            "SM Gmu width formula");
    }
  }
}

void testContactAmplitudeApi()
{
  SMEFTInput coefficients;
  coefficients.setLambdaGeV(1000.0);
  const Generation one=Generation::first;
  const Generation two=Generation::second;
  coefficients.setCee(one,one,two,two,0.2);
  const double expected=0.25*0.2/(1000.0*1000.0);
  close(fourFermionContactAmplitude(Fermion::ELE,Fermion::MUO,
        Current::vector,Current::vector,coefficients),expected,
        "typed public contact amplitude normalization");
}

void testCrossSectionFromAmplitudes()
{
  typedef std::array<Cplx,4> Amplitudes;
  const double s=100.0,c=0.25,conversion=2.0;
  const auto leptonSquare=[&](const Amplitudes& values) {
    return differentialCrossSectionFromAmplitudes(
        values,Fermion::ELE,Fermion::MUO,s,c,conversion);
  };
  const Amplitudes a={{Cplx(1.0,0.2),Cplx(-0.4,0.3),Cplx(0.1,-0.5),Cplx(0.7,0.2)}};
  const Amplitudes b={{Cplx(0.2,-0.1),Cplx(0.3,0.1),Cplx(-0.2,0.4),Cplx(0.1,0.2)}};
  double even=0.0;
  for(Cplx value : a) even+=std::norm(value);
  const double expected=s/(32.0*Pi)*conversion
      *((1+c*c)*even+4*c*real(a[0]*conj(a[3])+a[2]*conj(a[1])));
  close(leptonSquare(a),expected,"angular-square normalization");
  for(Fermion initial : {Fermion::ELE,Fermion::MUO,Fermion::TAU})
  {
    for(Fermion final : {Fermion::ELE,Fermion::MUO,Fermion::TAU})
      if(initial != final)
        close(differentialCrossSectionFromAmplitudes(a,initial,final,s,c,conversion),
              expected,"charged-lepton normalization");
    for(Fermion final : {Fermion::DQU,Fermion::UQU,Fermion::SQU,Fermion::CQU,Fermion::BQU})
      close(differentialCrossSectionFromAmplitudes(a,initial,final,s,c,conversion),
            3.0*expected,"quark color multiplicity");
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,initial,initial,s,c); },
            "identical-species scattering accepted");
  }
  close(differentialCrossSectionFromAmplitudes(a,Fermion::ELE,Fermion::MUO,s,c),
        expected/conversion,"default GeV^-2 normalization");
  close(leptonSquare(Amplitudes{}),0.0,"zero amplitudes gave nonzero cross section");
  for(std::size_t k=0; k<4; ++k)
  {
    Amplitudes single={};
    single[k]=Cplx(1.0,0.5);
    close(leptonSquare(single),s/(32.0*Pi)*conversion*(1+c*c)*1.25,
          "single VV/AV/VA/AA channel normalization");
  }
  // Compare the legacy angular expression with an independent sum of chiral
  // squares, then apply the two-body phase space and physical unit conversions.
  // Supplied finite amplitudes also support the angular endpoints.
  const Cplx vv=a[0],av=a[1],va=a[2],aa=a[3];
  const Cplx ll=vv+av+va+aa,rr=vv-av-va+aa;
  const Cplx lr=vv+av-va-aa,rl=vv-av+va-aa;
  for(double angle : {-1.0,-0.8,0.0,0.5,0.8,1.0})
  {
    const double angular=real((1+angle*angle)
        *(vv*conj(vv)+av*conj(av)+va*conj(va)+aa*conj(aa))
        +4*angle*(vv*conj(aa)+va*conj(av)));
    const double chiral=0.25*((1+angle)*(1+angle)*(std::norm(ll)+std::norm(rr))
        +(1-angle)*(1-angle)*(std::norm(lr)+std::norm(rl)));
    close(chiral,angular,"chiral-square identity");
    for(Fermion final : {Fermion::MUO,Fermion::DQU})
    {
      const double colors=final==Fermion::DQU ? 3.0 : 1.0;
      const double sigma=differentialCrossSectionFromAmplitudes(
          a,Fermion::ELE,final,s,angle);
      close(sigma*(32.0*Pi*s),colors*s*s*chiral,
            "spin-averaged, color-summed matrix-element normalization");
      for(double unit : {1.0,0.38937966e6,0.38937966e9})
        close(differentialCrossSectionFromAmplitudes(
              a,Fermion::ELE,final,s,angle,unit),
              colors*s/(32.0*Pi)*angular*unit,"legacy GeV^-2/nb/pb normalization");
    }
  }
  Amplitudes plus=a,minus=a;
  for(std::size_t k=0; k<4; ++k) { plus[k]+=b[k]; minus[k]-=b[k]; }
  close(leptonSquare(plus)+leptonSquare(minus),
        2.0*(leptonSquare(a)+leptonSquare(b)),
        "full-square quadratic identity");
  require(leptonSquare(b)>0.0,"correction square was discarded");
  for(double bad : {0.0,-1.0})
  {
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,Fermion::ELE,
        Fermion::MUO,bad,c); },"nonpositive s accepted");
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,Fermion::ELE,
        Fermion::MUO,s,c,bad); },"nonpositive conversion accepted");
  }
  for(double bad : {-1.1,1.1})
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,Fermion::ELE,
        Fermion::MUO,s,bad); },"invalid angle accepted");
  for(double bad : {std::numeric_limits<double>::quiet_NaN(),
                   std::numeric_limits<double>::infinity(),
                   -std::numeric_limits<double>::infinity()})
  {
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,Fermion::ELE,
        Fermion::MUO,bad,c); },"nonfinite s accepted");
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,Fermion::ELE,
        Fermion::MUO,s,bad); },"nonfinite angle accepted");
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,Fermion::ELE,
        Fermion::MUO,s,c,bad); },"nonfinite unit conversion accepted");
  }
  for(Fermion bad : {Fermion::NUE,Fermion::NUM,Fermion::NUT,
                    Fermion::DQU,Fermion::UQU,Fermion::SQU,Fermion::CQU,Fermion::BQU,
                    static_cast<Fermion>(999)})
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,bad,Fermion::MUO,s,c); },
            "unsupported initial state accepted");
  for(Fermion bad : {Fermion::ELE,Fermion::NUE,Fermion::NUM,
                    Fermion::NUT,static_cast<Fermion>(6),static_cast<Fermion>(999)})
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,Fermion::ELE,bad,s,c); },
            "unsupported final state accepted");
}

} // namespace

int main()
{
  try
  {
    testInputsAndTemplates();
    testContactAmplitudeApi();
    testCrossSectionFromAmplitudes();
    std::cout << "Finite public API tests: PASS\n";
    return 0;
  }
  catch(const std::exception& error)
  {
    std::cerr << "Finite public API tests: FAIL: " << error.what() << '\n';
    return 1;
  }
}
