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

using namespace std;

using namespace griffin;

static_assert(is_base_of<inval,SMEFTInput>::value,
    "SMEFT inputs must support ordinary SM consumers");
static_assert(is_base_of<SMEFTInput,SMEFTval>::value,
    "direct-mass input must keep one unified parameter point");
static_assert(is_base_of<SMEFTInput,SMEFTvalGmu>::value,
    "derived Gmu input must keep one unified parameter point");
static_assert(is_constructible<FA_smeft<>,Fermion,const SMEFTInput&>::value,
    "SMEFT form factors accept the unified input directly");
static_assert(is_constructible<SW_smeft<>,Fermion,const SMEFTInput&>::value,
    "SMEFT weak angles accept the unified input directly");
static_assert(is_same<matsmeft<>,matsmeft<mat_SMNNLO> >::value,
    "the default SMEFT matrix selects mat_SMNNLO");

static void require(bool condition, const string& message)
{ if(!condition) throw runtime_error(message); }

static void close(Cplx actual, Cplx expected, const string& message)
{
  if(!isfinite(real(actual)) || !isfinite(imag(actual))
      || abs(actual-expected)
          > 1.0e-15+3.0e-12*max(abs(actual),abs(expected)))
    throw runtime_error(message);
}

template<typename Callable>
static void rejects(const Callable& call, const string& message)
{
  try { call(); }
  catch(const exception&) { return; }
  throw runtime_error(message);
}

static SMval makeInput()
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

template<class Input>
static void testInputsAndTemplates(const inval& input)
{
  SMEFTInput zero;
  zero.setLambdaGeV(1000.0);
  // Inline SM responses must keep their pole-mass slots even when the
  // umbrella also makes the running-width input classes available.
  const double mw=input.get(InputPar::MWc);
  const double mz=input.get(InputPar::MZc);
  const double rho=delrho2a2(&input);
  close(SW_SMNNLO(Fermion::ELE,input).drho2a2(),
        (mw*mw)/(mz*mz)*rho,"umbrella changed SW pole-mass prefactor");
  close(dr_SMNNLO(input).drho2a2(),
        rho/(1.0-(mz*mz)/(mw*mw)),"umbrella changed Delta-r pole-mass prefactor");
  const SMEFTInput point=Input(SMEFTInput(input,zero));
  FA_smeft<> fai(Fermion::ELE,point),faf(Fermion::MUO,point);
  SW_smeft<> swi(Fermion::ELE,point),swf(Fermion::MUO,point);
  FA_SMNNLO smFAi(Fermion::ELE,point),smFAf(Fermion::MUO,point);
  SW_SMNNLO smSWi(Fermion::ELE,point),smSWf(Fermion::MUO,point);
  matsmeft<> matrix(Fermion::ELE,Fermion::MUO,Current::VEC,Current::VEC,
                   fai,faf,swi,swf,8100.0,.5,point);
  mat_SMNNLO smMatrix(Fermion::ELE,Fermion::MUO,Current::VEC,Current::VEC,
                     smFAi,smFAf,smSWi,smSWf,8100.0,.5,point);
  for(Current initial : {Current::VEC,Current::AXV})
    for(Current final : {Current::VEC,Current::AXV})
    {
      matrix.setform(initial,final);
      smMatrix.setform(initial,final);
      close(matrix.result(),smMatrix.result(),"zero Wilson amplitude differs from SM");
    }
  const double sigma=DifferentialCrossSection<matsmeft<> >(matrix,0.38937966e9).result();
  require(sigma>0.0,"zero-coefficient cross section is not positive");
  close(sigma,DifferentialCrossSection<mat_SMNNLO>(smMatrix,0.38937966e9).result(),
        "zero Wilson cross section differs from SM");
  if(!is_base_of<SMEFTvalGmu,Input>::value)
    close(point.get(InputPar::MWc),mw,"direct-MW input changed mass");
  else
  {
    // Independent stopping points need only satisfy the same finite equation.
    smeft_test::checkGmuEquation(point,"zero Wilson Gmu mass equation");
    const SMEFTInput smPoint(input,zero);
    smeft_test::checkGmuEquation(smPoint,"SM Gmu mass equation");
    close(point.get(InputPar::GWc),
          smeft_test::gmuPoleWidth(point,point.get(InputPar::MWc)),
          "zero Wilson Gmu width formula");
    close(input.get(InputPar::GWc),smeft_test::gmuPoleWidth(input,mw),
          "SM Gmu width formula");
  }

}

static void testContactAmplitudeApi()
{
  SMEFTInput coefficients;
  coefficients.setLambdaGeV(1000.0);
  const Generation one=Generation::first;
  const Generation two=Generation::second;
  coefficients.set(Wilson4::Cee, one,one,two,two,0.2);
  const double expected=0.25*0.2/(1000.0*1000.0);
  close(fourFermionContactAmplitude(Fermion::ELE,Fermion::MUO,
        Current::VEC,Current::VEC,coefficients),expected,
        "typed public contact amplitude normalization");
}

static void testCrossSectionFromAmplitudes()
{
  typedef array<Cplx,6> Amplitudes;
  const double s=100.0,c=0.25,conversion=2.0;
  const auto leptonSquare=[&](const Amplitudes& values) {
    return differentialCrossSectionFromAmplitudes(
        values,Fermion::ELE,Fermion::MUO,s,c,conversion);
  };
  const Amplitudes a={{Cplx(1.0,0.2),Cplx(-0.4,0.3),Cplx(0.1,-0.5),Cplx(0.7,0.2),0,0}};
  const Amplitudes b={{Cplx(0.2,-0.1),Cplx(0.3,0.1),Cplx(-0.2,0.4),Cplx(0.1,0.2),0,0}};
  double even=0.0;
  for(Cplx value : a) even+=norm(value);
  const double expected=s/(32.0*Pi)*conversion
      *((1+c*c)*even+4*c*real(a[0]*conj(a[3])+a[2]*conj(a[1])));
  close(leptonSquare(a),expected,"angular-square normalization");
  for(Fermion initial : {Fermion::ELE,Fermion::MUO,Fermion::TAU})
  {
    for(Fermion final : {Fermion::ELE,Fermion::MUO,Fermion::TAU})
      close(differentialCrossSectionFromAmplitudes(a,initial,final,s,c,conversion),
            expected,"charged-lepton normalization for supplied amplitudes");
    for(Fermion final : {Fermion::DQU,Fermion::UQU,Fermion::SQU,Fermion::CQU,Fermion::BQU})
      close(differentialCrossSectionFromAmplitudes(a,initial,final,s,c,conversion),
            3.0*expected,"quark color multiplicity");
  }
  close(differentialCrossSectionFromAmplitudes(a,Fermion::ELE,Fermion::MUO,s,c),
        expected/conversion,"default GeV^-2 normalization");
  close(leptonSquare(Amplitudes{}),0.0,"zero amplitudes gave nonzero cross section");
  for(size_t k=0; k<4; ++k)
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
    const double chiral=0.25*((1+angle)*(1+angle)*(norm(ll)+norm(rr))
        +(1-angle)*(1-angle)*(norm(lr)+norm(rl)));
    close(chiral,angular,"chiral-square identity");
    const struct { Fermion initial,final; double colors; } channels[]={
      {ELE,MUO,1.0},{ELE,DQU,3.0},{UQU,MUO,1.0/3.0},{DQU,TAU,1.0/3.0}
    };
    for(const auto& channel : channels)
    {
      const double sigma=differentialCrossSectionFromAmplitudes(
          a,channel.initial,channel.final,s,angle);
      close(sigma*(32.0*Pi*s),channel.colors*s*s*chiral,
            "spin-averaged, color-summed matrix-element normalization");
      for(double unit : {1.0,0.38937966e6,0.38937966e9})
        close(differentialCrossSectionFromAmplitudes(
              a,channel.initial,channel.final,s,angle,unit),
              channel.colors*s/(32.0*Pi)*chiral*unit,"GeV^-2/nb/pb normalization");
    }
  }
  Amplitudes plus=a,minus=a;
  for(size_t k=0; k<4; ++k) { plus[k]+=b[k]; minus[k]-=b[k]; }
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
  for(double bad : {numeric_limits<double>::quiet_NaN(),
                   numeric_limits<double>::infinity(),
                   -numeric_limits<double>::infinity()})
  {
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,Fermion::ELE,
        Fermion::MUO,bad,c); },"nonfinite s accepted");
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,Fermion::ELE,
        Fermion::MUO,s,bad); },"nonfinite angle accepted");
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,Fermion::ELE,
        Fermion::MUO,s,c,bad); },"nonfinite unit conversion accepted");
  }
  for(Fermion bad : {Fermion::NUE,Fermion::NUM,Fermion::NUT,
                    static_cast<Fermion>(6),static_cast<Fermion>(999)})
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,bad,Fermion::MUO,s,c); },
            "unsupported initial state accepted");
  for(Fermion bad : {static_cast<Fermion>(6),static_cast<Fermion>(999)})
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,Fermion::ELE,bad,s,c); },
            "unsupported final state accepted");
  for(Fermion initial : {UQU,DQU,SQU,CQU,BQU})
  {
    for(Fermion final : {UQU,DQU,SQU,CQU,BQU})
      rejects([&]{ differentialCrossSectionFromAmplitudes(a,initial,final,s,c); },
              "unsupported quark-beam final state accepted");
    rejects([&]{ differentialCrossSectionFromAmplitudes(a,initial,MUO,s,1.1); },
            "quark beam bypassed angular validation");
  }
}

static void testNeutrinoFinalSpinSum()
{
  // Only LL and RL survive for a left-handed final neutrino. The initial
  // charged fermions still have the ordinary 1/4 spin average; there is no
  // additional final-state average or factor of two.
  const Cplx ll(.3,-.2),rl(-.1,.4);
  const array<Cplx,6> amplitudes={{(ll+rl)/4.0,(ll-rl)/4.0,
                                 (ll+rl)/4.0,(ll-rl)/4.0,0,0}};
  const double s=14400.0;
  for(Fermion initial : {ELE,MUO,TAU,UQU,DQU,SQU,CQU,BQU})
    for(Fermion final : {NUE,NUM,NUT})
    {
      const double colors=(initial==ELE || initial==MUO || initial==TAU) ? 1.0 : 1.0/3.0;
      const auto differential=[&](double angle) {
        return differentialCrossSectionFromAmplitudes(amplitudes,initial,final,s,angle);
      };
      for(double angle : {-1.0,-.3,0.0,.4,1.0})
      {
        const double expected=colors*s/(128.0*Pi)
            *(sqr(1+angle)*norm(ll)+sqr(1-angle)*norm(rl));
        close(differential(angle)/expected,1.0,"final-neutrino helicity normalization");
      }
      const double integrated=(differential(-1.0)+4*differential(0.0)+differential(1.0))/3.0;
      close(integrated/(colors*s/(48.0*Pi)*(norm(ll)+norm(rl))),1.0,
            "integrated final-neutrino cross section");
    }
}

static void testPhotonDrellYan()
{
  // Independent massless photon result, with a spin and initial-color average:
  // d sigma / d cos(theta) = pi alpha^2 Qq^2 (1+cos^2(theta)) / (6s).
  // Quark charges are explicit here rather than read from the library tables.
  const struct { Fermion type; double charge; } quarks[]={
    {UQU,2.0/3.0},{DQU,-1.0/3.0},{SQU,-1.0/3.0},
    {CQU,2.0/3.0},{BQU,-1.0/3.0}
  };
  const double alpha=1.0/137.03599976,pb=0.38937966e9;
  for(double s : {2500.0,14400.0})
    for(const auto& quark : quarks)
      for(Fermion lepton : {ELE,MUO,TAU})
      {
        const array<Cplx,6> amplitudes={{-4.0*Pi*alpha*quark.charge/s,0,0,0,0,0}};
        const auto differential=[&](double angle) {
          return differentialCrossSectionFromAmplitudes(amplitudes,quark.type,lepton,s,angle);
        };
        for(double angle : {-1.0,-0.35,0.0,0.2,1.0})
        {
          const double expected=Pi*alpha*alpha*quark.charge*quark.charge
              *(1.0+angle*angle)/(6.0*s);
          close(differential(angle)/expected,1.0,"analytic photon Drell-Yan normalization");
          close(differentialCrossSectionFromAmplitudes(amplitudes,
                static_cast<int>(quark.type),static_cast<int>(lepton),s,angle,pb)
                /(expected*pb),1.0,"integer-label Drell-Yan picobarn normalization");
        }
        // Simpson's rule is exact for this quadratic angular distribution.
        const double integrated=(differential(-1.0)+4.0*differential(0.0)
                                 +differential(1.0))/3.0;
        const double expectedTotal=4.0*Pi*alpha*alpha*quark.charge*quark.charge/(9.0*s);
        close(integrated/expectedTotal,1.0,"analytic integrated photon Drell-Yan normalization");
      }
  const double s=14400.0;
  const array<Cplx,6> up={{-4.0*Pi*alpha*(2.0/3.0)/s,0,0,0,0,0}};
  const array<Cplx,6> down={{4.0*Pi*alpha/(3.0*s),0,0,0,0,0}};
  close(differentialCrossSectionFromAmplitudes(up,UQU,MUO,s,0.4)
      /differentialCrossSectionFromAmplitudes(down,DQU,MUO,s,0.4),
      4.0,"photon-only up/down charge ratio");
}

static void testCrossSectionValidationBeforeAmplitudes()
{
  struct MatrixProbe {
    Fermion initial,final;
    double angle;
    unsigned* evaluations;
    unsigned* forms;
    Fermion initialFermion() const { return initial; }
    Fermion finalFermion() const { return final; }
    double invariantMassSquared() const { return 14400.0; }
    double cosTheta() const { return angle; }
    void setform(Current initial,Current final)
    { *forms |= 1U << (4*initial+final); }
    Cplx result() const { ++*evaluations; return 0; }
  };
  const pair<Fermion,Fermion> rejected[]={
    {NUE,ELE},{ELE,NUE},{MUO,NUM},{TAU,NUT},{UQU,DQU},{UQU,UQU},
    {static_cast<Fermion>(6),ELE},{UQU,static_cast<Fermion>(999)}
  };
  for(const auto& channel : rejected)
  {
    unsigned evaluations=0,forms=0;
    const MatrixProbe matrix={channel.first,channel.second,0.3,&evaluations,&forms};
    rejects([&]{ DifferentialCrossSection<MatrixProbe>(matrix).result(); },
            "unsupported process entered cross-section wrapper");
    require(evaluations==0,"cross-section wrapper entered amplitudes before process validation");
  }
  const unsigned vectorAxialForms=(1U << (4*VEC+VEC)) | (1U << (4*AXV+VEC))
      | (1U << (4*VEC+AXV)) | (1U << (4*AXV+AXV));
  const unsigned scalarForms=(1U << (4*SCA+SCA)) | (1U << (4*PSC+PSC));
  const pair<Fermion,Fermion> supported[]={
    {ELE,ELE},{MUO,MUO},{TAU,TAU},{ELE,MUO},{ELE,UQU},{UQU,MUO},
    {ELE,NUM},{MUO,NUT},{TAU,NUE},{UQU,NUT}
  };
  for(const auto& channel : supported)
  {
    unsigned evaluations=0,forms=0;
    const MatrixProbe matrix={channel.first,channel.second,0.3,&evaluations,&forms};
    close(DifferentialCrossSection<MatrixProbe>(matrix).result(),0.0,
          "zero probe amplitudes gave a nonzero cross section");
    const bool identical=channel.first==channel.second;
    require(evaluations==(identical ? 6U : 4U),"wrong number of cross-section currents");
    require(forms==(vectorAxialForms | (identical ? scalarForms : 0U)),
            "wrong cross-section current selection");
  }
  for(Fermion lepton : {ELE,MUO,TAU})
  {
    unsigned evaluations=0,forms=0;
    const MatrixProbe forward={lepton,lepton,1.0,&evaluations,&forms};
    rejects([&]{ DifferentialCrossSection<MatrixProbe>(forward).result(); },
            "forward Bhabha pole accepted");
    require(evaluations==0,"forward Bhabha pole entered low-level amplitudes");
  }
  struct InvalidAmplitudeMatrix {
    Cplx amplitude;
    Fermion initialFermion() const { return ELE; }
    Fermion finalFermion() const { return NUM; }
    double invariantMassSquared() const { return 14400.0; }
    double cosTheta() const { return .3; }
    void setform(Current,Current) {}
    Cplx result() const { return amplitude; }
  };
  for(Cplx invalid : {Cplx(numeric_limits<double>::quiet_NaN(),0),
                      Cplx(numeric_limits<double>::infinity(),0),
                      Cplx(0,numeric_limits<double>::infinity()),Cplx(1e300,0)})
  {
    const InvalidAmplitudeMatrix matrix={invalid};
    rejects([&]{ DifferentialCrossSection<InvalidAmplitudeMatrix>(matrix).result(); },
            "nonfinite amplitude or squared result escaped the matrix wrapper");
  }
}

int main()
{
  try
  {
    const SMval direct=makeInput();
    const SMvalGmu derived(direct);
    testInputsAndTemplates<SMEFTval>(direct);
    testInputsAndTemplates<SMEFTvalGmu>(derived);
    testContactAmplitudeApi();
    testCrossSectionFromAmplitudes();
    testNeutrinoFinalSpinSum();
    testPhotonDrellYan();
    testCrossSectionValidationBeforeAmplitudes();
    cout << "Finite public API tests: PASS\n";
    return 0;
  }
  catch(const exception& error)
  {
    cerr << "Finite public API tests: FAIL: " << error.what() << '\n';
    return 1;
  }
}
