// Public SM-class selection, finite-input binding and numerical preservation.
// The frozen values below come from the pre-template 8e2fddc executable.
#include "template_observables.h"
#include "gmu_equation_check.h"
#include "griffin/SMEFT.h"
#include "reference_scattering.h"
#include "griffin/sm/ff0.h"
#include "griffin/sm/ff.h"
#include "griffin/core/tools.h"
#include "griffin/sm/xscaas.h"
#include "griffin/smeft/SMEFTvalG.h"
#include "griffin/smeft/ff0_smeft.h"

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
const auto one=Generation::first, two=Generation::second,
           three=Generation::third;
const double pb=0.38937966e9;
const Current initialCurrent[]={Current::VEC,Current::AXV,Current::VEC,Current::AXV};
const Current finalCurrent[]={Current::VEC,Current::VEC,Current::AXV,Current::AXV};
static void require(bool condition,const char* message)
{ if(!condition) throw runtime_error(message); }
static void close(Cplx actual,Cplx expected,const char* message,
           double relative=3e-11,double absolute=2e-15)
{
  if(!isfinite(real(actual)) || !isfinite(imag(actual))
      || abs(actual-expected)>absolute+relative*max(abs(actual),abs(expected)))
    throw runtime_error(string(message)+": discrepancy "+to_string(abs(actual-expected)));
}
template<class Call> static void rejects(Call call,const char* message)
{
  try { call(); } catch(const exception&) { return; }
  throw runtime_error(message);
}
template<class Observable, class Input>
class CanSetInput {
  template<class O, class I>
  static auto check(int) -> decltype(
      declval<O&>().setinput(declval<I>()),true_type());
  template<class, class> static false_type check(...);
public:
  static const bool value=decltype(check<Observable,Input>(0))::value;
};

// Both construction and rebinding borrow inputs; const temporaries must not
// bypass the lifetime protection provided by deleted rvalue overloads.
template<class Observable, class Input>
static void checkBorrowedInputAPI()
{
  static_assert(is_constructible<Observable,Fermion,Input&>::value,
      "form factors must accept mutable input lvalues");
  static_assert(is_constructible<Observable,Fermion,const Input&>::value,
      "form factors must accept const input lvalues");
  static_assert(!is_constructible<Observable,Fermion,Input&&>::value,
      "form factors must reject temporary inputs");
  static_assert(!is_constructible<Observable,Fermion,const Input&&>::value,
      "form factors must reject const temporary inputs");
  static_assert(!is_constructible<Observable,int,Input&>::value
      && !is_constructible<Observable,int,const Input&>::value,
      "form-factor constructors must reject integer labels");
  static_assert(CanSetInput<Observable,Input&>::value,
      "setinput must accept mutable input lvalues");
  static_assert(CanSetInput<Observable,const Input&>::value,
      "setinput must accept const input lvalues");
  static_assert(!CanSetInput<Observable,Input&&>::value,
      "setinput must reject temporary inputs");
  static_assert(!CanSetInput<Observable,const Input&&>::value,
      "setinput must reject const temporary inputs");
}
template<class Matrix, class Input>
static void checkBorrowedMatrixInputAPI()
{
  static_assert(is_constructible<Matrix,Fermion,Fermion,Current,Current,
      const psobs&,const psobs&,const psobs&,const psobs&,double,double,Input&>::value,
      "matrices must accept mutable input lvalues");
  static_assert(is_constructible<Matrix,Fermion,Fermion,Current,Current,
      const psobs&,const psobs&,const psobs&,const psobs&,double,double,const Input&>::value,
      "matrices must accept const input lvalues");
  static_assert(!is_constructible<Matrix,Fermion,Fermion,Current,Current,
      const psobs&,const psobs&,const psobs&,const psobs&,double,double,Input&&>::value,
      "matrices must reject temporary inputs");
  static_assert(!is_constructible<Matrix,Fermion,Fermion,Current,Current,
      const psobs&,const psobs&,const psobs&,const psobs&,double,double,const Input&&>::value,
      "matrices must reject const temporary inputs");
  static_assert(!is_constructible<Matrix,int,int,int,int,
      const psobs&,const psobs&,const psobs&,const psobs&,double,double,const Input&>::value,
      "matrix constructors must reject integer labels");
  static_assert(!is_constructible<Matrix,Fermion,int,Current,int,
      const psobs&,const psobs&,const psobs&,const psobs&,double,double,const Input&>::value,
      "matrix constructors must reject mixed integer and enum labels");
  static_assert(CanSetInput<Matrix,Input&>::value,
      "matrix setinput must accept mutable input lvalues");
  static_assert(CanSetInput<Matrix,const Input&>::value,
      "matrix setinput must accept const input lvalues");
  static_assert(!CanSetInput<Matrix,Input&&>::value,
      "matrix setinput must reject temporary inputs");
  static_assert(!CanSetInput<Matrix,const Input&&>::value,
      "matrix setinput must reject const temporary inputs");
}
static SMval makeSM()
{
  SMval input;
  input.set(InputPar::al,1.0/137.03599976);
  input.set(InputPar::MZ,91.1876);
  input.set(InputPar::MW,80.377);
  input.set(InputPar::GamZ,2.4952);
  input.set(InputPar::GamW,2.085);
  input.set(InputPar::MH,125.1);
  input.set(InputPar::MT,172.5);
  input.set(InputPar::MB,2.87);
  input.set(InputPar::MC,0.652);
  input.set(InputPar::ML,1.777);
  for(InputPar mass:{InputPar::MS,InputPar::MU,InputPar::MD,
                    InputPar::MM,InputPar::ME}) input.set(mass,0.0);
  input.set(InputPar::Delal,0.059);
  input.set(InputPar::als,0.1179);
  input.set(InputPar::Gmu,1.166379e-5);
  return input;
}

static void checkLabelAPI()
{
  SMEFTInput input(makeSM());
  input.setLambdaGeV(1000.0);
  input.set(SMEFTPar::CphiD, .001);
  input.set(Wilson4::Cee, one,one,two,two,.002);
  const Fermion initial=ELE,final=MUO;
  const Current vectorCurrent=VEC,axialCurrent=AXV;
  const FA_smeft<> fai(initial,input),faf(final,input);
  const SW_smeft<> swi(initial,input),swf(final,input);
  const FV_smeft<> fv(final,input);
  close(fai.result(),FA_smeft<>(Fermion::ELE,input).result(),"short-label SMEFT FA");
  close(swf.result(),SW_smeft<>(Fermion::MUO,input).result(),"short-label SMEFT SW");
  close(fv.result(),FV_smeft<>(Fermion::MUO,input).result(),"short-label SMEFT FV");
  matsmeft<> aliased(initial,final,vectorCurrent,axialCurrent,
      fai,faf,swi,swf,120.0*120.0,.2,input);
  matsmeft<> mixed(Fermion::ELE,final,Current::VEC,axialCurrent,
      fai,faf,swi,swf,120.0*120.0,.2,input);
  matsmeft<> typed(Fermion::ELE,Fermion::MUO,Current::VEC,Current::AXV,
      fai,faf,swi,swf,120.0*120.0,.2,input);
  const int integerInitial=initial,integerFinal=final;
  for(unsigned k=0;k<4;++k)
  {
    int ci=initialCurrent[k],cf=finalCurrent[k];
    aliased.setform(ci,cf);
    mixed.setform(initialCurrent[k],cf);
    typed.setform(initialCurrent[k],finalCurrent[k]);
    close(aliased.result(),typed.result(),"integer-current setter SMEFT amplitude");
    close(mixed.result(),typed.result(),"mixed-current setter SMEFT amplitude");
    close(fourFermionContactAmplitude(integerInitial,Fermion::MUO,ci,finalCurrent[k],input),
          typed.contactAmplitude(),"mixed-label SMEFT contact");
  }
  close(deltaFA_smeft(integerInitial,input),deltaFA_smeft(Fermion::ELE,input),"integer SMEFT FA shift");
  close(deltaSW_smeft(integerFinal,input),deltaSW_smeft(Fermion::MUO,input),"integer SMEFT SW shift");
}
// Exactly the coefficient points used for the frozen original executable.
static SMEFTInput coefficients(unsigned kind)
{
  SMEFTInput c; c.setLambdaGeV(246.0);
  const double value=6.0516e-5;
  if(kind==1 || kind==3) c.set(SMEFTPar::CphiD, value);
  if(kind==2) c.set(Wilson4::Cll, one,one,two,two,value);
  if(kind==3)
  {
    c.set(SMEFTPar::CphiWB, value);
    for(auto g:{one,two})
    {
      c.set(Wilson2::Cphil1, g,g,value); c.set(Wilson2::Cphil3, g,g,value); c.set(Wilson2::Cphie, g,g,value);
    }
    c.set(Wilson4::Cll, one,one,two,two,2*value); c.set(Wilson4::Cll, one,two,two,one,2*value);
    c.set(Wilson4::Cee, one,one,two,two,8.0688e-5);
    c.set(Wilson4::Cle, one,one,two,two,3.0258e-5); c.set(Wilson4::Cle, two,two,one,one,1.5129e-5);
  }
  return c;
}
static SMEFTInput scanCoefficients(unsigned kind)
{
  auto c=coefficients(kind);
  if(kind==1 || kind==3)
    for(auto g:{one,two,three})
    {
      c.set(Wilson2::Cphil1, g,g,.00012); c.set(Wilson2::Cphil3, g,g,-.00015); c.set(Wilson2::Cphie, g,g,.00018);
      c.set(Wilson2::Cphiq1, g,g,.00014); c.set(Wilson2::Cphiq3, g,g,-.00011);
      c.set(Wilson2::Cphiu, g,g,.00013); c.set(Wilson2::Cphid, g,g,-.00017);
    }
  if(kind==2 || kind==3)
  {
    for(auto g:{two,three})
    {
      c.set(Wilson4::Cll, one,one,g,g,.0004); c.set(Wilson4::Cll, one,g,g,one,.0001);
      c.set(Wilson4::Cle, one,one,g,g,-.0002); c.set(Wilson4::Cle, g,g,one,one,.0003);
      c.set(Wilson4::Cee, one,one,g,g,.0002);
    }
    for(auto g:{one,two,three})
    {
      c.set(Wilson4::Clq1, one,one,g,g,.0003); c.set(Wilson4::Clq3, one,one,g,g,-.0001);
      c.set(Wilson4::Clu, one,one,g,g,.0002); c.set(Wilson4::Cld, one,one,g,g,-.0002);
      c.set(Wilson4::Cqe, g,g,one,one,.00015); c.set(Wilson4::Ceu, one,one,g,g,-.0001);
      c.set(Wilson4::Ced, one,one,g,g,.0001);
    }
  }
  return c;
}
struct Frozen {
  bool gmu; unsigned kind; double energy,mw,fa,sw,sigma;
  array<Cplx,4> amplitude;
};
// Frozen from the unmodified pre-template 8e2fddc binary on 2026-11-24.
// Regression preservation of the mat_SMaas prescription, not independent physics.
const Frozen frozen[] = {
  // individual_0000
  {false,0,50,80.349970922628273,0.034498958330921044,0.23117201002622412,14.097683208433464, {{Cplx(3.871764010338529e-05,-8.2602767542411959e-07),Cplx(-4.321538072938449e-07,6.1559222174009896e-08),Cplx(-4.3215380729384474e-07,6.1559222174009896e-08),Cplx(-5.9952627881120346e-06,2.2160701793559619e-07)}}},
  // individual_0004
  {false,1,50,80.349970922628273,0.034501538725124743,0.23114761269036391,14.097364127808392, {{Cplx(3.8717550278207782e-05,-8.2601296825542156e-07),Cplx(-4.3276602363879043e-07,6.1560013214749002e-08),Cplx(-4.3276602363879027e-07,6.1560013214749002e-08),Cplx(-5.9957063388085251e-06,2.2160354686011566e-07)}}},
  // individual_0164
  {false,2,50,80.349970922628273,0.034498958330921044,0.23117201002622412,14.098030258566958, {{Cplx(3.8717890103385287e-05,-8.2602767542411959e-07),Cplx(-4.3190380729384488e-07,6.1559222174009896e-08),Cplx(-4.3190380729384472e-07,6.1559222174009896e-08),Cplx(-5.9950127881120349e-06,2.2160701793559619e-07)}}},
  // native_tables67_0011
  {false,3,50,80.349970922628273,0.034513448231739775,0.2310760700060126,14.097891953343151, {{Cplx(3.8718802802691096e-05,-8.2596844107904711e-07),Cplx(-4.3388921173001124e-07,6.1571280552911992e-08),Cplx(-4.3401421173001109e-07,6.1571280552911992e-08),Cplx(-5.9966076616602292e-06,2.2158752651859694e-07)}}},
  // native_tables67_0041
  {false,3,95,80.349970922628273,0.034513448231739775,0.2310760700060126,133.085223370086, {{Cplx(1.1063787403177121e-05,-3.2585563513806142e-07),Cplx(3.0942907824115928e-06,-1.6981700382629367e-06),Cplx(3.0941657824115929e-06,-1.6981700382629367e-06),Cplx(4.3289350201829075e-05,-1.5173423382904584e-05)}}},
  // individual_0260
  {true,0,50,80.331102094755494,0.034461884745100244,0.23152407238551007,14.102146331952712, {{Cplx(3.8718797998518919e-05,-8.262427063380151e-07),Cplx(-4.2351458004549912e-07,6.1413760926967393e-08),Cplx(-4.2351458004549907e-07,6.1413760926967393e-08),Cplx(-5.9889302352682901e-06,2.2141842475516781e-07)}}},
  // individual_0264
  {true,1,50,80.329258101156597,0.03446084072458263,0.23153406041743693,14.102263845641829, {{Cplx(3.8718821893155704e-05,-8.2624899535907101e-07),Cplx(-4.2328254688536398e-07,6.1400349727121566e-08),Cplx(-4.2328254688536393e-07,6.1400349727121566e-08),Cplx(-5.988754672091605e-06,2.2139658385973111e-07)}}},
  // individual_0424
  {true,2,50,80.331102094755494,0.034461884745100244,0.23152407238551007,14.10249365190532, {{Cplx(3.8719047998518917e-05,-8.262427063380151e-07),Cplx(-4.232645800454991e-07,6.1413760926967393e-08),Cplx(-4.2326458004549905e-07,6.1413760926967393e-08),Cplx(-5.9886802352682904e-06,2.2141842475516781e-07)}}},
  // native_tables67_0071
  {true,3,50,80.324433845762798,0.034463282823647599,0.23155235489679027,14.103933911393463, {{Cplx(3.8720373014496212e-05,-8.262593773695941e-07),Cplx(-4.221977619746151e-07,6.1374458368753489e-08),Cplx(-4.2232276197461495e-07,6.1374458368753489e-08),Cplx(-5.9880387907468387e-06,2.2133247753489884e-07)}}},
  // native_tables67_0101
  {true,3,95,80.324433845762798,0.034463282823647599,0.23155235489679027,132.61431198998832, {{Cplx(1.1051874165798984e-05,-3.191020651531998e-07),Cplx(3.0077830228595392e-06,-1.6653530639608008e-06),Cplx(3.0076580228595394e-06,-1.6653530639608008e-06),Cplx(4.3227400590919429e-05,-1.5148530425576184e-05)}}},
};

static void checkFrozen(const inval& alpha,const inval& gmu)
{
  for(const auto& reference:frozen)
  {
    const SMEFTInput raw(reference.gmu ? gmu : alpha,coefficients(reference.kind));
    SMEFTInput point;
    if(reference.gmu) point=SMEFTvalGmu(raw);
    else point=SMEFTval(raw);
    if(reference.gmu)
    {
      smeft_test::checkGmuEquation(point,"new seed violates frozen-point mass equation");
      // Preserve the archived observable inputs, independently checking that
      // their different stopping mass also solves the same finite equation.
      point.set(InputPar::MWc,reference.mw);
      smeft_test::checkGmuEquation(point,"archived mass violates finite equation");
      const double width=smeft_test::gmuPoleWidth(point,reference.mw);
      const double conversion=sqrt(1+sqr(width/reference.mw));
      point.set(InputPar::GWc,width);
      point.set(InputPar::MW,reference.mw*conversion);
      point.set(InputPar::GamW,width*conversion);
    }
    else close(point.get(InputPar::MWc),reference.mw,"frozen direct MW");
    FA_smeft<> fai(Fermion::ELE,point), faf(Fermion::MUO,point);
    SW_smeft<> swi(Fermion::ELE,point), swf(Fermion::MUO,point);
    matsmeft<mat_SMaas> matrix(Fermion::ELE,Fermion::MUO,Current::VEC,Current::VEC,
                              fai,faf,swi,swf,reference.energy*reference.energy,.5,point);
    close(fai.result(),reference.fa,"frozen FA");
    close(swi.result(),reference.sw,"frozen SW");
    for(unsigned k=0;k<4;++k)
    {
      matrix.setform(initialCurrent[k],finalCurrent[k]);
      close(matrix.result(),reference.amplitude[k],"frozen amplitude");
    }
    close(DifferentialCrossSection<matsmeft<mat_SMaas> >(matrix,pb).result(),reference.sigma,
          "frozen differential cross section",3e-11,1e-11);
  }
}

template<class Input>
static void checkAasScan(const inval& smInput)
{
  for(unsigned kind=0;kind<4;++kind)
  {
    const auto eft=scanCoefficients(kind);
    const SMEFTInput resolved=Input(SMEFTInput(smInput,eft));
    for(Fermion final:{Fermion::MUO,Fermion::TAU,Fermion::UQU,Fermion::DQU,
                       Fermion::SQU,Fermion::CQU,Fermion::BQU})
    {
      FA_smeft<> fai(Fermion::ELE,resolved),faf(final,resolved);
      SW_smeft<> swi(Fermion::ELE,resolved),swf(final,resolved);
      const auto expectedPole=regression_reference::pole(final,resolved,eft);
      close(faf.result(),expectedPole.fa,"NNLO FA assembly");
      close(swf.result(),expectedPole.sw,"NNLO SW assembly");
      for(double energy:{90.0,120.0}) for(double angle:{-.3,.5})
      {
        const smeft_test::Kinematics request(Fermion::ELE,final,energy*energy,angle,pb);
        const auto expected=regression_reference::amplitudes(request,resolved,eft,
            regression_reference::ScatteringContent::ExtendedSMaas);
        matsmeft<mat_SMaas> matrix(Fermion::ELE,final,Current::VEC,Current::VEC,
                                  fai,faf,swi,swf,request.s,angle,resolved);
        for(unsigned k=0;k<4;++k)
        {
          matrix.setform(initialCurrent[k],finalCurrent[k]);
          close(matrix.result(),expected[k],"mixed EW/QCD matrix assembly");
          const mat_SMaas smPart(Fermion::ELE,final,initialCurrent[k],finalCurrent[k],
                               fai,faf,swi,swf,request.s,angle,resolved.smInput());
          const auto contact=fourFermionContactAmplitude(Fermion::ELE,final,
                          initialCurrent[k],finalCurrent[k],eft);
          close(matrix.result(),smPart.result()+contact,"contact must be added exactly once");
        }
        close(DifferentialCrossSection<matsmeft<mat_SMaas> >(matrix,pb).result(),
              regression_reference::crossSection(request,expected),"mixed EW/QCD cross section assembly");
      }
    }
  }
}

template<class FA,class SW,class Matrix,class DR,class Input>
static void checkSelection(const inval& smInput)
{
  for(unsigned kind:{0u,3u})
  {
    const SMEFTInput resolved=Input(SMEFTInput(smInput,coefficients(kind)));
    const inval& input=resolved.smInput();
    const double mw=input.get(InputPar::MWc),mz=input.get(InputPar::MZc);
    if(is_base_of<SMEFTvalGmu,Input>::value)
    {
      const double k=Pi*input.get(InputPar::al)/(sqrt(2.0)*input.get(InputPar::Gmu)*mz*mz);
      const double root=sqrt(1-4*k);
      const double cw2=(1+root)/2,sw2=(1-root)/2;
      const double epsilon=resolved.inverseLambdaSquaredGeV()
          /(sqrt(2.0)*input.get(InputPar::Gmu));
      const double muonDecay=resolved.get(Wilson2::Cphil3, one,one)+resolved.get(Wilson2::Cphil3, two,two)
          -.5*resolved.get(Wilson4::Cll, one,two,two,one);
      const double additive=-k/root*epsilon*(2*sqrt(cw2/sw2)*resolved.get(SMEFTPar::CphiWB)
          +cw2/(2*sw2)*resolved.get(SMEFTPar::CphiD)+muonDecay);
      const double candidate=mz*mz*(.5+sqrt(.25-k*(1+real(DR(input).result())))
                                    +additive);
      require(abs(candidate-mw*mw)<=1.01e-4,"selected Delta-r equation residual");
    }
    for(Fermion final:{Fermion::MUO,Fermion::BQU})
    {
      FA_smeft<FA> fai(Fermion::ELE,resolved),faf(final,resolved);
      SW_smeft<SW> swi(Fermion::ELE,resolved),swf(final,resolved);
      const double a=az0(final,input),v=vz0(final,input);
      const double da=directZAxialShift(final,input,resolved.coefficients());
      const double dv=directZVectorShift(final,input,resolved.coefficients());
      close(faf.result(),FA(final,input).result()+2*a*da,"selected SM axial class");
      close(swf.result(),SW(final,input).result()-(dv/a-v*da/(a*a))/(4*abs(Qf[index(final)])),
            "selected SM weak-angle class");
      matsmeft<Matrix> matrix(Fermion::ELE,final,Current::VEC,Current::VEC,
                             fai,faf,swi,swf,10000,.2,resolved);
      array<Cplx,6> amplitudes = {};
      for(unsigned k=0;k<4;++k)
      {
        matrix.setform(initialCurrent[k],finalCurrent[k]);
        Matrix sm(Fermion::ELE,final,initialCurrent[k],finalCurrent[k],
                  fai,faf,swi,swf,10000,.2,input);
        const Cplx contact=fourFermionContactAmplitude(
                Fermion::ELE,final,initialCurrent[k],finalCurrent[k],resolved.coefficients());
        amplitudes[k]=sm.result()+contact;
        close(matrix.result(),amplitudes[k],"selected SM matrix class");
        close(matrix.coeffR(),sm.coeffR(),"local contact changed pole residue");
        close(matrix.coeffS(),sm.coeffS()+contact,"local contact missing from regular coefficient");
        close(matrix.coeffSp(),sm.coeffSp(),"constant contact changed regular derivative");
        close(matrix.resoffZ(),sm.resoffZ()+contact,"local contact missing from background");
        if(kind==0)
          close(DifferentialCrossSection<matsmeft<Matrix> >(matrix).result(),
                DifferentialCrossSection<Matrix>(sm).result(),"zero Wilson cross section SM limit");
      }
      close(DifferentialCrossSection<matsmeft<Matrix> >(matrix).result(),
            differentialCrossSectionFromAmplitudes(amplitudes,Fermion::ELE,final,10000,.2),
            "selected matrix cross-section square");
    }
  }
}

template<class SMFA, class SMSW, class SMFV, class Input>
static void checkVectorSelection(const inval& smInput)
{
  static_assert(is_base_of<SMFV,FV_smeft<SMFV> >::value,
                "FV must inherit its selected SM implementation");
  checkBorrowedInputAPI<FV_smeft<SMFV>,SMEFTInput>();
  checkBorrowedInputAPI<FV_smeft<SMFV>,SMEFTval>();
  checkBorrowedInputAPI<FV_smeft<SMFV>,SMEFTvalGmu>();
  for(unsigned kind:{0u,3u})
  {
    const SMEFTInput raw(smInput,scanCoefficients(kind));
    Input point(raw); // Keep the selected input computation active during mutation.
    FA_smeft<SMFA> fa(Fermion::ELE,point);
    FV_smeft<SMFV> fv(Fermion::ELE,point);
    SMFA smfa(Fermion::ELE,point);
    SMFV smfv(Fermion::ELE,point);
    for(Fermion f:{Fermion::ELE,Fermion::MUO,Fermion::TAU,
                   Fermion::UQU,Fermion::CQU,Fermion::DQU,Fermion::SQU,Fermion::BQU,
                   Fermion::NUE,Fermion::NUM,Fermion::NUT})
    {
      fa.setftype(f); fv.setftype(f); smfv.setftype(f);
      if(kind==0) close(fv.result(),smfv.result(),"FV selected SM limit");
      if(isNeutrino(f))
      {
        close(fv.result(),fa.result(),"neutrino FV must equal shifted FA");
        const double mz=point.get(InputPar::MZc);
        const double width=mz*real(fa.result())/(6*Pi);
        close(partzwidth(fa,fv,f,point),width,"neutrino pole width");
        const double conversion=sqrt(1+pow(point.get(InputPar::GZc)/mz,2));
        close(partzwidth(fa,fv,f,point,RUNWIDTHSCHEME),width*conversion,
              "neutrino running width");
      }
      else
      {
        const SW_smeft<SMSW> sw(f,point);
        const double ratio=1-4*fabs(Qf[index(f)])*real(sw.result());
        double imaginary=0;
        if(is_base_of<FV_SMNNLO,SMFV>::value)
        {
          const double a=az0(f,point),v=vz0(f,point);
          imaginary=(a*(iz1f(f,Current::VEC,point)+iz1b(f,Current::VEC,point))
                    -v*(iz1f(f,Current::AXV,point)+iz1b(f,Current::AXV,point)))/(a*a);
        }
        close(fv.result(),fa.result()*(ratio*ratio+imaginary*imaginary),
              "FV matching FA/SW precision and imaginary contribution");
      }
      const double width=partzwidth(fa,fv,f,point);
      require(isfinite(width) && width>0,"SMEFT partial width failed");
      if(kind==0)
        close(width,partzwidth(smfa,smfv,f,point),"partial width SM limit");
    }
    for(int widthScheme:{COMPPOLESCHEME,RUNWIDTHSCHEME})
    {
      const double total=zwidth(fa,fv,point,widthScheme);
      const double smTotal=zwidth(smfa,smfv,point,widthScheme);
      require(isfinite(total) && total>0,"SMEFT total Z width failed");
      if(kind==0) close(total,smTotal,"total Z width SM limit");
      else require(abs(total-smTotal)>1e-8,"total Z width omitted SMEFT shifts");
    }
    fv.setftype(Fermion::MUO);
    FV_smeft<SMFV> copied(fv);
    copied.setftype(Fermion::NUT);
    close(copied.result(),FA_smeft<SMFA>(Fermion::NUT,point).result(),
          "FV copy lost matching SMEFT helper precision");
    copied=fv;
    close(copied.result(),fv.result(),"FV copy assignment lost helpers");
    FV_smeft<SMFV> moved(std::move(copied));
    close(moved.result(),fv.result(),"FV move lost helpers");
    point.set(SMEFTPar::CphiWB, point.get(SMEFTPar::CphiWB)+0.0001);
    close(fv.result(),FV_smeft<SMFV>(Fermion::MUO,point).result(),
          "FV did not observe input mutation");
    close(moved.result(),fv.result(),"FV copy stopped borrowing the input");
  }
}

template<class Input>
static void checkBindings(const inval& smInput)
{
  const SMEFTInput first=Input(SMEFTInput(smInput,scanCoefficients(3))), second=Input(SMEFTInput(smInput,coefficients(0)));
  FA_smeft<> fai(Fermion::ELE,first),faf(Fermion::MUO,first);
  SW_smeft<> swi(Fermion::ELE,first),swf(Fermion::MUO,first);
  const auto axialBefore=faf.result();
  auto copiedFA=faf; copiedFA.setftype(Fermion::BQU);
  close(copiedFA.result(),FA_smeft<>(Fermion::BQU,first).result(),"FA flavor setter");
  close(faf.result(),axialBefore,"FA copy flavor affected original");
  auto copiedSW=swf; copiedSW.setftype(Fermion::BQU);
  close(copiedSW.result(),SW_smeft<>(Fermion::BQU,first).result(),"SW flavor setter");
  copiedFA.setinput(second); copiedSW.setinput(second);
  close(copiedFA.result(),FA_smeft<>(Fermion::BQU,second).result(),"FA point setter");
  close(copiedSW.result(),SW_smeft<>(Fermion::BQU,second).result(),"SW point setter");
  psobs& erasedFA=faf; psobs& erasedSW=swf;
  erasedFA.setinput(second); erasedSW.setinput(second);
  const auto reboundFA=FA_smeft<>(Fermion::MUO,second).result();
  const auto reboundSW=SW_smeft<>(Fermion::MUO,second).result();
  close(faf.result(),reboundFA,"virtual FA rebinding lost SMEFT input");
  close(swf.result(),reboundSW,"virtual SW rebinding lost SMEFT input");
  require(&faf.getinput()==&second && &swf.getinput()==&second,
          "virtual rebinding retained old input");
  const inval plain(second);
  rejects([&]{ erasedFA.setinput(plain); },"FA accepted plain inval without coefficients");
  rejects([&]{ erasedSW.setinput(plain); },"SW accepted plain inval without coefficients");
  require(&faf.getinput()==&second && &swf.getinput()==&second,
          "rejected input changed SMEFT binding");
  close(faf.result(),reboundFA,"rejected input changed FA");
  close(swf.result(),reboundSW,"rejected input changed SW");
  // Like SM form factors, construction and rebinding only borrow an input.
  // Numerical parameters need to be populated before result() is called.
  SMEFTInput incomplete;
  const FA_smeft<> stagedFA(Fermion::MUO,incomplete);
  const SW_smeft<> stagedSW(Fermion::MUO,incomplete);
  erasedFA.setinput(incomplete); erasedSW.setinput(incomplete);
  require(&faf.getinput()==&incomplete && &swf.getinput()==&incomplete,
          "rebinding incomplete input failed");
  incomplete=second;
  close(stagedFA.result(),reboundFA,"FA did not observe completed input");
  close(stagedSW.result(),reboundSW,"SW did not observe completed input");
  close(faf.result(),reboundFA,"rebound FA did not observe completed input");
  close(swf.result(),reboundSW,"rebound SW did not observe completed input");
  erasedFA.setinput(second); erasedSW.setinput(second);
  // A scheme-independent SMEFTInput also carries the complete owned point.
  const SMEFTInput complete(first);
  erasedFA.setinput(complete); erasedSW.setinput(complete);
  close(faf.result(),axialBefore,"virtual FA rebinding requires derived input");
  close(swf.result(),SW_smeft<>(Fermion::MUO,first).result(),
        "virtual SW rebinding requires derived input");
  erasedFA.setinput(first); erasedSW.setinput(first);
  rejects([&]{ SW_smeft<> neutral(Fermion::NUM,first); neutral.result(); },"neutral SW accepted");
  const FV_smeft<> original(Fermion::ELE,first);
  const auto fv=original.result();
  FV_smeft<> copied(original);
  close(copied.result(),fv,"FV copy sliced SMEFT FA/SW helpers");
  require(abs(fv-FV_SMNNLO(Fermion::ELE,first.smInput()).result())>1e-9,
          "FV copy test needs a nonzero SMEFT signal");
  psobs& erasedFV=copied;
  erasedFV.setinput(second);
  close(copied.result(),FV_smeft<>(Fermion::ELE,second).result(),
        "FV virtual rebinding did not update SMEFT helpers");
  close(original.result(),fv,"FV copy rebinding changed original helpers");
  const Cplx reboundFV=copied.result();
  rejects([&]{ erasedFV.setinput(plain); },"FV accepted plain inval without coefficients");
  require(&copied.getinput()==&second,"rejected input changed FV binding");
  close(copied.result(),reboundFV,"rejected input changed FV helpers");
  FV_smeft<> reboundCopy(copied);
  erasedFV.setinput(first);
  close(copied.result(),fv,"FV rebinding did not restore SMEFT signal");
  close(reboundCopy.result(),FV_smeft<>(Fermion::ELE,second).result(),
        "FV copy after rebinding shared mutable helpers");

  matsmeft<> matrix(Fermion::ELE,Fermion::MUO,Current::AXV,Current::VEC,
                    fai,faf,swi,swf,10000,.2,first);
  const auto selected=matrix.result();
  const auto detached=[&]() {
    matsmeft<> local(matrix); matsmeft<> copy(local);
    return std::move(copy);
  }();
  close(detached.result(),selected,"matrix copy depended on destroyed matrix source");
  DifferentialCrossSection<matsmeft<> > sigma(matrix,pb);
  const double initialSigma=sigma.result();
  close(matrix.result(),selected,"cross section changed caller current channel");
  matrix.setkinvar(14400,-.4);
  close(sigma.result(),initialSigma,"cross section retained caller matrix state");
  sigma.setkinvar(14400,-.4);
  close(sigma.result(),DifferentialCrossSection<matsmeft<> >(matrix,pb).result(),"cross section kinematics setter");
  close(sigma.result(),pb*DifferentialCrossSection<matsmeft<> >(matrix).result(),"cross section units");
  auto copiedSigma=sigma;
  copiedSigma.setkinvar(8100,.5);
  close(sigma.result(),DifferentialCrossSection<matsmeft<> >(matrix,pb).result(),"cross section copy shared mutable state");
  close(sigma.matrix().result(),matrix.result(),"cross section changed stored current channel");
  for(double bad:{0.0,-1.0,numeric_limits<double>::quiet_NaN()})
    rejects([&]{ DifferentialCrossSection<matsmeft<> > invalid(matrix,bad); invalid.result(); },"bad cross section units accepted");
  rejects([&]{ sigma.setkinvar(-1,.2); sigma.result(); },"bad energy accepted");
  sigma.setkinvar(10000,.2);
  rejects([&]{ sigma.setkinvar(10000,1.1); sigma.result(); },"bad angle accepted");
  const double mz=first.smInput().get(InputPar::MZc);
  sigma.setkinvar(mz*mz,.2);
  require(isfinite(sigma.result()) && sigma.result()>0,
          "default NNLO cross section rejected the finite real Z pole");

  matrix.setkinvar(10000,.2);
  const SMEFTInput equivalent(first);
  fai.setinput(equivalent); faf.setinput(equivalent);
  swi.setinput(equivalent); swf.setinput(equivalent);
  close(matrix.result(),selected,"equivalent copied SMEFT form-factor input changed amplitude");
  psobs& erasedMatrix=matrix;
  erasedMatrix.setinput(second);
  fai.setinput(second); faf.setinput(second); swi.setinput(second); swf.setinput(second);
  const matsmeft<> rebound(Fermion::ELE,Fermion::MUO,Current::AXV,Current::VEC,
                          fai,faf,swi,swf,10000,.2,second);
  const auto reboundResult=rebound.result();
  close(matrix.result(),reboundResult,"virtual matrix rebinding lost SMEFT input");
  close(matrix.contactAmplitude(),rebound.contactAmplitude(),"virtual matrix rebinding retained old coefficients");
  require(&matrix.getinput()==&second,"virtual matrix rebinding retained old SM input");
  rejects([&]{ erasedMatrix.setinput(plain); },"matrix accepted plain inval without coefficients");
  require(&matrix.getinput()==&second,"rejected input changed matrix binding");
  close(matrix.result(),reboundResult,"rejected input changed matrix amplitude");
  close(matrix.contactAmplitude(),rebound.contactAmplitude(),"rejected input changed matrix coefficients");
  matrix.setinput(first);
  fai.setinput(first); faf.setinput(first); swi.setinput(first); swf.setinput(first);
  close(matrix.result(),selected,"typed matrix rebinding did not restore SMEFT amplitude");
  close(matrix.contactAmplitude(),fourFermionContactAmplitude(Fermion::ELE,Fermion::MUO,
      Current::AXV,Current::VEC,first),"typed matrix rebinding did not restore coefficients");
  matrix.setinput(second);
  fai.setinput(second); faf.setinput(second); swi.setinput(second); swf.setinput(second);
  matrix.setftype(Fermion::ELE,Fermion::BQU);
  faf.setftype(Fermion::BQU); swf.setftype(Fermion::BQU);
  const matsmeft<> bottom(Fermion::ELE,Fermion::BQU,Current::AXV,Current::VEC,
                         fai,faf,swi,swf,10000,.2,second);
  close(matrix.result(),bottom.result(),"matrix flavor setter after rebinding factors");
}

static void checkOrdinaryPoleBindings(const inval& smInput)
{
  const SMEFTInput point(smInput,coefficients(0)),other(point);
  // Like the SM matrix, the wrapper uses supplied form-factor values. An
  // equivalent copy of the input need not have the same object address.
  FA_SMNLO fai(Fermion::ELE,point);
  FA_SMNNLO faf(Fermion::MUO,point);
  SW_SMNNLO swi(Fermion::ELE,point);
  SW_SMNLO swf(Fermion::MUO,point);
  const matel sm(Fermion::ELE,Fermion::MUO,Current::AXV,Current::VEC,
                 fai,faf,swi,swf,10000,.2,point);
  const auto expected=sm.result();
  const matsmeft<matel> matrix(Fermion::ELE,Fermion::MUO,
      Current::AXV,Current::VEC,fai,faf,swi,swf,10000,.2,point);
  close(matrix.result(),expected,"matching ordinary SM form factors rejected");
  faf.setinput(other);
  close(matrix.result(),expected,"equivalent copied FA input changed amplitude");
  swf.setinput(other);
  close(matrix.result(),expected,"equivalent copied SW input changed amplitude");
  fai.setinput(other); swi.setinput(other);
  close(matrix.result(),expected,"equivalent copied form-factor inputs changed amplitude");

  // Fixed values have no fermion metadata. Their nominal input may differ;
  // callers remain responsible for supplying appropriate numerical values.
  const psobsfix fixedFAi(real(fai.result()),other),fixedFAf(real(faf.result()),other),
                 fixedSWi(real(swi.result()),other),fixedSWf(real(swf.result()),other);
  const matsmeft<matel> fixed(Fermion::ELE,Fermion::MUO,
      Current::AXV,Current::VEC,fixedFAi,fixedFAf,fixedSWi,fixedSWf,10000,.2,point);
  close(fixed.result(),expected,"fixed psobs values no longer accepted");
}

static void checkContactWithoutScatteringInputs()
{
  const SMEFTInput input=coefficients(2);
  const double nan=numeric_limits<double>::quiet_NaN();
  const psobsfix unused(nan,input);
  matsmeft<> matrix(Fermion::ELE,Fermion::MUO,Current::VEC,Current::AXV,
                    unused,unused,unused,unused,nan,nan,input);
  close(matrix.contactAmplitude(),fourFermionContactAmplitude(Fermion::ELE,Fermion::MUO,
      Current::VEC,Current::AXV,input),"local contact depended on scattering inputs");
  rejects([&]{ matrix.result(); },"full matrix accepted undefined scattering inputs");
  matrix.setftype(Fermion::ELE,Fermion::NUM);
  close(matrix.contactAmplitude(),fourFermionContactAmplitude(Fermion::ELE,Fermion::NUM,
      Current::VEC,Current::AXV,input),"standalone neutrino contact was unavailable");
}

static void checkNNLO2Selection()
{
  SMval smInput=makeSM();
  smInput.set(InputPar::MS,.342);
  smInput.set(InputPar::MU,.246);
  smInput.set(InputPar::MD,.246);
  smInput.set(InputPar::MM,.1057);
  smInput.set(InputPar::ME,.000511);
  const SMEFTInput point(smInput,coefficients(3));
  const FA_smeft<> fai(Fermion::ELE,point),faf(Fermion::MUO,point);
  const SW_smeft<> swi(Fermion::ELE,point),swf(Fermion::MUO,point);
  matsmeft<mat_SMNNLO2> matrix(Fermion::ELE,Fermion::MUO,Current::VEC,Current::VEC,
                             fai,faf,swi,swf,10000,.2,point);
  mat_SMNNLO2 sm(Fermion::ELE,Fermion::MUO,Current::VEC,Current::VEC,
                fai,faf,swi,swf,10000,.2,point);
  for(unsigned k=0;k<4;++k)
  {
    matrix.setform(initialCurrent[k],finalCurrent[k]);
    sm.setform(initialCurrent[k],finalCurrent[k]);
    const Cplx contact=fourFermionContactAmplitude(Fermion::ELE,Fermion::MUO,
        initialCurrent[k],finalCurrent[k],point);
    close(matrix.result(),sm.result()+contact,"NNLO2 wrapper lost selected SM contributions");
    close(matrix.resoffZ(),sm.resoffZ()+contact,"NNLO2 wrapper changed off-resonance assembly");
  }
}

template<class Input>
static void checkPointSnapshots(const inval& smInput)
{
  auto eft=coefficients(3);
  const SMEFTInput original=Input(SMEFTInput(smInput,eft));
  SMEFTInput copy(original);
  SMEFTInput moved(std::move(copy));
  eft.clearWilsonCoefficients();
  close(moved.coefficients().get(SMEFTPar::CphiD),6.0516e-5,"resolved point aliases caller coefficients");
  close(moved.smInput().get(InputPar::MWc),original.smInput().get(InputPar::MWc),"resolved point move changed mass");
  const auto detached=[]() {
    const SMval local=makeSM(); const SMvalGmu gmu(local);
    return InputPoint<>(SMEFTInput(gmu,coefficients(3)));
  }();
  require(detached.smInput().get(InputPar::MWc)>80,"resolved point borrows destroyed input");
}
template<class Input>
static void checkInputClass(const inval& smInput)
{
  using LOInput = typename conditional<is_base_of<SMEFTvalGmu,Input>::value,
                                      InputPoint<dr_SMLO>,Input>::type;
  using NLOInput = typename conditional<is_base_of<SMEFTvalGmu,Input>::value,
                                       InputPoint<dr_SMNLO>,Input>::type;
  checkAasScan<Input>(smInput);
  checkSelection<FA_SMLO,SW_SMLO,matel,dr_SMLO,LOInput>(smInput);
  checkSelection<FA_SMNLO,SW_SMNLO,mat_SMNLO,dr_SMNLO,NLOInput>(smInput);
  checkSelection<FA_SMNNLO,SW_SMNNLO,mat_SMNNLO,dr_SMNNLO,Input>(smInput);
  checkSelection<FA_SMNNLO,SW_SMNNLO,mat_SMaas,dr_SMNNLO,Input>(smInput);
  checkVectorSelection<FA_SMLO,SW_SMLO,FV_SMLO,Input>(smInput);
  checkVectorSelection<FA_SMNLO,SW_SMNLO,FV_SMNLO,Input>(smInput);
  checkVectorSelection<FA_SMNNLO,SW_SMNNLO,FV_SMNNLO,Input>(smInput);
  checkBindings<Input>(smInput);
  checkOrdinaryPoleBindings(smInput);
  checkPointSnapshots<Input>(smInput);
}

int main()
{
  try {
    static_assert(is_base_of<psobs,FA_smeft<> >::value,"FA remains a psobs");
    static_assert(is_base_of<psobs,SW_smeft<> >::value,"SW remains a psobs");
    checkBorrowedInputAPI<FA_smeft<>,SMEFTInput>();
    checkBorrowedInputAPI<SW_smeft<>,SMEFTInput>();
    checkBorrowedInputAPI<FA_smeft<>,SMEFTval>();
    checkBorrowedInputAPI<SW_smeft<>,SMEFTval>();
    checkBorrowedInputAPI<FA_smeft<>,SMEFTvalGmu>();
    checkBorrowedInputAPI<SW_smeft<>,SMEFTvalGmu>();
    checkBorrowedMatrixInputAPI<matsmeft<>,SMEFTInput>();
    checkBorrowedMatrixInputAPI<matsmeft<>,SMEFTval>();
    checkBorrowedMatrixInputAPI<matsmeft<>,SMEFTvalGmu>();
    checkLabelAPI();
    checkContactWithoutScatteringInputs();
    checkNNLO2Selection();
    const SMval direct=makeSM(); const SMvalGmu derived(direct);
    checkFrozen(direct,derived);
    checkInputClass<SMEFTval>(direct);
    checkInputClass<SMEFTvalGmu>(derived);
    const auto zero=coefficients(0);
    const InputPoint<dr_SMLO> lo(SMEFTInput(derived,zero));
    const InputPoint<dr_SMNLO> nlo(SMEFTInput(derived,zero));
    const InputPoint<> nnlo(SMEFTInput(derived,zero));
    require(abs(lo.smInput().get(InputPar::MWc)-nlo.smInput().get(InputPar::MWc))>.001,
            "LO and NLO solver selections did not change mass");
    require(abs(nlo.smInput().get(InputPar::MWc)-nnlo.smInput().get(InputPar::MWc))>.001,
            "NLO and NNLO solver selections did not change mass");
    cout<<"Public SMEFT templates, frozen NNLO+ predictions and object bindings: PASS\n";
  } catch(const exception& error) {
    cerr<<"SMEFT templates: FAIL: "<<error.what()<<'\n';return 1;
  }
  return 0;
}
