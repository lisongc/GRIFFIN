/*
  File: test_smeft_aas.cc
  Purpose: Check template SMEFT mixed electroweak/QCD amplitudes,
           full and SM results, and cross sections against a separate assembly.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-11-16
*/

// Integration of the existing mixed electroweak/QCD SM amplitude into the
// SMEFT form-factor and matrix-element templates. These checks independently assemble the public
// low-level ingredients; they are not an independent theory calculation.
#include "griffin/SMEFT.h"
#include "template_observables.h"
#include "griffin/sm/ff0.h"
#include "griffin/sm/xscaas.h"
#include "griffin/smeft/ff0_smeft.h"
#include "griffin/smeft/xsc_smeft.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace std;

using namespace griffin;
using smeft_test::Amplitudes;
using smeft_test::Kinematics;

const Generation one=Generation::first;
const Generation two=Generation::second;
const Generation three=Generation::third;
const double pbPerGeV2=0.38937966e9;

static void require(bool condition, const string& message)
{
  if(!condition) throw runtime_error(message);
}

static void close(Cplx actual, Cplx expected, const string& message,
           double relative=3e-12, double absolute=1e-15)
{
  if(!isfinite(real(actual)) || !isfinite(imag(actual))
      || !isfinite(real(expected)) || !isfinite(imag(expected))
      || abs(actual-expected)
          > absolute+relative*max(abs(actual),abs(expected)))
    throw runtime_error(message);
}

static SMval makeSM(double alphaS=0.1179)
{
  SMval input;
  input.set(InputPar::MZ,91.1876);
  input.set(InputPar::MW,80.377);
  input.set(InputPar::GamZ,2.4952);
  input.set(InputPar::GamW,2.085);
  input.set(InputPar::al,1.0/137.03599976);
  input.set(InputPar::als,alphaS);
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

// 0: zero, 1: vertices, 2: contacts, 3: both. All supported final-state
// families receive nonzero direct coefficients in the appropriate cases.
static SMEFTInput coefficients(unsigned kind, double sign=1.0)
{
  SMEFTInput result;
  result.setLambdaGeV(246.0);
  if(kind==1 || kind==3)
  {
    result.set(SMEFTPar::CphiD, sign*.0003);
    result.set(SMEFTPar::CphiWB, sign*.0002);
    for(Generation generation : {one,two,three})
    {
      result.set(Wilson2::Cphil1, generation,generation,sign*.0001);
      result.set(Wilson2::Cphil3, generation,generation,-sign*.00015);
      result.set(Wilson2::Cphie, generation,generation,sign*.00012);
      result.set(Wilson2::Cphiq1, generation,generation,sign*.00008);
      result.set(Wilson2::Cphiq3, generation,generation,-sign*.00011);
      result.set(Wilson2::Cphiu, generation,generation,sign*.00009);
      result.set(Wilson2::Cphid, generation,generation,-sign*.00007);
    }
  }
  if(kind==2 || kind==3)
  {
    for(Generation generation : {two,three})
    {
      result.set(Wilson4::Cll, one,one,generation,generation,sign*.0004);
      result.set(Wilson4::Cll, one,generation,generation,one,sign*.0001);
      result.set(Wilson4::Cle, one,one,generation,generation,-sign*.0002);
      result.set(Wilson4::Cle, generation,generation,one,one,sign*.0003);
      result.set(Wilson4::Cee, one,one,generation,generation,sign*.0002);
    }
    for(Generation generation : {one,two,three})
    {
      result.set(Wilson4::Clq1, one,one,generation,generation,sign*.0003);
      result.set(Wilson4::Clq3, one,one,generation,generation,-sign*.0001);
      result.set(Wilson4::Clu, one,one,generation,generation,sign*.0002);
      result.set(Wilson4::Cld, one,one,generation,generation,-sign*.0002);
      result.set(Wilson4::Cqe, generation,generation,one,one,sign*.00015);
      result.set(Wilson4::Ceu, one,one,generation,generation,-sign*.0001);
      result.set(Wilson4::Ced, one,one,generation,generation,sign*.0001);
    }
  }
  return result;
}

class FixedPoleInput : public psobs {
  Cplx value_;
public:
  FixedPoleInput(Cplx value, const inval& input) : psobs(input), value_(value) {}
  Cplx result() const override { return value_; }
};

static Cplx explicitFA(Fermion f, const inval& input, const SMEFTInput& eft)
{
  return FA_SMNNLO(f,input).result()
      +2.0*az0(f,input)*directZAxialShift(f,input,eft);
}

static Cplx explicitSW(Fermion f, const inval& input, const SMEFTInput& eft)
{
  const Fermion type=f;
  const double a=az0(type,input), v=vz0(type,input);
  const double da=directZAxialShift(f,input,eft);
  const double dv=directZVectorShift(f,input,eft);
  return SW_SMNNLO(f,input).result()-(dv/a-v*da/(a*a))/(4.0*fabs(Qf[index(type)]));
}

struct Assembly {
  Amplitudes total, previous, poleAddition, backgroundAddition, contacts;
};

static Assembly assemble(const inval& input, const SMEFTInput& eft,
                  const Kinematics& point)
{
  const FixedPoleInput fai(explicitFA(point.initial,input,eft),input);
  const FixedPoleInput faf(explicitFA(point.final,input,eft),input);
  const FixedPoleInput swi(explicitSW(point.initial,input,eft),input);
  const FixedPoleInput swf(explicitSW(point.final,input,eft),input);
  const double mz=input.get(InputPar::MZc);
  const Cplx denominator(point.s-mz*mz,mz*input.get(InputPar::GZc));
  const Current ci[]={Current::VEC,Current::AXV,Current::VEC,Current::AXV};
  const Current cf[]={Current::VEC,Current::VEC,Current::AXV,Current::AXV};
  Assembly result;
  for(unsigned k=0;k<4;++k)
  {
    // Use two concrete objects: a base reference to the extended object is
    // not a reliable way to request the old nonvirtual residue/remainder.
    const mat_SMNNLO oldMatrix(point.initial,point.final,ci[k],cf[k],
        fai,faf,swi,swf,point.s,point.cosTheta,input);
    const mat_SMaas extendedMatrix(point.initial,point.final,ci[k],cf[k],
        fai,faf,swi,swf,point.s,point.cosTheta,input);
    result.contacts[k]=fourFermionContactAmplitude(point.initial,point.final,ci[k],cf[k],eft);
    result.previous[k]=oldMatrix.result()+result.contacts[k];
    result.poleAddition[k]=(extendedMatrix.coeffR()-oldMatrix.coeffR())/denominator;
    result.backgroundAddition[k]=extendedMatrix.resoffZaas();
    result.total[k]=extendedMatrix.result()+result.contacts[k];
    close(result.total[k],result.previous[k]+result.poleAddition[k]
          +result.backgroundAddition[k],"explicit residue/background decomposition");
  }
  return result;
}

static double square(const Amplitudes& a, const Kinematics& point)
{
  double even=0.0;
  for(Cplx value:a) even+=norm(value);
  const bool quark=point.final==Fermion::UQU || point.final==Fermion::DQU
      || point.final==Fermion::SQU || point.final==Fermion::CQU || point.final==Fermion::BQU;
  const double c=point.cosTheta;
  return (quark?3.0:1.0)*point.s/(32.0*Pi)*point.unitConversion
      *((1.0+c*c)*even+4.0*c*real(a[0]*conj(a[3])+a[2]*conj(a[1])));
}

template<class Input>
static unsigned testScan(const inval& input)
{
  const SMEFTInput zero=coefficients(0);
  const SMEFTInput smPoint=Input(SMEFTInput(input,zero));
  double maxPoleAddition=0.0, maxBackgroundAddition=0.0, maxCrossSectionChange=0.0;
  unsigned points=0;
  for(unsigned kind=0;kind<=3;++kind)
    for(double sign : {-1.0,1.0})
    {
      if(kind==0 && sign<0.0) continue;
      const SMEFTInput eft=coefficients(kind,sign);
      const SMEFTInput resolved=Input(SMEFTInput(input,eft));
      for(Fermion final : {Fermion::MUO,Fermion::TAU,Fermion::UQU,Fermion::DQU,
                            Fermion::SQU,Fermion::CQU,Fermion::BQU})
        for(double energy : {50.0,60.0,90.0,95.0,120.0})
          for(double cosine : {-.3,.5})
          {
            const Kinematics point(Fermion::ELE,final,energy*energy,cosine,pbPerGeV2);
            const Assembly full=assemble(resolved,eft,point);
            const Assembly sm=assemble(smPoint,zero,point);
            const auto actual=smeft_test::amplitudes(resolved,point);
            const auto actualSM=smeft_test::amplitudes(smPoint,point);
            const auto actualContact=smeft_test::contacts(resolved,point);
            for(unsigned k=0;k<4;++k)
            {
              close(actual[k],full.total[k],"public full amplitude does not use complete mat_SMaas");
              close(actualSM[k],sm.total[k],"public SM result does not use complete mat_SMaas");
              close(actualContact[k],full.contacts[k],"contact contribution changed in extended amplitude");
              maxPoleAddition=max(maxPoleAddition,abs(full.poleAddition[k]));
              maxBackgroundAddition=max(maxBackgroundAddition,abs(full.backgroundAddition[k]));
            }
            const double sigma=smeft_test::crossSection(resolved,point);
            const double sigmaSM=smeft_test::crossSection(smPoint,point);
            const double fullSquare=square(full.total,point), smSquare=square(sm.total,point);
            close(sigma,fullSquare,"extended full angular square");
            close(sigmaSM,smSquare,"extended SM angular square");
            close(sigma-sigmaSM,fullSquare-smSquare,
                  "explicit finite total-minus-SM comparison",3e-11,2e-12);
            maxCrossSectionChange=max(maxCrossSectionChange,
                fabs(fullSquare-square(full.previous,point)));
            ++points;
          }
    }
  require(maxPoleAddition>1e-12,"scan did not exercise the extra imaginary pole residue");
  require(maxBackgroundAddition>1e-12,"scan did not exercise the extra off-resonance term");
  require(maxCrossSectionChange>1e-7,"scan has no measurable added SM contribution");
  return points;
}

template<class Input>
static void testZeroStrongCoupling(const inval& input)
{
  for(unsigned kind : {0u,3u})
  {
    const SMEFTInput eft=coefficients(kind);
    const SMEFTInput resolved=Input(SMEFTInput(input,eft));
    for(Fermion final : {Fermion::MUO,Fermion::BQU})
      for(double energy : {50.0,90.0,120.0})
      {
        const Kinematics point(Fermion::ELE,final,energy*energy,.5,pbPerGeV2);
        const Assembly expected=assemble(resolved,eft,point);
        const auto actual=smeft_test::amplitudes(resolved,point);
        for(unsigned k=0;k<4;++k)
        {
          close(expected.poleAddition[k],0.0,"alpha_s=0 left an added pole term",0.0,1e-22);
          close(expected.backgroundAddition[k],0.0,"alpha_s=0 left an added background term",0.0,0.0);
          close(actual[k],expected.previous[k],"alpha_s=0 failed to recover mat_SMNNLO");
        }
        close(smeft_test::crossSection(resolved,point),square(expected.previous,point),
              "alpha_s=0 full cross section differs from old SM content");
      }
  }
}

int main()
{
  try
  {
    const SMval direct=makeSM();
    const SMvalGmu derived(direct);
    const unsigned count=testScan<SMEFTval>(direct)
        +testScan<SMEFTvalGmu>(derived);
    // Set alpha_s=0 before solving the Gmu input.
    const SMval zeroStrong=makeSM(0.0);
    const SMvalGmu zeroStrongGmu(zeroStrong);
    close(getalphas(50.0*50.0,91.1876*91.1876,0.0),0.0,
          "zero strong-coupling running limit",0.0,0.0);
    testZeroStrongCoupling<SMEFTval>(zeroStrong);
    testZeroStrongCoupling<SMEFTvalGmu>(zeroStrongGmu);
    cout << "Mixed electroweak/QCD SMEFT amplitude tests: PASS ("
              << count << " scan points plus zero-alpha_s limits)\n";
    return 0;
  }
  catch(const exception& error)
  {
    cerr << "Mixed electroweak/QCD SMEFT amplitude tests: FAIL: " << error.what() << '\n';
    return 1;
  }
}
