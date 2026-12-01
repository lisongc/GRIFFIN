/*
  File: test_native_smeft.cc
  Purpose: Test finite SMEFT mass matching, direct shifts, observables, amplitude
           assembly, full cross-section squares, ownership and domain validation.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-11-16
*/

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include "griffin/sm/EWPOZ2.h"
#include "griffin/sm/SMvalG.h"
#include "griffin/sm/ff.h"
#include "griffin/sm/ff0.h"
#include "template_observables.h"
#include "gmu_equation_check.h"
#include "griffin/smeft/ff0_smeft.h"
#include "griffin/sm/xscaas.h"

using namespace griffin;
using smeft_test::Amplitudes;
using smeft_test::Kinematics;
using smeft_test::PoleQuantity;

namespace {

const Generation one = Generation::first;
const Generation two = Generation::second;
const double pbPerGeV2 = 0.38937966e9;

void require(bool condition, const std::string& message)
{
  if(!condition) throw std::runtime_error(message);
}

void close(Cplx actual, Cplx expected, const std::string& message,
           double relative = 3.0e-12, double absolute = 1.0e-15)
{
  if(!std::isfinite(real(actual)) || !std::isfinite(imag(actual))
      || std::abs(actual-expected)
         > absolute+relative*std::max(std::abs(actual),std::abs(expected)))
    throw std::runtime_error(message);
}

template<typename Callable>
void throws(const Callable& call, const std::string& message)
{
  try { call(); }
  catch(const std::exception&) { return; }
  throw std::runtime_error(message);
}

template<typename Callable>
void throwsInvalidArgument(const Callable& call, const std::string& message)
{
  try { call(); }
  catch(const std::invalid_argument&) { return; }
  throw std::runtime_error(message);
}

SMval makeSM()
{
  SMval input;
  input.set(InputPar::MZ,91.1876); input.set(InputPar::MW,80.377);
  input.set(InputPar::GamZ,2.4952); input.set(InputPar::GamW,2.085);
  input.set(InputPar::al,1.0/137.03599976); input.set(InputPar::als,0.1179);
  input.set(InputPar::MH,125.1); input.set(InputPar::MT,172.5); input.set(InputPar::MB,2.87);
  input.set(InputPar::MC,0.652); input.set(InputPar::ML,1.777);
  input.set(InputPar::MS,0.0); input.set(InputPar::MU,0.0); input.set(InputPar::MD,0.0);
  input.set(InputPar::MM,0.0); input.set(InputPar::ME,0.0);
  input.set(InputPar::Delal,0.059); input.set(InputPar::Gmu,1.166379e-5);
  return input;
}

SMEFTInput zero(double lambda = 246.0)
{
  SMEFTInput result;
  result.setLambdaGeV(lambda);
  return result;
}

SMEFTInput benchmark(double factor = 1.0, double lambda = 246.0)
{
  SMEFTInput result = zero(lambda);
  result.setCphiD(0.0003*factor);
  result.setCphiWB(0.0002*factor);
  result.setCphil1(one,one,0.0001*factor);
  result.setCphil3(two,two,-0.00015*factor);
  result.setCphie(two,two,0.00012*factor);
  result.setCll(one,one,two,two,0.0004*factor);
  result.setCll(one,two,two,one,0.0001*factor);
  result.setCle(one,one,two,two,-0.0002*factor);
  result.setCle(two,two,one,one,0.0003*factor);
  result.setCee(one,one,two,two,0.0002*factor);
  return result;
}

Kinematics point(double energy = 90.0, Fermion final = Fermion::MUO)
{
  return Kinematics(Fermion::ELE,final,energy*energy,0.5,pbPerGeV2);
}

Amplitudes independentSM(
    const inval& input, const Kinematics& where)
{
  const FA_SMNNLO fai(where.initial,input), faf(where.final,input);
  const SW_SMNNLO swi(where.initial,input), swf(where.final,input);
  const Current initial[]={Current::vector,Current::axial,Current::vector,Current::axial};
  const Current final[]={Current::vector,Current::vector,Current::axial,Current::axial};
  Amplitudes result;
  for(std::size_t k=0; k<result.size(); ++k)
  {
    const mat_SMaas matrix(where.initial,where.final,
        initial[k],final[k],
        fai,faf,swi,swf,where.s,where.cosTheta,input);
    result[k] = matrix.result();
  }
  return result;
}

double independentSquare(const Amplitudes& a,
                          const Kinematics& where)
{
  const double c = where.cosTheta;
  const double color = (where.final == Fermion::DQU || where.final == Fermion::UQU
      || where.final == Fermion::SQU || where.final == Fermion::CQU
      || where.final == Fermion::BQU) ? 3.0 : 1.0;
  double even = 0.0;
  for(Cplx value : a) even += std::norm(value);
  return color*where.s/(32.0*Pi)*where.unitConversion
    *((1.0+c*c)*even+4.0*c*real(a[0]*conj(a[3])+a[2]*conj(a[1])));
}

void samePrediction(const SMEFTInput& first,
                    const SMEFTInput& second,
                    const std::string& label)
{
  for(PoleQuantity observable : {PoleQuantity::SW,PoleQuantity::FA,
                                     PoleQuantity::FV})
    close(smeft_test::observable(observable,Fermion::ELE,first),
          smeft_test::observable(observable,Fermion::ELE,second),label);
  close(first.get(InputPar::MWc),second.get(InputPar::MWc),label);
  const auto a = smeft_test::amplitudes(first,point()), b = smeft_test::amplitudes(second,point());
  for(std::size_t k=0; k<a.size(); ++k) close(a[k],b[k],label);
  close(smeft_test::crossSection(first,point()),
        smeft_test::crossSection(second,point()),label);
}

void testZeroAndSquare(const inval& context, EWInputScheme scheme)
{
  const SMEFTInput prediction=smeft_test::resolveInput<>(SMEFTInput(context,zero()),scheme);
  const inval& input = prediction;
  if(scheme==EWInputScheme::AlphaMWMZ)
    close(input.get(InputPar::MWc),context.get(InputPar::MWc),
          "zero SMEFT changed direct MW",2.0e-11,1.0e-10);
  else
  {
    smeft_test::checkGmuEquation(prediction,"zero SMEFT Gmu mass equation");
    const SMEFTInput smPoint(context,zero());
    smeft_test::checkGmuEquation(smPoint,"SM Gmu mass equation");
    close(input.get(InputPar::GamWc),
          smeft_test::gmuPoleWidth(input,input.get(InputPar::MWc)),
          "zero SMEFT Gmu width formula");
    close(context.get(InputPar::GamWc),
          smeft_test::gmuPoleWidth(context,context.get(InputPar::MWc)),
          "SM Gmu width formula");
  }
  for(Fermion fermion : {Fermion::ELE,Fermion::MUO,Fermion::TAU,
                         Fermion::UQU,Fermion::BQU})
  {
    close(smeft_test::observable(PoleQuantity::SW,fermion,prediction),
          SW_SMNNLO(fermion,input).result(),"zero SW is not highest SM");
    close(smeft_test::observable(PoleQuantity::FA,fermion,prediction),
          FA_SMNNLO(fermion,input).result(),"zero FA is not highest SM");
    // Legacy FV constructors allocate their own FA/SW helpers. This small
    // comparison deliberately tests the existing public highest-SM result.
    close(smeft_test::observable(PoleQuantity::FV,fermion,prediction),
          FV_SMNNLO(fermion,input).result(),"zero FV is not highest SM");
  }
  for(Fermion final : {Fermion::MUO,Fermion::BQU})
    for(double energy : {50.0,90.0,95.0,120.0})
    {
      const Kinematics where = point(energy,final);
      const auto expected = independentSM(input,where);
      const auto actual = smeft_test::amplitudes(prediction,where);
      const auto contacts = smeft_test::contacts(prediction,where);
      for(std::size_t k=0; k<actual.size(); ++k)
      {
        close(actual[k],expected[k],"zero amplitude differs from full SM");
        close(contacts[k],0.0,"zero input produced contact amplitude",0.0,0.0);
      }
      const auto result = smeft_test::crossSection(prediction,where);
      close(result,independentSquare(expected,where),"full SM square mismatch");
    }

  const SMEFTInput nonzero=smeft_test::resolveInput<>(SMEFTInput(context,benchmark()),scheme);
  const Current initial[]={Current::vector,Current::axial,Current::vector,Current::axial};
  const Current final[]={Current::vector,Current::vector,Current::axial,Current::axial};
  for(double energy : {50.0,90.0,120.0})
  {
    const Kinematics where = point(energy);
    const auto a = smeft_test::amplitudes(nonzero,where);
    close(smeft_test::crossSection(nonzero,where),
          independentSquare(a,where),"nonzero prediction is not the full square");
    const FA_smeft<> fai(where.initial,nonzero), faf(where.final,nonzero);
    const SW_smeft<> swi(where.initial,nonzero), swf(where.final,nonzero);
    matsmeft<mat_SMaas> matrix(where.initial,where.final,Current::vector,Current::vector,
        fai,faf,swi,swf,where.s,where.cosTheta,nonzero);
    for(std::size_t k=0; k<a.size(); ++k)
    {
      matrix.setform(initial[k],final[k]);
      close(matrix.result(),a[k],"single-channel ordering");
    }
  }
}

void testFVAndLambda(const inval& context, EWInputScheme scheme)
{
  const SMEFTInput prediction=smeft_test::resolveInput<>(SMEFTInput(context,benchmark()),scheme);
  const SMEFTInput scaled=smeft_test::resolveInput<>(SMEFTInput(context,benchmark(4.0,492.0)),scheme);
  samePrediction(prediction,scaled,"C/Lambda^2 rescaling changed finite result");
  const inval& input = prediction;
  for(Fermion fermion : {Fermion::ELE,Fermion::MUO,Fermion::BQU})
  {
    const Fermion type = fermion;
    const Cplx fa = smeft_test::observable(PoleQuantity::FA,fermion,prediction);
    const Cplx sw = smeft_test::observable(PoleQuantity::SW,fermion,prediction);
    const Cplx fv = smeft_test::observable(PoleQuantity::FV,fermion,prediction);
    const double a0 = az0(type,input), v0 = vz0(type,input);
    const double imaginaryRatio =
      (a0*(iz1f(type,Current::vector,input)+iz1b(type,Current::vector,input))
       -v0*(iz1f(type,Current::axial,input)+iz1b(type,Current::axial,input)))/(a0*a0);
    const double q = 1.0-4.0*std::fabs(Qf[index(type)])*real(sw);
    close(fv,fa*(q*q+imaginaryRatio*imaginaryRatio),"FV lost FA/SW identity");
    require(std::abs(fv-fa*q*q)>1.0e-15,"FV test has no absorptive contribution");
    const double dv = directZVectorShift(type,input,benchmark());
    require(std::abs(fv-(v0*v0+2.0*v0*dv))>1.0e-8,
            "FV reverted to independent tree direct formula");
  }
}

// Independently evaluate the native finite fixed-point equation at its
// returned point. This checks the equation itself, not a derivative or a
// first-order approximation to its solution.
void checkFiniteEquation(const SMEFTInput& prediction)
{
  const inval& input=prediction;
  const SMEFTInput& coefficients=prediction;
  const double mw=input.get(InputPar::MWc);
  const double mz=input.get(InputPar::MZc);
  const double gmu=input.get(InputPar::Gmu);
  const double alpha=input.get(InputPar::al);
  const double k=Pi*alpha/(std::sqrt(2.0)*gmu*mz*mz);
  const double root=std::sqrt(1.0-4.0*k);
  const double cw2=(1.0+root)/2.0, sw2=(1.0-root)/2.0;
  const double muonDecay=coefficients.Cphil3(one,one)
      +coefficients.Cphil3(two,two)
      -.5*coefficients.Cll(one,two,two,one);
  // This is a unique-operator strength. The reversed spelling is an alias,
  // so adding its getter here would count the same operator twice.
  const double matching=coefficients.inverseLambdaSquaredGeV()
      /(std::sqrt(2.0)*gmu)
      *(2.0*std::sqrt(cw2/sw2)*coefficients.CphiWB()
         +cw2/(2.0*sw2)*coefficients.CphiD()+muonDecay);
  const double additive=-k/root*matching;
  const double smDeltaR=real(dr_SMNNLO(input).result());
  const double next=mz*mz*(.5+.5*std::sqrt(1.0-4.0*k*(1.0+smDeltaR))+additive);
  const double residual=std::fabs(next-mw*mw);
  // The public solver uses a fixed 1e-4 GeV^2 residual tolerance. Independent
  // square-root arithmetic and MW*MW can differ by a few floating-point ulps.
  require(residual<=1e-4+5e-11,
          "returned MW does not solve the independently evaluated finite equation");
}

void testFiniteGmu(const inval& context, EWInputScheme scheme)
{
  SMEFTInput plus = zero(), minus = zero();
  plus.setCphiWB(0.00060516); minus.setCphiWB(-0.00060516);
  const SMEFTInput p=smeft_test::resolveInput<>(SMEFTInput(context,plus),scheme), m=smeft_test::resolveInput<>(SMEFTInput(context,minus),scheme);
  const SMEFTInput z=smeft_test::resolveInput<>(SMEFTInput(context,zero()),scheme);
  const double mwp = p.get(InputPar::MWc);
  const double mwm = m.get(InputPar::MWc);
  const double mw0 = z.get(InputPar::MWc);
  require(mwp<mw0 && mwm>mw0,"finite Gmu MW has incorrect shift direction");
  require(std::fabs(mwp+mwm-2.0*mw0)>1.0e-7,
          "finite Gmu MW was accidentally linearized");
  const SMEFTInput mixed=smeft_test::resolveInput<>(SMEFTInput(context,benchmark()),scheme);
  checkFiniteEquation(p); checkFiniteEquation(m);
  checkFiniteEquation(z); checkFiniteEquation(mixed);
  const double gw = p.get(InputPar::GamWc);
  const double expectedWidth = 0.3376186*p.get(InputPar::Gmu)
      *powint(mwp,3)*(1.0+0.2122066*p.get(InputPar::als));
  close(gw,expectedWidth,"finite mass did not update W width");
  close(p.get(InputPar::MW),
        mwp*std::sqrt(1.0+sqr(gw/mwp)),"running/pole W conversion changed");
}

void testContactOnce(const inval& context, EWInputScheme scheme)
{
  SMEFTInput plus = zero(), minus = zero();
  plus.setCee(one,one,two,two,0.002);
  minus.setCee(one,one,two,two,-0.002);
  const SMEFTInput p=smeft_test::resolveInput<>(SMEFTInput(context,plus),scheme), m=smeft_test::resolveInput<>(SMEFTInput(context,minus),scheme), z=smeft_test::resolveInput<>(SMEFTInput(context,zero()),scheme);
  const Kinematics where = point(50.0);
  const auto a = smeft_test::amplitudes(p,where), b = smeft_test::amplitudes(m,where);
  const auto sm = smeft_test::amplitudes(z,where), contact = smeft_test::contacts(p,where);
  const double strength = 0.002/(4.0*246.0*246.0);
  const double signs[4] = {1.0,-1.0,-1.0,1.0};
  for(std::size_t k=0; k<a.size(); ++k)
  {
    close(contact[k],signs[k]*strength,"canonical RR contact projection changed");
    close(a[k]-sm[k],contact[k],"contact not added exactly once");
    close(a[k]+b[k],2.0*sm[k],"contact amplitude is not linear");
  }
  const double quadratic = independentSquare(contact,where);
  const double even = smeft_test::crossSection(p,where)
      +smeft_test::crossSection(m,where)-2.0*smeft_test::crossSection(z,where);
  require(quadratic>0.0,"contact-square test is degenerate");
  close(even,2.0*quadratic,"full square lost its contact quadratic term",
        1.0e-6,1.0e-12);
  require(even>0.0,"contact-only full prediction was linearized");
}

void sameContactPredictions(const SMEFTInput& actual,
                            const SMEFTInput& expected,
                            const std::string& label)
{
  samePrediction(actual,expected,label);
  for(double energy:{50.0,90.0,95.0,120.0})
  {
    const Kinematics where=point(energy);
    const auto a=smeft_test::amplitudes(actual,where), b=smeft_test::amplitudes(expected,where);
    const auto ac=smeft_test::contacts(actual,where), bc=smeft_test::contacts(expected,where);
    for(std::size_t k=0;k<a.size();++k)
    {
      close(a[k],b[k],label+" amplitude");
      close(ac[k],bc[k],label+" contact");
    }
    close(smeft_test::crossSection(actual,where),smeft_test::crossSection(expected,where),
          label+" full cross section");
  }
}

void testEquivalentContactLabels(const inval& context, EWInputScheme scheme)
{
  const Generation rr[4][4]={{one,one,two,two},{two,two,one,one},
      {one,two,two,one},{two,one,one,two}};
  const Generation ll[2][2][4]={
      {{one,one,two,two},{two,two,one,one}},
      {{one,two,two,one},{two,one,one,two}}
  };
  const double c=.00060516;
  const SMEFTInput sm=smeft_test::resolveInput<>(SMEFTInput(context,zero()),scheme);

  // A lone RR coefficient has four equivalent setter spellings, not four
  // independently added strengths. Repeating every spelling remains one C.
  SMEFTInput rrCanonical=zero(), rrRepeated=zero();
  rrCanonical.setCee(one,one,two,two,c);
  const SMEFTInput expectedRR=smeft_test::resolveInput<>(SMEFTInput(context,rrCanonical),scheme);
  for(const auto& label:rr)
  {
    SMEFTInput input=zero();
    input.setCee(label[0],label[1],label[2],label[3],c);
    rrRepeated.setCee(label[0],label[1],label[2],label[3],c);
    sameContactPredictions(smeft_test::resolveInput<>(SMEFTInput(context,input),scheme),expectedRR,
                           "single equivalent Cee spelling");
  }
  sameContactPredictions(smeft_test::resolveInput<>(SMEFTInput(context,rrRepeated),scheme),expectedRR,
                         "repeated Cee spellings must not accumulate");

  for(int contraction=0;contraction<2;++contraction)
  {
    const auto& canonical=ll[contraction][0];
    SMEFTInput input=zero(), repeated=zero();
    input.setCll(canonical[0],canonical[1],canonical[2],canonical[3],c);
    const SMEFTInput expected=smeft_test::resolveInput<>(SMEFTInput(context,input),scheme);
    for(const auto& label:ll[contraction])
    {
      SMEFTInput alias=zero();
      alias.setCll(label[0],label[1],label[2],label[3],c);
      repeated.setCll(label[0],label[1],label[2],label[3],c);
      sameContactPredictions(smeft_test::resolveInput<>(SMEFTInput(context,alias),scheme),expected,
                             "single equivalent Cll spelling");
    }
    sameContactPredictions(smeft_test::resolveInput<>(SMEFTInput(context,repeated),scheme),expected,
                           "repeated Cll pair must not accumulate");
    const double mw=expected.get(InputPar::MWc);
    const double mwSM=sm.get(InputPar::MWc);
    if(scheme==EWInputScheme::GmuAlphaMZ && contraction==1)
    {
      // Independent one-coefficient normalization, with no sum of aliased
      // getters: delta_mu = -c/2, exactly once.
      const inval& resolved=expected;
      const double mz=resolved.get(InputPar::MZc);
      const double gmu=resolved.get(InputPar::Gmu);
      const double k=Pi*resolved.get(InputPar::al)/(std::sqrt(2.0)*gmu*mz*mz);
      const double epsilon=1.0/(std::sqrt(2.0)*gmu*246.0*246.0);
      const double expectedAdditive=k/std::sqrt(1.0-4.0*k)*epsilon*c/2.0;
      const double smDeltaR=real(dr_SMNNLO(resolved).result());
      const double candidate=mz*mz*(.5+.5*std::sqrt(1-4*k*(1+smDeltaR))
                                    +expectedAdditive);
      require(std::abs(candidate-mw*mw)<=1e-4+5e-11,
              "canonical Cll muon-decay strength was not counted once");
      require(mw>mwSM,"positive canonical Cll1221 has no positive finite MW shift");
      checkFiniteEquation(expected);
    }
    else
    {
      close(mw,mwSM,"Cll1122 or direct-MW contact unexpectedly shifted MW",0.0,0.0);
      if(scheme==EWInputScheme::GmuAlphaMZ) checkFiniteEquation(expected);
    }
    // Both independent Cll contractions must still contribute to contact LL.
    const double expectedContact=c/(4.0*246.0*246.0);
    for(Cplx value:smeft_test::contacts(expected,point()))
      close(value,expectedContact,"canonical LL contact has wrong normalization");
  }

  // All 2*2*4 mixed alias combinations retain the same physical strengths,
  // also in the presence of vertex operators and a coefficient-dependent MW.
  const SMEFTInput canonicalMixed=smeft_test::resolveInput<>(SMEFTInput(context,benchmark()),scheme);
  for(int a=0;a<2;++a) for(int b=0;b<2;++b) for(int r=0;r<4;++r)
  {
    SMEFTInput input=benchmark();
    input.setCll(one,one,two,two,0.0);
    input.setCll(one,two,two,one,0.0);
    input.setCee(one,one,two,two,0.0);
    input.setCll(ll[0][a][0],ll[0][a][1],ll[0][a][2],ll[0][a][3],.0004);
    input.setCll(ll[1][b][0],ll[1][b][1],ll[1][b][2],ll[1][b][3],.0001);
    input.setCee(rr[r][0],rr[r][1],rr[r][2],rr[r][3],.0002);
    sameContactPredictions(smeft_test::resolveInput<>(SMEFTInput(context,input),scheme),canonicalMixed,
                           "mixed contact alias population");
  }
}

void testExplicitRawContactImport(const inval& context, EWInputScheme scheme)
{
  // Historical Jackson raw entries carried independently added strengths.
  // Import their sums explicitly; aliases in the public API are assignments.
  const double ll1122=.0002, ll2211=-.0001, ll1221=.0003, ll2112=.00015;
  const double ee1122=.0001, ee1221=.0002, ee2211=-.00005, ee2112=.00015;
  const double a=ll1122+ll2211, b=ll1221+ll2112;
  const double rr=ee1122+ee1221+ee2211+ee2112;
  SMEFTInput imported=zero(), alternative=zero();
  imported.setCll(one,one,two,two,a); imported.setCll(one,two,two,one,b);
  imported.setCee(one,one,two,two,rr);
  alternative.setCll(two,two,one,one,a); alternative.setCll(two,one,one,two,b);
  alternative.setCee(two,one,one,two,rr);
  const SMEFTInput expected=smeft_test::resolveInput<>(SMEFTInput(context,imported),scheme);
  sameContactPredictions(smeft_test::resolveInput<>(SMEFTInput(context,alternative),scheme),expected,
                         "explicit summed raw-contact import");
  const double scale=1.0/(4.0*246.0*246.0);
  const double signs[4]={1.0,-1.0,-1.0,1.0};
  const auto contacts=smeft_test::contacts(expected,point());
  for(unsigned k=0;k<4;++k)
    close(contacts[k],scale*(a+b+signs[k]*rr),"raw-import summed contact strength");
  if(scheme==EWInputScheme::GmuAlphaMZ)
    checkFiniteEquation(expected);

  SMEFTInput assigned=zero();
  assigned.setCee(one,one,two,two,ee1122);
  assigned.setCee(one,two,two,one,ee1221);
  assigned.setCee(two,two,one,one,ee2211);
  assigned.setCee(two,one,one,two,ee2112);
  close(assigned.Cee(one,one,two,two),ee2112,
        "sequential alias setters did not use the latest value",0.0,0.0);
  require(assigned.Cee(one,one,two,two)!=rr,
          "raw import was incorrectly made implicit in alias setters");
}

SMEFTInput detachedPrediction()
{
  const SMval direct = makeSM();
  const SMvalGmu local(direct);
  const inval& context=local;
  const EWInputScheme scheme=EWInputScheme::GmuAlphaMZ;
  return smeft_test::resolveInput<>(SMEFTInput(context,benchmark()),scheme);
}

void testOwnership()
{
  SMval direct = makeSM();
  SMEFTInput coefficients = benchmark();
  const inval& context=direct;
  const EWInputScheme scheme=EWInputScheme::AlphaMWMZ;
  const SMEFTInput original=smeft_test::resolveInput<>(SMEFTInput(context,coefficients),scheme);
  SMEFTInput copied(original);
  SMEFTInput moved(std::move(copied));
  direct.set(InputPar::MW,80.30); coefficients.clearWilsonCoefficients();
  samePrediction(original,moved,"copy/move or caller mutation changed snapshot");
  close(original.CphiWB(),0.0002,"Wilson snapshot aliases caller");
  require(std::fabs(original.get(InputPar::MWc)
                    -direct.get(InputPar::MWc))>0.01,
          "SM snapshot aliases caller");
  SMEFTInput assigned = detachedPrediction();
  assigned = original;
  samePrediction(original,assigned,"copy assignment changed owned snapshot");
  assigned = detachedPrediction();
  const SMEFTInput detached = detachedPrediction();
  samePrediction(assigned,detached,"temporary context or move assignment dangles");
  const double before = smeft_test::crossSection(detached,point());
  for(unsigned i=0; i<4; ++i)
    close(smeft_test::crossSection(detached,point()),before,
          "repeated call mutated native prediction",0.0,0.0);
}

void testValidation(const inval& alpha, const inval& gmu)
{
  const SMEFTInput prediction=smeft_test::resolveInput<>(SMEFTInput(alpha,zero()),EWInputScheme::AlphaMWMZ);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  for(double invalid : {nan,inf,-1.0,0.0})
  {
    Kinematics where = point(); where.s = invalid;
    throws([&]{ smeft_test::crossSection(prediction,where); },"invalid s accepted");
    where = point(); where.unitConversion = invalid;
    throws([&]{ smeft_test::crossSection(prediction,where); },"invalid conversion accepted");
  }
  for(double invalid : {nan,inf,-1.0,1.0,1.01})
  {
    Kinematics where = point(); where.cosTheta = invalid;
    throws([&]{ smeft_test::amplitudes(prediction,where); },"invalid/singular angle accepted");
  }
  throws([&]{ smeft_test::amplitudes(prediction,point(90.0,Fermion::ELE)); },"Bhabha accepted");
  throws([&]{ smeft_test::amplitudes(prediction,point(90.0,Fermion::NUE)); },
         "same-generation lepton/neutrino process accepted without W exchange");
  const double mz=prediction.get(InputPar::MZc);
  throws([&]{ smeft_test::amplitudes(prediction,point(mz)); },"unsupported exact-pole background accepted");
  SMEFTInput overflow = zero(1.0e-100);
  overflow.setCee(one,one,two,two,1.0e200);
  const SMEFTInput contactOverflow=smeft_test::resolveInput<>(SMEFTInput(alpha,overflow),EWInputScheme::AlphaMWMZ);
  const FA_smeft<> overflowFAi(Fermion::ELE,contactOverflow),
                   overflowFAf(Fermion::MUO,contactOverflow);
  const SW_smeft<> overflowSWi(Fermion::ELE,contactOverflow),
                   overflowSWf(Fermion::MUO,contactOverflow);
  const matsmeft<> overflowMatrix(Fermion::ELE,Fermion::MUO,
      Current::vector,Current::vector,overflowFAi,overflowFAf,overflowSWi,overflowSWf,
      8100.0,.5,contactOverflow);
  const Cplx expectedContact=fourFermionContactAmplitude(Fermion::ELE,Fermion::MUO,
      Current::vector,Current::vector,contactOverflow);
  require(std::isinf(real(expectedContact)),"contact overflow fixture remained finite");
  require(overflowMatrix.contactAmplitude()==expectedContact,
          "matrix contact changed standalone overflow behavior");
  throws([&]{ auto p=point(); p.initial=Fermion::MUO; smeft_test::amplitudes(prediction,p); },
         "identical muon initial/final species accepted");
  const FA_smeft<> fai(Fermion::ELE,prediction), faf(Fermion::MUO,prediction);
  const SW_smeft<> swi(Fermion::ELE,prediction), swf(Fermion::MUO,prediction);
  matsmeft<> invalidCurrent(Fermion::ELE,Fermion::MUO,
      Current::scalar,Current::vector,fai,faf,swi,swf,8100.0,.5,prediction);
  throws([&]{ invalidCurrent.result(); },"unsupported current accepted");
  throws([&]{ SW_smeft<> neutral(Fermion::NUM,prediction); neutral.result(); },
         "neutrino SW accepted");
  // The private lookup must reject unsupported identifiers before any legacy
  // array is indexed, both through form factors and standalone shifts.
  // Include negative/out-of-range indices and unsupported in-range species.
  const SMEFTInput zeroCoefficients=zero();
  for(int invalid : {-1,0,6,10,17,20,999})
  {
    const Fermion fermion=static_cast<Fermion>(invalid);
    for(PoleQuantity observable : {PoleQuantity::FA,PoleQuantity::FV,
                                       PoleQuantity::SW})
      throwsInvalidArgument([&]{ smeft_test::observable(observable,fermion,prediction); },
                            "invalid observable fermion accepted");
    throwsInvalidArgument([&]{ directZAxialShift(fermion,alpha,zeroCoefficients); },
                          "invalid axial-shift fermion accepted");
    throwsInvalidArgument([&]{ directZVectorShift(fermion,alpha,zeroCoefficients); },
                          "invalid vector-shift fermion accepted");
  }
  throws([&]{
    const SMEFTInput p(alpha,SMEFTInput());
    FA_smeft<>(Fermion::ELE,p).result();
  },"missing Lambda accepted");

  for(double invalid : {nan,inf,-1.0,0.0})
  {
    inval bad(alpha); bad.set(InputPar::al,invalid);
    const inval& context=bad;
    throws([&]{
      const SMEFTInput p(context,zero());
      FA_smeft<>(Fermion::ELE,p).result();
    },"invalid alpha accepted");
  }
  inval badMass(alpha); badMass.set(InputPar::MWc,100.0);
  const inval& badContext=badMass;
  throws([&]{
    const SMEFTInput p(badContext,zero());
    FA_smeft<>(Fermion::ELE,p).result();
  },"MW >= MZ accepted");
  SMEFTInput badFA = zero(); badFA.setCphil1(one,one,-10.0);
  const SMEFTInput negativeFA=smeft_test::resolveInput<>(SMEFTInput(alpha,badFA),EWInputScheme::AlphaMWMZ);
  const Cplx rawFA=FA_smeft<>(Fermion::ELE,negativeFA).result();
  const Cplx expectedFA=FA_SMNNLO(Fermion::ELE,negativeFA).result()
      +2.0*az0(Fermion::ELE,negativeFA)
          *directZAxialShift(Fermion::ELE,negativeFA,negativeFA);
  close(rawFA,expectedFA,"negative FA changed the SM plus direct-shift formula");
  require(real(rawFA)<0.0,"negative FA fixture no longer exercises the pole domain");
  throws([&]{ smeft_test::amplitudes(negativeFA,point()); },
         "pole matrix accepted nonpositive FA");

  SMEFTInput huge = zero(); huge.setCphiWB(1000.0);
  throws([&]{ SMEFTInput p=smeft_test::resolveInput<>(SMEFTInput(gmu,huge),EWInputScheme::GmuAlphaMZ); },"nonphysical mass solution accepted");
}

} // namespace

int main(int argc, char* argv[])
{
  if(argc==2 && std::string(argv[1])=="--missing-sm-input")
  {
    try
    {
      const SMval sm=makeSM();
      SMEFTInput missing(sm,zero());
      missing.set(InputPar::al,std::numeric_limits<double>::quiet_NaN());
      const FA_smeft<> fa(Fermion::ELE,missing);
      throwsInvalidArgument([&]{ fa.result(); },
                            "missing SM input did not throw std::invalid_argument");
      missing.set(InputPar::al,sm.get(InputPar::al));
      const SMEFTInput restored(sm,zero());
      close(fa.result(),FA_smeft<>(Fermion::ELE,restored).result(),
            "form factor did not recover after repairing input");
      std::cout << "Missing SM input exception and recovery: PASS\n";
      return 0;
    }
    catch(const std::exception& error)
    {
      std::cerr << "Missing SM input test failed: " << error.what() << '\n';
      return 1;
    }
  }
  try
  {
    const SMval direct = makeSM();
    const SMvalGmu derived(direct);
    const inval& alpha=direct;
    const inval& gmu=derived;
    testZeroAndSquare(alpha,EWInputScheme::AlphaMWMZ); testZeroAndSquare(gmu,EWInputScheme::GmuAlphaMZ);
    testFVAndLambda(alpha,EWInputScheme::AlphaMWMZ); testFVAndLambda(gmu,EWInputScheme::GmuAlphaMZ);
    testFiniteGmu(gmu,EWInputScheme::GmuAlphaMZ);
    testContactOnce(alpha,EWInputScheme::AlphaMWMZ); testContactOnce(gmu,EWInputScheme::GmuAlphaMZ);
    testEquivalentContactLabels(alpha,EWInputScheme::AlphaMWMZ); testEquivalentContactLabels(gmu,EWInputScheme::GmuAlphaMZ);
    testExplicitRawContactImport(alpha,EWInputScheme::AlphaMWMZ); testExplicitRawContactImport(gmu,EWInputScheme::GmuAlphaMZ);
    testOwnership(); testValidation(alpha,gmu);
    std::cout << "Native SMEFT structural tests passed\n";
    return 0;
  }
  catch(const std::exception& error)
  {
    std::cerr << "Native SMEFT structural test failed: " << error.what() << '\n';
    return 1;
  }
}
