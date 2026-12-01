/*
  Unified SMEFT inputs: inval interoperability, derived-input recomputation,
  running/pole conversions, ownership and failed-solve invalidation.
*/
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include "griffin/SMEFT.h"
#include "gmu_equation_check.h"
#include "griffin/sm/ff0.h"
#include "griffin/smeft/SMEFTvalG.h"
#include "griffin/smeft/ff0_smeft.h"

namespace {
using namespace griffin;
const Generation one=Generation::first, two=Generation::second;

void require(bool condition, const char* message)
{
  if(!condition) throw std::runtime_error(message);
}
void close(double actual, double expected, const char* message,
           double tolerance=2e-12)
{
  require(std::isfinite(actual) && std::isfinite(expected)
      && std::abs(actual-expected)<=tolerance*(1.0+std::abs(expected)),message);
}
template<class Function> void rejects(Function call, const char* message)
{
  try { call(); } catch(const std::exception&) { return; }
  throw std::runtime_error(message);
}

// This ordinary SM initializer also works with the SMEFT input hierarchy.
void commonInputs(inval& input, bool includeGmu=true)
{
  input.set(InputPar::al,1.0/137.03599976);
  input.set(InputPar::MZ,91.1876);
  input.set(InputPar::GamZ,2.4952);
  input.set(InputPar::MH,125.1);
  input.set(InputPar::MT,172.5);
  input.set(InputPar::MB,2.87);
  input.set(InputPar::MC,0.652);
  input.set(InputPar::ML,1.777);
  input.set(InputPar::ME,0.0);
  input.set(InputPar::MM,0.0);
  input.set(InputPar::MU,0.0);
  input.set(InputPar::MD,0.0);
  input.set(InputPar::MS,0.0);
  input.set(InputPar::als,0.1179);
  input.set(InputPar::Delal,0.059);
  if(includeGmu) input.set(InputPar::Gmu,1.166379e-5);
}
SMEFTInput makeInput()
{
  SMEFTInput input;
  commonInputs(input);
  input.setLambdaGeV(1000.0);
  return input;
}

// Inspect undefined slots without invoking inval::get(), which throws.
class InspectableGmu : public SMEFTvalGmu {
public:
  using SMEFTvalGmu::SMEFTvalGmu;
  InspectableGmu() : SMEFTvalGmu() {}
  double raw(InputPar parameter) const { return data[index(parameter)]; }
};
void requireInvalidW(const InspectableGmu& input)
{
  for(InputPar parameter : {InputPar::MWc,InputPar::GamWc,
                           InputPar::MW,InputPar::GamW})
    require(!std::isfinite(input.raw(parameter)),"stale derived W parameter survived invalid input");
}

void checkInputBase()
{
  SMval sm;
  commonInputs(sm);
  sm.set(InputPar::MW,80.377);
  sm.set(InputPar::GamW,2.085);
  SMEFTInput input(sm);
  input.setLambdaGeV(1000.0);
  require(&input.smInput()==static_cast<const inval*>(&input),"SM view is a separate input object");
  require(&input.coefficients()==&input,"coefficient view is a separate input object");
  close(input.get(InputPar::MWc),sm.get(InputPar::MWc),"SM constructor lost masses");
  close(input.CphiWB(),0.0,"SM constructor did not start at zero coefficients");

  FA_smeft<FA_SMLO> fai(Fermion::ELE,input),faf(Fermion::MUO,input);
  SW_smeft<SW_SMLO> swi(Fermion::ELE,input),swf(Fermion::MUO,input);
  const double before=real(fai.result());
  close(before,real(FA_SMLO(Fermion::ELE,input).result()),"SMEFTInput does not work as ordinary SM input");
  input.setCphil1(one,one,.01);
  require(std::abs(real(fai.result())-before)>1e-8,"borrowed form factor missed Wilson update");
  close(real(fai.result()),real(FA_SMLO(Fermion::ELE,input).result())
      +2.0*az0(Fermion::ELE,input)*directZAxialShift(Fermion::ELE,input,input),
      "direct unified form factor disagrees with vertex matching");

  matsmeft<matel> matrix(Fermion::ELE,Fermion::MUO,
      Current::vector,Current::vector,fai,faf,swi,swf,10000.0,.2,input);
  const Cplx amplitude=matrix.result();
  input.setCee(one,one,two,two,.01);
  const Cplx expected=fourFermionContactAmplitude(Fermion::ELE,Fermion::MUO,
      Current::vector,Current::vector,input);
  require(std::abs(matrix.result()-amplitude-expected)<1e-18,
          "borrowed matrix missed unified contact update");

  SMEFTInput copied(input);
  copied.set(InputPar::al,1.0/128.0);
  copied.clearWilsonCoefficients();
  close(input.get(InputPar::al),sm.get(InputPar::al),"copied SM inputs alias source");
  close(input.CphiWB(),0.0,"unexpected Wilson mutation");
  close(input.Cee(one,one,two,two),.01,"copied coefficients alias source");
  const SMEFTInput merged(sm,input);
  close(merged.get(InputPar::al),sm.get(InputPar::al),"merged constructor lost SM input");
  close(merged.Cee(one,one,two,two),.01,"merged constructor lost coefficients");
}

// Independent finite-equation check: no solver diagnostics are needed.
template<class DeltaR> void checkEquation(const SMEFTInput& input)
{
  smeft_test::checkGmuEquation<DeltaR>(input,"unified input violates finite mass equation");
}
void checkConversionsAndEquation(const SMEFTInput& input)
{
  const double mzRun=input.get(InputPar::MZ);
  const double gzRun=input.get(InputPar::GamZ);
  const double zConversion=std::sqrt(1.0+sqr(gzRun/mzRun));
  close(input.get(InputPar::MZc),mzRun/zConversion,"running Z mass conversion");
  close(input.get(InputPar::GamZc),gzRun/zConversion,"running Z width conversion");
  const double mw=input.get(InputPar::MWc);
  const double gw=.3376186*input.get(InputPar::Gmu)*powint(mw,3)
      *(1.0+.2122066*input.get(InputPar::als));
  const double wConversion=std::sqrt(1.0+sqr(gw/mw));
  close(input.get(InputPar::GamWc),gw,"derived W width");
  close(input.get(InputPar::MW),mw*wConversion,"running W mass conversion");
  close(input.get(InputPar::GamW),gw*wConversion,"running W width conversion");
  checkEquation<dr_SMNNLO>(input);
}
void sameAsFresh(const SMEFTvalGmu& input)
{
  const SMEFTvalGmu fresh(static_cast<const SMEFTInput&>(input));
  for(InputPar parameter : {InputPar::MWc,InputPar::GamWc,
                           InputPar::MW,InputPar::GamW})
    close(input.get(parameter),fresh.get(parameter),"input update disagrees with fresh resolution");
  checkConversionsAndEquation(input);
}
void checkDerivedInputs()
{
  const SMEFTInput raw=makeInput();
  const SMEFTvalGmu zero(raw);
  SMvalGmu sm;
  commonInputs(sm);
  // Both solve the same equation, but their different seeds can stop at
  // different masses within the fixed 1e-4 GeV^2 residual accuracy.
  checkConversionsAndEquation(zero);
  checkConversionsAndEquation(SMEFTInput(sm,raw));

  InspectableGmu staged;
  staged.setLambdaGeV(1000.0);
  commonInputs(staged,false);
  requireInvalidW(staged);
  staged.set(InputPar::Gmu,1.166379e-5);
  close(staged.get(InputPar::MWc),zero.get(InputPar::MWc),"staged SM input initialization");
  InspectableGmu scaleLast;
  scaleLast.setCphiWB(.01); // Wilson inputs are also legal before SM inputs/Lambda.
  scaleLast.set(InputPar::GamZ,2.4952); // width before mass
  commonInputs(scaleLast);
  requireInvalidW(scaleLast);
  require(!scaleLast.hasLambdaGeV(),"default input silently supplied Lambda");
  scaleLast.setLambdaGeV(1000.0);
  sameAsFresh(scaleLast);
  scaleLast.clearWilsonCoefficients();
  close(scaleLast.get(InputPar::MWc),zero.get(InputPar::MWc),"staged Lambda initialization");
  SMEFTInput missingScale;
  commonInputs(missingScale);
  rejects([&]{ const SMEFTvalGmu invalid(missingScale); },"eager unified constructor accepted missing Lambda");

  const double before=staged.get(InputPar::MWc);
  inval& ordinary=staged;
  ordinary.set(InputPar::MT,174.0);
  require(std::abs(staged.get(InputPar::MWc)-before)>1e-4,"inval::set skipped SMEFT compute");
  sameAsFresh(staged);
  SMEFTInput& unified=staged;
  const double zeroMass=staged.get(InputPar::MWc);
  unified.setCphiWB(.01);
  require(std::abs(staged.get(InputPar::MWc)-zeroMass)>1e-4,"bosonic setter skipped SMEFT compute");
  sameAsFresh(staged);
  const double shifted=staged.get(InputPar::MWc);
  unified.setLambdaGeV(2000.0);
  require(std::abs(staged.get(InputPar::MWc)-shifted)>1e-4,"Lambda setter skipped SMEFT compute");
  sameAsFresh(staged);
  unified.setCphiD(.02); sameAsFresh(staged);
  unified.setCphil3(one,one,.004); sameAsFresh(staged);
  unified.setCll(one,two,two,one,.003); sameAsFresh(staged);
  unified.clearWilsonCoefficients();
  close(staged.get(InputPar::MWc),zeroMass,"clearing coefficients left a stale mass");
  close(staged.lambdaGeV(),2000.0,"clearing coefficients changed Lambda");

  InspectableGmu copied(staged);
  copied.setCphiWB(.02);
  close(staged.CphiWB(),0.0,"derived copy shares coefficients");
  close(staged.get(InputPar::MWc),zeroMass,"derived copy shares SM slots");
  InspectableGmu moved(std::move(copied));
  sameAsFresh(moved);
  moved=staged;
  sameAsFresh(moved);

  rejects([&]{ staged.setCphiWB(1000.0); },"nonphysical recomputation accepted");
  requireInvalidW(staged);
  staged.setCphiWB(.01);
  sameAsFresh(staged);
  ordinary.set(InputPar::MT,std::numeric_limits<double>::quiet_NaN());
  requireInvalidW(staged);
  ordinary.set(InputPar::MT,172.5);
  sameAsFresh(staged);
  rejects([&]{ ordinary.set(InputPar::al,std::numeric_limits<double>::infinity()); },
          "infinite SM input accepted");
  requireInvalidW(staged);
  ordinary.set(InputPar::al,1.0/137.03599976);
  sameAsFresh(staged);

  // Boundary rejection leaves the previous point valid: no input was changed.
  const double validMass=staged.get(InputPar::MWc);
  for(double invalid : {std::numeric_limits<double>::quiet_NaN(),
                        std::numeric_limits<double>::infinity()})
  {
    rejects([&]{ unified.setCphiWB(invalid); },"nonfinite Wilson input accepted");
    rejects([&]{ unified.setLambdaGeV(invalid); },"nonfinite Lambda accepted");
    close(staged.get(InputPar::MWc),validMass,"rejected setter changed valid solution");
    close(staged.CphiWB(),.01,"rejected setter changed Wilson coefficient");
    close(staged.lambdaGeV(),2000.0,"rejected setter changed Lambda");
  }
}

void checkAssignment()
{
  SMEFTvalGmu target(makeInput());
  target.setCphiWB(.01);
  const double originalMass=target.get(InputPar::MWc);
  SMEFTInput replacement(target);
  replacement.setCphiD(.02);
  SMEFTInput& unified=target;
  unified=replacement;
  const SMEFTvalGmu expectedWilson(replacement);
  close(target.get(InputPar::MWc),expectedWilson.get(InputPar::MWc),
        "assignment through SMEFTInput retained stale mass");
  require(std::abs(target.get(InputPar::MWc)-originalMass)>1e-4,
          "base Wilson assignment test did not change the solution");
  sameAsFresh(target);

  inval changed(target);
  changed.set(InputPar::MT,175.0);
  inval& ordinary=target;
  ordinary=changed;
  close(target.CphiWB(),.01,"assignment through inval erased Wilson coefficients");
  close(target.CphiD(),.02,"assignment through inval erased Wilson coefficients");
  close(target.lambdaGeV(),1000.0,"assignment through inval erased Lambda");
  require(std::abs(target.get(InputPar::MWc)
      -expectedWilson.get(InputPar::MWc))>1e-4,
      "assignment through inval retained stale mass");
  sameAsFresh(target);

  // Copying the complete derived object preserves the selected evaluator.
  const InputPoint<dr_SMLO> lo(target);
  target=lo;
  close(target.get(InputPar::MWc),lo.get(InputPar::MWc),
        "derived assignment changed selected-precision mass");
  SMEFTvalGmu copied(lo);
  target.setCphiD(.03);
  copied.setCphiD(.03);
  const InputPoint<dr_SMLO> expectedLO(target);
  close(target.get(InputPar::MWc),expectedLO.get(InputPar::MWc),
        "derived assignment lost selected Delta-r evaluator");
  close(copied.get(InputPar::MWc),expectedLO.get(InputPar::MWc),
        "derived copy lost selected Delta-r evaluator");
  checkEquation<dr_SMLO>(target);
}

void checkPoleInputsAndPrecision()
{
  const SMEFTvalGmu solved(makeInput());
  SMEFTInput pole(solved);
  const double nan=std::numeric_limits<double>::quiet_NaN();
  pole.set(InputPar::MZ,nan);
  pole.set(InputPar::GamZ,nan);
  const SMEFTvalGmu fallback(pole);
  close(fallback.get(InputPar::MZc),solved.get(InputPar::MZc),"pole-only input changed MZ");
  close(fallback.get(InputPar::MWc),solved.get(InputPar::MWc),"pole-only input changed finite solve");
  checkEquation<dr_SMNNLO>(fallback);

  // Running-width inputs always take precedence when both conventions exist.
  SMEFTInput running(solved);
  running.set(InputPar::MZc,99.0);
  running.set(InputPar::GamZc,3.0);
  const SMEFTvalGmu converted(running);
  close(converted.get(InputPar::MZc),solved.get(InputPar::MZc),
        "running Z input did not replace an inconsistent pole value");
  close(converted.get(InputPar::MWc),solved.get(InputPar::MWc),
        "running Z precedence changed the finite solve");

  // A partial running pair must not silently reuse old pole values.
  InspectableGmu staged(solved);
  staged.set(InputPar::GamZ,nan);
  requireInvalidW(staged);
  require(!std::isfinite(staged.raw(InputPar::MZc)),"partial running input reused pole MZ");
  rejects([&]{ const SMEFTvalGmu incomplete(static_cast<const SMEFTInput&>(staged)); },
          "eager constructor accepted a partial running Z pair");
  staged.set(InputPar::GamZ,2.4952);
  sameAsFresh(staged);

  const InputPoint<dr_SMLO> lo(makeInput());
  const InputPoint<dr_SMNLO> nlo(makeInput());
  const InputPoint<> nnlo(makeInput());
  require(std::abs(lo.get(InputPar::MWc)-nlo.get(InputPar::MWc))>.001,
          "unified LO/NLO Delta-r selections coincide");
  require(std::abs(nlo.get(InputPar::MWc)-nnlo.get(InputPar::MWc))>.001,
          "unified NLO/NNLO Delta-r selections coincide");
  checkEquation<dr_SMLO>(lo);
  checkEquation<dr_SMNLO>(nlo);
  checkEquation<dr_SMNNLO>(nnlo);
}

// A deterministic oscillating map checks the fixed iteration bound cheaply.
// This also exercises the protected precision adapter and failure recovery.
class ControlledGmu : public SMEFTvalGmu {
public:
  static bool oscillate;
  static unsigned calls;
  static double firstMass, fixedDeltaR;
  explicit ControlledGmu(const SMEFTInput& input)
    : SMEFTvalGmu(input,&evaluate) {}
  double raw(InputPar parameter) const { return data[index(parameter)]; }
private:
  static Cplx evaluate(const inval& input)
  {
    if(calls++==0) firstMass=input.get(InputPar::MWc);
    if(!oscillate) return fixedDeltaR;
    const double target=input.get(InputPar::MWc)<80.0 ? 82.0 : 78.0;
    const double mz2=sqr(input.get(InputPar::MZc));
    const double root=sqr(target)/mz2-.5;
    return (.25-root*root)*input.get(InputPar::Gmu)*mz2
        /(2.221441469079183*input.get(InputPar::al))-1.0;
  }
};
bool ControlledGmu::oscillate=false;
unsigned ControlledGmu::calls=0;
double ControlledGmu::firstMass=0.0;
double ControlledGmu::fixedDeltaR=0.0;
void checkSeedAndGuards()
{
  for(double mzRun : {76.0,91.1876,110.0})
  {
    SMEFTInput raw=makeInput();
    raw.set(InputPar::MZ,mzRun);
    for(double coefficient : {0.0,.02})
    {
      raw.setCphiD(coefficient);
      ControlledGmu::calls=0;
      const ControlledGmu input(raw);
      const double mz=input.get(InputPar::MZc);
      const double k=Pi*input.get(InputPar::al)
          /(std::sqrt(2.0)*input.get(InputPar::Gmu)*mz*mz);
      const double expected=mz*std::sqrt((1+std::sqrt(1-4*k))/2);
      close(ControlledGmu::firstMass,expected,"first iterate is not the SM tree mass");
      if(coefficient==0.0)
        require(ControlledGmu::calls==1,"tree-level zero-Wilson input needed another iterate");
      checkEquation<dr_SMLO>(input);
    }
  }

  // A copied inval can be smaller than the derived slots; the solver grows it.
  const SMEFTvalGmu complete(makeInput());
  inval small(17);
  for(InputPar parameter : {InputPar::al,InputPar::MZc,InputPar::Gmu,
      InputPar::als,InputPar::MH,InputPar::MT,InputPar::MB,InputPar::Delal})
    small.set(parameter,complete.get(parameter));
  SMEFTInput shortInput(small);
  shortInput.setLambdaGeV(1000.0);
  const ControlledGmu expanded(shortInput);
  require(expanded.getsize()>GamZ,"short input has no space for derived slots");
  checkEquation<dr_SMLO>(expanded);
  close(expanded.get(GamWc),smeft_test::gmuPoleWidth(expanded,expanded.get(MWc)),
        "expanded input lost the derived W width");

  ControlledGmu input(makeInput());
  const double validMass=input.get(InputPar::MWc);
  for(double invalidDeltaR : {std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::infinity(),1e6})
  {
    ControlledGmu::fixedDeltaR=invalidDeltaR;
    rejects([&]{input.set(InputPar::MT,174.0);},"nonphysical fixed-point map accepted");
    for(InputPar parameter : {InputPar::MWc,InputPar::GamWc,InputPar::MW,InputPar::GamW})
      require(!std::isfinite(input.raw(parameter)),"failed map retained stale W parameters");
    ControlledGmu::fixedDeltaR=0.0;
    input.set(InputPar::MT,172.5);
    close(input.get(InputPar::MWc),validMass,"solver did not recover after an invalid map");
  }
}

void checkNonconvergence()
{
  ControlledGmu input(makeInput());
  const double validMass=input.get(InputPar::MWc);
  ControlledGmu::oscillate=true;
  ControlledGmu::calls=0;
  rejects([&]{input.set(InputPar::MT,174.0);},"oscillating solver did not stop");
  require(ControlledGmu::calls==1000,"solver did not enforce its fixed iteration bound");
  for(InputPar parameter : {InputPar::MWc,InputPar::GamWc,InputPar::MW,InputPar::GamW})
    require(!std::isfinite(input.raw(parameter)),"nonconvergence retained stale W parameters");
  ControlledGmu::oscillate=false;
  input.set(InputPar::MT,172.5);
  close(input.get(InputPar::MWc),validMass,"solver did not recover after nonconvergence");
}

} // namespace

int main()
{
  static_assert(std::is_base_of<griffin::inval,griffin::SMEFTInput>::value,
                "SMEFTInput must participate in the inval architecture");
  static_assert(std::is_base_of<griffin::SMEFTInput,griffin::SMEFTvalGmu>::value,
                "SMEFTvalGmu must retain the complete SMEFT input");
  try {
    checkInputBase();
    checkDerivedInputs();
    checkAssignment();
    checkPoleInputsAndPrecision();
    checkSeedAndGuards();
    checkNonconvergence();
    std::cout << "Unified SMEFT input hierarchy and recomputation: PASS\n";
  } catch(const std::exception& error) {
    std::cerr << "Unified SMEFT inputs: FAIL: " << error.what() << '\n';
    return 1;
  }
  return 0;
}
