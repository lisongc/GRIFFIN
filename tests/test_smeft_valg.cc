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
#include "griffin/smeft/SMEFTval.h"
#include "griffin/smeft/SMEFTvalG.h"
#include "griffin/smeft/ff0_smeft.h"

using namespace std;

using namespace griffin;
const Generation one=Generation::first, two=Generation::second;

static void require(bool condition, const char* message)
{
  if(!condition) throw runtime_error(message);
}
static void close(double actual, double expected, const char* message,
           double tolerance=2e-12)
{
  require(isfinite(actual) && isfinite(expected)
      && abs(actual-expected)<=tolerance*(1.0+abs(expected)),message);
}
template<class Function> static void rejects(Function call, const char* message)
{
  try { call(); } catch(const exception&) { return; }
  throw runtime_error(message);
}

// This ordinary SM initializer also works with the SMEFT input hierarchy.
static void commonInputs(inval& input, bool includeGmu=true)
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
static SMEFTInput makeInput()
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
static void requireInvalidW(const InspectableGmu& input)
{
  for(InputPar parameter : {InputPar::MWc,InputPar::GWc,
                           InputPar::MW,InputPar::GamW})
    require(!isfinite(input.raw(parameter)),"stale derived W parameter survived invalid input");
}

static void checkInputBase()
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
  close(input.get(SMEFTPar::CphiWB),0.0,"SM constructor did not start at zero coefficients");

  FA_smeft<FA_SMLO> fai(Fermion::ELE,input),faf(Fermion::MUO,input);
  SW_smeft<SW_SMLO> swi(Fermion::ELE,input),swf(Fermion::MUO,input);
  const double before=real(fai.result());
  close(before,real(FA_SMLO(Fermion::ELE,input).result()),"SMEFTInput does not work as ordinary SM input");
  input.set(Wilson2::Cphil1, one,one,.01);
  require(abs(real(fai.result())-before)>1e-8,"borrowed form factor missed Wilson update");
  close(real(fai.result()),real(FA_SMLO(Fermion::ELE,input).result())
      +2.0*az0(Fermion::ELE,input)*directZAxialShift(Fermion::ELE,input,input),
      "direct unified form factor disagrees with vertex matching");

  matsmeft<matel> matrix(Fermion::ELE,Fermion::MUO,
      Current::VEC,Current::VEC,fai,faf,swi,swf,10000.0,.2,input);
  const Cplx amplitude=matrix.result();
  input.set(Wilson4::Cee, one,one,two,two,.01);
  const Cplx expected=fourFermionContactAmplitude(Fermion::ELE,Fermion::MUO,
      Current::VEC,Current::VEC,input);
  require(abs(matrix.result()-amplitude-expected)<1e-18,
          "borrowed matrix missed unified contact update");

  SMEFTInput copied(input);
  copied.set(InputPar::al,1.0/128.0);
  copied.clearWilsonCoefficients();
  close(input.get(InputPar::al),sm.get(InputPar::al),"copied SM inputs alias source");
  close(input.get(SMEFTPar::CphiWB),0.0,"unexpected Wilson mutation");
  close(input.get(Wilson4::Cee, one,one,two,two),.01,"copied coefficients alias source");
  const SMEFTInput merged(sm,input);
  close(merged.get(InputPar::al),sm.get(InputPar::al),"merged constructor lost SM input");
  close(merged.get(Wilson4::Cee, one,one,two,two),.01,"merged constructor lost coefficients");
}

// Independent finite-equation check: no solver diagnostics are needed.
template<class DeltaR> static void checkEquation(const SMEFTInput& input)
{
  smeft_test::checkGmuEquation<DeltaR>(input,"unified input violates finite mass equation");
}
static void checkConversionsAndEquation(const SMEFTInput& input)
{
  const double mzRun=input.get(InputPar::MZ);
  const double gzRun=input.get(InputPar::GamZ);
  const double zConversion=sqrt(1.0+sqr(gzRun/mzRun));
  close(input.get(InputPar::MZc),mzRun/zConversion,"running Z mass conversion");
  close(input.get(InputPar::GZc),gzRun/zConversion,"running Z width conversion");
  const double mw=input.get(InputPar::MWc);
  const double gw=.3376186*input.get(InputPar::Gmu)*powint(mw,3)
      *(1.0+.2122066*input.get(InputPar::als));
  const double wConversion=sqrt(1.0+sqr(gw/mw));
  close(input.get(InputPar::GWc),gw,"derived W width");
  close(input.get(InputPar::MW),mw*wConversion,"running W mass conversion");
  close(input.get(InputPar::GamW),gw*wConversion,"running W width conversion");
  checkEquation<dr_SMNNLO>(input);
}
static void sameAsFresh(const SMEFTvalGmu& input)
{
  const SMEFTvalGmu fresh(static_cast<const SMEFTInput&>(input));
  for(InputPar parameter : {InputPar::MWc,InputPar::GWc,
                           InputPar::MW,InputPar::GamW})
    close(input.get(parameter),fresh.get(parameter),"input update disagrees with fresh resolution");
  checkConversionsAndEquation(input);
}
static void checkDerivedInputs()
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
  scaleLast.set(SMEFTPar::CphiWB, .01); // Wilson inputs are also legal before SM inputs/Lambda.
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
  require(abs(staged.get(InputPar::MWc)-before)>1e-4,"inval::set skipped SMEFT compute");
  sameAsFresh(staged);
  SMEFTInput& unified=staged;
  const double zeroMass=staged.get(InputPar::MWc);
  unified.set(SMEFTPar::CphiWB, .01);
  require(abs(staged.get(InputPar::MWc)-zeroMass)>1e-4,"bosonic setter skipped SMEFT compute");
  sameAsFresh(staged);
  const double shifted=staged.get(InputPar::MWc);
  unified.setLambdaGeV(2000.0);
  require(abs(staged.get(InputPar::MWc)-shifted)>1e-4,"Lambda setter skipped SMEFT compute");
  sameAsFresh(staged);
  unified.set(SMEFTPar::CphiD, .02); sameAsFresh(staged);
  unified.set(Wilson2::Cphil3, one,one,.004); sameAsFresh(staged);
  unified.set(Wilson4::Cll, one,two,two,one,.003); sameAsFresh(staged);
  unified.clearWilsonCoefficients();
  close(staged.get(InputPar::MWc),zeroMass,"clearing coefficients left a stale mass");
  close(staged.lambdaGeV(),2000.0,"clearing coefficients changed Lambda");

  InspectableGmu copied(staged);
  copied.set(SMEFTPar::CphiWB, .02);
  close(staged.get(SMEFTPar::CphiWB),0.0,"derived copy shares coefficients");
  close(staged.get(InputPar::MWc),zeroMass,"derived copy shares SM slots");
  InspectableGmu moved(std::move(copied));
  sameAsFresh(moved);
  moved=staged;
  sameAsFresh(moved);

  rejects([&]{ staged.set(SMEFTPar::CphiWB, 1000.0); },"nonphysical recomputation accepted");
  requireInvalidW(staged);
  staged.set(SMEFTPar::CphiWB, .01);
  sameAsFresh(staged);
  ordinary.set(InputPar::MT,numeric_limits<double>::quiet_NaN());
  requireInvalidW(staged);
  ordinary.set(InputPar::MT,172.5);
  sameAsFresh(staged);
  rejects([&]{ ordinary.set(InputPar::al,numeric_limits<double>::infinity()); },
          "infinite SM input accepted");
  requireInvalidW(staged);
  ordinary.set(InputPar::al,1.0/137.03599976);
  sameAsFresh(staged);

  // Wilson values are stored before recomputation. An invalid mass result
  // leaves W undefined until the coefficient is repaired.
  const double validMass=staged.get(InputPar::MWc);
  for(double invalid : {numeric_limits<double>::quiet_NaN(),
                        numeric_limits<double>::infinity()})
  {
    rejects([&]{ unified.set(SMEFTPar::CphiWB, invalid); },
            "nonfinite Wilson input produced a valid W mass");
    requireInvalidW(staged);
    const double stored=staged.get(SMEFTPar::CphiWB);
    require(isnan(invalid) ? isnan(stored) : stored==invalid,
            "Wilson setter did not store the supplied value");
    unified.set(SMEFTPar::CphiWB,.01);
    sameAsFresh(staged);
    // Lambda still rejects invalid values before changing the input point.
    rejects([&]{ unified.setLambdaGeV(invalid); },"nonfinite Lambda accepted");
    close(staged.get(InputPar::MWc),validMass,"rejected setter changed valid solution");
    close(staged.get(SMEFTPar::CphiWB),.01,"rejected setter changed Wilson coefficient");
    close(staged.lambdaGeV(),2000.0,"rejected setter changed Lambda");
  }
}

static void checkAssignment()
{
  SMEFTvalGmu target(makeInput());
  target.set(SMEFTPar::CphiWB, .01);
  const double originalMass=target.get(InputPar::MWc);
  SMEFTInput replacement(target);
  replacement.set(SMEFTPar::CphiD, .02);
  SMEFTInput& unified=target;
  unified=replacement;
  const SMEFTvalGmu expectedWilson(replacement);
  close(target.get(InputPar::MWc),expectedWilson.get(InputPar::MWc),
        "assignment through SMEFTInput retained stale mass");
  require(abs(target.get(InputPar::MWc)-originalMass)>1e-4,
          "base Wilson assignment test did not change the solution");
  sameAsFresh(target);

  inval changed(target);
  changed.set(InputPar::MT,175.0);
  inval& ordinary=target;
  ordinary=changed;
  close(target.get(SMEFTPar::CphiWB),.01,"assignment through inval erased Wilson coefficients");
  close(target.get(SMEFTPar::CphiD),.02,"assignment through inval erased Wilson coefficients");
  close(target.lambdaGeV(),1000.0,"assignment through inval erased Lambda");
  require(abs(target.get(InputPar::MWc)
      -expectedWilson.get(InputPar::MWc))>1e-4,
      "assignment through inval retained stale mass");
  sameAsFresh(target);

  // Copying the complete derived object preserves the selected evaluator.
  const InputPoint<dr_SMLO> lo(target);
  target=lo;
  close(target.get(InputPar::MWc),lo.get(InputPar::MWc),
        "derived assignment changed selected-precision mass");
  SMEFTvalGmu copied(lo);
  target.set(SMEFTPar::CphiD, .03);
  copied.set(SMEFTPar::CphiD, .03);
  const InputPoint<dr_SMLO> expectedLO(target);
  close(target.get(InputPar::MWc),expectedLO.get(InputPar::MWc),
        "derived assignment lost selected Delta-r evaluator");
  close(copied.get(InputPar::MWc),expectedLO.get(InputPar::MWc),
        "derived copy lost selected Delta-r evaluator");
  checkEquation<dr_SMLO>(target);
}

static void checkPoleInputsAndPrecision()
{
  const SMEFTvalGmu solved(makeInput());
  SMEFTInput pole(solved);
  const double nan=numeric_limits<double>::quiet_NaN();
  pole.set(InputPar::MZ,nan);
  pole.set(InputPar::GamZ,nan);
  const SMEFTvalGmu fallback(pole);
  close(fallback.get(InputPar::MZc),solved.get(InputPar::MZc),"pole-only input changed MZ");
  close(fallback.get(InputPar::MWc),solved.get(InputPar::MWc),"pole-only input changed finite solve");
  checkEquation<dr_SMNNLO>(fallback);

  // Running-width inputs always take precedence when both conventions exist.
  SMEFTInput running(solved);
  running.set(InputPar::MZc,99.0);
  running.set(InputPar::GZc,3.0);
  const SMEFTvalGmu converted(running);
  close(converted.get(InputPar::MZc),solved.get(InputPar::MZc),
        "running Z input did not replace an inconsistent pole value");
  close(converted.get(InputPar::MWc),solved.get(InputPar::MWc),
        "running Z precedence changed the finite solve");

  // A partial running pair must not silently reuse old pole values.
  InspectableGmu staged(solved);
  staged.set(InputPar::GamZ,nan);
  requireInvalidW(staged);
  require(!isfinite(staged.raw(InputPar::MZc)),"partial running input reused pole MZ");
  rejects([&]{ const SMEFTvalGmu incomplete(static_cast<const SMEFTInput&>(staged)); },
          "eager constructor accepted a partial running Z pair");
  staged.set(InputPar::GamZ,2.4952);
  sameAsFresh(staged);

  const InputPoint<dr_SMLO> lo(makeInput());
  const InputPoint<dr_SMNLO> nlo(makeInput());
  const InputPoint<> nnlo(makeInput());
  require(abs(lo.get(InputPar::MWc)-nlo.get(InputPar::MWc))>.001,
          "unified LO/NLO Delta-r selections coincide");
  require(abs(nlo.get(InputPar::MWc)-nnlo.get(InputPar::MWc))>.001,
          "unified NLO/NNLO Delta-r selections coincide");
  checkEquation<dr_SMLO>(lo);
  checkEquation<dr_SMNLO>(nlo);
  checkEquation<dr_SMNNLO>(nnlo);
}

static void checkMinimalTreeInputs()
{
  SMEFTInput full=makeInput();
  full.set(SMEFTPar::CphiWB, .01);
  const InputPoint<dr_SMLO> reference(full);
  SMEFTInput minimal;
  minimal.setLambdaGeV(full.lambdaGeV());
  minimal.set(SMEFTPar::CphiWB, full.get(SMEFTPar::CphiWB));
  for(InputPar parameter : {al,MZc,Gmu,als})
    minimal.set(parameter,reference.get(parameter));

  InputPoint<dr_SMLO> lo(minimal);
  for(InputPar parameter : {MWc,GWc,MW,GamW})
    close(lo.get(parameter),reference.get(parameter),
          "tree-level resolution depends on unused loop inputs");
  checkEquation<dr_SMLO>(lo);
  rejects([&]{ const InputPoint<dr_SMNLO> missing(minimal); },
          "NLO resolution no longer requires its loop inputs");
  rejects([&]{ const SMEFTvalGmu missing(minimal); },
          "NNLO resolution no longer requires its loop inputs");

  // An analytic LO solution retains shifts smaller than the iterative tolerance.
  lo.set(SMEFTPar::CphiWB, 1e-8);
  require(abs(smeft_test::gmuEquationResidual<dr_SMLO>(lo,lo.get(MWc)))<5e-11,
          "tree-level solution discarded a small Wilson shift");
  const double mass=lo.get(MWc);
  lo.set(Gmu,numeric_limits<double>::quiet_NaN());
  rejects([&]{ lo.get(MWc); },"incomplete tree-level update retained its W mass");
  lo.set(Gmu,minimal.get(Gmu));
  close(lo.get(MWc),mass,"tree-level input did not recover after staged update");
}

static void checkDirectClassTransition()
{
  // Changing the input class selects Gmu. The original supplied W mass and
  // width are irrelevant, while running-width and equivalent pole Z inputs
  // must give the same finite SMEFT solution.
  for(double zWidth : {0.0,2.4952,6.0})
  for(double strength : {-.02,0.0,.02})
  {
    SMEFTval measured;
    commonInputs(measured);
    measured.set(GamZ,zWidth);
    measured.set(MW,80.377);
    measured.set(GamW,2.085);
    measured.setLambdaGeV(1500.0);
    measured.set(SMEFTPar::CphiWB, strength);
    measured.set(SMEFTPar::CphiD, -.6*strength);
    measured.set(Wilson2::Cphil3, one,one,.3*strength);
    measured.set(Wilson2::Cphil3, two,two,-.2*strength);
    measured.set(Wilson4::Cll, one,two,two,one,.7*strength);
    const SMEFTvalGmu derived(measured);
    checkConversionsAndEquation(derived);

    SMval legacy;
    commonInputs(legacy);
    legacy.set(GamZ,zWidth);
    legacy.set(MW,80.377);
    legacy.set(GamW,2.085);
    const SMEFTvalGmu fromLegacy(SMEFTInput(legacy,measured));
    SMEFTInput pole(measured);
    pole.set(MZ,numeric_limits<double>::quiet_NaN());
    pole.set(GamZ,numeric_limits<double>::quiet_NaN());
    const SMEFTvalGmu fromPole(pole);
    checkEquation<dr_SMNNLO>(fromPole);

    SMEFTInput arbitraryW(measured);
    arbitraryW.set(MW,55.0);
    arbitraryW.set(GamW,30.0);
    arbitraryW.set(MWc,110.0);
    arbitraryW.set(GWc,20.0);
    SMEFTvalGmu ignoresW(arbitraryW);
    for(InputPar parameter : {MW,GamW,MWc,GWc,MZc,GZc})
    {
      close(derived.get(parameter),fromLegacy.get(parameter),
            "SMEFTval-to-Gmu transition changed legacy result");
      close(derived.get(parameter),fromPole.get(parameter),
            "equivalent running/pole Z inputs changed Gmu result");
      close(derived.get(parameter),ignoresW.get(parameter),
            "supplied W inputs affected Gmu solution");
    }
    for(InputPar parameter : {MW,GamW,MWc,GWc})
    {
      ignoresW.set(parameter,10.0);
      close(ignoresW.get(parameter),derived.get(parameter),
            "setter overrode a derived Gmu W parameter");
    }
    close(measured.get(MW),80.377,"Gmu construction changed source input");
    close(measured.get(GamW),2.085,"Gmu construction changed source width");

    if(strength==0.0)
    {
      const SMvalGmu standard(legacy);
      checkEquation<dr_SMNNLO>(SMEFTInput(standard,measured));
      // Both fixed-point solvers stop at 1e-4 GeV^2; their different seeds
      // allow sub-micro-GeV differences. Bound the observed mass/width drift.
      for(InputPar parameter : {MW,GamW,MWc,GWc})
        require(abs(derived.get(parameter)-standard.get(parameter))<2e-6,
                "zero-Wilson class transition disagrees with SMvalGmu");
    }
  }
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
static void checkSeedAndGuards()
{
  for(double mzRun : {76.0,91.1876,110.0})
  {
    SMEFTInput raw=makeInput();
    raw.set(InputPar::MZ,mzRun);
    for(double coefficient : {0.0,.02})
    {
      raw.set(SMEFTPar::CphiD, coefficient);
      ControlledGmu::calls=0;
      const ControlledGmu input(raw);
      const double mz=input.get(InputPar::MZc);
      const double k=Pi*input.get(InputPar::al)
          /(sqrt(2.0)*input.get(InputPar::Gmu)*mz*mz);
      const double expected=mz*sqrt((1+sqrt(1-4*k))/2);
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
  close(expanded.get(GWc),smeft_test::gmuPoleWidth(expanded,expanded.get(MWc)),
        "expanded input lost the derived W width");

  ControlledGmu input(makeInput());
  const double validMass=input.get(InputPar::MWc);
  for(double invalidDeltaR : {numeric_limits<double>::quiet_NaN(),
                             numeric_limits<double>::infinity(),1e6})
  {
    ControlledGmu::fixedDeltaR=invalidDeltaR;
    rejects([&]{input.set(InputPar::MT,174.0);},"nonphysical fixed-point map accepted");
    for(InputPar parameter : {InputPar::MWc,InputPar::GWc,InputPar::MW,InputPar::GamW})
      require(!isfinite(input.raw(parameter)),"failed map retained stale W parameters");
    ControlledGmu::fixedDeltaR=0.0;
    input.set(InputPar::MT,172.5);
    close(input.get(InputPar::MWc),validMass,"solver did not recover after an invalid map");
  }
}

static void checkNonconvergence()
{
  ControlledGmu input(makeInput());
  const double validMass=input.get(InputPar::MWc);
  ControlledGmu::oscillate=true;
  ControlledGmu::calls=0;
  rejects([&]{input.set(InputPar::MT,174.0);},"oscillating solver did not stop");
  require(ControlledGmu::calls==1000,"solver did not enforce its fixed iteration bound");
  for(InputPar parameter : {InputPar::MWc,InputPar::GWc,InputPar::MW,InputPar::GamW})
    require(!isfinite(input.raw(parameter)),"nonconvergence retained stale W parameters");
  ControlledGmu::oscillate=false;
  input.set(InputPar::MT,172.5);
  close(input.get(InputPar::MWc),validMass,"solver did not recover after nonconvergence");
}

int main()
{
  static_assert(is_base_of<griffin::inval,griffin::SMEFTInput>::value,
                "SMEFTInput must participate in the inval architecture");
  static_assert(is_base_of<griffin::SMEFTInput,griffin::SMEFTvalGmu>::value,
                "SMEFTvalGmu must retain the complete SMEFT input");
  try {
    checkInputBase();
    checkDerivedInputs();
    checkAssignment();
    checkPoleInputsAndPrecision();
    checkMinimalTreeInputs();
    checkDirectClassTransition();
    checkSeedAndGuards();
    checkNonconvergence();
    cout << "Unified SMEFT input hierarchy and recomputation: PASS\n";
  } catch(const exception& error) {
    cerr << "Unified SMEFT inputs: FAIL: " << error.what() << '\n';
    return 1;
  }
  return 0;
}
