/* Direct-mass SMEFT inputs: legacy equivalence, complex poles and live updates. */
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include "griffin/SMEFT.h"
#include "griffin/smeft/SMEFTval.h"

using namespace std;

using namespace griffin;
const Generation one=Generation::first,two=Generation::second;

static void require(bool condition,const char* message)
{
  if(!condition) throw runtime_error(message);
}
static void close(double actual,double expected,const char* message,double tolerance=3e-13)
{
  require(isfinite(actual) && isfinite(expected)
      && abs(actual-expected)<=tolerance*(1.0+abs(expected)),message);
}
static void close(Cplx actual,Cplx expected,const char* message)
{
  close(real(actual),real(expected),message);
  close(imag(actual),imag(expected),message);
}
template<class Function> static void rejects(Function call,const char* message)
{
  try { call(); } catch(const exception&) { return; }
  throw runtime_error(message);
}

static void fill(inval& input,double mw=80.377,double mz=91.1876,
          double gw=2.085,double gz=2.4952)
{
  input.set(al,1.0/137.03599976);
  input.set(als,.1179);
  input.set(MH,125.1);
  input.set(MT,172.5);
  input.set(MB,2.87);
  input.set(MC,.652);
  input.set(ML,1.777);
  for(InputPar parameter : {ME,MM,MU,MD,MS}) input.set(parameter,0.0);
  input.set(Delal,.059);
  input.set(Gmu,1.166379e-5);
  input.set(MW,mw);
  input.set(MZ,mz);
  input.set(GamW,gw);
  input.set(GamZ,gz);
}
static void coefficients(SMEFTInput& input,double strength)
{
  input.setLambdaGeV(1700.0);
  input.set(SMEFTPar::CphiWB, strength);
  input.set(SMEFTPar::CphiD, -.6*strength);
  input.set(Wilson2::Cphil1, one,one,.3*strength);
  input.set(Wilson2::Cphil3, two,two,-.2*strength);
  input.set(Wilson2::Cphie, two,two,.4*strength);
  input.set(Wilson4::Cll, one,two,two,one,.7*strength);
  input.set(Wilson4::Cee, one,one,two,two,-.5*strength);
}

// Solve the running-width propagator denominator for its complex s pole.
// This is an independent oracle for both M_pole and Gamma_pole.
static void checkPole(const inval& input,InputPar mass,InputPar width,
               InputPar poleMass,InputPar poleWidth)
{
  const double m=input.get(mass),g=input.get(width);
  const complex<double> pole=m*m/complex<double>(1.0,g/m);
  const double expectedMass=sqrt(real(pole));
  close(input.get(poleMass),expectedMass,"mass disagrees with propagator pole");
  close(input.get(poleWidth),-imag(pole)/expectedMass,
        "width disagrees with propagator pole");
}
static void checkPoles(const inval& input)
{
  checkPole(input,MW,GamW,MWc,GWc);
  checkPole(input,MZ,GamZ,MZc,GZc);
}
static void sameMasses(const inval& actual,const inval& expected)
{
  for(InputPar parameter : {MW,GamW,MZ,GamZ,MWc,GWc,MZc,GZc})
    close(actual.get(parameter),expected.get(parameter),"legacy mass conversion changed");
}

template<class SMFA,class SMSW,class SMMatrix>
static void sameObservables(const SMEFTInput& actual,const SMEFTInput& expected)
{
  FA_smeft<SMFA> ai(ELE,actual),af(MUO,actual),ei(ELE,expected),ef(MUO,expected);
  SW_smeft<SMSW> as(ELE,actual),at(MUO,actual),es(ELE,expected),et(MUO,expected);
  close(ai.result(),ei.result(),"input class changed electron FA");
  close(af.result(),ef.result(),"input class changed muon FA");
  close(as.result(),es.result(),"input class changed electron SW");
  close(at.result(),et.result(),"input class changed muon SW");
  matsmeft<SMMatrix> am(ELE,MUO,VEC,VEC,ai,af,as,at,10000.0,.37,actual);
  matsmeft<SMMatrix> em(ELE,MUO,VEC,VEC,ei,ef,es,et,10000.0,.37,expected);
  for(Current initial : {VEC,AXV}) for(Current final : {VEC,AXV})
  {
    am.setform(initial,final);
    em.setform(initial,final);
    close(am.result(),em.result(),"input class changed SMEFT amplitude");
  }
  DifferentialCrossSection<matsmeft<SMMatrix>> ac(am),ec(em);
  close(ac.result(),ec.result(),"input class changed SMEFT cross section");
}

static void checkLegacyEquivalence()
{
  // Widths vary independently: zero widths, physical widths and broad poles.
  for(double gw : {0.0,2.085,12.0}) for(double gz : {0.0,2.4952,15.0})
  for(double strength : {0.0,.025})
  {
    SMval sm;
    fill(sm,80.377,91.1876,gw,gz);
    SMEFTInput wc;
    coefficients(wc,strength);
    const SMEFTInput legacy(sm,wc);
    SMEFTval input;
    fill(input,80.377,91.1876,gw,gz);
    coefficients(input,strength);
    sameMasses(input,legacy);
    checkPoles(input);
    sameObservables<FA_SMLO,SW_SMLO,matel>(input,legacy);
  }
  // Also cover the normal precision selection and signed finite coefficients.
  for(double strength : {-.025,0.0,.025})
  {
    SMval sm;
    fill(sm);
    SMEFTInput wc;
    coefficients(wc,strength);
    const SMEFTInput legacy(sm,wc);
    const SMEFTval input(sm,wc);
    sameObservables<FA_SMNNLO,SW_SMNNLO,mat_SMNNLO>(input,legacy);
  }
}

static void checkUpdatesAndOwnership()
{
  SMEFTval input;
  fill(input);
  coefficients(input,.02);
  inval& ordinary=input;
  SMEFTInput& unified=input;
  for(InputPar parameter : {MW,GamW,MZ,GamZ})
  {
    ordinary.set(parameter,input.get(parameter)*1.03);
    checkPoles(input);
  }
  const SMEFTval before(input);
  // Coefficient/scale/unrelated-SM setters invoke compute() repeatedly. They
  // must convert the original running inputs, never the existing pole values.
  for(int iteration=0;iteration<10;++iteration)
  {
    unified.set(SMEFTPar::CphiWB, .003*iteration);
    unified.setLambdaGeV(1500.0+iteration);
    ordinary.set(MT,173.0+iteration);
    sameMasses(input,before);
  }
  unified.clearWilsonCoefficients();
  sameMasses(input,before);

  SMEFTval copied(before);
  copied.set(MW,79.8);
  copied.set(SMEFTPar::CphiWB, -.03);
  sameMasses(before,input);
  close(before.get(SMEFTPar::CphiWB),.02,"copy shares Wilson coefficients");
  checkPoles(copied);

  // Assignment through either base must dispatch the conversion hook.
  SMEFTInput replacement(before);
  replacement.set(MW,81.0);
  replacement.set(MZ,92.0);
  replacement.set(SMEFTPar::CphiWB, -.01);
  unified=replacement;
  checkPoles(input);
  close(input.get(SMEFTPar::CphiWB),-.01,"SMEFTInput assignment lost coefficient");
  inval raw(before);
  raw.set(GamW,4.0);
  raw.set(GamZ,5.0);
  ordinary=raw;
  checkPoles(input);
  close(input.get(SMEFTPar::CphiWB),-.01,"inval assignment erased coefficient");
  close(input.lambdaGeV(),before.lambdaGeV(),"inval assignment erased Lambda");
  input=before;
  sameMasses(input,before);
  close(input.get(SMEFTPar::CphiWB),before.get(SMEFTPar::CphiWB),"derived assignment lost coefficient");

  // The storage-only base remains available to explicit pole-input clients.
  SMEFTInput poles(input);
  poles.set(MW,70.0);
  close(poles.get(MWc),input.get(MWc),"SMEFTInput unexpectedly converts masses");
}

static void checkConstructorsAndPartialInputs()
{
  inval raw;
  fill(raw);
  raw.set(MWc,1.0);
  raw.set(GWc,2.0);
  raw.set(MZc,3.0);
  raw.set(GZc,4.0);
  const SMEFTval fromSM(raw);
  checkPoles(fromSM);
  require(!fromSM.hasLambdaGeV(),"conversion unexpectedly needs or supplies Lambda");
  SMEFTInput wc;
  coefficients(wc,.025);
  const SMEFTval merged(raw,wc);
  checkPoles(merged);
  close(merged.get(Wilson4::Cee, one,one,two,two),wc.get(Wilson4::Cee, one,one,two,two),
        "split construction lost contact coefficient");
  const SMEFTInput unified(raw,wc);
  const SMEFTval fromUnified(unified);
  sameMasses(fromUnified,merged);

  const double nan=numeric_limits<double>::quiet_NaN();
  SMEFTval input(merged);
  for(InputPar parameter : {MW,GamW,MZ,GamZ})
  {
    input=merged;
    input.set(parameter,nan);
    const bool w=parameter==MW || parameter==GamW;
    rejects([&]{(void)input.get(w ? MWc : MZc);},"partial pair retained pole mass");
    rejects([&]{(void)input.get(w ? GWc : GZc);},"partial pair retained pole width");
    close(input.get(w ? MZc : MWc),merged.get(w ? MZc : MWc),
          "partial pair invalidated the independent boson");
    input.set(parameter,merged.get(parameter));
    sameMasses(input,merged);
  }

  // A short copied inval must be safely expanded before running inputs arrive.
  inval shortInput(17);
  shortInput.set(al,1.0/137.0);
  shortInput.set(MWc,80.0);
  shortInput.set(MZc,91.0);
  SMEFTval expanded(shortInput);
  require(expanded.getsize()>GamZ,"short input was not expanded");
  rejects([&]{(void)expanded.get(MWc);},"running-input class retained pole-only W");
  rejects([&]{(void)expanded.get(MZc);},"running-input class retained pole-only Z");
  expanded.set(GamW,0.0); // Width-first staged initialization is supported.
  expanded.set(GamZ,2.4952);
  expanded.set(MW,80.377);
  expanded.set(MZ,91.1876);
  checkPoles(expanded);
  inval& base=expanded;
  base=shortInput;
  require(expanded.getsize()>GamZ,"short base assignment was not expanded");
  rejects([&]{(void)expanded.get(MWc);},"short base assignment retained old W");
  rejects([&]{(void)expanded.get(MZc);},"short base assignment retained old Z");
}

int main()
{
  static_assert(is_base_of<griffin::SMEFTInput,griffin::SMEFTval>::value,
                "SMEFTval must retain unified SMEFT storage");
  try {
    checkLegacyEquivalence();
    checkUpdatesAndOwnership();
    checkConstructorsAndPartialInputs();
    cout << "Direct-mass SMEFT input conversions and legacy equivalence: PASS\n";
  } catch(const exception& error) {
    cerr << "Direct-mass SMEFT inputs: FAIL: " << error.what() << '\n';
    return 1;
  }
  return 0;
}
