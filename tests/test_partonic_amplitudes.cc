// Neutral-current reduced amplitudes, including quark and neutrino initial
// states. These checks cover amplitude assembly, not hadronic cross sections.
#include "griffin/SMEFT.h"
#include "griffin/sm/ff0.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

using namespace griffin;

namespace {
const Fermion species[] = {ELE,MUO,TAU,NUE,NUM,NUT,UQU,DQU,CQU,SQU,BQU};
const Current currents[] = {Current::vector,Current::axial};
const Generation one=Generation::first,two=Generation::second,three=Generation::third;

bool quark(Fermion f)
{ return f==UQU || f==DQU || f==CQU || f==SQU || f==BQU; }

bool sameDoublet(Fermion a,Fermion b)
{
  return (a==ELE && b==NUE) || (a==NUE && b==ELE)
      || (a==MUO && b==NUM) || (a==NUM && b==MUO)
      || (a==TAU && b==NUT) || (a==NUT && b==TAU);
}

std::string label(Fermion a,Fermion b,Current ca,Current cb)
{
  std::ostringstream text;
  text << index(a) << " -> " << index(b) << " currents " << index(ca) << index(cb);
  return text.str();
}

void close(Cplx actual,Cplx expected,const std::string& context,
           double absolute=2e-15,double relative=3e-11)
{
  if(!std::isfinite(real(actual)) || !std::isfinite(imag(actual))
      || !std::isfinite(real(expected)) || !std::isfinite(imag(expected))
      || std::abs(actual-expected)>absolute+relative*std::max(std::abs(actual),std::abs(expected)))
  {
    std::ostringstream text;
    text.precision(17);
    text << context << ": got " << actual << ", expected " << expected;
    throw std::runtime_error(text.str());
  }
}

// Order VV, VA, AV, AA. A massless neutrino has only a left-handed current.
void neutralChirality(Fermion initial,Fermion final,const Cplx (&values)[4])
{
  if(isNeutrino(initial))
  {
    close(values[0],values[2],"initial neutrino VV=AV");
    close(values[1],values[3],"initial neutrino VA=AA");
  }
  if(isNeutrino(final))
  {
    close(values[0],values[1],"final neutrino VV=VA");
    close(values[2],values[3],"final neutrino AV=AA");
  }
}

template<class Call> void rejects(Call call,const char* context)
{
  try { call(); }
  catch(const std::invalid_argument&) { return; }
  catch(const std::domain_error&) { return; }
  throw std::runtime_error(context);
}

SMEFTInput makeInput()
{
  SMval sm;
  sm.set(InputPar::MZ,91.1876); sm.set(InputPar::MW,80.377);
  sm.set(InputPar::GamZ,2.4952); sm.set(InputPar::GamW,2.085);
  sm.set(InputPar::al,1.0/137.03599976); sm.set(InputPar::als,.1179);
  sm.set(InputPar::MH,125.1); sm.set(InputPar::MT,172.5);
  sm.set(InputPar::MB,2.87); sm.set(InputPar::MC,1.27);
  sm.set(InputPar::ML,1.777); sm.set(InputPar::MS,.342);
  sm.set(InputPar::MU,.246); sm.set(InputPar::MD,.246);
  sm.set(InputPar::MM,.1057); sm.set(InputPar::ME,.000511);
  sm.set(InputPar::Delal,.059); sm.set(InputPar::Gmu,1.166379e-5);
  SMEFTInput input(sm);
  input.setLambdaGeV(1500.0);
  return input;
}

template<class Matrix,class FA,class SW> void zeroWilson()
{
  const SMEFTInput input=makeInput();
  const bool nnlo2=std::is_base_of<mat_SMNNLO2,Matrix>::value;
  unsigned pairs=0;
  for(Fermion initial:species) for(Fermion final:species)
  {
    if(initial==final || (quark(initial)&&quark(final)) || sameDoublet(initial,final)) continue;
    if(nnlo2 && (isNeutrino(initial)||isNeutrino(final)||initial==BQU||final==BQU)) continue;
    ++pairs;
    const FA_smeft<FA> fai(initial,input),faf(final,input);
    const SW_smeft<SW> swi(initial,input),swf(final,input);
    const FA smFAi(initial,input),smFAf(final,input);
    const SW smSWi(initial,input),smSWf(final,input);
    // Both sides use the same supplied masses, while their form factors are
    // constructed separately. A neutrino SW_smeft::result() would throw;
    // successful vector amplitudes demonstrate that the kernels skip it.
    for(unsigned point=0;point<2;++point)
    {
      const double s=point ? 120.0*120.0 : 50.0*50.0;
      const double angle=point ? .35 : -.4;
      matsmeft<Matrix> actual(initial,final,VEC,VEC,fai,faf,swi,swf,s,angle,input);
      Matrix expected(initial,final,VEC,VEC,smFAi,smFAf,smSWi,smSWf,s,angle,input);
      Cplx amplitudes[4];
      unsigned channel=0;
      for(Current ci:currents) for(Current cf:currents)
      {
        actual.setform(ci,cf); expected.setform(ci,cf);
        const std::string context=label(initial,final,ci,cf);
        amplitudes[channel]=actual.result();
        close(amplitudes[channel++],expected.result(),"zero-Wilson total "+context);
        close(actual.coeffS(),expected.coeffS(),"zero-Wilson regular coefficient "+context);
        close(actual.resoffZ(),expected.resoffZ(),"zero-Wilson background "+context);
      }
      neutralChirality(initial,final,amplitudes);
    }
  }
  if(pairs!=(nnlo2 ? 30u : 84u))
    throw std::runtime_error("unexpected neutral-current channel coverage");
}

struct ContactCase { Fermion initial,final; double ll,lr,rl,rr; };

SMEFTInput contactInput()
{
  SMEFTInput p=makeInput();
  // Distinct strengths and generation indices make current transposition and
  // the up/down triplet sign observable, independently of the contact helper.
  p.setClq1(three,three,one,one,.31);
  p.setClq3(three,three,one,one,.07);
  p.setClu(three,three,one,one,-.19);
  p.setCqe(one,one,three,three,.11);
  p.setCeu(three,three,one,one,.05);
  p.setClq1(two,two,one,one,.31);
  p.setClq3(two,two,one,one,.07);
  p.setCld(two,two,one,one,-.19);
  p.setCll(one,one,two,two,.23);
  p.setCll(one,two,two,one,-.08);
  p.setCle(one,one,two,two,-.09);
  // Include nonzero vertex corrections as well as local contacts. These use
  // direct supplied masses, so changing Lambda does not solve another W mass.
  p.setCphiD(-.002); p.setCphiWB(.001);
  p.setCphil1(two,two,.003); p.setCphiq1(one,one,-.004);
  return p;
}

template<class Matrix> void contactAssembly()
{
  const ContactCase channels[]={
    {UQU,TAU,.24,.11,-.19,.05}, {TAU,UQU,.24,-.19,.11,.05},
    {NUT,UQU,.38,-.19,0,0}, {UQU,NUT,.38,0,-.19,0},
    {NUM,DQU,.24,-.19,0,0}, {DQU,NUM,.24,0,-.19,0},
    {NUE,NUM,.15,0,0,0}, {NUM,NUE,.15,0,0,0},
    {MUO,NUE,.23,0,-.09,0}, {NUE,MUO,.23,-.09,0,0}
  };
  for(const ContactCase& c:channels)
  {
    if(std::is_base_of<mat_SMNNLO2,Matrix>::value
        && (isNeutrino(c.initial)||isNeutrino(c.final))) continue;
    for(double scale:{1500.0,3000.0})
    {
      SMEFTInput input=contactInput(); input.setLambdaGeV(scale);
      const FA_smeft<> fai(c.initial,input),faf(c.final,input);
      const SW_smeft<> swi(c.initial,input),swf(c.final,input);
      matsmeft<Matrix> actual(c.initial,c.final,VEC,VEC,fai,faf,swi,swf,14400,.25,input);
      Matrix suppliedPole(c.initial,c.final,VEC,VEC,fai,faf,swi,swf,14400,.25,input);
      Cplx amplitudes[4];
      unsigned channel=0;
      for(Current ci:currents) for(Current cf:currents)
      {
        const double si=ci==Current::vector ? 1 : -1;
        const double sf=cf==Current::vector ? 1 : -1;
        const double contact=(c.ll+sf*c.lr+si*c.rl+si*sf*c.rr)/(4*scale*scale);
        actual.setform(ci,cf); suppliedPole.setform(ci,cf);
        const std::string context=label(c.initial,c.final,ci,cf);
        close(actual.contactAmplitude(),contact,"independent chiral contact "+context,2e-20,3e-13);
        amplitudes[channel]=actual.result();
        close(amplitudes[channel++],suppliedPole.result()+contact,"single contact in total "+context);
        close(actual.coeffS()-suppliedPole.coeffS(),contact,"single contact in coefficient "+context);
        close(actual.resoffZ()-suppliedPole.resoffZ(),contact,"single contact in background "+context);
      }
      neutralChirality(c.initial,c.final,amplitudes);
    }
  }
}

void analyticNeutrinoPole()
{
  const SMEFTInput input=contactInput();
  for(const auto& pair:{std::pair<Fermion,Fermion>(NUE,MUO),{NUM,DQU},{NUT,UQU},{NUE,NUM}})
  {
    const Fermion initial=pair.first,final=pair.second;
    const FA_smeft<FA_SMLO> fai(initial,input),faf(final,input);
    const SW_smeft<SW_SMLO> swi(initial,input),swf(final,input);
    const double s=14400,mz=input.get(InputPar::MZc),gz=input.get(InputPar::GamZc);
    matsmeft<matel> forward(initial,final,VEC,VEC,fai,faf,swi,swf,s,.2,input);
    matsmeft<matel> reverse(final,initial,VEC,VEC,faf,fai,swf,swi,s,.2,input);
    for(Current ci:currents) for(Current cf:currents)
    {
      forward.setform(ci,cf); reverse.setform(cf,ci);
      const double weakFinal=isNeutrino(final) || cf==Current::axial
          ? 1.0 : 1.0-4*std::fabs(Qf[index(final)])*real(swf.result());
      const Cplx pole=4*I3f[index(initial)]*I3f[index(final)]
          *std::sqrt(real(fai.result())*real(faf.result()))*weakFinal/Cplx(s-mz*mz,mz*gz);
      // The photon term vanishes when either leg is a neutrino. The initial
      // neutrino's vector and axial couplings are equal and need no SW.
      close(forward.result()-forward.contactAmplitude(),pole,"analytic neutral LO pole");
      close(forward.result(),reverse.result(),"LO reciprocity with exchanged currents");
    }
  }
  rejects([&]{SW_smeft<>(NUE,input).result();},"standalone neutrino SW acquired a definition");
}

template<class Matrix> void scopeGuards()
{
  const SMEFTInput input=makeInput();
  const psobsfix fa(.034,input),sw(.23,input);
  const std::pair<Fermion,Fermion> rejected[]={
    {ELE,ELE},{NUE,NUE},{UQU,DQU},{DQU,UQU},
    {ELE,NUE},{NUE,ELE},{MUO,NUM},{NUM,MUO},{TAU,NUT},{NUT,TAU},
    {static_cast<Fermion>(6),ELE},{ELE,static_cast<Fermion>(6)}
  };
  for(const auto& pair:rejected)
  {
    const matsmeft<Matrix> m(pair.first,pair.second,VEC,VEC,fa,fa,sw,sw,14400,.3,input);
    rejects([&]{m.result();},"unsupported process entered full amplitude");
    rejects([&]{m.coeffS();},"unsupported process entered regular coefficient");
    rejects([&]{m.resoffZ();},"unsupported process entered background");
  }
  matsmeft<Matrix> allowed(UQU,MUO,VEC,VEC,fa,fa,sw,sw,14400,.3,input);
  for(Current unsupported:{SCA,PSC})
  {
    allowed.setform(unsupported,VEC);
    rejects([&]{allowed.result();},"scalar/pseudoscalar initial current accepted");
    allowed.setform(VEC,unsupported);
    rejects([&]{allowed.result();},"scalar/pseudoscalar final current accepted");
  }
  allowed.setform(VEC,VEC);
  const double mz=input.get(InputPar::MZc);
  allowed.setkinvar(mz*mz,.3);
  rejects([&]{allowed.result();},"exact real pole accepted");
  rejects([&]{allowed.resoffZ();},"exact real pole background accepted");
  if(std::is_base_of<mat_SMNNLO2,Matrix>::value)
    for(Fermion unsupported:{NUE,NUM,NUT,BQU})
      for(bool reverse:{false,true})
      {
        const matsmeft<Matrix> m(reverse ? ELE : unsupported,reverse ? unsupported : ELE,
            VEC,VEC,fa,fa,sw,sw,14400,.3,input);
        rejects([&]{m.result();},"NNLO2 unsupported species entered total");
        rejects([&]{m.coeffS();},"NNLO2 unsupported species entered coefficient");
        rejects([&]{m.resoffZ();},"NNLO2 unsupported species entered background");
      }
}
} // namespace

int main() try
{
  zeroWilson<matel,FA_SMLO,SW_SMLO>();
  zeroWilson<mat_SMNLO,FA_SMNLO,SW_SMNLO>();
  zeroWilson<mat_SMNNLO,FA_SMNNLO,SW_SMNNLO>();
  zeroWilson<mat_SMaas,FA_SMNNLO,SW_SMNNLO>();
  zeroWilson<mat_SMNNLO2,FA_SMNNLO,SW_SMNNLO>();
  contactAssembly<matel>(); contactAssembly<mat_SMNNLO>();
  contactAssembly<mat_SMaas>(); contactAssembly<mat_SMNNLO2>();
  analyticNeutrinoPole();
  scopeGuards<matel>(); scopeGuards<mat_SMNNLO>();
  scopeGuards<mat_SMaas>(); scopeGuards<mat_SMNNLO2>();
  std::cout << "neutral-current partonic amplitude checks passed\n";
  return 0;
}
catch(const std::exception& error)
{
  std::cerr << error.what() << '\n';
  return 1;
}
