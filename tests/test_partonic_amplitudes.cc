// Neutral-current reduced amplitudes, including quark and neutrino initial
// states, and spin/color-averaged quark-annihilation cross sections. These
// checks cover partonic predictions, not PDF-convoluted hadronic cross sections.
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

using namespace std;

using namespace griffin;

const Fermion species[] = {ELE,MUO,TAU,NUE,NUM,NUT,UQU,DQU,CQU,SQU,BQU};
const Current currents[] = {Current::VEC,Current::AXV};
const Generation one=Generation::first,two=Generation::second,three=Generation::third;

static bool quark(Fermion f)
{ return f==UQU || f==DQU || f==CQU || f==SQU || f==BQU; }

static bool sameDoublet(Fermion a,Fermion b)
{
  return (a==ELE && b==NUE) || (a==NUE && b==ELE)
      || (a==MUO && b==NUM) || (a==NUM && b==MUO)
      || (a==TAU && b==NUT) || (a==NUT && b==TAU);
}

static string label(Fermion a,Fermion b,Current ca,Current cb)
{
  ostringstream text;
  text << index(a) << " -> " << index(b) << " currents " << index(ca) << index(cb);
  return text.str();
}

static void close(Cplx actual,Cplx expected,const string& context,
           double absolute=2e-15,double relative=3e-11)
{
  if(!isfinite(real(actual)) || !isfinite(imag(actual))
      || !isfinite(real(expected)) || !isfinite(imag(expected))
      || abs(actual-expected)>absolute+relative*max(abs(actual),abs(expected)))
  {
    ostringstream text;
    text.precision(17);
    text << context << ": got " << actual << ", expected " << expected;
    throw runtime_error(text.str());
  }
}

// Order VV, VA, AV, AA. A massless neutrino has only a left-handed current.
static void neutralChirality(Fermion initial,Fermion final,const Cplx (&values)[4])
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

// Amplitudes here are ordered VV, VA, AV, AA. The independent chiral square
// includes the initial spin average and the 1/3 color average for q qbar -> l lbar.
static double quarkCrossSection(const Cplx (&values)[4],double s,double angle)
{
  const Cplx ll=values[0]+values[1]+values[2]+values[3];
  const Cplx rr=values[0]-values[1]-values[2]+values[3];
  const Cplx lr=values[0]-values[1]+values[2]-values[3];
  const Cplx rl=values[0]+values[1]-values[2]-values[3];
  return s/(384.0*Pi)*((1+angle)*(1+angle)*(norm(ll)+norm(rr))
      +(1-angle)*(1-angle)*(norm(lr)+norm(rl)));
}

template<class Call> static void rejects(Call call,const char* context)
{
  try { call(); }
  catch(const invalid_argument&) { return; }
  catch(const domain_error&) { return; }
  throw runtime_error(context);
}

static SMEFTInput makeInput()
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

template<class Matrix,class FA,class SW> static void zeroWilson()
{
  const SMEFTInput input=makeInput();
  const bool nnlo2=is_base_of<mat_SMNNLO2,Matrix>::value;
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
        const string context=label(initial,final,ci,cf);
        amplitudes[channel]=actual.result();
        close(amplitudes[channel++],expected.result(),"zero-Wilson total "+context);
        close(actual.coeffS(),expected.coeffS(),"zero-Wilson regular coefficient "+context);
        close(actual.resoffZ(),expected.resoffZ(),"zero-Wilson background "+context);
      }
      neutralChirality(initial,final,amplitudes);
      if(quark(initial) && !isNeutrino(final))
      {
        const double sigma=quarkCrossSection(amplitudes,s,angle);
        close(DifferentialCrossSection<matsmeft<Matrix> >(actual).result()/sigma,
              1.0,"SMEFT quark-annihilation cross section from chiral amplitudes");
        close(DifferentialCrossSection<Matrix>(expected).result()/sigma,
              1.0,"SM quark-annihilation cross section from chiral amplitudes");
      }
    }
  }
  if(pairs!=(nnlo2 ? 30u : 84u))
    throw runtime_error("unexpected neutral-current channel coverage");
}

struct ContactCase { Fermion initial,final; double ll,lr,rl,rr; };

static SMEFTInput contactInput()
{
  SMEFTInput p=makeInput();
  // Distinct strengths and generation indices make current transposition and
  // the up/down triplet sign observable, independently of the contact helper.
  p.set(Wilson4::Clq1, three,three,one,one,.31);
  p.set(Wilson4::Clq3, three,three,one,one,.07);
  p.set(Wilson4::Clu, three,three,one,one,-.19);
  p.set(Wilson4::Cqe, one,one,three,three,.11);
  p.set(Wilson4::Ceu, three,three,one,one,.05);
  p.set(Wilson4::Clq1, two,two,one,one,.31);
  p.set(Wilson4::Clq3, two,two,one,one,.07);
  p.set(Wilson4::Cld, two,two,one,one,-.19);
  p.set(Wilson4::Cll, one,one,two,two,.23);
  p.set(Wilson4::Cll, one,two,two,one,-.08);
  p.set(Wilson4::Cle, one,one,two,two,-.09);
  // Include nonzero vertex corrections as well as local contacts. These use
  // direct supplied masses, so changing Lambda does not solve another W mass.
  p.set(SMEFTPar::CphiD, -.002); p.set(SMEFTPar::CphiWB, .001);
  p.set(Wilson2::Cphil1, two,two,.003); p.set(Wilson2::Cphiq1, one,one,-.004);
  return p;
}

template<class Matrix> static void contactAssembly()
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
    if(is_base_of<mat_SMNNLO2,Matrix>::value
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
        const double si=ci==Current::VEC ? 1 : -1;
        const double sf=cf==Current::VEC ? 1 : -1;
        const double contact=(c.ll+sf*c.lr+si*c.rl+si*sf*c.rr)/(4*scale*scale);
        actual.setform(ci,cf); suppliedPole.setform(ci,cf);
        const string context=label(c.initial,c.final,ci,cf);
        close(actual.contactAmplitude(),contact,"independent chiral contact "+context,2e-20,3e-13);
        amplitudes[channel]=actual.result();
        close(amplitudes[channel++],suppliedPole.result()+contact,"single contact in total "+context);
        close(actual.coeffS()-suppliedPole.coeffS(),contact,"single contact in coefficient "+context);
        close(actual.resoffZ()-suppliedPole.resoffZ(),contact,"single contact in background "+context);
      }
      neutralChirality(c.initial,c.final,amplitudes);
      if(quark(c.initial) && !isNeutrino(c.final))
      {
        // The nonzero contacts interfere with the electroweak amplitudes;
        // squaring the full chiral sum checks their cross-section contribution.
        const double sigma=quarkCrossSection(amplitudes,14400.0,.25);
        close(DifferentialCrossSection<matsmeft<Matrix> >(actual).result()/sigma,
              1.0,"nonzero-Wilson Drell-Yan cross section from chiral amplitudes");
      }
    }
  }
}

static void analyticNeutrinoPole()
{
  const SMEFTInput input=contactInput();
  for(const auto& pair:{pair<Fermion,Fermion>(NUE,MUO),{NUM,DQU},{NUT,UQU},{NUE,NUM}})
  {
    const Fermion initial=pair.first,final=pair.second;
    const FA_smeft<FA_SMLO> fai(initial,input),faf(final,input);
    const SW_smeft<SW_SMLO> swi(initial,input),swf(final,input);
    const double s=14400,mz=input.get(InputPar::MZc),gz=input.get(InputPar::GZc);
    matsmeft<matel> forward(initial,final,VEC,VEC,fai,faf,swi,swf,s,.2,input);
    matsmeft<matel> reverse(final,initial,VEC,VEC,faf,fai,swf,swi,s,.2,input);
    for(Current ci:currents) for(Current cf:currents)
    {
      forward.setform(ci,cf); reverse.setform(cf,ci);
      const double weakFinal=isNeutrino(final) || cf==Current::AXV
          ? 1.0 : 1.0-4*fabs(Qf[index(final)])*real(swf.result());
      const Cplx pole=4*I3f[index(initial)]*I3f[index(final)]
          *sqrt(real(fai.result())*real(faf.result()))*weakFinal/Cplx(s-mz*mz,mz*gz);
      // The photon term vanishes when either leg is a neutrino. The initial
      // neutrino's vector and axial couplings are equal and need no SW.
      close(forward.result()-forward.contactAmplitude(),pole,"analytic neutral LO pole");
      close(forward.result(),reverse.result(),"LO reciprocity with exchanged currents");
    }
  }
  rejects([&]{SW_smeft<>(NUE,input).result();},"standalone neutrino SW acquired a definition");
}

template<class Matrix> static void scopeGuards()
{
  const SMEFTInput input=makeInput();
  const psobsfix fa(.034,input),sw(.23,input);
  const pair<Fermion,Fermion> rejected[]={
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
    rejects([&]{DifferentialCrossSection<matsmeft<Matrix> >(m).result();},
            "unsupported process entered differential cross section");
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
  if(!is_base_of<mat_SMaas,Matrix>::value)
  {
    const Matrix sm(UQU,MUO,VEC,VEC,fa,fa,sw,sw,mz*mz,.3,input);
    close(allowed.result(),sm.result()+allowed.contactAmplitude(),
          "finite real-Z-pole amplitude");
    close(allowed.resoffZ(),sm.resoffZ()+allowed.contactAmplitude(),
          "finite real-Z-pole background");
  }
  if(is_base_of<mat_SMNNLO2,Matrix>::value)
    for(Fermion unsupported:{NUE,NUM,NUT,BQU})
      for(bool reverse:{false,true})
      {
        const matsmeft<Matrix> m(reverse ? ELE : unsupported,reverse ? unsupported : ELE,
            VEC,VEC,fa,fa,sw,sw,14400,.3,input);
        rejects([&]{m.result();},"NNLO2 unsupported species entered total");
        if(sameDoublet(m.initialFermion(),m.finalFermion()))
          rejects([&]{m.coeffS();},"missing W exchange entered coefficient");
        else
        {
          const mat_SMNNLO sm(m.initialFermion(),m.finalFermion(),
              VEC,VEC,fa,fa,sw,sw,14400,.3,input);
          close(m.coeffS(),sm.coeffS()+m.contactAmplitude(),
                "NNLO2 inherited coefficient unnecessarily rejected species");
        }
        rejects([&]{m.resoffZ();},"NNLO2 unsupported species entered background");
        rejects([&]{DifferentialCrossSection<matsmeft<Matrix> >(m).result();},
                "NNLO2 unsupported species entered differential cross section");
      }
}

static void treeBoundaries()
{
  const SMEFTInput input=contactInput();
  const psobsfix fa(.034,input),sw(.23,input);
  const double mz=input.get(MZc),gz=input.get(GZc);
  matsmeft<matel> matrix(ELE,MUO,VEC,VEC,fa,fa,sw,sw,10000,0,input);
  for(double s:{10000.0,mz*mz}) for(double angle:{-1.0,1.0})
    for(Current ci:currents) for(Current cf:currents)
    {
      matrix.setkinvar(s,angle);
      matrix.setform(ci,cf);
      const double qi=ci==VEC ? 1-4*.23 : 1;
      const double qf=cf==VEC ? 1-4*.23 : 1;
      const Cplx expected=.034*qi*qf/Cplx(s-mz*mz,mz*gz)
          +g0(ELE,ci,input)*g0(MUO,cf,input)/s+matrix.contactAmplitude();
      close(matrix.result(),expected,"analytic tree amplitude at endpoints and real pole");
    }
  // The tree-level Laurent coefficient has no scattering-energy/angle input.
  matrix.setform(VEC,VEC);
  const Cplx coefficient=matrix.coeffS();
  matrix.setkinvar(0,NAN);
  close(matrix.coeffS(),coefficient,"tree S depends on unused kinematics");
  rejects([&]{DifferentialCrossSection<matsmeft<matel> >(matrix).result();},
          "invalid cross-section kinematics accepted");
}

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
  treeBoundaries();
  scopeGuards<matel>(); scopeGuards<mat_SMNNLO>();
  scopeGuards<mat_SMaas>(); scopeGuards<mat_SMNNLO2>();
  cout << "neutral-current partonic amplitude and Drell-Yan cross-section checks passed\n";
  return 0;
}
catch(const exception& error)
{
  cerr << error.what() << '\n';
  return 1;
}
