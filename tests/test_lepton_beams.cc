// Charged-lepton beam integration: SM universality, independent flavor-specific
// contact shifts and process guards. These checks validate the extension within
// the existing massless external-fermion SM approximation.
#include "griffin/SMEFT.h"
#include "griffin/core/tools.h"
#include "griffin/sm/ff0.h"
#include "griffin/sm/xscaas.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

using namespace std;

using namespace griffin;

const Generation one=Generation::first, two=Generation::second,
                 three=Generation::third;
const Current ci[]={Current::VEC,Current::AXV,Current::VEC,Current::AXV};
const Current cf[]={Current::VEC,Current::VEC,Current::AXV,Current::AXV};

static void close(Cplx actual,Cplx expected,const char* message)
{
  if(!isfinite(real(actual)) || !isfinite(imag(actual))
      || !isfinite(real(expected)) || !isfinite(imag(expected))
      || abs(actual-expected)>2e-15+3e-11*max(abs(actual),abs(expected)))
    throw runtime_error(message);
}

template<class Call> static void rejects(Call call,const char* message)
{
  try { call(); } catch(const exception&) { return; }
  throw runtime_error(message);
}

static SMEFTInput makeInput()
{
  SMval sm;
  sm.set(InputPar::MZ,91.1876);
  sm.set(InputPar::MW,80.377);
  sm.set(InputPar::GamZ,2.4952);
  sm.set(InputPar::GamW,2.085);
  sm.set(InputPar::al,1.0/137.03599976);
  sm.set(InputPar::als,0.1179);
  sm.set(InputPar::MH,125.1);
  sm.set(InputPar::MT,172.5);
  sm.set(InputPar::MB,2.87);
  sm.set(InputPar::MC,1.27);
  sm.set(InputPar::ML,1.777);
  sm.set(InputPar::MS,0.342);
  sm.set(InputPar::MU,0.246);
  sm.set(InputPar::MD,0.246);
  sm.set(InputPar::MM,0.1057);
  sm.set(InputPar::ME,0.000511);
  sm.set(InputPar::Delal,0.059);
  sm.set(InputPar::Gmu,1.166379e-5);
  SMEFTInput point(sm);
  point.setLambdaGeV(1500.0);
  return point;
}

template<class SMMatrix> static void testUniversality()
{
  const SMEFTInput point=makeInput();
  const double s=95.0*95.0,angle=.3;
  for(Fermion initial:{Fermion::ELE,Fermion::MUO,Fermion::TAU})
    for(Fermion final:{Fermion::ELE,Fermion::MUO,Fermion::TAU,
                      Fermion::UQU,Fermion::DQU,Fermion::SQU,Fermion::CQU,Fermion::BQU})
    {
      if(initial==final) continue;
      if(is_base_of<mat_SMNNLO2,SMMatrix>::value && final==Fermion::BQU) continue;
      const Fermion referenceFinal=final==Fermion::ELE ? Fermion::MUO : final;
      const FA_smeft<> fai(initial,point),faf(final,point);
      const SW_smeft<> swi(initial,point),swf(final,point);
      const FA_SMNNLO referenceFAi(Fermion::ELE,point),referenceFAf(referenceFinal,point);
      const SW_SMNNLO referenceSWi(Fermion::ELE,point),referenceSWf(referenceFinal,point);
      matsmeft<SMMatrix> matrix(initial,final,ci[0],cf[0],fai,faf,swi,swf,s,angle,point);
      SMMatrix reference(Fermion::ELE,referenceFinal,ci[0],cf[0],
          referenceFAi,referenceFAf,referenceSWi,referenceSWf,s,angle,point);
      for(unsigned k=0;k<4;++k)
      {
        matrix.setform(ci[k],cf[k]);
        reference.setform(ci[k],cf[k]);
        close(matrix.result(),reference.result(),"zero-Wilson charged-lepton universality");
      }
      close(DifferentialCrossSection<matsmeft<SMMatrix> >(matrix).result(),
            DifferentialCrossSection<SMMatrix>(reference).result(),
            "zero-Wilson charged-lepton cross-section universality");
    }
}

struct ContactCase {
  Fermion initial,final;
  Generation i,j;
  bool quark;
  bool up;
};

template<class SMMatrix> static void testFlavorContacts()
{
  const ContactCase channels[]={
    {Fermion::MUO,Fermion::TAU,two,three,false,false},
    {Fermion::TAU,Fermion::ELE,three,one,false,false},
    {Fermion::MUO,Fermion::CQU,two,two,true,true},
    {Fermion::TAU,Fermion::BQU,three,three,true,false}
  };
  for(const ContactCase& channel:channels)
  {
    if(is_base_of<mat_SMNNLO2,SMMatrix>::value && channel.final==Fermion::BQU) continue;
    SMEFTInput point=makeInput();
    // Distinct LL/LR/RL/RR strengths catch incorrect initial generation,
    // swapped currents, aliases, and the up/down triplet sign.
    double ll,lr,rl,rr;
    if(channel.quark)
    {
      point.set(Wilson4::Clq1, channel.i,channel.i,channel.j,channel.j,.3);
      point.set(Wilson4::Clq3, channel.i,channel.i,channel.j,channel.j,.1);
      point.set(Wilson4::Cqe, channel.j,channel.j,channel.i,channel.i,.05);
      if(channel.up)
      {
        point.set(Wilson4::Clu, channel.i,channel.i,channel.j,channel.j,-.2);
        point.set(Wilson4::Ceu, channel.i,channel.i,channel.j,channel.j,.08);
        ll=.2;
      }
      else
      {
        point.set(Wilson4::Cld, channel.i,channel.i,channel.j,channel.j,-.2);
        point.set(Wilson4::Ced, channel.i,channel.i,channel.j,channel.j,.08);
        ll=.4;
      }
      lr=-.2; rl=.05; rr=.08;
    }
    else
    {
      point.set(Wilson4::Cll, channel.i,channel.i,channel.j,channel.j,.2);
      point.set(Wilson4::Cll, channel.i,channel.j,channel.j,channel.i,.1);
      point.set(Wilson4::Cle, channel.i,channel.i,channel.j,channel.j,-.2);
      point.set(Wilson4::Cle, channel.j,channel.j,channel.i,channel.i,.05);
      point.set(Wilson4::Cee, channel.i,channel.i,channel.j,channel.j,.08);
      ll=.3; lr=-.2; rl=.05; rr=.08;
    }
    point.set(Wilson2::Cphil1, channel.i,channel.i,.001);
    const double chiralProjection[]={ll+lr+rl+rr,ll+lr-rl-rr,
                                     ll-lr+rl-rr,ll-lr-rl+rr};
    for(double scale:{1500.0,3000.0})
    {
      point.setLambdaGeV(scale);
      const FA_smeft<> fai(channel.initial,point),faf(channel.final,point);
      const SW_smeft<> swi(channel.initial,point),swf(channel.final,point);
      const double s=95.0*95.0,angle=-.4;
      matsmeft<SMMatrix> matrix(channel.initial,channel.final,ci[0],cf[0],
          fai,faf,swi,swf,s,angle,point);
      SMMatrix suppliedPole(channel.initial,channel.final,ci[0],cf[0],
          fai,faf,swi,swf,s,angle,point);
      array<Cplx,4> expected;
      for(unsigned k=0;k<4;++k)
      {
        matrix.setform(ci[k],cf[k]);
        suppliedPole.setform(ci[k],cf[k]);
        const double contact=.25*chiralProjection[k]/(scale*scale);
        close(matrix.contactAmplitude(),contact,"generation-specific local contact");
        expected[k]=suppliedPole.result()+contact;
        close(matrix.result(),expected[k],"full amplitude must add contact once");
        close(matrix.coeffS()-suppliedPole.coeffS(),contact,"regular coefficient contact");
        close(matrix.resoffZ()-suppliedPole.resoffZ(),contact,"off-pole contact");
      }
      const Cplx llAmplitude=expected[0]+expected[1]+expected[2]+expected[3];
      const Cplx rrAmplitude=expected[0]-expected[1]-expected[2]+expected[3];
      const Cplx lrAmplitude=expected[0]+expected[1]-expected[2]-expected[3];
      const Cplx rlAmplitude=expected[0]-expected[1]+expected[2]-expected[3];
      const double angular=.25*((1+angle)*(1+angle)*(norm(llAmplitude)+norm(rrAmplitude))
          +(1-angle)*(1-angle)*(norm(lrAmplitude)+norm(rlAmplitude)));
      const double expectedSigma=(channel.quark?3.0:1.0)*s/(32*Pi)*angular;
      close(DifferentialCrossSection<matsmeft<SMMatrix> >(matrix).result(),expectedSigma,
            "charged-lepton contact cross section and color normalization");
    }
  }
}

static void testScope()
{
  const SMEFTInput point=makeInput();
  const psobsfix fa(.034,point),sw(.23,point);
  for(Fermion initial:{Fermion::NUE,Fermion::NUM,Fermion::NUT})
  {
    const matsmeft<> matrix(initial,Fermion::ELE,ci[0],cf[0],
        fa,fa,sw,sw,95.0*95.0,.3,point);
    close(matrix.contactAmplitude(),0.0,"broader standalone contact unavailable");
    // Neutrino amplitudes retain broader scope than the cross-section helper.
    // Quark-beam cross sections are covered in test_partonic_amplitudes.
    rejects([&]{DifferentialCrossSection<matsmeft<> >(matrix).result();},
            "unsupported beam entered cross section");
  }
  for(Fermion initial:{Fermion::ELE,Fermion::MUO,Fermion::TAU})
  {
    const matsmeft<> identical(initial,initial,ci[0],cf[0],fa,fa,sw,sw,95.0*95.0,.3,point);
    rejects([&]{identical.result();},"identical-species amplitude accepted");
    rejects([&]{DifferentialCrossSection<matsmeft<> >(identical).result();},
            "identical-species cross section accepted");
    for(Fermion final:{Fermion::NUE,Fermion::NUM,Fermion::NUT})
    {
      const matsmeft<> matrix(initial,final,ci[0],cf[0],fa,fa,sw,sw,95.0*95.0,.3,point);
      close(matrix.contactAmplitude(),0.0,"neutrino standalone contact unavailable");
      const bool sameDoublet=(initial==ELE && final==NUE)
          || (initial==MUO && final==NUM) || (initial==TAU && final==NUT);
      if(sameDoublet)
        rejects([&]{DifferentialCrossSection<matsmeft<> >(matrix).result();},
                "same-generation neutrino final accepted without W exchange");
      else
        close(DifferentialCrossSection<matsmeft<> >(matrix).result(),
              DifferentialCrossSection<mat_SMNNLO>(
                  mat_SMNNLO(initial,final,ci[0],cf[0],fa,fa,sw,sw,95.0*95.0,.3,point)).result(),
              "zero-Wilson final-neutrino cross section differs from SM");
    }
    const matsmeft<mat_SMNNLO2> bottom(initial,Fermion::BQU,ci[0],cf[0],
        fa,fa,sw,sw,95.0*95.0,.3,point);
    rejects([&]{bottom.result();},"NNLO2 bottom restriction lost for lepton beam");
  }
}

static void testNeutrinoFinals()
{
  SMEFTInput point=makeInput();
  point.set(Wilson4::Cll, one,one,two,two,.3);
  point.set(Wilson4::Cle, two,two,one,one,-.17);
  const double mz=point.get(InputPar::MZc),gz=point.get(InputPar::GZc);
  for(const auto& channel : {pair<Fermion,Fermion>(ELE,NUM),{MUO,NUT},{TAU,NUE},
                             {UQU,NUM},{DQU,NUT}})
  {
    const Fermion initial=channel.first,final=channel.second;
    const FA_smeft<FA_SMLO> fai(initial,point),faf(final,point);
    const SW_smeft<SW_SMLO> swi(initial,point),swf(final,point);
    const double color=(initial==UQU || initial==DQU) ? 1.0/3.0 : 1.0;
    for(double s : {2500.0,14400.0})
      for(double angle : {-.6,0.0,.4})
      {
        // Independent tree-level helicity amplitudes, including a nonzero
        // LL/RL contact in e+e- -> nu_mu nubar_mu. No final-spin average.
        const Cplx propagator(s-mz*mz,mz*gz);
        Cplx ll=2*az0(final,point)*(vz0(initial,point)+az0(initial,point))/propagator;
        Cplx rl=2*az0(final,point)*(vz0(initial,point)-az0(initial,point))/propagator;
        if(initial==ELE)
        {
          ll+=.3/(1500.0*1500.0);
          rl-=.17/(1500.0*1500.0);
        }
        const double expected=color*s/(128.0*Pi)
            *(sqr(1+angle)*norm(ll)+sqr(1-angle)*norm(rl));
        const matsmeft<matel> matrix(initial,final,VEC,VEC,fai,faf,swi,swf,s,angle,point);
        close(DifferentialCrossSection<matsmeft<matel> >(matrix).result()/expected,1.0,
              "neutrino final: Z/contact helicity cross section");
      }
  }
  const psobsfix fa(.034,point),sw(.23,point);
  for(const auto& channel : {pair<Fermion,Fermion>(ELE,NUE),{MUO,NUM},{TAU,NUT}})
  {
    const matel matrix(channel.first,channel.second,VEC,VEC,fa,fa,sw,sw,14400,.3,point);
    rejects([&]{DifferentialCrossSection<matel>(matrix).result();},
            "SM neutrino final accepted without same-generation W exchange");
  }
}

int main()
{
  try
  {
    testUniversality<mat_SMNLO>();
    testUniversality<mat_SMNNLO>();
    testUniversality<mat_SMaas>();
    testUniversality<mat_SMNNLO2>();
    testFlavorContacts<mat_SMNLO>();
    testFlavorContacts<mat_SMNNLO>();
    testFlavorContacts<mat_SMaas>();
    testFlavorContacts<mat_SMNNLO2>();
    testScope();
    testNeutrinoFinals();
    cout << "Charged-lepton beams: universality, contacts and scope PASS\n";
    return 0;
  }
  catch(const exception& error)
  {
    cerr << "Charged-lepton beams: FAIL: " << error.what() << '\n';
    return 1;
  }
}
