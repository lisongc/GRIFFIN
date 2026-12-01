// Charged-lepton beam integration: SM universality, independent flavor-specific
// contact shifts and process guards. These checks validate the extension within
// the existing massless external-fermion SM approximation.
#include "griffin/SMEFT.h"
#include "griffin/core/tools.h"
#include "griffin/sm/xscaas.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <type_traits>

using namespace griffin;

namespace {
const Generation one=Generation::first, two=Generation::second,
                 three=Generation::third;
const Current ci[]={Current::vector,Current::axial,Current::vector,Current::axial};
const Current cf[]={Current::vector,Current::vector,Current::axial,Current::axial};

void close(Cplx actual,Cplx expected,const char* message)
{
  if(!std::isfinite(real(actual)) || !std::isfinite(imag(actual))
      || !std::isfinite(real(expected)) || !std::isfinite(imag(expected))
      || std::abs(actual-expected)>2e-15+3e-11*std::max(std::abs(actual),std::abs(expected)))
    throw std::runtime_error(message);
}

template<class Call> void rejects(Call call,const char* message)
{
  try { call(); } catch(const std::exception&) { return; }
  throw std::runtime_error(message);
}

SMEFTInput makeInput()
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

template<class SMMatrix> void testUniversality()
{
  const SMEFTInput point=makeInput();
  const double s=95.0*95.0,angle=.3;
  for(Fermion initial:{Fermion::ELE,Fermion::MUO,Fermion::TAU})
    for(Fermion final:{Fermion::ELE,Fermion::MUO,Fermion::TAU,
                      Fermion::UQU,Fermion::DQU,Fermion::SQU,Fermion::CQU,Fermion::BQU})
    {
      if(initial==final) continue;
      if(std::is_base_of<mat_SMNNLO2,SMMatrix>::value && final==Fermion::BQU) continue;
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

template<class SMMatrix> void testFlavorContacts()
{
  const ContactCase channels[]={
    {Fermion::MUO,Fermion::TAU,two,three,false,false},
    {Fermion::TAU,Fermion::ELE,three,one,false,false},
    {Fermion::MUO,Fermion::CQU,two,two,true,true},
    {Fermion::TAU,Fermion::BQU,three,three,true,false}
  };
  for(const ContactCase& channel:channels)
  {
    if(std::is_base_of<mat_SMNNLO2,SMMatrix>::value && channel.final==Fermion::BQU) continue;
    SMEFTInput point=makeInput();
    // Distinct LL/LR/RL/RR strengths catch incorrect initial generation,
    // swapped currents, aliases, and the up/down triplet sign.
    double ll,lr,rl,rr;
    if(channel.quark)
    {
      point.setClq1(channel.i,channel.i,channel.j,channel.j,.3);
      point.setClq3(channel.i,channel.i,channel.j,channel.j,.1);
      point.setCqe(channel.j,channel.j,channel.i,channel.i,.05);
      if(channel.up)
      {
        point.setClu(channel.i,channel.i,channel.j,channel.j,-.2);
        point.setCeu(channel.i,channel.i,channel.j,channel.j,.08);
        ll=.2;
      }
      else
      {
        point.setCld(channel.i,channel.i,channel.j,channel.j,-.2);
        point.setCed(channel.i,channel.i,channel.j,channel.j,.08);
        ll=.4;
      }
      lr=-.2; rl=.05; rr=.08;
    }
    else
    {
      point.setCll(channel.i,channel.i,channel.j,channel.j,.2);
      point.setCll(channel.i,channel.j,channel.j,channel.i,.1);
      point.setCle(channel.i,channel.i,channel.j,channel.j,-.2);
      point.setCle(channel.j,channel.j,channel.i,channel.i,.05);
      point.setCee(channel.i,channel.i,channel.j,channel.j,.08);
      ll=.3; lr=-.2; rl=.05; rr=.08;
    }
    point.setCphil1(channel.i,channel.i,.001);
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
      std::array<Cplx,4> expected;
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
      const double angular=.25*((1+angle)*(1+angle)*(std::norm(llAmplitude)+std::norm(rrAmplitude))
          +(1-angle)*(1-angle)*(std::norm(lrAmplitude)+std::norm(rlAmplitude)));
      const double expectedSigma=(channel.quark?3.0:1.0)*s/(32*Pi)*angular;
      close(DifferentialCrossSection<matsmeft<SMMatrix> >(matrix).result(),expectedSigma,
            "charged-lepton contact cross section and color normalization");
    }
  }
}

void testScope()
{
  const SMEFTInput point=makeInput();
  const psobsfix fa(.034,point),sw(.23,point);
  for(Fermion initial:{Fermion::NUE,Fermion::NUM,Fermion::NUT,
                      Fermion::UQU,Fermion::DQU,Fermion::SQU,Fermion::CQU,Fermion::BQU})
  {
    const matsmeft<> matrix(initial,Fermion::ELE,ci[0],cf[0],
        fa,fa,sw,sw,95.0*95.0,.3,point);
    close(matrix.contactAmplitude(),0.0,"broader standalone contact unavailable");
    // Partonic amplitudes have wider scope (tested in test_partonic_amplitudes).
    // The charged-lepton cross-section conversion still rejects these beams.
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
      rejects([&]{DifferentialCrossSection<matsmeft<> >(matrix).result();},
              "neutrino final entered cross section");
    }
    const matsmeft<mat_SMNNLO2> bottom(initial,Fermion::BQU,ci[0],cf[0],
        fa,fa,sw,sw,95.0*95.0,.3,point);
    rejects([&]{bottom.result();},"NNLO2 bottom restriction lost for lepton beam");
  }
}
} // namespace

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
    std::cout << "Charged-lepton beams: universality, contacts and scope PASS\n";
    return 0;
  }
  catch(const std::exception& error)
  {
    std::cerr << "Charged-lepton beams: FAIL: " << error.what() << '\n';
    return 1;
  }
}
