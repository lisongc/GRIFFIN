/*
  File: test_contact_amplitudes.cc
  Purpose: Test standalone contact amplitudes, flavor/generation matching,
           coefficient aliases, normalization and invalid-process rejection.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-12-01
*/

// Standalone contacts: normalization, flavor matching and existing aliases.
// Full finite amplitudes and contact counting belong to test_native_smeft.
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include "griffin/smeft/xsc_smeft.h"

using namespace std;

using namespace griffin;
using griffin::Generation;
using griffin::SMEFTInput;

const Generation one=Generation::first, two=Generation::second, three=Generation::third;
static void require(bool condition, const string& message)
{
  if(!condition) throw runtime_error(message);
}
static void close(Cplx value, Cplx expected, const string& message)
{
  require(isfinite(real(value)) && isfinite(imag(value))
      && abs(value-expected)<=1e-20+2e-12*abs(expected),message);
}
template<class Exception,class Function>
static void throws(Function f, const string& message)
{
  bool caught=false;
  try { f(); } catch(const Exception&) { caught=true; }
  require(caught,message);
}
static SMEFTInput empty()
{
  SMEFTInput input; input.setLambdaGeV(1000.0); return input;
}
static double projected(double ll,double lr,double rl,double rr,Current ci,Current cf,
                 double inverseLambdaSquared)
{
  // Left/right signs in the amplitude's vector/axial convention.
  const double initialRight=ci==Current::AXV?-1.0:1.0;
  const double finalRight=cf==Current::AXV?-1.0:1.0;
  return .25*inverseLambdaSquared*(ll+finalRight*lr+initialRight*rl
                                  +initialRight*finalRight*rr);
}
static void check(const SMEFTInput& input,Fermion initial,Fermion final,
           double ll,double lr,double rl,double rr)
{
  SMEFTInput scaled=input; scaled.setLambdaGeV(2.0*input.lambdaGeV());
  for(Current ci:{Current::VEC,Current::AXV})
    for(Current cf:{Current::VEC,Current::AXV})
    {
      const double expected=projected(ll,lr,rl,rr,ci,cf,input.inverseLambdaSquaredGeV());
      const Cplx actual=fourFermionContactAmplitude(initial,final,ci,cf,input);
      close(actual,expected,"contact chiral projection/flavor normalization mismatch");
      close(fourFermionContactAmplitude(initial,final,ci,cf,scaled),expected/4.0,
            "contact inverse-scale normalization changed");
      // Exchanging the two neutral currents transposes the chiral amplitude:
      // LL/RR remain fixed, LR/RL and consequently VA/AV exchange places.
      close(fourFermionContactAmplitude(final,initial,cf,ci,input),expected,
            "reversed process failed to transpose vector/axial currents");
      close(fourFermionContactAmplitude(final,initial,cf,ci,scaled),expected/4.0,
            "reversed process inverse-scale normalization changed");
    }
}
static void check(const SMEFTInput& input,Fermion final,double ll,double lr,double rl,double rr)
{
  check(input,Fermion::ELE,final,ll,lr,rl,rr);
}
static void testQuarks()
{
  const Fermion down[]={Fermion::DQU,Fermion::SQU,Fermion::BQU};
  const Generation gen[]={one,two,three};
  for(int i=0;i<3;++i)
  {
    SMEFTInput input=empty();
    input.set(Wilson4::Clq1, one,one,gen[i],gen[i],.8);
    input.set(Wilson4::Clq3, one,one,gen[i],gen[i],-.2);
    input.set(Wilson4::Cld, one,one,gen[i],gen[i],-.4);
    input.set(Wilson4::Cqe, gen[i],gen[i],one,one,.3);
    input.set(Wilson4::Ced, one,one,gen[i],gen[i],-.1);
    check(input,down[i],.6,-.4,.3,-.1);
    for(int j=0;j<3;++j) if(j!=i) check(input,down[j],0,0,0,0);
  }
  const Fermion up[]={Fermion::UQU,Fermion::CQU};
  for(int i=0;i<2;++i)
  {
    SMEFTInput input=empty();
    input.set(Wilson4::Clq1, one,one,gen[i],gen[i],.5);
    input.set(Wilson4::Clq3, one,one,gen[i],gen[i],.2);
    input.set(Wilson4::Clu, one,one,gen[i],gen[i],.1);
    input.set(Wilson4::Ceq, one,one,gen[i],gen[i],-.4);
    input.set(Wilson4::Ceu, one,one,gen[i],gen[i],.6);
    close(input.get(Wilson4::Cqe, gen[i],gen[i],one,one),-.4,"Ceq/Cqe ordering alias lost");
    check(input,up[i],.3,.1,-.4,.6);
    check(input,up[1-i],0,0,0,0);
  }
}
static void testChargedLeptons()
{
  const Fermion final[]={Fermion::MUO,Fermion::TAU};
  const Generation gen[]={two,three};
  for(int i=0;i<2;++i)
  {
    SMEFTInput input=empty();
    input.set(Wilson4::Cll, one,one,gen[i],gen[i],.2);
    input.set(Wilson4::Cll, one,gen[i],gen[i],one,.3);
    input.set(Wilson4::Cle, one,one,gen[i],gen[i],-.1);
    input.set(Wilson4::Cle, gen[i],gen[i],one,one,.4);
    input.set(Wilson4::Cee, one,gen[i],gen[i],one,.2); // Fierz alias of 11ii
    close(input.get(Wilson4::Cee, one,one,gen[i],gen[i]),.2,"Cee Fierz alias lost");
    check(input,final[i],.5,-.1,.4,.2);
    check(input,final[1-i],0,0,0,0);
    SMEFTInput canonical=input;
    canonical.set(Wilson4::Cee, one,one,gen[i],gen[i],.2);
    check(canonical,final[i],.5,-.1,.4,.2); // no duplicate alias contribution
  }
}
static void testNeutrinos()
{
  const Fermion final[]={Fermion::NUE,Fermion::NUM,Fermion::NUT};
  const Generation gen[]={one,two,three};
  for(int i=0;i<3;++i)
  {
    SMEFTInput input=empty();
    input.set(Wilson4::Cll, one,one,gen[i],gen[i],.6);
    input.set(Wilson4::Cle, gen[i],gen[i],one,one,-.2);
    if(i!=0) input.set(Wilson4::Cll, one,gen[i],gen[i],one,9.0);
    // Only nu_e has coincident contractions and therefore twice Cll1111.
    // Charged-lepton exchange contractions do not enter nu_mu/nu_tau.
    check(input,final[i],i==0?1.2:.6,0.0,-.2,0.0);
  }
}

static void testEquivalentContactLabels()
{
  const Fermion final[]={Fermion::MUO,Fermion::TAU};
  const Generation gen[]={two,three};
  for(int i=0;i<2;++i)
  {
    const Generation rr[4][4]={{one,one,gen[i],gen[i]},
        {gen[i],gen[i],one,one},{one,gen[i],gen[i],one},
        {gen[i],one,one,gen[i]}};
    SMEFTInput repeated=empty();
    for(const auto& label:rr)
    {
      SMEFTInput single=empty();
      single.set(Wilson4::Cee, label[0],label[1],label[2],label[3],.2);
      check(single,final[i],0.0,0.0,0.0,.2);
      repeated.set(Wilson4::Cee, label[0],label[1],label[2],label[3],.2);
      check(repeated,final[i],0.0,0.0,0.0,.2);
    }
    repeated.set(Wilson4::Cee, rr[3][0],rr[3][1],rr[3][2],rr[3][3],-.3);
    check(repeated,final[i],0.0,0.0,0.0,-.3);
    repeated.set(Wilson4::Cee, rr[1][0],rr[1][1],rr[1][2],rr[1][3],0.0);
    check(repeated,final[i],0.0,0.0,0.0,0.0);

    const Generation ll[2][2][4]={
      {{one,one,gen[i],gen[i]},{gen[i],gen[i],one,one}},
      {{one,gen[i],gen[i],one},{gen[i],one,one,gen[i]}}
    };
    for(int contraction=0;contraction<2;++contraction)
    {
      SMEFTInput pair=empty();
      for(const auto& label:ll[contraction])
      {
        SMEFTInput single=empty();
        single.set(Wilson4::Cll, label[0],label[1],label[2],label[3],.2);
        check(single,final[i],.2,0.0,0.0,0.0);
        pair.set(Wilson4::Cll, label[0],label[1],label[2],label[3],.2);
        check(pair,final[i],.2,0.0,0.0,0.0);
      }
      const auto& other=ll[1-contraction][1];
      pair.set(Wilson4::Cll, other[0],other[1],other[2],other[3],.3);
      check(pair,final[i],.5,0.0,0.0,0.0);
    }
  }
}

static void testAllLeptonGenerations()
{
  const Fermion charged[]={Fermion::ELE,Fermion::MUO,Fermion::TAU};
  const Fermion neutrino[]={Fermion::NUE,Fermion::NUM,Fermion::NUT};
  const Generation gen[]={one,two,three};
  for(int i=0;i<3;++i)
    for(int j=0;j<3;++j)
    {
      const Generation a=gen[i], b=gen[j];
      SMEFTInput mixed=empty();
      mixed.set(Wilson4::Cll, a,a,b,b,.6);
      mixed.set(Wilson4::Cle, b,b,a,a,-.2);
      // The exchange contraction contains charged-current components for
      // unequal generations, not this neutral charged-lepton/neutrino pair.
      if(i!=j)
      {
        mixed.set(Wilson4::Cll, a,b,b,a,9.0);
        mixed.set(Wilson4::Cle, a,a,b,b,7.0);
      }
      mixed.set(Wilson4::Cee, a,a,b,b,11.0); // no right-handed neutrino in the SM field set
      check(mixed,charged[i],neutrino[j],i==j?1.2:.6,0.0,-.2,0.0);

      if(i==j) continue; // same-species scattering requires crossed contractions
      SMEFTInput input=empty();
      input.set(Wilson4::Cll, a,a,b,b,.2);
      input.set(Wilson4::Cll, a,b,b,a,.3);
      input.set(Wilson4::Cle, a,a,b,b,-.1);
      input.set(Wilson4::Cle, b,b,a,a,.4);
      input.set(Wilson4::Cee, a,a,b,b,-.6);
      check(input,charged[i],charged[j],.5,-.1,.4,-.6);
      check(input,neutrino[i],neutrino[j],.5,0.0,0.0,0.0);
      const int unused=3-i-j;
      check(input,charged[i],charged[unused],0.0,0.0,0.0,0.0);
      check(input,neutrino[i],neutrino[unused],0.0,0.0,0.0,0.0);

      // A single independent same-isospin Cll contraction contributes once,
      // including when it is assigned through its reversed-current alias.
      input.clearWilsonCoefficients();
      input.set(Wilson4::Cll, b,b,a,a,.7);
      check(input,charged[i],charged[j],.7,0.0,0.0,0.0);
      check(input,neutrino[i],neutrino[j],.7,0.0,0.0,0.0);
      input.set(Wilson4::Cll, a,a,b,b,.7);
      check(input,neutrino[i],neutrino[j],.7,0.0,0.0,0.0);
      input.set(Wilson4::Cll, a,a,b,b,0.0);
      input.set(Wilson4::Cll, b,a,a,b,-.4);
      check(input,charged[i],charged[j],-.4,0.0,0.0,0.0);
      check(input,neutrino[i],neutrino[j],-.4,0.0,0.0,0.0);
      input.set(Wilson4::Cll, a,b,b,a,0.0);
      check(input,neutrino[i],neutrino[j],0.0,0.0,0.0,0.0);

      const Generation rr[4][4]={{a,a,b,b},{b,b,a,a},{a,b,b,a},{b,a,a,b}};
      for(const auto& label:rr)
      {
        input.set(Wilson4::Cee, label[0],label[1],label[2],label[3],.8);
        check(input,charged[i],charged[j],0.0,0.0,0.0,.8);
        check(input,neutrino[i],neutrino[j],0.0,0.0,0.0,0.0);
      }
      input.set(Wilson4::Cee, b,a,a,b,0.0);
      check(input,charged[i],charged[j],0.0,0.0,0.0,0.0);
    }
}

static void testSemileptonicOperators()
{
  const Fermion charged[]={Fermion::ELE,Fermion::MUO,Fermion::TAU};
  const Fermion neutrino[]={Fermion::NUE,Fermion::NUM,Fermion::NUT};
  const Generation gen[]={one,two,three};
  struct Quark { Fermion type; Generation generation; bool up; };
  const Quark quarks[]={{Fermion::UQU,one,true},{Fermion::CQU,two,true},
      {Fermion::DQU,one,false},{Fermion::SQU,two,false},{Fermion::BQU,three,false}};
  // One Wilson coefficient at a time fixes normalization and prevents
  // cancellation from hiding wrong Clq3 signs or transposed LR/RL currents.
  // These are weak-isospin/chirality expectations, independent of dispatch:
  // Qlq3 changes sign between the two members of either weak doublet.
  struct Term {
    Wilson4 coefficient;
    double ll,lr,rl,rr;
    double neutrinoLL,neutrinoLR;
    bool quarkCurrentFirst;
  };
  for(int i=0;i<3;++i)
    for(const auto& q:quarks)
    {
      const double triplet=q.up?-1.0:1.0;
      const Term terms[]={
        {Wilson4::Clq1,1,0,0,0,1,0,false},
        {Wilson4::Clq3,triplet,0,0,0,-triplet,0,false},
        {q.up?Wilson4::Clu:Wilson4::Cld,0,1,0,0,0,1,false},
        {Wilson4::Cqe,0,0,1,0,0,0,true},
        {q.up?Wilson4::Ceu:Wilson4::Ced,0,0,0,1,0,0,false}
      };
      for(const auto& term:terms)
      {
        SMEFTInput input=empty();
        const Generation first=term.quarkCurrentFirst?q.generation:gen[i];
        const Generation second=term.quarkCurrentFirst?gen[i]:q.generation;
        input.set(term.coefficient,first,first,second,second,1.0);
        check(input,charged[i],q.type,term.ll,term.lr,term.rl,term.rr);
        check(input,neutrino[i],q.type,term.neutrinoLL,term.neutrinoLR,0.0,0.0);
        for(int other=0;other<3;++other)
          if(other!=i)
          {
            check(input,charged[other],q.type,0.0,0.0,0.0,0.0);
            check(input,neutrino[other],q.type,0.0,0.0,0.0,0.0);
          }
        for(const auto& other:quarks)
          if(other.generation!=q.generation)
          {
            check(input,charged[i],other.type,0.0,0.0,0.0,0.0);
            check(input,neutrino[i],other.type,0.0,0.0,0.0,0.0);
          }
      }
      SMEFTInput alias=empty();
      alias.set(Wilson4::Ceq, gen[i],gen[i],q.generation,q.generation,.7);
      alias.set(Wilson4::Cqe, q.generation,q.generation,gen[i],gen[i],.7);
      check(alias,charged[i],q.type,0.0,0.0,.7,0.0);
      check(alias,neutrino[i],q.type,0.0,0.0,0.0,0.0);
      alias.set(Wilson4::Ceq, gen[i],gen[i],q.generation,q.generation,0.0);
      check(alias,charged[i],q.type,0.0,0.0,0.0,0.0);
    }
}

static void testZeroAndValidation()
{
  SMEFTInput input=empty();
  for(Fermion f:{Fermion::DQU,Fermion::UQU,Fermion::SQU,Fermion::CQU,Fermion::BQU,
                 Fermion::MUO,Fermion::TAU,Fermion::NUE,
                 Fermion::NUM,Fermion::NUT}) check(input,f,0,0,0,0);
  check(input,Fermion::MUO,Fermion::CQU,0,0,0,0);
  throws<domain_error>([&]{fourFermionContactAmplitude(Fermion::ELE,
      Fermion::ELE,Current::VEC,Current::VEC,input);},"Bhabha contacts accepted");
  const Fermion leptons[]={Fermion::ELE,Fermion::MUO,Fermion::TAU,
      Fermion::NUE,Fermion::NUM,Fermion::NUT};
  const Fermion quarks[]={Fermion::DQU,Fermion::UQU,Fermion::SQU,
      Fermion::CQU,Fermion::BQU};
  for(Fermion initial:leptons)
  {
    throws<domain_error>([&]{fourFermionContactAmplitude(initial,initial,
        Current::VEC,Current::VEC,input);},"same-species lepton contacts accepted");
    for(Fermion final:leptons)
      if(initial!=final) check(input,initial,final,0,0,0,0);
    for(Fermion final:quarks) check(input,initial,final,0,0,0,0);
  }
  for(Fermion initial:quarks)
    for(Fermion final:quarks)
      throws<domain_error>([&]{fourFermionContactAmplitude(initial,final,
          Current::VEC,Current::VEC,input);},"four-quark contacts accepted");
  for(Current bad:{Current::SCA,Current::PSC,
                   static_cast<Current>(-1),static_cast<Current>(999)})
  {
    throws<invalid_argument>([&]{fourFermionContactAmplitude(Fermion::ELE,
        Fermion::TAU,bad,Current::VEC,input);},"non-vector/axial initial current accepted");
    throws<invalid_argument>([&]{fourFermionContactAmplitude(Fermion::ELE,
        Fermion::TAU,Current::VEC,bad,input);},"non-vector/axial final current accepted");
    throws<invalid_argument>([&]{fourFermionContactAmplitude(Fermion::NUM,
        Fermion::CQU,bad,Current::VEC,input);},"neutrino initial current accepted");
    throws<invalid_argument>([&]{fourFermionContactAmplitude(Fermion::CQU,
        Fermion::NUM,Current::VEC,bad,input);},"neutrino final current accepted");
  }
  for(int invalid : {-1,0,6,10,17,20,999})
  {
    throws<invalid_argument>([&]{fourFermionContactAmplitude(Fermion::ELE,
        static_cast<Fermion>(invalid),Current::VEC,Current::VEC,input);},
        "typed contact API accepted invalid final fermion");
    throws<invalid_argument>([&]{fourFermionContactAmplitude(
        static_cast<Fermion>(invalid),Fermion::TAU,Current::VEC,Current::VEC,input);},
        "typed contact API accepted invalid initial fermion");
  }
}

int main()
{
  try
  {
    testQuarks(); testChargedLeptons(); testNeutrinos();
    testEquivalentContactLabels(); testAllLeptonGenerations();
    testSemileptonicOperators(); testZeroAndValidation();
    cout << "Standalone contacts: flavors, normalization, aliases, validation PASS\n";
    return 0;
  }
  catch(const exception& error)
  {
    cerr << "Contact test failed: " << error.what() << '\n'; return 1;
  }
}
