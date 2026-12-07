/*
  Exhaustive storage/API regression test for griffin::SMEFTInput.

  The test exercises every flavor spelling of the canonical coefficient
  family names documented in SMEFT_IMPLEMENTATION.md:
    2 scalar values
    7 * 3^2 = 63 two-index values
    10 * 3^4 = 810 four-index values
  for 875 getter/setter spellings, not 875 independent coefficients. Cll has
  45 independent current-exchange orbits and Cee has 36 current-exchange/Fierz
  orbits. Exhaustive checks below verify aliases and non-alias isolation,
  replacement semantics, validation, copying and clearing. The additional
  current-reordered Ceq selector aliases are covered by representative checks.
*/

#include <cmath>
#include <array>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <set>
#include <vector>

#include "griffin/smeft/SMEFTInput.h"

using namespace std;

using griffin::Generation;
using griffin::SMEFTInput;
using griffin::SMEFTPar;
using griffin::Wilson2;
using griffin::Wilson4;

// Iterate in the same one-based order used by the public API and JSON formulas.
const Generation generations[3] = {
  Generation::first,
  Generation::second,
  Generation::third
};

static int generationNumber(Generation generation)
{
  return static_cast<int>(generation);
}

static void require(bool condition, const string& message)
{
  if(!condition)
    throw runtime_error(message);
}

static double nextValue(double& magnitude, size_t count)
{
  // Alternating signs and unique magnitudes expose indexing/aliasing mistakes.
  const double value = (count % 2 == 0) ? magnitude : -magnitude;
  magnitude += 0.001;
  return value;
}

static void assignMatrix(SMEFTInput& input, ostream& out, const char* name,
                  Wilson2 coefficient,
                  double& magnitude, size_t& count)
{
  for(int i = 0; i < 3; ++i)
  {
    for(int j = 0; j < 3; ++j)
    {
      const double value = nextValue(magnitude,count);
      input.set(coefficient,generations[i],generations[j],value);
      const double stored = input.get(coefficient,generations[i],generations[j]);
      require(stored == value, string("round-trip failure for ") + name);
      out << name << '[' << generationNumber(generations[i]) << ','
          << generationNumber(generations[j]) << "] = " << stored << '\n';
      ++count;
    }
  }
}

static void assignTensor(SMEFTInput& input, ostream& out, const char* name,
                  Wilson4 coefficient,
                  double& magnitude, size_t& count)
{
  for(int p = 0; p < 3; ++p)
  {
    for(int r = 0; r < 3; ++r)
    {
      for(int s = 0; s < 3; ++s)
      {
        for(int t = 0; t < 3; ++t)
        {
          const double value = nextValue(magnitude,count);
          input.set(coefficient,generations[p],generations[r],generations[s],
                          generations[t],value);
          const double stored = input.get(coefficient,
              generations[p],generations[r],generations[s],generations[t]);
          require(stored == value,
                  string("round-trip failure for ") + name);
          out << name << '[' << generationNumber(generations[p]) << ','
              << generationNumber(generations[r]) << ','
              << generationNumber(generations[s]) << ','
              << generationNumber(generations[t]) << "] = " << stored << '\n';
          ++count;
        }
      }
    }
  }
}

template <typename Exception, typename Function>
static void requireThrows(Function function, const string& message)
{
  bool threw = false;
  try
  {
    function();
  }
  catch(const Exception&)
  {
    threw = true;
  }
  require(threw,message);
}

using Label = array<Generation,4>;

static vector<Label> allLabels()
{
  vector<Label> labels;
  for(Generation p:generations) for(Generation r:generations)
    for(Generation s:generations) for(Generation t:generations)
      labels.push_back(Label{{p,r,s,t}});
  return labels;
}

static set<Label> expectedOrbit(const Label& x, bool fierz)
{
  set<Label> orbit={x,Label{{x[2],x[3],x[0],x[1]}}};
  if(fierz)
  {
    orbit.insert(Label{{x[0],x[3],x[2],x[1]}});
    orbit.insert(Label{{x[2],x[1],x[0],x[3]}});
  }
  return orbit;
}

static void testTensorOrbits(Wilson4 coefficient, bool fierz,
                      size_t expectedCount)
{
  const auto labels=allLabels();
  set<Label> representatives;
  for(const Label& selected:labels)
  {
    const auto orbit=expectedOrbit(selected,fierz);
    representatives.insert(*orbit.begin());
    SMEFTInput input; input.setLambdaGeV(1000.0);
    input.set(coefficient,selected[0],selected[1],selected[2],selected[3],.375);
    for(const Label& query:labels)
      require(input.get(coefficient,query[0],query[1],query[2],query[3])
                  ==(orbit.count(query)? .375:0.0),
              "tensor alias orbit or non-alias isolation is incorrect");
    // Setting an alternate spelling is assignment to one coefficient, not
    // addition of another operator. This includes repeated identical writes.
    for(const Label& alias:orbit)
    {
      input.set(coefficient,alias[0],alias[1],alias[2],alias[3],.375);
      require(input.get(coefficient,selected[0],selected[1],selected[2],selected[3])==.375,
              "repeated alias setter accumulated the coefficient");
      input.set(coefficient,alias[0],alias[1],alias[2],alias[3],-.625);
      for(const Label& query:orbit)
        require(input.get(coefficient,query[0],query[1],query[2],query[3])==-.625,
                "latest alias assignment did not replace every spelling");
      input.set(coefficient,alias[0],alias[1],alias[2],alias[3],0.0);
      for(const Label& query:labels)
        require(input.get(coefficient,query[0],query[1],query[2],query[3])==0.0,
                "setting an alias to zero left a duplicate stored coefficient");
    }
    input.set(coefficient,selected[0],selected[1],selected[2],selected[3],.375);
    SMEFTInput copy=input;
    const Label alternate=*orbit.rbegin();
    copy.set(coefficient,alternate[0],alternate[1],alternate[2],alternate[3],.125);
    require(input.get(coefficient,selected[0],selected[1],selected[2],selected[3])==.375,
            "copy mutation changed original tensor orbit");
    copy.clearWilsonCoefficients();
    for(const Label& query:labels)
      require(copy.get(coefficient,query[0],query[1],query[2],query[3])==0.0,
              "clear failed for aliased tensor entry");
    require(copy.lambdaGeV()==1000.0,"clear changed Lambda");
  }
  require(representatives.size()==expectedCount,"wrong number of independent tensor orbits");

  SMEFTInput valid;
  valid.setLambdaGeV(1000.0);
  const Label seed={{generations[0],generations[0],generations[1],generations[1]}};
  valid.set(coefficient,seed[0],seed[1],seed[2],seed[3],.375);
  for(unsigned position=0;position<4;++position)
    for(int invalid:{-1,0,4})
    {
      Label bad=seed; bad[position]=static_cast<Generation>(invalid);
      requireThrows<out_of_range>([&]{
        valid.set(coefficient,bad[0],bad[1],bad[2],bad[3],.75);
      },"aliased setter accepted an invalid generation");
      requireThrows<out_of_range>([&]{
        valid.get(coefficient,bad[0],bad[1],bad[2],bad[3]);
      },"aliased getter accepted an invalid generation");
    }
  require(valid.get(coefficient,seed[0],seed[1],seed[2],seed[3])==.375,
          "failed setter damaged an existing coefficient");
}

static void testDistinctOperators()
{
  const Generation one=Generation::first,two=Generation::second;
  SMEFTInput input;
  input.set(Wilson4::Cll, one,one,two,two,.25);
  input.set(Wilson4::Cll, one,two,two,one,-.5);
  require(input.get(Wilson4::Cll, two,two,one,one)==.25
          && input.get(Wilson4::Cll, two,one,one,two)==-.5,
          "Cll1122 and Cll1221 were incorrectly merged");
  // Pair exchange is not Hermitian conjugation; do not silently impose it.
  input.set(Wilson4::Cll, one,one,one,two,.75);
  require(input.get(Wilson4::Cll, one,one,two,one)==0.0,"Cll gained an unrequested Hermitian alias");
  input.set(Wilson4::Cee, one,one,one,two,.75);
  require(input.get(Wilson4::Cee, one,one,two,one)==0.0,"Cee gained an unrequested Hermitian alias");
  input.set(Wilson4::Cle, one,one,two,two,.125);
  require(input.get(Wilson4::Cle, two,two,one,one)==0.0,"Cle gained an unrequested pair alias");
}

static void testSelectorDispatch()
{
  struct CountingInput:SMEFTInput {
    size_t recomputations=0;
    void compute() override { ++recomputations; }
  } input;
  const SMEFTPar scalars[]={SMEFTPar::CphiWB,SMEFTPar::CphiD};
  const Wilson2 matrices[]={Wilson2::Cphil1,Wilson2::Cphil3,Wilson2::Cphie,
      Wilson2::Cphiq1,Wilson2::Cphiq3,Wilson2::Cphiu,Wilson2::Cphid};
  const Wilson4 tensors[]={Wilson4::Cll,Wilson4::Clq1,Wilson4::Clq3,
      Wilson4::Clu,Wilson4::Cld,Wilson4::Cqe,Wilson4::Ceu,Wilson4::Ced,
      Wilson4::Cle,Wilson4::Cee};
  const auto one=Generation::first,two=Generation::second,three=Generation::third;
  input.setLambdaGeV(1000.0);
  input.set(griffin::MZ,91.0);
  input.set(static_cast<int>(griffin::MW),80.0);
  size_t updates=input.recomputations;
  for(size_t i=0;i<2;++i)
  {
    input.set(scalars[i],.125*(i+1));
    require(input.recomputations==++updates,"scalar set must recompute once");
  }
  for(size_t i=0;i<7;++i)
  {
    input.set(matrices[i],one,two,.125*(i+3));
    require(input.recomputations==++updates,"matrix set must recompute once");
  }
  for(size_t i=0;i<10;++i)
  {
    input.set(tensors[i],one,two,three,one,.125*(i+10));
    require(input.recomputations==++updates,"tensor set must recompute once");
  }
  input.set(Wilson4::Ceq,three,one,one,two,.125*15);
  require(input.recomputations==++updates,"Ceq alias set must recompute once");
  // Invalid selectors must not dispatch into a different family or SM slot.
  for(int invalid:{-1,2,999})
  {
    const auto selector=static_cast<SMEFTPar>(invalid);
    requireThrows<out_of_range>([&]{ input.set(selector,2.0); },"invalid scalar selector accepted");
    requireThrows<out_of_range>([&]{ input.get(selector); },"invalid scalar selector read accepted");
  }
  for(int invalid:{-1,7,999})
  {
    const auto selector=static_cast<Wilson2>(invalid);
    requireThrows<out_of_range>([&]{ input.set(selector,one,two,2.0); },"invalid matrix selector accepted");
    requireThrows<out_of_range>([&]{ input.get(selector,one,two); },"invalid matrix selector read accepted");
  }
  for(int invalid:{-1,11,999})
  {
    const auto selector=static_cast<Wilson4>(invalid);
    requireThrows<out_of_range>([&]{ input.set(selector,one,two,three,one,2.0); },"invalid tensor selector accepted");
    requireThrows<out_of_range>([&]{ input.get(selector,one,two,three,one); },"invalid tensor selector read accepted");
  }
  require(input.recomputations==updates,"failed selector validation recomputed inputs");
  for(size_t i=0;i<2;++i)
    require(input.get(scalars[i])==.125*(i+1),"scalar selector storage is not isolated");
  for(size_t i=0;i<7;++i)
    require(input.get(matrices[i],one,two)==.125*(i+3),"matrix selector storage is not isolated");
  for(size_t i=0;i<10;++i)
    require(input.get(tensors[i],one,two,three,one)==.125*(i+10),"tensor selector storage is not isolated");
  input.clearWilsonCoefficients();
  require(input.recomputations==++updates,"clear must recompute once");
  for(auto coefficient:scalars)
    require(input.get(coefficient)==0.0,"clear missed a scalar selector");
  for(auto coefficient:matrices)
    for(auto i:generations) for(auto j:generations)
      require(input.get(coefficient,i,j)==0.0,"clear missed a matrix selector");
  for(auto coefficient:tensors)
    for(const auto& label:allLabels())
      require(input.get(coefficient,label[0],label[1],label[2],label[3])==0.0,
              "clear missed a tensor selector");
  require(input.get(griffin::MZ)==91.0
          && input.get(static_cast<int>(griffin::MW))==80.0,
          "Wilson operations changed inherited SM inputs");
  require(input.lambdaGeV()==1000.0,"Wilson operations changed Lambda");
}

static void testIntegerGenerations()
{
  struct CountingInput:SMEFTInput {
    size_t recomputations=0;
    void compute() override { ++recomputations; }
  } input;
  const SMEFTInput& view=input;
  const auto one=Generation::first,two=Generation::second,three=Generation::third;
  size_t updates=0;

  input.set(Wilson2::Cphil3,1,3,.125);
  require(input.recomputations==++updates,"integer matrix set must recompute once");
  require(view.get(Wilson2::Cphil3,one,three)==.125,
          "integer matrix setter disagrees with typed getter");
  input.set(Wilson2::Cphil3,three,two,-.25);
  require(input.recomputations==++updates,"typed matrix set must recompute once");
  require(view.get(Wilson2::Cphil3,3,2)==-.25,
          "integer matrix getter disagrees with typed setter");

  input.set(Wilson4::Clq1,1,2,3,1,.375);
  require(input.recomputations==++updates,"integer tensor set must recompute once");
  require(view.get(Wilson4::Clq1,one,two,three,one)==.375,
          "integer tensor setter disagrees with typed getter");
  input.set(Wilson4::Clq1,three,one,two,three,-.5);
  require(input.recomputations==++updates,"typed tensor set must recompute once");
  require(view.get(Wilson4::Clq1,3,1,2,3)==-.5,
          "integer tensor getter disagrees with typed setter");

  input.set(Wilson4::Cll,1,1,2,2,.625);
  require(input.recomputations==++updates,"integer Cll set must recompute once");
  require(view.get(Wilson4::Cll,two,two,one,one)==.625
          && view.get(Wilson4::Cll,1,2,2,1)==0.0,
          "integer Cll indices changed the current-exchange aliases");
  input.set(Wilson4::Cee,one,two,two,one,.75);
  require(input.recomputations==++updates,"typed Cee set must recompute once");
  require(view.get(Wilson4::Cee,1,1,2,2)==.75,
          "integer Cee getter lost the Fierz alias");
  input.set(Wilson4::Ceq,1,2,3,1,.875);
  require(input.recomputations==++updates,"integer Ceq set must recompute once");
  require(view.get(Wilson4::Cqe,three,one,one,two)==.875,
          "integer Ceq setter did not reorder the currents");
  input.set(Wilson4::Cqe,3,1,1,2,0.0);
  require(input.recomputations==++updates,"integer Cqe set must recompute once");
  require(view.get(Wilson4::Ceq,1,2,3,1)==0.0,
          "integer alias setter did not replace the stored coefficient");

  for(int invalid:{numeric_limits<int>::min(),-1,0,4,numeric_limits<int>::max()})
  {
    for(unsigned position=0;position<2;++position)
    {
      array<int,2> bad={{1,3}}; bad[position]=invalid;
      requireThrows<out_of_range>([&]{
        input.set(Wilson2::Cphil3,bad[0],bad[1],1.0);
      },"integer matrix setter accepted an invalid generation");
      requireThrows<out_of_range>([&]{
        view.get(Wilson2::Cphil3,bad[0],bad[1]);
      },"integer matrix getter accepted an invalid generation");
    }
    for(unsigned position=0;position<4;++position)
    {
      array<int,4> bad={{1,2,3,1}}; bad[position]=invalid;
      requireThrows<out_of_range>([&]{
        input.set(Wilson4::Clq1,bad[0],bad[1],bad[2],bad[3],1.0);
      },"integer tensor setter accepted an invalid generation");
      requireThrows<out_of_range>([&]{
        view.get(Wilson4::Clq1,bad[0],bad[1],bad[2],bad[3]);
      },"integer tensor getter accepted an invalid generation");
    }
  }
  require(input.recomputations==updates,"integer getter or failed setter recomputed inputs");
  require(view.get(Wilson2::Cphil3,1,3)==.125
          && view.get(Wilson2::Cphil3,3,2)==-.25
          && view.get(Wilson4::Clq1,1,2,3,1)==.375
          && view.get(Wilson4::Clq1,3,1,2,3)==-.5,
          "failed integer setter damaged an existing coefficient");
}

int main()
{
  try
  {
    SMEFTInput input;

    require(input.get(SMEFTPar::CphiWB) == 0.0, "CphiWB must default to zero");
    require(input.get(SMEFTPar::CphiD) == 0.0, "CphiD must default to zero");
    require(input.get(Wilson2::Cphil3, Generation::first,Generation::first) == 0.0,
            "matrix coefficients must default to zero");
    require(input.get(Wilson4::Cll, Generation::first,Generation::second,
                      Generation::second,Generation::first) == 0.0,
            "tensor coefficients must default to zero");

    requireThrows<logic_error>([&input]() { input.lambdaGeV(); },
                                    "unset Lambda must throw");
    requireThrows<invalid_argument>([&input]() { input.setLambdaGeV(0.0); },
                                         "zero Lambda must throw");
    requireThrows<invalid_argument>([&input]() { input.setLambdaGeV(-1.0); },
                                         "negative Lambda must throw");
    requireThrows<invalid_argument>([&input]() {
      input.setLambdaGeV(numeric_limits<double>::infinity());
    }, "infinite Lambda must throw");
    requireThrows<out_of_range>([&input]() {
      input.get(Wilson2::Cphil1, static_cast<Generation>(0),Generation::first);
    }, "invalid generation must throw");

    input.setLambdaGeV(1000.0);

    cout << "SMEFT input parameter test\n";
    cout << "==========================\n";
    cout << fixed << setprecision(6);
    cout << "LambdaGeV = " << input.lambdaGeV() << '\n';
    cout << "InverseLambdaSquaredGeV = "
              << input.inverseLambdaSquaredGeV() << '\n';

    double magnitude = 0.001;
    size_t count = 0;

    double value = nextValue(magnitude,count);
    input.set(SMEFTPar::CphiWB, value);
    require(input.get(SMEFTPar::CphiWB) == value, "CphiWB round-trip failure");
    cout << "CphiWB = " << input.get(SMEFTPar::CphiWB) << '\n';
    ++count;

    value = nextValue(magnitude,count);
    input.set(SMEFTPar::CphiD, value);
    require(input.get(SMEFTPar::CphiD) == value, "CphiD round-trip failure");
    cout << "CphiD = " << input.get(SMEFTPar::CphiD) << '\n';
    ++count;

    assignMatrix(input,cout,"Cphil1",Wilson2::Cphil1,
                 magnitude,count);
    assignMatrix(input,cout,"Cphil3",Wilson2::Cphil3,
                 magnitude,count);
    assignMatrix(input,cout,"Cphie",Wilson2::Cphie,
                 magnitude,count);
    assignMatrix(input,cout,"Cphiq1",Wilson2::Cphiq1,
                 magnitude,count);
    assignMatrix(input,cout,"Cphiq3",Wilson2::Cphiq3,
                 magnitude,count);
    assignMatrix(input,cout,"Cphiu",Wilson2::Cphiu,
                 magnitude,count);
    assignMatrix(input,cout,"Cphid",Wilson2::Cphid,
                 magnitude,count);

    assignTensor(input,cout,"Cll",Wilson4::Cll,
                 magnitude,count);
    assignTensor(input,cout,"Clq1",Wilson4::Clq1,
                 magnitude,count);
    assignTensor(input,cout,"Clq3",Wilson4::Clq3,
                 magnitude,count);
    assignTensor(input,cout,"Clu",Wilson4::Clu,
                 magnitude,count);
    assignTensor(input,cout,"Cld",Wilson4::Cld,
                 magnitude,count);
    assignTensor(input,cout,"Cqe",Wilson4::Cqe,
                 magnitude,count);
    assignTensor(input,cout,"Ceu",Wilson4::Ceu,
                 magnitude,count);
    assignTensor(input,cout,"Ced",Wilson4::Ced,
                 magnitude,count);
    assignTensor(input,cout,"Cle",Wilson4::Cle,
                 magnitude,count);
    assignTensor(input,cout,"Cee",Wilson4::Cee,
                 magnitude,count);

    require(count == 875, "unexpected number of public Wilson-coefficient spellings");
    testTensorOrbits(Wilson4::Cll,false,45);
    testTensorOrbits(Wilson4::Cee,true,36);
    testDistinctOperators();
    testSelectorDispatch();
    testIntegerGenerations();

    // The historical Ceq ordering reverses the two currents and must address
    // the same storage as canonical Warsaw/WCxf Cqe.
    const Generation one = Generation::first;
    const Generation two = Generation::second;
    const Generation three = Generation::third;
    input.set(Wilson4::Ceq, one,two,three,one,1.2345);
    require(input.get(Wilson4::Cqe, three,one,one,two) == 1.2345,
            "Ceq selector write did not update canonical Cqe storage");
    input.set(Wilson4::Cqe, two,three,one,one,-2.3456);
    require(input.get(Wilson4::Ceq, one,one,two,three) == -2.3456,
            "Ceq selector read did not read canonical Cqe storage");

    input.set(Wilson4::Cee, one,two,two,one,3.4567);
    require(input.get(Wilson4::Cee, one,one,two,two) == 3.4567,
            "Cee Fierz alias did not update its canonical slot");
    input.set(Wilson4::Cee, one,one,three,three,-4.5678);
    require(input.get(Wilson4::Cee, one,three,three,one) == -4.5678,
            "Cee Fierz alias did not read its canonical slot");

    SMEFTInput copy = input;
    require(copy.lambdaGeV() == input.lambdaGeV(), "copy lost Lambda");
    require(copy.get(SMEFTPar::CphiWB) == input.get(SMEFTPar::CphiWB), "copy lost scalar coefficient");
    require(copy.get(Wilson2::Cphil3, Generation::second,Generation::third)
            == input.get(Wilson2::Cphil3, Generation::second,Generation::third),
            "copy lost matrix coefficient");
    require(copy.get(Wilson4::Cll, Generation::first,Generation::second,
                     Generation::third,Generation::first)
            == input.get(Wilson4::Cll, Generation::first,Generation::second,
                         Generation::third,Generation::first),
            "copy lost tensor coefficient");

    copy.clearWilsonCoefficients();
    require(copy.get(SMEFTPar::CphiWB) == 0.0, "clear failed for scalar coefficient");
    require(copy.get(Wilson2::Cphil3, Generation::second,Generation::third) == 0.0,
            "clear failed for matrix coefficient");
    require(copy.get(Wilson4::Cll, Generation::first,Generation::second,
                     Generation::third,Generation::first) == 0.0,
            "clear failed for tensor coefficient");
    require(input.get(SMEFTPar::CphiWB) != 0.0, "clearing copy modified original input");

    cout << "ScalarSpellings = 2\n";
    cout << "TwoIndexSpellings = 63\n";
    cout << "FourIndexSpellings = 810\n";
    cout << "PublicWilsonCoefficientSpellings = " << count << '\n';
    cout << "IndependentCllOrbits = 45\nIndependentCeeOrbits = 36\n";
    cout << "CeqCompatibilityAlias = PASS\n";
    cout << "ExhaustiveCllCeeAliasOrbits = PASS\n";
    cout << "ValidationChecks = PASS\n";
    cout << "STATUS = PASS\n";
    return 0;
  }
  catch(const exception& error)
  {
    cerr << "STATUS = FAIL\n";
    cerr << error.what() << '\n';
    return 1;
  }
}
