// Library failures must be catchable, carry context, and leave printing to callers.
#include "griffin/SMEFT.h"
#include "griffin/numerics/oneloop.h"

#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

using namespace std;

using namespace griffin;

class CaptureErrors {
public:
  ostringstream output;
  CaptureErrors() : previous_(cerr.rdbuf(output.rdbuf())) {}
  ~CaptureErrors() { cerr.rdbuf(previous_); }
private:
  streambuf* previous_;
};

template<class Exception, class Call>
static void expectException(Call call, const char* context)
{
  CaptureErrors captured;
  string message;
  try { call(); }
  catch(const Exception& error) { message = error.what(); }
  if(message.find(context) == string::npos)
    throw runtime_error(string("missing exception or error context: ") + context);
  if(!captured.output.str().empty())
    throw runtime_error(string("library printed before throwing: ") + context);
}

static void checkInputs()
{
  inval input;
  input.set(InputPar::al,1.0/137.0);
  for(int bad : {-1,static_cast<int>(input.getsize()),999})
  {
    const InputPar parameter = static_cast<InputPar>(bad);
    expectException<out_of_range>([&]{ input.set(parameter,1.0); },"Input value index");
    expectException<invalid_argument>([&]{ input.get(parameter); },"Invalid or undefined input value");
  }
  if(input.get(InputPar::al) != 1.0/137.0)
    throw runtime_error("invalid index changed an existing input");
  expectException<invalid_argument>([&]{ input.get(InputPar::MZc); },"Invalid or undefined input value");
  // Staged inputs may contain undefined values, but evaluation must reject them.
  for(double bad : {numeric_limits<double>::quiet_NaN(),
                   numeric_limits<double>::infinity(),
                   -numeric_limits<double>::infinity()})
  {
    input.set(InputPar::al,bad);
    expectException<invalid_argument>([&]{ input.get(InputPar::al); },"Invalid or undefined input value");
  }
  input.set(InputPar::al,1.0/137.0);
  if(input.get(InputPar::al) != 1.0/137.0)
    throw runtime_error("input did not recover after catching and repairing an error");
}

static void checkNumerics()
{
  expectException<invalid_argument>([]{ B0B(1,1,0); },"B0B");
  expectException<invalid_argument>([]{ DB0D(1,1,0); },"DB0D");
  expectException<invalid_argument>([]{ B0C(1,0,1); },"B0C");
  expectException<invalid_argument>([]{ B0C(1,1,0); },"B0C");
  expectException<invalid_argument>([]{ B0D(1,1,0); },"B0D");
  expectException<domain_error>([]{ DB0(4,1,1); },"DB0");
  expectException<domain_error>([]{ DM1B0(1,0,1); },"DM1B0");
  expectException<domain_error>([]{ DDM1B0(1,0,1); },"DDM1B0");
  expectException<domain_error>([]{ DDM1B0(1,1,0); },"DDM1B0");
  expectException<domain_error>([]{ C0(0,1,2,0,0,1); },"C0");
  expectException<domain_error>([]{ C0(-1,-1,-4,1,1,1); },"C0");
  expectException<domain_error>([]{ D0(1,2,3,4,5,6,1,1,1,1); },"D0");
  // A genuine zero result remains a valid result, distinct from an error.
  if(B0B(0,0,1) != Cplx(0) || B0D(0,0,1) != Cplx(0))
    throw runtime_error("valid zero-valued integrals changed");
}

static void checkUnsupportedProcesses()
{
  // Unsupported processes are rejected before attempting to read SM inputs.
  const inval input;
  const mat_SMaas mixed(Fermion::ELE,Fermion::ELE,
      Current::VEC,Current::VEC,.03,.03,.23,.23,10000,.5,input);
  expectException<domain_error>([&]{ mixed.resoffZaas(); },"mat_SMaas::resoffZaas");
  const mat_SMNNLO2 identical(Fermion::ELE,Fermion::ELE,
      Current::VEC,Current::VEC,.03,.03,.23,.23,10000,.5,input);
  expectException<domain_error>([&]{ identical.resoffZ2f(); },"mat_SMNNLO2::resoffZ2f");
  expectException<domain_error>([&]{ identical.resoffZfb(); },"mat_SMNNLO2::resoffZfb");
  for(Fermion unsupported : {Fermion::BQU,Fermion::NUE,Fermion::NUM,Fermion::NUT})
  {
    const mat_SMNNLO2 finalState(Fermion::ELE,unsupported,
        Current::VEC,Current::VEC,.03,.03,.23,.23,10000,.5,input);
    const mat_SMNNLO2 initialState(unsupported,Fermion::ELE,
        Current::VEC,Current::VEC,.03,.03,.23,.23,10000,.5,input);
    expectException<domain_error>([&]{ finalState.resoffZfb(); },"mat_SMNNLO2::resoffZfb");
    expectException<domain_error>([&]{ initialState.resoffZfb(); },"mat_SMNNLO2::resoffZfb");
  }
}

int main()
{
  try
  {
    checkInputs();
    checkNumerics();
    checkUnsupportedProcesses();
    cout << "Catchable library errors, silent propagation and input recovery: PASS\n";
    return 0;
  }
  catch(const exception& error)
  {
    cerr << "Error reporting tests: FAIL: " << error.what() << '\n';
    return 1;
  }
}
