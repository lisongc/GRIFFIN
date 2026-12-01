/*
  Independent contact regression against Jackson Wallace's r4fSMEFT routine.
  Frozen source: lisongc/GRIFFIN commit
  a25076d9cdcbe5171cd73e32d4f1656ee82174e8, ffSMEFT0.in lines 90-243:
  https://github.com/lisongc/GRIFFIN/blob/a25076d9cdcbe5171cd73e32d4f1656ee82174e8/ffSMEFT0.in#L90-L243
  See upstream_contact_reference/README.md for scope and input conversion.
*/
#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <stdexcept>
#include "griffin/smeft/xsc_smeft.h"

namespace upstream {
// Minimal adapter with independent raw tensor entries and legacy labels.
enum {Cll, Clq1, Clq3, Clu, Cld, Cqe, Ceu, Ced, Cle, Cee, coefficientCount};
enum {DQU=1,UQU=2,SQU=3,CQU=4,BQU=5,ELE=11,NUE=12,MUO=13,NUM=14,TAU=15,NUT=16};
enum {VEC=0,AXV=1,SCA=2,PSC=3};
using std::cout;
using std::endl;
double sqr(double x) { return x*x; }
int slot(int p,int r,int s,int t) { return 27*(p-1)+9*(r-1)+3*(s-1)+(t-1); }
struct inval {
  double values[coefficientCount][81] = {};
  double get(int c,int p,int r,int s,int t) const { return values[c][slot(p,r,s,t)]; }
};
// Unmodified upstream routine, with CRLF normalized to LF.
#include "upstream_contact_reference/r4fSMEFT.in"
} // namespace upstream

using griffin::Generation;
using griffin::Fermion;
using griffin::Current;
using griffin::SMEFTInput;

SMEFTInput canonical(const upstream::inval& raw)
{
  typedef void (SMEFTInput::*Setter)(Generation,Generation,Generation,Generation,double);
  const Setter setters[]={
    &SMEFTInput::setCll,&SMEFTInput::setClq1,&SMEFTInput::setClq3,
    &SMEFTInput::setClu,&SMEFTInput::setCld,&SMEFTInput::setCqe,
    &SMEFTInput::setCeu,&SMEFTInput::setCed,&SMEFTInput::setCle,&SMEFTInput::setCee};
  SMEFTInput out;
  for(int c=0;c<upstream::coefficientCount;++c)
    for(int p=1;p<=3;++p) for(int r=1;r<=3;++r)
      for(int s=1;s<=3;++s) for(int t=1;t<=3;++t) {
        const int idx=upstream::slot(p,r,s,t);
        // Sum distinct raw aliases once, then set only their representative.
        // Local alias setters overwrite; coincident tuples are not repeated.
        std::set<int> orbit{idx};
        if(c==upstream::Cll || c==upstream::Cee)
          orbit.insert(upstream::slot(s,t,p,r));
        if(c==upstream::Cee) {
          orbit.insert(upstream::slot(p,t,s,r));
          orbit.insert(upstream::slot(s,r,p,t));
        }
        if(idx!=*orbit.begin()) continue;
        double total=0;
        for(int n:orbit) total+=raw.values[c][n];
        (out.*setters[c])(static_cast<Generation>(p),static_cast<Generation>(r),
                         static_cast<Generation>(s),static_cast<Generation>(t),total);
      }
  return out;
}

int main()
{
  try {
    const int species[]={11,13,15,12,14,16,2,4,1,3,5};
    long long checks=0;
    int pairs=0;
    double maxAbsolute=0,maxScaled=0;
    // -2 is a dense tensor, -1 is zero, 0..809 isolate each raw tensor entry.
    for(int scenario=-2;scenario<810;++scenario) {
      upstream::inval raw;
      if(scenario==-2) {
        for(int c=0;c<10;++c) for(int n=0;n<81;++n)
          raw.values[c][n]=0.13*std::sin(0.7*(1+c*81+n))
                           +0.031*std::cos(1.3*(3+c*81+n));
      } else if(scenario>=0) {
        raw.values[scenario/81][scenario%81]=(scenario%2?-1.0:1.0)*0.27;
      }
      SMEFTInput local=canonical(raw);
      for(double lambda:{246.0,1000.0,2000.0}) {
        local.setLambdaGeV(lambda);
        for(int i:species) for(int o:species) {
          // These upstream channels are incomplete or unsupported; local
          // rejection is checked separately by test_contact_amplitudes.
          if(i==o || (i<10 && o<10)) continue;
          if(scenario==-2 && lambda==246.0) ++pairs;
          for(int ci=0;ci<2;++ci) for(int co=0;co<2;++co) {
            // The upstream routine hardcodes Lambda=246 GeV.
            const double expected=upstream::r4fSMEFT(i,o,ci,co,raw)
                                  *246.0*246.0/(lambda*lambda);
            const auto actual=griffin::fourFermionContactAmplitude(
              static_cast<Fermion>(i),static_cast<Fermion>(o),
              static_cast<Current>(ci),static_cast<Current>(co),local);
            const double error=std::abs(actual-expected);
            const double tolerance=1e-20+3e-13*std::abs(expected);
            ++checks;
            if(!std::isfinite(real(actual)) || !std::isfinite(imag(actual))
                || !std::isfinite(expected) || error>tolerance) {
              std::cerr << "scenario=" << scenario << " lambda=" << lambda
                        << " process=" << i << "->" << o << " currents="
                        << ci << co << " actual=" << actual
                        << " expected=" << expected << '\n';
              throw std::runtime_error("upstream contact mismatch or nonfinite amplitude");
            }
            maxAbsolute=std::max(maxAbsolute,error);
            maxScaled=std::max(maxScaled,error/tolerance);
          }
        }
      }
    }
    if(pairs!=90 || checks!=876960)
      throw std::runtime_error("upstream contact regression coverage changed");
    std::cout << "PASS: scenarios=812 (810 individual raw entries + dense + zero)"
              << ", pairs=" << pairs << ", currents=4, scales=3, checks=" << checks
              << ", max_abs_error=" << maxAbsolute
              << ", max_tolerance_fraction=" << maxScaled << '\n';
    return 0;
  } catch(const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
