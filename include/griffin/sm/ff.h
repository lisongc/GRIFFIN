#ifndef GRIFFIN_SM_FF_H
#define GRIFFIN_SM_FF_H

/* ff.h: header file for ff.cc */

#include "griffin/core/classes.h"

namespace griffin {

// real part of fermionic one-loop Z self-energy for k^2=mz^2
double rsz1f(const inval& input);
// imag. part of fermionic one-loop Z self-energy for k^2=mz^2
double isz1f(const inval& input);
// real part of bosonic one-loop Z self-energy for k^2=mz^2
double rsz1b(const inval& input);
// imag. part of bosonic one-loop Z self-energy for k^2=mz^2
double isz1b(const inval& input);
// deriv. of real part of fermionic one-loop Z self-energy for k^2=mz^2
double rsz1fp(const inval& input);
// deriv. of imag. part of fermionic one-loop Z self-energy for k^2=mz^2
double isz1fp(const inval& input);
// deriv. of real part of bosonic one-loop Z self-energy for k^2=mz^2
double rsz1bp(const inval& input);
// deriv. of imag. part of bosonic one-loop Z self-energy for k^2=mz^2
double isz1bp(const inval& input);
// 2nd deriv. of real part of fermionic one-loop Z self-energy for k^2=mz^2
double rsz1fpp(const inval& input);
// 2nd deriv. of imag. part of fermionic one-loop Z self-energy for k^2=mz^2
double isz1fpp(const inval& input);
// 2nd deriv. of real part of bosonic one-loop Z self-energy for k^2=mz^2
double rsz1bpp(const inval& input);
// 2nd deriv. of imag. part of bosonic one-loop Z self-energy for k^2=mz^2
double isz1bpp(const inval& input);

// real part of fermionic one-loop photon self-energy for k^2=mz^2
double rsg1f(const inval& input);
// imag. part of fermionic one-loop photon self-energy for k^2=mz^2
double isg1f(const inval& input);
// real part of bosonic one-loop photon self-energy for k^2=mz^2
double rsg1b(const inval& input);
// imag. part of bosonic one-loop photon self-energy for k^2=mz^2
double isg1b(const inval& input);

/* notation for the following functions:
   type = fermion type
   form = form factor type (Current::vector/Current::axial)
*/

// real part of fermionic one-loop Z vertex factor for k^2=mz^2
double rz1f(Fermion type, Current form, const inval& input);
// imag. part of fermionic one-loop Z vertex factor for k^2=mz^2
double iz1f(Fermion type, Current form, const inval& input);
// real part of bosonic one-loop Z vertex factor for k^2=mz^2
double rz1b(Fermion type, Current form, const inval& input);
// imag. part of bosonic one-loop Z vertex factor for k^2=mz^2
double iz1b(Fermion type, Current form, const inval& input);
// deriv. of real part of fermionic one-loop Z vertex factor for k^2=mz^2
double rz1fp(Fermion type, Current form, const inval& input);
// deriv. of imag. part of fermionic one-loop Z vertex factor for k^2=mz^2
double iz1fp(Fermion type, Current form, const inval& input);
// deriv. of real part of bosonic one-loop Z vertex factor for k^2=mz^2
double rz1bp(Fermion type, Current form, const inval& input);
// deriv. of imag. part of bosonic one-loop Z vertex factor for k^2=mz^2
double iz1bp(Fermion type, Current form, const inval& input);

// real part of fermionic one-loop photon vertex factor for k^2=mz^2
double rg1f(Fermion type, Current form, const inval& input);
// imag. part of fermionic one-loop photon vertex factor for k^2=mz^2
double ig1f(Fermion type, Current form, const inval& input);
// real part of bosonic one-loop photon vertex factor for k^2=mz^2
double rg1b(Fermion type, Current form, const inval& input);
// imag. part of bosonic one-loop photon vertex factor for k^2=mz^2
double ig1b(Fermion type, Current form, const inval& input);

// one-loop box diagrams for s=mz^2
// it/ot: ini-state/fin-state fermion type
// if1/of1: ini-state/fin-state form factor type (Current::vector/Current::axial)
// s, cost: kinematic variables
// inval: model input parameters
// AA, AZ: flags to turn on/off the gam-gam and gam-Z boxes (use with caution!)
// gzflag=1: use log(1-s/s0) for singular log term in gam-Z boxes
// 0<gzflag<<<1: use log(1-s/mz^2) for singular log term in gam-Z boxes
Cplx B1(Fermion it, Fermion ot, Current if1, Current of1, double s, double cost, const inval&
input, int AA, int AZ, double gzflag = 1);
// contribution from gamma-Z box contributing to R
double bRaz1(Fermion it, Fermion ot, double cost, const inval& input);


// real part of fermionic one-loop Z self-energy for k^2=s
double rsz1fs(double s, const inval& input);
// imag. part of fermionic one-loop Z self-energy for k^2=s
double isz1fs(double s, const inval& input);
// real part of bosonic one-loop Z self-energy for k^2=s
double rsz1bs(double s, const inval& input);
// imag. part of bosonic one-loop Z self-energy for k^2=s
double isz1bs(double s, const inval& input);
// deriv. of real part of fermionic one-loop Z self-energy for k^2=s

// real part of fermionic one-loop photon self-energy for k^2=s
double rsg1fs(double s, const inval& input);
// imag. part of fermionic one-loop photon self-energy for k^2=s
double isg1fs(double s, const inval& input);
// real part of bosonic one-loop photon self-energy for k^2=s
double rsg1bs(double s, const inval& input);
// imag. part of bosonic one-loop photon self-energy for k^2=s
double isg1bs(double s, const inval& input);

/* notation for the following functions:
   type = fermion type
   form = form factor type (Current::vector/Current::axial)
*/

// real part of fermionic one-loop Z vertex factor for k^2=s
double rz1fs(Fermion type, Current form, double s, const inval& input);
// imag. part of fermionic one-loop Z vertex factor for k^2=s
double iz1fs(Fermion type, Current form, double s, const inval& input);
// real part of bosonic one-loop Z vertex factor for k^2=s
double rz1bs(Fermion type, Current form, double s, const inval& input);
// imag. part of bosonic one-loop Z vertex factor for k^2=s
double iz1bs(Fermion type, Current form, double s, const inval& input);

// real part of fermionic one-loop photon vertex factor for k^2=s
double rg1fs(Fermion type, Current form, double s, const inval& input);
// imag. part of fermionic one-loop photon vertex factor for k^2=s
double ig1fs(Fermion type, Current form, double s, const inval& input);
// real part of bosonic one-loop photon vertex factor for k^2=s
double rg1bs(Fermion type, Current form, double s, const inval& input);
// imag. part of bosonic one-loop photon vertex factor for k^2=s
double ig1bs(Fermion type, Current form, double s, const inval& input);

// one-loop box diagrams for arbitrary s
// it/ot: ini-state/fin-state fermion type
// if1/of1: ini-state/fin-state form factor type (Current::vector/Current::axial)
// s, t: kinematic variables
// inval: model input parameters
// AA, AZ: flags to turn on/off the gam-gam and gam-Z boxes (use with caution!)
// LS=(0)1: (don't) use subtraction for singular log(1-s/mz^2) in gam-Z boxes
// ZZ, WW: flags to turn on/off the ZZ and WW boxes (use with caution!)
Cplx B1s(Fermion it, Fermion ot, Current if1, Current of1, double s, double t, const inval&
input, int AA, int AZ, int LS, int ZZ=1, int WW=1);
// account for log(1-s/s0) terms in one-loop boxes, equivalent to 
//  B1(it,ot,iff,off,s,cost,*ival,1,1) - B1(it,ot,iff,off,s,cost,*ival,1,1,1e-12)
// it/ot: ini-state/fin-state fermion type
// if1/of1: ini-state/fin-state form factor type (Current::vector/Current::axial)
// s, cost: kinematic variables
Cplx B1s0(Fermion it, Fermion ot, Current if1, Current of1, double s, double cost, const inval&
input);

// Integer labels used by older main programs forward to the enum interface.
inline double rz1f(int type, int form, const inval& input)
{ return rz1f(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline double iz1f(int type, int form, const inval& input)
{ return iz1f(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline double rz1b(int type, int form, const inval& input)
{ return rz1b(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline double iz1b(int type, int form, const inval& input)
{ return iz1b(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline double rz1fp(int type, int form, const inval& input)
{ return rz1fp(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline double iz1fp(int type, int form, const inval& input)
{ return iz1fp(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline double rz1bp(int type, int form, const inval& input)
{ return rz1bp(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline double iz1bp(int type, int form, const inval& input)
{ return iz1bp(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline double rg1f(int type, int form, const inval& input)
{ return rg1f(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline double ig1f(int type, int form, const inval& input)
{ return ig1f(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline double rg1b(int type, int form, const inval& input)
{ return rg1b(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline double ig1b(int type, int form, const inval& input)
{ return ig1b(static_cast<Fermion>(type),static_cast<Current>(form),input); }
inline Cplx B1(int it, int ot, int if1, int of1,
                double s, double cost, const inval& input, int AA, int AZ, double gzflag = 1)
{ return B1(static_cast<Fermion>(it),static_cast<Fermion>(ot),
      static_cast<Current>(if1),static_cast<Current>(of1),
      s,cost,input,AA,AZ,gzflag); }
inline double bRaz1(int it, int ot, double cost, const inval& input)
{ return bRaz1(static_cast<Fermion>(it),static_cast<Fermion>(ot),cost,input); }
inline double rz1fs(int type, int form, double s, const inval& input)
{ return rz1fs(static_cast<Fermion>(type),static_cast<Current>(form),s,input); }
inline double iz1fs(int type, int form, double s, const inval& input)
{ return iz1fs(static_cast<Fermion>(type),static_cast<Current>(form),s,input); }
inline double rz1bs(int type, int form, double s, const inval& input)
{ return rz1bs(static_cast<Fermion>(type),static_cast<Current>(form),s,input); }
inline double iz1bs(int type, int form, double s, const inval& input)
{ return iz1bs(static_cast<Fermion>(type),static_cast<Current>(form),s,input); }
inline double rg1fs(int type, int form, double s, const inval& input)
{ return rg1fs(static_cast<Fermion>(type),static_cast<Current>(form),s,input); }
inline double ig1fs(int type, int form, double s, const inval& input)
{ return ig1fs(static_cast<Fermion>(type),static_cast<Current>(form),s,input); }
inline double rg1bs(int type, int form, double s, const inval& input)
{ return rg1bs(static_cast<Fermion>(type),static_cast<Current>(form),s,input); }
inline double ig1bs(int type, int form, double s, const inval& input)
{ return ig1bs(static_cast<Fermion>(type),static_cast<Current>(form),s,input); }
inline Cplx B1s(int it, int ot, int if1, int of1,
                double s, double t, const inval& input, int AA, int AZ, int LS, int ZZ=1, int WW=1)
{ return B1s(static_cast<Fermion>(it),static_cast<Fermion>(ot),
      static_cast<Current>(if1),static_cast<Current>(of1),
      s,t,input,AA,AZ,LS,ZZ,WW); }
inline Cplx B1s0(int it, int ot, int if1, int of1, double s, double cost, const inval& input)
{ return B1s0(static_cast<Fermion>(it),static_cast<Fermion>(ot),
      static_cast<Current>(if1),static_cast<Current>(of1),
      s,cost,input); }

} // namespace

#endif // GRIFFIN_SM_FF_H
