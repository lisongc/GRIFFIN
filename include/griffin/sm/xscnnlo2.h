#ifndef GRIFFIN_SM_XSCNNLO2_H
#define GRIFFIN_SM_XSCNNLO2_H

/* xscnnlo2.h: header file for xscnnlo2.cc */

#include "griffin/sm/xscaas.h"

namespace griffin {

// Selected fermionic two-loop off-peak additions to mat_SMaas, updated to
// upstream 56fc36f: vertex/self-energy, complex-pole box and photon terms.
// Select this class explicitly when the added off-peak terms are needed.
// It requires positive charged-fermion masses and excludes bottom, neutrino
// and identical-flavor channels. The upstream compboxfb(sval) use of member s
// is retained. See docs/KNOWN_ISSUES.md for remaining limitations.
class mat_SMNNLO2 : public mat_SMaas {
private:
  Cplx compoffZ2f(double sval) const;  // for computation of O(af^2) off-resonance contribution
  Cplx compoffZfb(double sval) const;  // for computation of O(af*fb) off-resonance contribution
  Cplx compboxfb(double sval) const;   // for computation of O(af*fb) box contribution
public:
  using mat_SMaas::mat_SMaas;
  Cplx resoffZ2f(void) const;  // O(af^2) off-resonance contribution
  Cplx resoffZfb(void) const;  // O(af*ab) off-resonance contribution
  Cplx resoffZ(void) const     // total
  {
    return(mat_SMaas::resoffZ()+resoffZ2f()+resoffZfb());
  }
  Cplx resvpol(void) const;	// added by result(), separately from resoffZ()
  Cplx result(void) const;
};

} // namespace

#endif // GRIFFIN_SM_XSCNNLO2_H
