/*
  ff0_smeft.h: direct SMEFT changes to the axial/vector Zff couplings

  These functions return the explicit dimension-six tree vertex shifts, not
  the SM couplings themselves.  The supplied alpha, MW and MZ are held fixed
  while evaluating the formula.  There is no input-scheme selector and no
  additional W-mass response in these helpers.

  The form-factor templates supply an already-resolved input point. In Gmu mode
  that point contains the finite coefficient-dependent W mass.  Keeping the
  direct formula linear at a fixed point does not linearize the subsequent
  pole construction or the cross section.
*/

#ifndef GRIFFIN_SMEFT_FF0_H
#define GRIFFIN_SMEFT_FF0_H

#include "griffin/core/classes.h"
#include "griffin/smeft/SMEFTInput.h"

namespace griffin {

struct ZVertexShift {
  double vector;
  double axial;
};

// Compute both components together for observables that need their ratio.
ZVertexShift directZShift(Fermion type, const inval& smInput,
                         const SMEFTInput& eftInput);

inline ZVertexShift directZShift(int type, const inval& smInput,
                                const SMEFTInput& eftInput)
{ return directZShift(static_cast<Fermion>(type),smInput,eftInput); }

// Explicit change in the axial Zff coupling at the supplied mass point.
double directZAxialShift(Fermion type, const inval& smInput,
                        const SMEFTInput& eftInput);

// Explicit change in the vector Zff coupling at the supplied mass point.
double directZVectorShift(Fermion type, const inval& smInput,
                         const SMEFTInput& eftInput);

inline double directZAxialShift(int type, const inval& smInput,
                               const SMEFTInput& eftInput)
{ return directZAxialShift(static_cast<Fermion>(type),smInput,eftInput); }

inline double directZVectorShift(int type, const inval& smInput,
                                const SMEFTInput& eftInput)
{ return directZVectorShift(static_cast<Fermion>(type),smInput,eftInput); }

} // namespace griffin

#endif // GRIFFIN_SMEFT_FF0_H
