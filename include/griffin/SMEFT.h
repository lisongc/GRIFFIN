/*
  File: SMEFT.h
  Purpose: Collect SMEFT input classes, precision templates and SM inputs.
  Authors: Jackson Wallace and Lisong Chen
  Last updated: 2026-11-16
*/

#ifndef GRIFFIN_SMEFT_H
#define GRIFFIN_SMEFT_H

// The input -> form factor -> matrix element workflow mirrors the SM interface.
// InputPar names distinguish pole and running-width quantities in every header.
#include "griffin/sm/EWPOZ2.h"
#include "griffin/smeft/SMEFTInput.h"
#include "griffin/smeft/SMEFTval.h"
#include "griffin/smeft/SMEFTvalG.h"
#include "griffin/smeft/EWPO_smeft.h"
#include "griffin/smeft/xsc_smeft.h"
#include "griffin/sm/SMvalG.h"
#include "griffin/core/tools.h"

#endif // GRIFFIN_SMEFT_H
