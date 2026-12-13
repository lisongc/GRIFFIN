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
#include "sm/EWPOZ2.h"
#include "smeft/SMEFTInput.h"
#include "smeft/SMEFTval.h"
#include "smeft/SMEFTvalG.h"
#include "smeft/EWPO_smeft.h"
#include "smeft/xsc_smeft.h"
#include "sm/SMvalG.h"
#include "core/tools.h"

#endif // GRIFFIN_SMEFT_H
