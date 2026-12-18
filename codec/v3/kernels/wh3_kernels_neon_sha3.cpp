// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Internal specialization of NEON_PMULL. Only the dispatcher may enter
// this translation unit, after checking both FEAT_PMULL and FEAT_SHA3.
#define WH3_NEON_PMULL_TU 1
#define WH3_NEON_SHA3_TU 1
#include "wh3_kernels_neon.cpp"
