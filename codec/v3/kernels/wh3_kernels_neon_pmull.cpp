// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Isolated ARMv8 PMULL64 (+aes / FEAT_PMULL, runtime-gated via HWCAP_PMULL /
// sysctlbyname / IsProcessorFeaturePresent) Compute Kernels for Wirehair V3.
//
// Baseline `wh3_kernels_neon.cpp` remains strictly ARMv8.0-A AdvSIMD (+nocrypto,
// 0 64-bit PMULL, 0 SVE, 0 SHA3, 0 LSE, 0 Q-register stack spills).

#define WH3_NEON_PMULL_TU 1
#include "wh3_kernels_neon.cpp"
