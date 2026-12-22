// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Isolated ARMv8 PMULL64 (+aes / FEAT_PMULL, runtime-gated via HWCAP_PMULL /
// sysctlbyname / IsProcessorFeaturePresent) Compute Kernels for Wirehair V3.
//
// Baseline `wh3_kernels_neon.cpp` remains strictly ARMv8.0-A AdvSIMD (+nocrypto,
// 0 64-bit PMULL, 0 SVE, 0 SHA3, 0 LSE, 0 Q-register stack spills).

#include "wh3_kernels.hpp"
#include "wirehair/wirehair_v3.h"

#if defined(__aarch64__) || defined(_M_ARM64)
#if defined(_MSC_VER) && !defined(__clang__)
#include <arm64_neon.h>
#else
#include <arm_neon.h>
#endif
#include <cstring>

#if defined(__clang__) && !defined(__ARM_FEATURE_AES) && !defined(__ARM_FEATURE_CRYPTO)
#define WH3_NEON_PMULL_CLANG_ATTR_PUSHED 1
#pragma clang attribute push(__attribute__((target("aes"))), apply_to=function)
#endif
#endif

#define WH3_NEON_PMULL_TU 1
#include "wh3_kernels_neon.cpp"

#if defined(WH3_NEON_PMULL_CLANG_ATTR_PUSHED)
#pragma clang attribute pop
#undef WH3_NEON_PMULL_CLANG_ATTR_PUSHED
#endif
