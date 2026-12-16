// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.

#ifndef WIREHAIR_V3_INTERNAL_HPP
#define WIREHAIR_V3_INTERNAL_HPP

#include "wh3_kernels.hpp"
#include "wirehair/wirehair_v3.h"

namespace wirehair {
namespace v3 {

struct Wh3PcParams {
    uint32_t       k;
    uint32_t       s;
    uint32_t       h;
    uint32_t       n;
    uint32_t       p;
    uint32_t       a;
    uint32_t       tag_m;
    uint32_t       tag_dim;
    uint32_t       c0;
    uint32_t       c1;
    uint32_t       default_ucap;
    Wh3SupportRule rule;
};

bool wh3_get_pc_params(uint32_t k, Wh3PcParams* out) noexcept;

}  // namespace v3
}  // namespace wirehair

#endif  // WIREHAIR_V3_INTERNAL_HPP
