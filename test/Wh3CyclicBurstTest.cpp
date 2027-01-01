// SPDX-License-Identifier: BSD-3-Clause
#include <wirehair/wirehair_v3.h>
#include "../codec/v3/wh3_internal.hpp"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace {
constexpr uint32_t kSources = 200, kPackets = 512, kBurst = 302;
constexpr uint32_t kBytes = 64;

void check(bool ok, uint32_t start, const char* operation) {
    if (!ok) {
        std::fprintf(stderr, "Cyclic burst start %u, length %u failed at %s\n", start, kBurst, operation);
        std::abort();
    }
}

struct Arena {
    std::vector<uint8_t> bytes;
    explicit Arena(size_t n) : bytes(n + 63) {}
    void* data() {
        const auto addr = reinterpret_cast<uintptr_t>(bytes.data());
        return bytes.data() + ((64u - (addr & 63u)) & 63u);
    }
};
} // namespace

int main() {
    constexpr uint64_t message_size = kSources * kBytes;
    WirehairV3Descriptor desc{};
    check(wirehair_v3_descriptor_init(&desc, 0, message_size, kBytes, 1) == WirehairV3_Success, 0, "descriptor");
    WirehairV3EncoderOptions options{};
    WirehairV3Requirements req{};
    check(wirehair_v3_encoder_requirements(&desc, &options, &req) == WirehairV3_Success, 0, "encoder size");
    Arena encoder_memory(req.arena_bytes);
    std::vector<uint8_t> packets(kPackets * kBytes);
    for (uint32_t i = 0; i < kSources; ++i) {
        for (uint32_t j = 0; j < kBytes; ++j)
            packets[i * kBytes + j] = static_cast<uint8_t>((i + 1) * (j + 17) + (i ^ j));
    }
    WirehairV3Encoder* enc = nullptr;
    check(wirehair_v3_encoder_init(&desc, packets.data(), &options, encoder_memory.data(),
                                   req.arena_bytes, &enc) == WirehairV3_Success, 0, "encoder");
    for (uint32_t i = kSources; i < kPackets; ++i) {
        uint32_t bytes = 0;
        check(wirehair_v3_encoder_emit_repair(enc, i, packets.data() + i * kBytes, kBytes, &bytes)
              == WirehairV3_Success && bytes == kBytes, 0, "repair");
    }

    WirehairV3DecoderOptions limits{};
    limits.max_extra_repairs = kPackets - kBurst - kSources;
    check(wirehair_v3_decoder_requirements(&desc, &limits, &req) == WirehairV3_Success, 0, "decoder size");
    Arena decoder_memory(req.arena_bytes);
    uint32_t peak = 1;
    for (uint32_t start = 0; start < kPackets; ++start) {
        WirehairV3Decoder* dec = nullptr;
        check(wirehair_v3_decoder_init(&desc, &limits, decoder_memory.data(), req.arena_bytes, &dec)
              == WirehairV3_Success, start, "decoder");
        // Commit the whole survivor set before attempting a solve. Every shorter
        // burst at this start retains a superset and hence at least this rank.
        for (uint32_t id = 0; id < kPackets; ++id) {
            if ((id + kPackets - start) % kPackets < kBurst) continue;
            uint32_t slot = 0, capacity = 0;
            void* dst = nullptr;
            check(wirehair_v3_decoder_reserve_slot(dec, &slot, &dst, &capacity) == WirehairV3_Success
                  && capacity >= kBytes, start, "reserve");
            std::memcpy(dst, packets.data() + id * kBytes, kBytes);
            const auto rc = wirehair_v3_decoder_commit_slot(dec, slot, id, kBytes);
            check(rc == WirehairV3_NeedMore || rc == WirehairV3_Success, start, "commit");
        }

        // The compile phase rejects a peel that needs more than default_ucap
        // inactive columns. Raise a running bound only when a new start needs it.
        auto* state = reinterpret_cast<wirehair::v3::Wh3DecoderBase*>(dec);
        const auto cap = state->pm.default_ucap;
        while (!state->decoded_ready) {
            state->pm.default_ucap = peak;
            void* system = nullptr;
            size_t used = 0;
            bool prevalidate = false;
            const auto rc = wirehair::v3::wh3_pc_decoder_compile(state, &system, &used, &prevalidate);
            if (rc == WirehairV3_Success) break;
            check(rc == WirehairV3_NeedMore && peak < cap, start, "rank or inactivation bound");
            ++peak;
        }
        state->pm.default_ucap = cap;
        check(wirehair_v3_decoder_try_decode(dec) == WirehairV3_Success, start, "decode");
        const void* data = nullptr;
        uint64_t bytes = 0;
        check(wirehair_v3_decoder_message_view(dec, &data, &bytes) == WirehairV3_Success &&
              bytes == message_size && std::memcmp(data, packets.data(), bytes) == 0, start, "message");
    }
    check(peak <= 65, 0, "maximum inactive columns");
    std::printf("All %u starts recovered, burst %u, maximum inactive columns %u\n", kPackets, kBurst, peak);
}
