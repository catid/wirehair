// Copyright (c) 2026 Christopher A. Taylor. BSD-3-Clause
#pragma once

#include "wirehair_v3.h"

#include <atomic>
#include <new>
#include <span>
#include <utility>

namespace wirehair {
using Result = WirehairV3Result;
using Descriptor = WirehairV3Descriptor;
using Bytes = std::span<uint8_t>;
using View = std::span<const uint8_t>;

namespace detail {
// One allocation at init. Retain a plan while encoders use it and a decoder
// while reservations use it. No throwing allocator or shared_ptr control block.
template<class T>
class Arena {
    struct alignas(WIREHAIR_V3_ARENA_ALIGNMENT) Header {
        std::atomic<size_t> refs{1};
        T* handle = nullptr;
    };
    Header* header_ = nullptr;

public:
    Arena() noexcept = default;
    Arena(const Arena& other) noexcept : header_(other.header_) {
        if (header_) header_->refs.fetch_add(1, std::memory_order_relaxed);
    }
    Arena(Arena&& other) noexcept : header_(std::exchange(other.header_, nullptr)) {}
    Arena& operator=(Arena other) noexcept {
        std::swap(header_, other.header_);
        return *this;
    }
    ~Arena() {
        if (header_ && header_->refs.fetch_sub(1, std::memory_order_acq_rel) == 1) {
            header_->~Header();
            ::operator delete(header_, std::align_val_t{alignof(Header)});
        }
    }
    T* get() const noexcept { return header_ ? header_->handle : nullptr; }

    template<class Init>
    Result create(uint64_t bytes, Init init) noexcept {
        if (bytes > SIZE_MAX - sizeof(Header)) return WirehairV3_InvalidSize;
        void* p = ::operator new(sizeof(Header) + static_cast<size_t>(bytes),
                                 std::align_val_t{alignof(Header)}, std::nothrow);
        if (!p) return WirehairV3_BufferTooSmall;
        Arena next;
        next.header_ = ::new (p) Header;
        const auto rc = init(next.header_ + 1, static_cast<size_t>(bytes), &next.header_->handle);
        if (rc == WirehairV3_Success) *this = std::move(next);
        return rc;
    }
};

inline uint32_t capacity(size_t n) noexcept {
    return n > UINT32_MAX ? UINT32_MAX : static_cast<uint32_t>(n);
}
} // namespace detail

// Set options.exec once at init. The executor context and any external output
// must outlive all uses of the corresponding handle, including outstanding slots.
class Plan {
    friend class Encoder;
    friend class Decoder;
    detail::Arena<WirehairV3EncoderPlan> arena_;
public:
    [[nodiscard]] Result init(uint32_t blocks, uint32_t seed,
                              WirehairV3PlanOptions options = {}, uint64_t profile = 0) noexcept {
        WirehairV3PlanRequirements req{};
        auto rc = wirehair_v3_plan_requirements(profile, blocks, seed, &options, &req);
        if (rc != WirehairV3_Success) return rc;
        return arena_.create(req.arena_bytes, [&](void* p, size_t n, auto out) {
            return wirehair_v3_plan_init(profile, blocks, seed, &options, p, n, out);
        });
    }
};

class Encoder {
    Plan plan_;
    detail::Arena<WirehairV3Encoder> arena_;
    uint32_t block_ = 0;

    Result check(uint32_t count, Bytes dst, size_t stride) const noexcept {
        if (!arena_.get()) return WirehairV3_InvalidInput;
        if (!stride) stride = block_;
        if (stride < block_ || (count && stride > SIZE_MAX / count)) return WirehairV3_InvalidSize;
        return count * stride <= dst.size() ? WirehairV3_Success : WirehairV3_BufferTooSmall;
    }

public:
    // Consumes `src` synchronously unless `options.strip_resident == 1`, in which case `src`
    // is borrowed by reference (must outlive `Encoder` unmodified) and `emit_*` must be serialized.
    [[nodiscard]] Result init(const Descriptor& desc, View src, WirehairV3EncoderOptions options = {},
                              const Plan* plan = nullptr) noexcept {
        if (src.size() != desc.message_bytes) return WirehairV3_InvalidSize;
        auto* raw = plan ? plan->arena_.get() : nullptr;
        if (plan && !raw) return WirehairV3_InvalidInput;
        WirehairV3Requirements req{};
        auto rc = raw ? wirehair_v3_encoder_requirements_with_plan(raw, &desc, &options, &req)
                      : wirehair_v3_encoder_requirements(&desc, &options, &req);
        if (rc != WirehairV3_Success) return rc;
        rc = arena_.create(req.arena_bytes, [&](void* p, size_t n, auto out) {
            if (raw) return wirehair_v3_encoder_init_with_plan(
                raw, &desc, src.data(), &options, p, n, out);
            return wirehair_v3_encoder_init(&desc, src.data(), &options, p, n, out);
        });
        if (rc == WirehairV3_Success) {
            plan_ = plan ? *plan : Plan{};
            block_ = req.block_bytes;
        }
        return rc;
    }

    [[nodiscard]] Result emit_packet(uint32_t id, Bytes dst, uint32_t* written = nullptr) const noexcept {
        return wirehair_v3_encoder_emit_packet(arena_.get(), id, dst.data(),
                                               detail::capacity(dst.size()), written);
    }
    [[nodiscard]] Result emit_repair(uint32_t id, Bytes dst, uint32_t* written = nullptr) const noexcept {
        return wirehair_v3_encoder_emit_repair(arena_.get(), id, dst.data(),
                                               detail::capacity(dst.size()), written);
    }
    [[nodiscard]] Result emit_range(uint32_t first, uint32_t count, Bytes dst,
                                    size_t stride = 0) const noexcept {
        auto rc = check(count, dst, stride);
        if (rc != WirehairV3_Success) return rc;
        return wirehair_v3_encoder_emit_range(arena_.get(), first, count, dst.data(), stride);
    }
    [[nodiscard]] Result emit_repairs(std::span<const uint32_t> ids, Bytes dst,
                                      size_t stride = 0) const noexcept {
        if (ids.size() > UINT32_MAX) return WirehairV3_InvalidSize;
        const auto count = static_cast<uint32_t>(ids.size());
        auto rc = check(count, dst, stride);
        if (rc != WirehairV3_Success) return rc;
        return wirehair_v3_encoder_emit_repairs(arena_.get(), ids.data(), count, dst.data(), stride);
    }
};

class ReservedSlot {
    friend class Decoder;
    // Declared before `owner_` so `owner_` drops before `plan_` on destruction.
    Plan plan_;
    detail::Arena<WirehairV3Decoder> owner_;
    Bytes payload_;
    uint32_t slot_ = 0;

public:
    ReservedSlot() noexcept = default;
    ReservedSlot(const ReservedSlot&) = delete;
    ReservedSlot& operator=(const ReservedSlot&) = delete;
    ReservedSlot(ReservedSlot&& other) noexcept
        : plan_(std::move(other.plan_)), owner_(std::move(other.owner_)),
          payload_(std::exchange(other.payload_, Bytes{})), slot_(other.slot_) {}
    ReservedSlot& operator=(ReservedSlot&& other) noexcept {
        if (this != &other) {
            (void)abort();
            plan_ = std::move(other.plan_);
            owner_ = std::move(other.owner_);
            payload_ = std::exchange(other.payload_, Bytes{});
            slot_ = other.slot_;
        }
        return *this;
    }
    ~ReservedSlot() { (void)abort(); }

    // Discard all copies of this span before commit or abort.
    Bytes payload() const noexcept { return payload_; }
    [[nodiscard]] Result abort() noexcept {
        if (!owner_.get()) return WirehairV3_InvalidInput;
        payload_ = {};
        auto plan = std::move(plan_);
        auto owner = std::move(owner_);
        return wirehair_v3_decoder_abort_slot(owner.get(), slot_);
    }
    [[nodiscard]] Result commit(uint32_t id, size_t bytes) noexcept {
        if (!owner_.get()) return WirehairV3_InvalidInput;
        if (bytes > payload_.size()) {
            (void)abort();
            return WirehairV3_InvalidSize;
        }
        payload_ = {};
        auto plan = std::move(plan_);
        auto owner = std::move(owner_);
        return wirehair_v3_decoder_commit_slot(owner.get(), slot_, id, static_cast<uint32_t>(bytes));
    }
};

class Decoder {
    Plan plan_;
    detail::Arena<WirehairV3Decoder> arena_;
public:
    Decoder() noexcept = default;
    Decoder(const Decoder&) = delete;
    Decoder& operator=(const Decoder&) = delete;
    Decoder(Decoder&&) noexcept = default;
    Decoder& operator=(Decoder&&) noexcept = default;

    [[nodiscard]] Result init(const Descriptor& desc, WirehairV3DecoderOptions options = {},
                              const Plan* plan = nullptr) noexcept {
        auto* raw = plan ? plan->arena_.get() : nullptr;
        if (plan && !raw) return WirehairV3_InvalidInput;
        if (options.plan != nullptr && options.plan != raw) return WirehairV3_InvalidInput;
        options.plan = raw;
        WirehairV3Requirements req{};
        auto rc = wirehair_v3_decoder_requirements(&desc, &options, &req);
        if (rc != WirehairV3_Success) return rc;
        rc = arena_.create(req.arena_bytes, [&](void* p, size_t n, auto out) {
            return wirehair_v3_decoder_init(&desc, &options, p, n, out);
        });
        if (rc == WirehairV3_Success) plan_ = plan ? *plan : Plan{};
        return rc;
    }
    [[nodiscard]] Result reserve_slot(ReservedSlot& slot) noexcept {
        if (slot.owner_.get()) return WirehairV3_InvalidInput;
        void* p = nullptr;
        uint32_t n = 0;
        auto rc = wirehair_v3_decoder_reserve_slot(arena_.get(), &slot.slot_, &p, &n);
        if (rc == WirehairV3_Success) {
            slot.plan_ = plan_;
            slot.owner_ = arena_;
            slot.payload_ = {static_cast<uint8_t*>(p), n};
        }
        return rc;
    }
    [[nodiscard]] Result push_packet(uint32_t id, View packet) noexcept {
        if (packet.size() > UINT32_MAX) return WirehairV3_InvalidSize;
        return wirehair_v3_decoder_push_packet(arena_.get(), id, packet.data(),
                                               static_cast<uint32_t>(packet.size()));
    }
    [[nodiscard]] Result try_decode() noexcept {
        return wirehair_v3_decoder_try_decode(arena_.get());
    }
    // The view is valid until the decoder is reinitialized or destroyed.
    [[nodiscard]] Result message_view(View& out) const noexcept {
        const void* p = nullptr;
        uint64_t n = 0;
        const auto rc = wirehair_v3_decoder_message_view(arena_.get(), &p, &n);
        out = rc == WirehairV3_Success ? View(static_cast<const uint8_t*>(p), static_cast<size_t>(n))
                                       : View{};
        return rc;
    }
    [[nodiscard]] Result recover(Bytes dst, uint64_t* written = nullptr) const noexcept {
        return wirehair_v3_decoder_recover(arena_.get(), dst.data(),
                                           static_cast<uint64_t>(dst.size()), written);
    }
    [[nodiscard]] Result recover_block(uint32_t id, Bytes dst, uint32_t* written = nullptr) const noexcept {
        return wirehair_v3_decoder_recover_block(arena_.get(), id, dst.data(),
                                                 detail::capacity(dst.size()), written);
    }
};
} // namespace wirehair
