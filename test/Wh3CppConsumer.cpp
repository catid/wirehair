#include <wirehair/wirehair.hpp>

#include <array>
#include <cstring>
#include <type_traits>

#define CHECK(expr) do { if (!(expr)) return __LINE__; } while (false)

int main() {
    using namespace wirehair;
    static_assert(!std::is_copy_constructible_v<ReservedSlot>);
    static_assert(std::is_nothrow_move_constructible_v<Decoder>);
    unsigned calls = 0;
    WirehairV3Exec exec{[](void* ctx, uint32_t count, WirehairV3TaskFn task, void* arg) {
        ++*static_cast<unsigned*>(ctx);
        for (uint32_t i = 0; i < count; ++i) task(arg, i);
    }, &calls, 2};
    std::array<uint8_t, 16 * 64 - 3> src{};
    for (size_t i = 0; i < src.size(); ++i) src[i] = static_cast<uint8_t>(i * 31);
    const auto expected = src;
    Descriptor desc{};
    CHECK(wirehair_v3_descriptor_init(&desc, 0, src.size(), 64, 3) == WirehairV3_Success);
    Encoder enc;
    {
        Plan plan;
        WirehairV3PlanOptions po{};
        po.exec = exec;
        po.prefix_repair_cache = 512;
        CHECK(plan.init(16, 3, po) == WirehairV3_Success);
        CHECK(calls > 0);
        WirehairV3EncoderOptions eo{};
        eo.exec = exec;
        CHECK(enc.init(desc, src, eo, &plan) == WirehairV3_Success);
    }
    src.fill(0);
    std::array<uint8_t, 144> a{}, b{};
    const uint32_t ids[] = {16, 17};
    CHECK(enc.emit_range(16, 2, a, 72) == WirehairV3_Success);
    CHECK(enc.emit_repairs(ids, b, 72) == WirehairV3_Success && a == b);
    CHECK(enc.emit_range(16, 2, a, 73) == WirehairV3_BufferTooSmall);
    CHECK(enc.emit_range(16, 2, a, SIZE_MAX) == WirehairV3_InvalidSize);
    Decoder dec;
    WirehairV3DecoderOptions opts{};
    opts.exec = exec;
    CHECK(dec.init(desc, opts) == WirehairV3_Success);
    View view;
    CHECK(dec.message_view(view) == WirehairV3_NotReady && view.empty());
    {
        ReservedSlot slot;
        CHECK(dec.reserve_slot(slot) == WirehairV3_Success);
        ReservedSlot moved(std::move(slot));
        CHECK(slot.payload().empty() && moved.payload().size() == 64);
    }
    for (uint32_t i = 0; i < 16; ++i) {
        ReservedSlot slot;
        CHECK(dec.reserve_slot(slot) == WirehairV3_Success);
        uint32_t n = 0;
        CHECK(enc.emit_packet(i, slot.payload(), &n) == WirehairV3_Success);
        CHECK(slot.commit(i, n) == (i == 15 ? WirehairV3_Success : WirehairV3_NeedMore));
        CHECK(slot.abort() == WirehairV3_InvalidInput);
    }
    CHECK(dec.message_view(view) == WirehairV3_Success);
    CHECK(view.size() == expected.size() && !std::memcmp(view.data(), expected.data(), view.size()));
    std::array<uint8_t, 64> rep{};
    uint32_t rep_n = 0;
    CHECK(enc.emit_repair(16, rep, &rep_n) == WirehairV3_Success && rep_n == 64);
    CHECK(std::memcmp(rep.data(), a.data(), 64) == 0);
    std::array<uint8_t, 16 * 64 - 3> recovered{};
    uint64_t rec_n = 0;
    CHECK(dec.recover(recovered, &rec_n) == WirehairV3_Success && rec_n == expected.size() && recovered == expected);
    std::array<uint8_t, 64> blk{};
    uint32_t blk_n = 0;
    CHECK(dec.recover_block(15, blk, &blk_n) == WirehairV3_Success && blk_n == 61);
    CHECK(std::memcmp(blk.data(), expected.data() + 15 * 64, 61) == 0);
    CHECK(dec.push_packet(16, View(a).first(64)) == WirehairV3_Success);
    a[1] ^= 1;
    CHECK(dec.push_packet(16, View(a).first(64)) == WirehairV3_DuplicateConflict);

    // ReservedSlot must retain BOTH Decoder arena AND Plan arena even when
    // Plan and Decoder are destroyed while ReservedSlot remains open, and Decoder::init must
    // reject raw unretained `options.plan` pointers when `plan == nullptr`.
    {
        WirehairV3DecoderOptions raw_bypass{};
        raw_bypass.plan = reinterpret_cast<const WirehairV3EncoderPlan*>(alignof(std::max_align_t) * 64u);
        Decoder bad_dec;
        CHECK(bad_dec.init(desc, raw_bypass, nullptr) == WirehairV3_InvalidInput);

        ReservedSlot outliving_commit;
        ReservedSlot outliving_abort;
        {
            Decoder scoped_dec;
            {
                Plan scoped_plan;
                WirehairV3PlanOptions po{};
                po.prefix_repair_cache = 64;
                CHECK(scoped_plan.init(16, 3, po) == WirehairV3_Success);
                CHECK(scoped_dec.init(desc, opts, &scoped_plan) == WirehairV3_Success);
            }
            for (uint32_t i = 1; i < 16; ++i) {
                std::array<uint8_t, 64> p{};
                uint32_t pn = 0;
                CHECK(enc.emit_packet(i, p, &pn) == WirehairV3_Success);
                CHECK(scoped_dec.push_packet(i, View(p).first(pn)) == WirehairV3_NeedMore);
            }
            CHECK(scoped_dec.reserve_slot(outliving_commit) == WirehairV3_Success);
            CHECK(scoped_dec.reserve_slot(outliving_abort) == WirehairV3_Success);
            uint32_t rn = 0;
            CHECK(enc.emit_repair(16, outliving_commit.payload(), &rn) == WirehairV3_Success && rn == 64);
        }
        ReservedSlot moved_commit(std::move(outliving_commit));
        CHECK(moved_commit.commit(16, 64) == WirehairV3_NeedMore);
        CHECK(outliving_abort.abort() == WirehairV3_Success);
    }
    return 0;
}
