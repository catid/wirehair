#include "wh3_sparse_engine.hpp"

namespace wirehair_v3 {

// R2 Tail-Biting Circular Spatially Coupled Ring Engine (60,001 <= K <= 4,194,304)
// Uses uint32_t global column IDs + unsigned uint16_t window-relative offsets (W_c <= 34,816 < 65,535).
bool wh3_r2_encoder_size(
    uint32_t K,
    uint32_t S,
    WirehairV3SourcePolicy /*pol*/,
    uint32_t max_workers,
    size_t& out_bytes) noexcept
{
    return wh3_sparse_encoder_size_impl<uint32_t, true>(K, S, max_workers, out_bytes);
}

WirehairV3Result wh3_r2_encoder_init(Wh3EncoderBase* enc, Wh3Arena& arena) noexcept {
    return wh3_sparse_encoder_init_impl<uint32_t, true>(enc, arena);
}

WirehairV3Result wh3_r2_encoder_encode(Wh3EncoderBase* enc) noexcept {
    return wh3_sparse_encoder_encode_impl<uint32_t, true>(enc);
}

WirehairV3Result wh3_r2_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out) noexcept {
    return wh3_sparse_encoder_emit_repair_impl<uint32_t, true>(enc, repair_id, out);
}

bool wh3_r2_decoder_size(
    uint32_t K,
    uint32_t S,
    uint32_t max_extra,
    uint32_t max_workers,
    size_t& out_bytes) noexcept
{
    return wh3_sparse_decoder_size_impl<uint32_t, true>(K, S, max_extra, max_workers, out_bytes);
}

WirehairV3Result wh3_r2_decoder_init(Wh3DecoderBase* dec, Wh3Arena& arena) noexcept {
    return wh3_sparse_decoder_init_impl<uint32_t, true>(dec, arena);
}

WirehairV3Result wh3_r2_decoder_solve(Wh3DecoderBase* dec) noexcept {
    return wh3_sparse_decoder_solve_impl<uint32_t, true>(dec);
}

} // namespace wirehair_v3
