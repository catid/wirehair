#include "wh3_sparse_engine.hpp"

namespace wirehair_v3 {

// R1 Unified Flat uint16_t Engine (288 <= K <= 60,000, 0xFFFF reserved sentinel safe!)
bool wh3_r1_encoder_size(
    uint32_t K,
    uint32_t S,
    WirehairV3SourcePolicy /*pol*/,
    uint32_t max_workers,
    size_t& out_bytes) noexcept
{
    return wh3_sparse_encoder_size_impl<uint16_t, false>(K, S, max_workers, out_bytes);
}

WirehairV3Result wh3_r1_encoder_init(Wh3EncoderBase* enc, Wh3Arena& arena) noexcept {
    return wh3_sparse_encoder_init_impl<uint16_t, false>(enc, arena);
}

WirehairV3Result wh3_r1_encoder_encode(Wh3EncoderBase* enc) noexcept {
    return wh3_sparse_encoder_encode_impl<uint16_t, false>(enc);
}

WirehairV3Result wh3_r1_encoder_emit_repair(const Wh3EncoderBase* enc, uint32_t repair_id, uint8_t* out) noexcept {
    return wh3_sparse_encoder_emit_repair_impl<uint16_t, false>(enc, repair_id, out);
}

bool wh3_r1_decoder_size(
    uint32_t K,
    uint32_t S,
    uint32_t max_extra,
    uint32_t max_workers,
    size_t& out_bytes) noexcept
{
    return wh3_sparse_decoder_size_impl<uint16_t, false>(K, S, max_extra, max_workers, out_bytes);
}

WirehairV3Result wh3_r1_decoder_init(Wh3DecoderBase* dec, Wh3Arena& arena) noexcept {
    return wh3_sparse_decoder_init_impl<uint16_t, false>(dec, arena);
}

WirehairV3Result wh3_r1_decoder_solve(Wh3DecoderBase* dec) noexcept {
    return wh3_sparse_decoder_solve_impl<uint16_t, false>(dec);
}

} // namespace wirehair_v3
