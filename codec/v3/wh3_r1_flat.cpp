#include "wh3_sparse_engine.hpp"

namespace wirehair_v3 {

bool wh3_r1_encoder_layout(
    uint32_t K,
    uint32_t S,
    uint32_t max_workers,
    Wh3Arena* arena,
    Wh3EncoderBase* enc,
    size_t& total_bytes) noexcept
{
    return wh3_sparse_encoder_layout_impl<uint16_t, false>(K, S, max_workers, arena, enc, total_bytes);
}

WirehairV3Result wh3_r1_encoder_encode(Wh3EncoderBase* enc) noexcept {
    return wh3_sparse_encoder_encode_impl<uint16_t, false>(enc);
}

WirehairV3Result wh3_r1_encoder_emit_repair(
    const Wh3EncoderBase* enc,
    uint32_t repair_id,
    uint8_t* out,
    uint32_t out_bytes) noexcept
{
    return wh3_sparse_encoder_emit_repair_impl<uint16_t, false>(enc, repair_id, out, out_bytes);
}

WirehairV3Result wh3_r1_encoder_emit_repair_batch(
    const Wh3EncoderBase* enc,
    const uint32_t* repair_ids,
    void* const* repairs_out,
    uint32_t count) noexcept
{
    return wh3_sparse_encoder_emit_repair_batch_impl<uint16_t, false>(enc, repair_ids, repairs_out, count);
}

bool wh3_r1_decoder_layout(
    uint32_t K,
    uint32_t S,
    uint32_t max_extra,
    uint32_t max_workers,
    Wh3Arena* arena,
    Wh3DecoderBase* dec,
    size_t& total_bytes) noexcept
{
    return wh3_sparse_decoder_layout_impl<uint16_t, false>(K, S, max_extra, max_workers, arena, dec, total_bytes);
}

WirehairV3Result wh3_r1_decoder_solve(Wh3DecoderBase* dec) noexcept {
    return wh3_sparse_decoder_solve_impl<uint16_t, false>(dec);
}

} // namespace wirehair_v3
