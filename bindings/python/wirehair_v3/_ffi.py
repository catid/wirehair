"""Low-level ctypes bindings for Wirehair V3 (WIREHAIR_3.0, 24 C99 exports)."""

from __future__ import annotations

import ctypes
import os
from pathlib import Path

WIREHAIR_V3_API_VERSION = 1
WIREHAIR_V3_ENCODING_VERSION = 1
WIREHAIR_V3_DESCRIPTOR_BYTES = 32
WIREHAIR_V3_ARENA_ALIGNMENT = 64
WIREHAIR_V3_MIN_BLOCK_BYTES = 7
WIREHAIR_V3_MAX_BLOCK_BYTES = 64 * 1024 * 1024
WIREHAIR_V3_MIN_BLOCKS = 2
WIREHAIR_V3_MAX_BLOCKS = 262_144
WIREHAIR_V3_MAX_WORKERS = 63
WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2 = 0x574856334B303031
WIREHAIR_V3_PROFILE_STANDARD_2026_12 = WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2
WIREHAIR_V3_PROFILE_DEFAULT = WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2

_IS_ILP32 = ctypes.sizeof(ctypes.c_void_p) == 4


class WirehairV3Exec(ctypes.Structure):
    _fields_ = [
        ("parallel_for", ctypes.c_void_p),
        ("exec_ctx", ctypes.c_void_p),
        ("max_workers", ctypes.c_uint32),
        ("reserved", ctypes.c_uint32),
    ]


class WirehairV3Descriptor(ctypes.Structure):
    _fields_ = [
        ("magic", ctypes.c_uint8 * 4),
        ("encoding_version", ctypes.c_uint32),
        ("profile_id", ctypes.c_uint64),
        ("message_bytes", ctypes.c_uint64),
        ("block_bytes", ctypes.c_uint32),
        ("seed", ctypes.c_uint32),
    ]


class WirehairV3EncoderOptions(ctypes.Structure):
    _fields_ = [
        ("struct_bytes", ctypes.c_uint32),
        ("options_version", ctypes.c_uint32),
        ("source_policy", ctypes.c_int32),
        ("isa_override", ctypes.c_int32),
        ("exec", WirehairV3Exec),
        ("reserved", ctypes.c_uint64),
    ]


if _IS_ILP32:
    class WirehairV3DecoderOptions(ctypes.Structure):
        _fields_ = [
            ("struct_bytes", ctypes.c_uint32),
            ("options_version", ctypes.c_uint32),
            ("max_extra_repairs", ctypes.c_uint32),
            ("isa_override", ctypes.c_int32),
            ("external_output_buf", ctypes.c_void_p),
            ("external_ptr_pad", ctypes.c_uint32),
            ("external_output_bytes", ctypes.c_uint64),
            ("exec", WirehairV3Exec),
            ("reserved", ctypes.c_uint64),
        ]
else:
    class WirehairV3DecoderOptions(ctypes.Structure):
        _fields_ = [
            ("struct_bytes", ctypes.c_uint32),
            ("options_version", ctypes.c_uint32),
            ("max_extra_repairs", ctypes.c_uint32),
            ("isa_override", ctypes.c_int32),
            ("external_output_buf", ctypes.c_void_p),
            ("external_output_bytes", ctypes.c_uint64),
            ("exec", WirehairV3Exec),
            ("reserved", ctypes.c_uint64),
        ]


class WirehairV3PlanOptions(ctypes.Structure):
    _fields_ = [
        ("struct_bytes", ctypes.c_uint32),
        ("options_version", ctypes.c_uint32),
        ("isa_override", ctypes.c_int32),
        ("prefix_repair_cache", ctypes.c_uint32),
        ("exec", WirehairV3Exec),
        ("reserved", ctypes.c_uint64),
    ]


class WirehairV3PlanRequirements(ctypes.Structure):
    _fields_ = [
        ("arena_bytes", ctypes.c_uint64),
        ("profile_id", ctypes.c_uint64),
        ("block_count", ctypes.c_uint32),
        ("seed", ctypes.c_uint32),
        ("arena_alignment", ctypes.c_uint32),
        ("regime", ctypes.c_int32),
    ]


class WirehairV3Requirements(ctypes.Structure):
    _fields_ = [
        ("arena_bytes", ctypes.c_uint64),
        ("message_bytes", ctypes.c_uint64),
        ("block_bytes", ctypes.c_uint32),
        ("final_block_bytes", ctypes.c_uint32),
        ("block_count", ctypes.c_uint32),
        ("arena_alignment", ctypes.c_uint32),
        ("regime", ctypes.c_int32),
        ("reserved", ctypes.c_uint32),
    ]


# Runtime ABI layout assertions matching include/wirehair/wirehair_v3.h.
assert ctypes.sizeof(WirehairV3Descriptor) == 32
assert ctypes.sizeof(WirehairV3Requirements) == 40
assert ctypes.sizeof(WirehairV3Exec) == 2 * ctypes.sizeof(ctypes.c_void_p) + 8
assert ctypes.sizeof(WirehairV3PlanOptions) == 24 + ctypes.sizeof(WirehairV3Exec)
assert ctypes.sizeof(WirehairV3PlanRequirements) == 32
assert ctypes.sizeof(WirehairV3EncoderOptions) == 24 + ctypes.sizeof(WirehairV3Exec)
assert ctypes.sizeof(WirehairV3DecoderOptions) == 40 + ctypes.sizeof(WirehairV3Exec)
assert WirehairV3DecoderOptions.external_output_bytes.offset == 24


def _find_library_path() -> Path:
    env_lib = os.environ.get("WIREHAIR_V3_LIB")
    if env_lib:
        p = Path(env_lib)
        if p.is_file():
            return p
        raise FileNotFoundError(f"WIREHAIR_V3_LIB={p} does not exist")

    pkg_dir = Path(__file__).resolve().parent
    for pattern in (
        "_libwirehair_v3*.so",
        "_libwirehair_v3*.dylib",
        "_libwirehair_v3*.pyd",
    ):
        matches = sorted(pkg_dir.glob(pattern))
        if matches:
            return matches[0]

    raise RuntimeError(
        "Wirehair V3 native library not found in wirehair_v3/. "
        "Run `python3 setup.py build_ext --inplace` (or set WIREHAIR_V3_LIB)."
    )


def load_library() -> ctypes.CDLL:
    lib_path = _find_library_path()
    # ctypes.CDLL releases the Python GIL around every C call.
    lib = ctypes.CDLL(str(lib_path))

    c_vp = ctypes.c_void_p
    c_u32 = ctypes.c_uint32
    c_u64 = ctypes.c_uint64
    c_i32 = ctypes.c_int32
    c_sz = ctypes.c_size_t

    # 1-5: Diagnostics & Descriptor API
    lib.wirehair_v3_result_string.argtypes = [c_i32]
    lib.wirehair_v3_result_string.restype = ctypes.c_char_p

    lib.wirehair_v3_active_isa_name.argtypes = [c_i32]
    lib.wirehair_v3_active_isa_name.restype = ctypes.c_char_p

    lib.wirehair_v3_descriptor_init.argtypes = [
        ctypes.POINTER(WirehairV3Descriptor),
        c_u64,
        c_u64,
        c_u32,
        c_u32,
    ]
    lib.wirehair_v3_descriptor_init.restype = c_i32

    lib.wirehair_v3_descriptor_serialize.argtypes = [
        ctypes.POINTER(WirehairV3Descriptor),
        c_vp,
        c_sz,
    ]
    lib.wirehair_v3_descriptor_serialize.restype = c_i32

    lib.wirehair_v3_descriptor_validate.argtypes = [
        c_vp,
        c_sz,
        ctypes.POINTER(WirehairV3Descriptor),
    ]
    lib.wirehair_v3_descriptor_validate.restype = c_i32

    # Reusable Per-K Encoder Plan API
    lib.wirehair_v3_plan_requirements.argtypes = [
        c_u64,
        c_u32,
        c_u32,
        ctypes.POINTER(WirehairV3PlanOptions),
        ctypes.POINTER(WirehairV3PlanRequirements),
    ]
    lib.wirehair_v3_plan_requirements.restype = c_i32

    lib.wirehair_v3_plan_init.argtypes = [
        c_u64,
        c_u32,
        c_u32,
        ctypes.POINTER(WirehairV3PlanOptions),
        c_vp,
        c_sz,
        ctypes.POINTER(c_vp),
    ]
    lib.wirehair_v3_plan_init.restype = c_i32

    lib.wirehair_v3_encoder_requirements_with_plan.argtypes = [
        c_vp,
        ctypes.POINTER(WirehairV3Descriptor),
        ctypes.POINTER(WirehairV3EncoderOptions),
        ctypes.POINTER(WirehairV3Requirements),
    ]
    lib.wirehair_v3_encoder_requirements_with_plan.restype = c_i32

    lib.wirehair_v3_encoder_init_with_plan.argtypes = [
        c_vp,
        ctypes.POINTER(WirehairV3Descriptor),
        c_vp,
        ctypes.POINTER(WirehairV3EncoderOptions),
        c_vp,
        c_sz,
        ctypes.POINTER(c_vp),
    ]
    lib.wirehair_v3_encoder_init_with_plan.restype = c_i32

    # 6-12: Encoder API
    lib.wirehair_v3_encoder_requirements.argtypes = [
        ctypes.POINTER(WirehairV3Descriptor),
        ctypes.POINTER(WirehairV3EncoderOptions),
        ctypes.POINTER(WirehairV3Requirements),
    ]
    lib.wirehair_v3_encoder_requirements.restype = c_i32

    lib.wirehair_v3_encoder_init.argtypes = [
        ctypes.POINTER(WirehairV3Descriptor),
        c_vp,
        ctypes.POINTER(WirehairV3EncoderOptions),
        c_vp,
        c_sz,
        ctypes.POINTER(c_vp),
    ]
    lib.wirehair_v3_encoder_init.restype = c_i32

    lib.wirehair_v3_encoder_encode_block.argtypes = [c_vp]
    lib.wirehair_v3_encoder_encode_block.restype = c_i32

    lib.wirehair_v3_encoder_detach_input.argtypes = [c_vp]
    lib.wirehair_v3_encoder_detach_input.restype = c_i32

    lib.wirehair_v3_encoder_emit_packet.argtypes = [
        c_vp,
        c_u32,
        c_vp,
        c_u32,
        ctypes.POINTER(c_u32),
    ]
    lib.wirehair_v3_encoder_emit_packet.restype = c_i32

    lib.wirehair_v3_encoder_emit_repair.argtypes = [
        c_vp,
        c_u32,
        c_vp,
        c_u32,
        ctypes.POINTER(c_u32),
    ]
    lib.wirehair_v3_encoder_emit_repair.restype = c_i32

    lib.wirehair_v3_encoder_emit_repair_batch.argtypes = [
        c_vp,
        ctypes.POINTER(c_u32),
        ctypes.POINTER(c_vp),
        c_u32,
        c_u32,
    ]
    lib.wirehair_v3_encoder_emit_repair_batch.restype = c_i32

    # 13-20: Decoder API
    lib.wirehair_v3_decoder_requirements.argtypes = [
        ctypes.POINTER(WirehairV3Descriptor),
        ctypes.POINTER(WirehairV3DecoderOptions),
        ctypes.POINTER(WirehairV3Requirements),
    ]
    lib.wirehair_v3_decoder_requirements.restype = c_i32

    lib.wirehair_v3_decoder_init.argtypes = [
        ctypes.POINTER(WirehairV3Descriptor),
        ctypes.POINTER(WirehairV3DecoderOptions),
        c_vp,
        c_sz,
        ctypes.POINTER(c_vp),
    ]
    lib.wirehair_v3_decoder_init.restype = c_i32

    lib.wirehair_v3_decoder_reserve_slot.argtypes = [
        c_vp,
        ctypes.POINTER(c_u32),
        ctypes.POINTER(c_vp),
        ctypes.POINTER(c_u32),
    ]
    lib.wirehair_v3_decoder_reserve_slot.restype = c_i32

    lib.wirehair_v3_decoder_commit_slot.argtypes = [c_vp, c_u32, c_u32, c_u32]
    lib.wirehair_v3_decoder_commit_slot.restype = c_i32

    lib.wirehair_v3_decoder_try_decode.argtypes = [c_vp]
    lib.wirehair_v3_decoder_try_decode.restype = c_i32

    lib.wirehair_v3_decoder_push_packet.argtypes = [c_vp, c_u32, c_vp, c_u32]
    lib.wirehair_v3_decoder_push_packet.restype = c_i32

    lib.wirehair_v3_decoder_recover.argtypes = [
        c_vp,
        c_vp,
        c_u64,
        ctypes.POINTER(c_u64),
    ]
    lib.wirehair_v3_decoder_recover.restype = c_i32

    lib.wirehair_v3_decoder_recover_block.argtypes = [
        c_vp,
        c_u32,
        c_vp,
        c_u32,
        ctypes.POINTER(c_u32),
    ]
    lib.wirehair_v3_decoder_recover_block.restype = c_i32

    # Native Python bridge helpers (64B aligned alloc, POSIX MT pool, flat batch emitter).
    lib.wh3_py_aligned_alloc.argtypes = [c_sz, c_sz]
    lib.wh3_py_aligned_alloc.restype = c_vp

    lib.wh3_py_aligned_free.argtypes = [c_vp]
    lib.wh3_py_aligned_free.restype = None

    lib.wh3_py_pool_create.argtypes = [c_u32]
    lib.wh3_py_pool_create.restype = c_vp

    lib.wh3_py_pool_exec.argtypes = [c_vp, ctypes.POINTER(WirehairV3Exec)]
    lib.wh3_py_pool_exec.restype = None

    lib.wh3_py_probe_exec.argtypes = [c_u32, ctypes.POINTER(WirehairV3Exec)]
    lib.wh3_py_probe_exec.restype = None

    lib.wh3_py_pool_destroy.argtypes = [c_vp]
    lib.wh3_py_pool_destroy.restype = None

    lib.wh3_py_emit_repair_batch_flat.argtypes = [
        c_vp,
        ctypes.POINTER(c_u32),
        c_vp,
        c_u32,
        c_u32,
    ]
    lib.wh3_py_emit_repair_batch_flat.restype = c_i32

    return lib
