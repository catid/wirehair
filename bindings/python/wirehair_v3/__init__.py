"""Python bindings for Wirehair V3 (WIREHAIR_3.0) rateless erasure coding.

Supports K = 2..262,144 source blocks, 32-byte canonical "WHV3" descriptors,
zero-copy receive slots, optional external output buffers, and GIL-free
multi-threaded strip-parallel execution (1..63 workers).
"""

from __future__ import annotations

import ctypes
from dataclasses import dataclass
from enum import IntEnum
from typing import Iterable, Optional

from ._ffi import (
    WIREHAIR_V3_API_VERSION as API_VERSION,
    WIREHAIR_V3_ARENA_ALIGNMENT as ARENA_ALIGNMENT,
    WIREHAIR_V3_DESCRIPTOR_BYTES as DESCRIPTOR_BYTES,
    WIREHAIR_V3_ENCODING_VERSION as ENCODING_VERSION,
    WIREHAIR_V3_MAX_BLOCK_BYTES as MAX_BLOCK_BYTES,
    WIREHAIR_V3_MAX_BLOCKS as MAX_BLOCKS,
    WIREHAIR_V3_MAX_WORKERS as MAX_WORKERS,
    WIREHAIR_V3_MIN_BLOCK_BYTES as MIN_BLOCK_BYTES,
    WIREHAIR_V3_MIN_BLOCKS as MIN_BLOCKS,
    WIREHAIR_V3_PROFILE_DEFAULT as PROFILE_DEFAULT,
    WIREHAIR_V3_PROFILE_STANDARD_2026_12 as PROFILE_STANDARD_2026_12,
    WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2 as PROFILE_STANDARD_2026_12_R2,
    WirehairV3DecoderOptions,
    WirehairV3Descriptor,
    WirehairV3EncoderOptions,
    WirehairV3Exec,
    WirehairV3PlanOptions,
    WirehairV3PlanRequirements,
    WirehairV3Requirements,
    load_library,
)

__all__ = [
    "API_VERSION",
    "ARENA_ALIGNMENT",
    "DESCRIPTOR_BYTES",
    "ENCODING_VERSION",
    "MAX_BLOCK_BYTES",
    "MAX_BLOCKS",
    "MAX_WORKERS",
    "MIN_BLOCK_BYTES",
    "MIN_BLOCKS",
    "PROFILE_DEFAULT",
    "PROFILE_STANDARD_2026_12",
    "PROFILE_STANDARD_2026_12_R2",
    "Result",
    "Regime",
    "SourcePolicy",
    "IsaOverride",
    "WirehairError",
    "result_string",
    "active_isa_name",
    "Descriptor",
    "PlanRequirements",
    "Requirements",
    "EncoderPlan",
    "Encoder",
    "Decoder",
    "ReservedSlot",
]

_LIB = load_library()


class Result(IntEnum):
    SUCCESS = 0
    NEED_MORE = 1
    INVALID_INPUT = 2
    INVALID_SIZE = 3
    UNSUPPORTED_VERSION = 4
    UNSUPPORTED_PROFILE = 5
    RESERVED_NONZERO = 6
    BUFFER_TOO_SMALL = 7
    UNALIGNED_ARENA = 8
    POOL_FULL = 9
    DUPLICATE_CONFLICT = 10
    BAD_SEED = 11
    NOT_READY = 12


class Regime(IntEnum):
    PC16 = 0
    PC32 = 1


class SourcePolicy(IntEnum):
    BORROWED_IMMUTABLE = 0
    OWNED_COPY = 1
    PREPARED_FAST = 2


class IsaOverride(IntEnum):
    AUTO = 0
    SCALAR = 1
    SSSE3 = 2
    AVX2 = 3
    AVX2_GFNI = 4
    AVX512 = 5
    AVX512_GFNI = 6
    NEON = 7
    NEON_PMULL = 8


def result_string(code: int) -> str:
    raw = _LIB.wirehair_v3_result_string(int(code))
    return raw.decode("ascii") if raw else "WirehairV3_Unknown"


def active_isa_name(isa_override: IsaOverride = IsaOverride.AUTO) -> Optional[str]:
    raw = _LIB.wirehair_v3_active_isa_name(int(isa_override))
    return raw.decode("ascii") if raw else None


class WirehairError(RuntimeError):
    """Exception raised for non-success WirehairV3Result status codes."""

    def __init__(self, code: int) -> None:
        self.code = int(code)
        try:
            self.result: Optional[Result] = Result(self.code)
        except ValueError:
            self.result = None
        self.name = result_string(self.code)
        super().__init__(f"{self.name} ({self.code})")


def _check(rc: int) -> None:
    if rc != Result.SUCCESS:
        raise WirehairError(rc)


def _check_u32(value: int) -> int:
    ival = int(value)
    if ival < 0 or ival > 0xFFFFFFFF:
        raise WirehairError(Result.INVALID_INPUT)
    return ival


def _check_u64(value: int) -> int:
    ival = int(value)
    if ival < 0 or ival > 0xFFFFFFFFFFFFFFFF:
        raise WirehairError(Result.INVALID_INPUT)
    return ival


def _as_readable_buffer(data: bytes | bytearray | memoryview) -> tuple[ctypes.c_void_p, int, object]:
    if isinstance(data, bytes):
        n = len(data)
        if n == 0:
            return ctypes.c_void_p(0), 0, data
        return ctypes.cast(ctypes.c_char_p(data), ctypes.c_void_p), n, data
    if isinstance(data, bytearray):
        n = len(data)
        if n == 0:
            return ctypes.c_void_p(0), 0, data
        arr = (ctypes.c_uint8 * n).from_buffer(data)
        return ctypes.c_void_p(ctypes.addressof(arr)), n, arr
    mv = memoryview(data)
    try:
        if not mv.c_contiguous:
            b = mv.tobytes()
            buf = (ctypes.c_uint8 * len(b)).from_buffer_copy(b)
            return ctypes.c_void_p(ctypes.addressof(buf)), len(b), buf
        n = mv.nbytes
        if n == 0:
            return ctypes.c_void_p(0), 0, b""
        if not mv.readonly:
            byte_mv = mv if (mv.ndim == 1 and mv.format == "B") else mv.cast("B")
            arr = (ctypes.c_uint8 * n).from_buffer(byte_mv)
            return ctypes.c_void_p(ctypes.addressof(arr)), n, (arr, byte_mv)
        b = mv.tobytes()
        return ctypes.cast(ctypes.c_char_p(b), ctypes.c_void_p), n, b
    finally:
        mv.release()


def _as_writable_buffer(buf: bytearray | memoryview) -> tuple[ctypes.c_void_p, int, object]:
    if isinstance(buf, bytearray):
        n = len(buf)
        if n == 0:
            return ctypes.c_void_p(0), 0, buf
        arr = (ctypes.c_uint8 * n).from_buffer(buf)
        return ctypes.c_void_p(ctypes.addressof(arr)), n, arr
    mv = memoryview(buf)
    try:
        if mv.readonly or not mv.c_contiguous:
            raise TypeError("output buffer must be a writable C-contiguous buffer (e.g. bytearray)")
        n = mv.nbytes
        if n == 0:
            return ctypes.c_void_p(0), 0, buf
        byte_mv = mv if (mv.ndim == 1 and mv.format == "B") else mv.cast("B")
        arr = (ctypes.c_uint8 * n).from_buffer(byte_mv)
        return ctypes.c_void_p(ctypes.addressof(arr)), n, (arr, byte_mv)
    finally:
        mv.release()


@dataclass(frozen=True)
class Requirements:
    arena_bytes: int
    message_bytes: int
    block_bytes: int
    final_block_bytes: int
    block_count: int
    arena_alignment: int
    regime: Regime

    @classmethod
    def _from_raw(cls, raw: WirehairV3Requirements) -> "Requirements":
        return cls(
            arena_bytes=int(raw.arena_bytes),
            message_bytes=int(raw.message_bytes),
            block_bytes=int(raw.block_bytes),
            final_block_bytes=int(raw.final_block_bytes),
            block_count=int(raw.block_count),
            arena_alignment=int(raw.arena_alignment),
            regime=Regime(int(raw.regime)),
        )


class Descriptor:
    """Canonical 32-byte 'WHV3' session descriptor."""

    __slots__ = ("_raw",)

    def __init__(
        self,
        message_bytes: int,
        block_bytes: int,
        seed: int = 1,
        *,
        profile_id: int = PROFILE_DEFAULT,
    ) -> None:
        p_id = _check_u64(profile_id)
        m_bytes = _check_u64(message_bytes)
        b_bytes = _check_u32(block_bytes)
        s_val = _check_u32(seed)
        raw = WirehairV3Descriptor()
        rc = _LIB.wirehair_v3_descriptor_init(
            ctypes.byref(raw),
            p_id,
            m_bytes,
            b_bytes,
            s_val,
        )
        _check(rc)
        self._raw = raw

    @classmethod
    def _from_raw(cls, raw: WirehairV3Descriptor) -> "Descriptor":
        obj = cls.__new__(cls)
        obj._raw = raw
        return obj

    def serialize(self) -> bytes:
        out = (ctypes.c_uint8 * DESCRIPTOR_BYTES)()
        rc = _LIB.wirehair_v3_descriptor_serialize(
            ctypes.byref(self._raw),
            ctypes.c_void_p(ctypes.addressof(out)),
            DESCRIPTOR_BYTES,
        )
        _check(rc)
        return bytes(out)

    @classmethod
    def validate(cls, data: bytes | bytearray | memoryview) -> "Descriptor":
        ptr, n, _keep = _as_readable_buffer(data)
        raw = WirehairV3Descriptor()
        rc = _LIB.wirehair_v3_descriptor_validate(ptr, n, ctypes.byref(raw))
        _check(rc)
        return cls._from_raw(raw)

    @property
    def encoding_version(self) -> int:
        return int(self._raw.encoding_version)

    @property
    def profile_id(self) -> int:
        return int(self._raw.profile_id)

    @property
    def message_bytes(self) -> int:
        return int(self._raw.message_bytes)

    @property
    def block_bytes(self) -> int:
        return int(self._raw.block_bytes)

    @property
    def seed(self) -> int:
        return int(self._raw.seed)

    @property
    def block_count(self) -> int:
        q, rem = divmod(self.message_bytes, self.block_bytes)
        return q + (1 if rem else 0)

    @property
    def final_block_bytes(self) -> int:
        rem = self.message_bytes % self.block_bytes
        return rem if rem else self.block_bytes

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, Descriptor):
            return NotImplemented
        return (
            self.encoding_version == other.encoding_version
            and self.profile_id == other.profile_id
            and self.message_bytes == other.message_bytes
            and self.block_bytes == other.block_bytes
            and self.seed == other.seed
        )

    def __repr__(self) -> str:
        return (
            f"Descriptor(message_bytes={self.message_bytes}, block_bytes={self.block_bytes}, "
            f"K={self.block_count}, seed={self.seed})"
        )


def _make_encoder_options(
    source_policy: SourcePolicy,
    isa_override: IsaOverride,
    pool_ptr: Optional[int],
    probe_workers: int = 1,
) -> WirehairV3EncoderOptions:
    opts = WirehairV3EncoderOptions()
    opts.struct_bytes = ctypes.sizeof(WirehairV3EncoderOptions)
    opts.options_version = API_VERSION
    opts.source_policy = int(source_policy)
    opts.isa_override = int(isa_override)
    if pool_ptr:
        _LIB.wh3_py_pool_exec(ctypes.c_void_p(pool_ptr), ctypes.byref(opts.exec))
    elif probe_workers > 1:
        _LIB.wh3_py_probe_exec(int(probe_workers), ctypes.byref(opts.exec))
    else:
        opts.exec = WirehairV3Exec(0, 0, 1, 0)
    opts.reserved = 0
    return opts


def _make_decoder_options(
    max_extra_repairs: int,
    isa_override: IsaOverride,
    pool_ptr: Optional[int],
    ext_ptr: int,
    ext_bytes: int,
    probe_workers: int = 1,
) -> WirehairV3DecoderOptions:
    opts = WirehairV3DecoderOptions()
    opts.struct_bytes = ctypes.sizeof(WirehairV3DecoderOptions)
    opts.options_version = API_VERSION
    opts.max_extra_repairs = _check_u32(max_extra_repairs)
    opts.isa_override = int(isa_override)
    opts.external_output_buf = ctypes.c_void_p(ext_ptr)
    opts.external_output_bytes = int(ext_bytes)
    if pool_ptr:
        _LIB.wh3_py_pool_exec(ctypes.c_void_p(pool_ptr), ctypes.byref(opts.exec))
    elif probe_workers > 1:
        _LIB.wh3_py_probe_exec(int(probe_workers), ctypes.byref(opts.exec))
    else:
        opts.exec = WirehairV3Exec(0, 0, 1, 0)
    opts.reserved = 0
    return opts


@dataclass(frozen=True)
class PlanRequirements:
    arena_bytes: int
    profile_id: int
    block_count: int
    seed: int
    arena_alignment: int
    regime: Regime

    @classmethod
    def _from_raw(cls, raw: WirehairV3PlanRequirements) -> "PlanRequirements":
        return cls(
            arena_bytes=int(raw.arena_bytes),
            profile_id=int(raw.profile_id),
            block_count=int(raw.block_count),
            seed=int(raw.seed),
            arena_alignment=int(raw.arena_alignment),
            regime=Regime(int(raw.regime)),
        )


def _make_plan_options(
    isa_override: IsaOverride,
    prefix_repair_cache: int,
    pool_ptr: Optional[int],
    probe_workers: int = 1,
) -> WirehairV3PlanOptions:
    opts = WirehairV3PlanOptions()
    opts.struct_bytes = ctypes.sizeof(WirehairV3PlanOptions)
    opts.options_version = API_VERSION
    opts.isa_override = int(isa_override)
    opts.prefix_repair_cache = _check_u32(prefix_repair_cache)
    if pool_ptr:
        _LIB.wh3_py_pool_exec(ctypes.c_void_p(pool_ptr), ctypes.byref(opts.exec))
    elif probe_workers > 1:
        _LIB.wh3_py_probe_exec(int(probe_workers), ctypes.byref(opts.exec))
    else:
        opts.exec = WirehairV3Exec(0, 0, 1, 0)
    opts.reserved = 0
    return opts


class EncoderPlan:
    """Immutable precompiled per-(profile_id, K, seed) Wirehair V3 encoder plan."""

    def __init__(
        self,
        block_count: int,
        seed: int = 0,
        *,
        profile_id: int = PROFILE_DEFAULT,
        isa_override: IsaOverride = IsaOverride.AUTO,
        prefix_repair_cache: int = 0,
        workers: int = 1,
    ) -> None:
        self._raw: Optional[int] = None
        self._arena: Optional[int] = None
        self._refs: int = 1
        self._closed: bool = False

        if workers < 0 or workers > MAX_WORKERS:
            raise WirehairError(Result.INVALID_INPUT)
        p_id = _check_u64(profile_id)
        k_val = _check_u32(block_count)
        s_val = _check_u32(seed)

        pool_ptr: Optional[int] = None
        try:
            if workers > 1:
                pool = _LIB.wh3_py_pool_create(int(workers))
                if not pool:
                    raise WirehairError(Result.INVALID_INPUT)
                pool_ptr = int(pool)

            raw_opts = _make_plan_options(isa_override, prefix_repair_cache, pool_ptr)
            raw_req = WirehairV3PlanRequirements()
            _check(
                _LIB.wirehair_v3_plan_requirements(
                    p_id,
                    k_val,
                    s_val,
                    ctypes.byref(raw_opts),
                    ctypes.byref(raw_req),
                )
            )
            self._req = PlanRequirements._from_raw(raw_req)

            arena = _LIB.wh3_py_aligned_alloc(self._req.arena_alignment, self._req.arena_bytes)
            if not arena:
                raise MemoryError("failed to allocate Wirehair V3 plan arena")
            self._arena = int(arena)

            plan_out = ctypes.c_void_p(0)
            _check(
                _LIB.wirehair_v3_plan_init(
                    p_id,
                    k_val,
                    s_val,
                    ctypes.byref(raw_opts),
                    ctypes.c_void_p(self._arena),
                    self._req.arena_bytes,
                    ctypes.byref(plan_out),
                )
            )
            self._raw = int(plan_out.value or 0)
            if not self._raw:
                raise WirehairError(Result.INVALID_INPUT)
        except Exception:
            self.close()
            raise
        finally:
            if pool_ptr:
                _LIB.wh3_py_pool_destroy(ctypes.c_void_p(pool_ptr))

    @classmethod
    def requirements(
        cls,
        block_count: int,
        seed: int = 0,
        *,
        profile_id: int = PROFILE_DEFAULT,
        isa_override: IsaOverride = IsaOverride.AUTO,
        prefix_repair_cache: int = 0,
        workers: int = 1,
    ) -> PlanRequirements:
        if workers < 0 or workers > MAX_WORKERS:
            raise WirehairError(Result.INVALID_INPUT)
        p_id = _check_u64(profile_id)
        k_val = _check_u32(block_count)
        s_val = _check_u32(seed)
        raw_opts = _make_plan_options(isa_override, prefix_repair_cache, None, probe_workers=workers)
        raw_req = WirehairV3PlanRequirements()
        _check(
            _LIB.wirehair_v3_plan_requirements(
                p_id,
                k_val,
                s_val,
                ctypes.byref(raw_opts),
                ctypes.byref(raw_req),
            )
        )
        return PlanRequirements._from_raw(raw_req)

    def _retain(self) -> int:
        if self._closed or not self._raw:
            raise WirehairError(Result.INVALID_INPUT)
        self._refs += 1
        return self._raw

    def _release_ref(self) -> None:
        self._refs -= 1
        if self._refs <= 0 and self._arena:
            _LIB.wh3_py_aligned_free(ctypes.c_void_p(self._arena))
            self._arena = None

    def close(self) -> None:
        if not self._closed:
            self._closed = True
            self._raw = None
            self._release_ref()

    def __enter__(self) -> "EncoderPlan":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    @property
    def info(self) -> PlanRequirements:
        return self._req

    def new_encoder(
        self,
        descriptor: Descriptor,
        message: bytes | bytearray | memoryview,
        *,
        source_policy: SourcePolicy = SourcePolicy.OWNED_COPY,
        isa_override: IsaOverride = IsaOverride.AUTO,
        workers: int = 1,
    ) -> "Encoder":
        return Encoder(
            descriptor,
            message,
            source_policy=source_policy,
            isa_override=isa_override,
            workers=workers,
            plan=self,
        )


class Encoder:
    """Wirehair V3 encoder backed by a 64-byte-aligned native arena."""

    def __init__(
        self,
        descriptor: Descriptor,
        message: bytes | bytearray | memoryview,
        *,
        source_policy: SourcePolicy = SourcePolicy.PREPARED_FAST,
        isa_override: IsaOverride = IsaOverride.AUTO,
        workers: int = 1,
        plan: Optional[EncoderPlan] = None,
    ) -> None:
        self._raw: Optional[int] = None
        self._arena: Optional[int] = None
        self._borrowed_buf: Optional[int] = None
        self._pool: Optional[int] = None
        self._plan_ref: Optional[EncoderPlan] = None
        self._desc = descriptor

        if workers < 0 or workers > MAX_WORKERS:
            raise WirehairError(Result.INVALID_INPUT)

        msg_ptr, msg_len, _keep = _as_readable_buffer(message)
        if msg_len != descriptor.message_bytes:
            raise WirehairError(Result.INVALID_SIZE)

        try:
            if workers > 1:
                pool = _LIB.wh3_py_pool_create(int(workers))
                if not pool:
                    raise WirehairError(Result.INVALID_INPUT)
                self._pool = int(pool)

            plan_raw_ptr: Optional[int] = None
            if plan is not None:
                plan_raw_ptr = plan._retain()
                self._plan_ref = plan

            raw_opts = _make_encoder_options(source_policy, isa_override, self._pool)
            raw_req = WirehairV3Requirements()
            if plan_raw_ptr is not None:
                _check(
                    _LIB.wirehair_v3_encoder_requirements_with_plan(
                        ctypes.c_void_p(plan_raw_ptr),
                        ctypes.byref(descriptor._raw),
                        ctypes.byref(raw_opts),
                        ctypes.byref(raw_req),
                    )
                )
            else:
                _check(
                    _LIB.wirehair_v3_encoder_requirements(
                        ctypes.byref(descriptor._raw),
                        ctypes.byref(raw_opts),
                        ctypes.byref(raw_req),
                    )
                )
            self._req = Requirements._from_raw(raw_req)

            arena = _LIB.wh3_py_aligned_alloc(self._req.arena_alignment, self._req.arena_bytes)
            if not arena:
                raise MemoryError("failed to allocate Wirehair V3 encoder arena")
            self._arena = int(arena)

            init_msg_ptr = msg_ptr
            if source_policy == SourcePolicy.BORROWED_IMMUTABLE:
                # Copy into a C-owned buffer so C's borrowed_msg cannot dangle even if caller mutates input.
                bcopy = _LIB.wh3_py_aligned_alloc(ARENA_ALIGNMENT, msg_len)
                if not bcopy:
                    raise MemoryError("failed to allocate Wirehair V3 borrowed input buffer")
                ctypes.memmove(ctypes.c_void_p(bcopy), msg_ptr, msg_len)
                self._borrowed_buf = int(bcopy)
                init_msg_ptr = ctypes.c_void_p(self._borrowed_buf)

            enc_out = ctypes.c_void_p(0)
            if plan_raw_ptr is not None:
                _check(
                    _LIB.wirehair_v3_encoder_init_with_plan(
                        ctypes.c_void_p(plan_raw_ptr),
                        ctypes.byref(descriptor._raw),
                        init_msg_ptr,
                        ctypes.byref(raw_opts),
                        ctypes.c_void_p(self._arena),
                        self._req.arena_bytes,
                        ctypes.byref(enc_out),
                    )
                )
            else:
                _check(
                    _LIB.wirehair_v3_encoder_init(
                        ctypes.byref(descriptor._raw),
                        init_msg_ptr,
                        ctypes.byref(raw_opts),
                        ctypes.c_void_p(self._arena),
                        self._req.arena_bytes,
                        ctypes.byref(enc_out),
                    )
                )
            self._raw = int(enc_out.value or 0)
            if not self._raw:
                raise WirehairError(Result.INVALID_INPUT)
        except Exception:
            self.close()
            raise

    @classmethod
    def from_plan(
        cls,
        plan: EncoderPlan,
        descriptor: Descriptor,
        message: bytes | bytearray | memoryview,
        *,
        source_policy: SourcePolicy = SourcePolicy.OWNED_COPY,
        isa_override: IsaOverride = IsaOverride.AUTO,
        workers: int = 1,
    ) -> "Encoder":
        return cls(
            descriptor,
            message,
            source_policy=source_policy,
            isa_override=isa_override,
            workers=workers,
            plan=plan,
        )

    @classmethod
    def requirements(
        cls,
        descriptor: Descriptor,
        *,
        source_policy: SourcePolicy = SourcePolicy.PREPARED_FAST,
        isa_override: IsaOverride = IsaOverride.AUTO,
        workers: int = 1,
        plan: Optional[EncoderPlan] = None,
    ) -> Requirements:
        if workers < 0 or workers > MAX_WORKERS:
            raise WirehairError(Result.INVALID_INPUT)
        raw_opts = _make_encoder_options(source_policy, isa_override, None, probe_workers=workers)
        raw_req = WirehairV3Requirements()
        if plan is not None:
            if not plan._raw:
                raise WirehairError(Result.INVALID_INPUT)
            _check(
                _LIB.wirehair_v3_encoder_requirements_with_plan(
                    ctypes.c_void_p(plan._raw),
                    ctypes.byref(descriptor._raw),
                    ctypes.byref(raw_opts),
                    ctypes.byref(raw_req),
                )
            )
        else:
            _check(
                _LIB.wirehair_v3_encoder_requirements(
                    ctypes.byref(descriptor._raw),
                    ctypes.byref(raw_opts),
                    ctypes.byref(raw_req),
                )
            )
        return Requirements._from_raw(raw_req)

    def close(self) -> None:
        self._raw = None
        if self._borrowed_buf:
            _LIB.wh3_py_aligned_free(ctypes.c_void_p(self._borrowed_buf))
            self._borrowed_buf = None
        if self._arena:
            _LIB.wh3_py_aligned_free(ctypes.c_void_p(self._arena))
            self._arena = None
        if self._pool:
            _LIB.wh3_py_pool_destroy(ctypes.c_void_p(self._pool))
            self._pool = None
        if self._plan_ref is not None:
            pref = self._plan_ref
            self._plan_ref = None
            pref._release_ref()

    def __enter__(self) -> "Encoder":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    def _require_open(self) -> ctypes.c_void_p:
        if not self._raw:
            raise WirehairError(Result.INVALID_INPUT)
        return ctypes.c_void_p(self._raw)

    @property
    def descriptor(self) -> Descriptor:
        return self._desc

    @property
    def info(self) -> Requirements:
        return self._req

    def encode_block(self) -> None:
        _check(_LIB.wirehair_v3_encoder_encode_block(self._require_open()))

    def detach_input(self) -> None:
        _check(_LIB.wirehair_v3_encoder_detach_input(self._require_open()))
        if self._borrowed_buf:
            _LIB.wh3_py_aligned_free(ctypes.c_void_p(self._borrowed_buf))
            self._borrowed_buf = None

    def emit_packet_into(self, packet_id: int, out_buf: bytearray | memoryview) -> int:
        pid = _check_u32(packet_id)
        ptr, cap, _keep = _as_writable_buffer(out_buf)
        written = ctypes.c_uint32(0)
        _check(
            _LIB.wirehair_v3_encoder_emit_packet(
                self._require_open(),
                pid,
                ptr,
                min(cap, 0xFFFFFFFF),
                ctypes.byref(written),
            )
        )
        return int(written.value)

    def emit_packet(self, packet_id: int) -> bytes:
        pid = _check_u32(packet_id)
        cap = (
            self._req.final_block_bytes
            if pid == self._req.block_count - 1
            else self._req.block_bytes
        )
        buf = bytearray(cap)
        n = self.emit_packet_into(pid, buf)
        return bytes(buf[:n])

    def emit_repair_into(self, repair_id: int, out_buf: bytearray | memoryview) -> int:
        rid = _check_u32(repair_id)
        ptr, cap, _keep = _as_writable_buffer(out_buf)
        written = ctypes.c_uint32(0)
        _check(
            _LIB.wirehair_v3_encoder_emit_repair(
                self._require_open(),
                rid,
                ptr,
                min(cap, 0xFFFFFFFF),
                ctypes.byref(written),
            )
        )
        return int(written.value)

    def emit_repair(self, repair_id: int) -> bytes:
        rid = _check_u32(repair_id)
        buf = bytearray(self._req.block_bytes)
        n = self.emit_repair_into(rid, buf)
        return bytes(buf[:n])

    def emit_repair_batch_into(
        self,
        repair_ids: Iterable[int],
        flat_out: bytearray | memoryview,
    ) -> int:
        ids_list = [_check_u32(x) for x in repair_ids]
        count = len(ids_list)
        if count == 0:
            return 0
        stride = self._req.block_bytes
        ptr, cap, _keep = _as_writable_buffer(flat_out)
        if cap < count * stride:
            raise WirehairError(Result.BUFFER_TOO_SMALL)
        ids_arr = (ctypes.c_uint32 * count)(*ids_list)
        _check(
            _LIB.wh3_py_emit_repair_batch_flat(
                self._require_open(),
                ids_arr,
                ptr,
                count,
                stride,
            )
        )
        return count * stride

    def emit_repair_batch(self, repair_ids: Iterable[int]) -> list[bytes]:
        ids_list = [int(x) for x in repair_ids]
        count = len(ids_list)
        if count == 0:
            return []
        stride = self._req.block_bytes
        flat = bytearray(count * stride)
        self.emit_repair_batch_into(ids_list, flat)
        return [bytes(flat[i * stride : (i + 1) * stride]) for i in range(count)]


class ReservedSlot:
    """Zero-copy receive slot reserved from Decoder.reserve_slot()."""

    def __init__(self, decoder: "Decoder", slot_id: int, buf_addr: int, capacity: int) -> None:
        self._decoder = decoder
        self._slot_id = slot_id
        self._capacity = capacity
        self._committed = False
        arr = (ctypes.c_uint8 * capacity).from_address(buf_addr)
        self._mv: Optional[memoryview] = memoryview(arr)

    @property
    def slot_id(self) -> int:
        return self._slot_id

    @property
    def capacity(self) -> int:
        return self._capacity

    @property
    def payload(self) -> memoryview:
        if self._committed or self._mv is None:
            raise WirehairError(Result.INVALID_INPUT)
        return self._mv

    def commit(self, packet_id: int, data_bytes: int) -> bool:
        if self._committed:
            raise WirehairError(Result.INVALID_INPUT)
        self._committed = True
        if self._mv is not None:
            self._mv.release()
            self._mv = None
        if packet_id < 0 or packet_id > 0xFFFFFFFF:
            _LIB.wirehair_v3_decoder_commit_slot(
                self._decoder._require_open(), self._slot_id, 0, 0
            )
            raise WirehairError(Result.INVALID_INPUT)
        if data_bytes < 0 or data_bytes > self._capacity:
            _LIB.wirehair_v3_decoder_commit_slot(
                self._decoder._require_open(), self._slot_id, 0, 0
            )
            raise WirehairError(Result.INVALID_SIZE)
        rc = _LIB.wirehair_v3_decoder_commit_slot(
            self._decoder._require_open(),
            self._slot_id,
            int(packet_id),
            int(data_bytes),
        )
        if rc == Result.SUCCESS:
            return True
        if rc == Result.NEED_MORE:
            return False
        raise WirehairError(rc)

    def release(self) -> None:
        if self._committed:
            return
        self._committed = True
        if self._mv is not None:
            self._mv.release()
            self._mv = None
        if self._decoder._raw:
            _LIB.wirehair_v3_decoder_commit_slot(
                ctypes.c_void_p(self._decoder._raw), self._slot_id, 0, 0
            )

    def __enter__(self) -> "ReservedSlot":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.release()


class Decoder:
    """Wirehair V3 decoder backed by a 64-byte-aligned native arena."""

    def __init__(
        self,
        descriptor: Descriptor,
        *,
        max_extra_repairs: int = 16,
        isa_override: IsaOverride = IsaOverride.AUTO,
        workers: int = 1,
        use_external_output: bool = False,
    ) -> None:
        self._raw: Optional[int] = None
        self._arena: Optional[int] = None
        self._ext_buf: Optional[int] = None
        self._ext_bytes: int = 0
        self._pool: Optional[int] = None
        self._desc = descriptor

        if workers < 0 or workers > MAX_WORKERS:
            raise WirehairError(Result.INVALID_INPUT)

        try:
            if workers > 1:
                pool = _LIB.wh3_py_pool_create(int(workers))
                if not pool:
                    raise WirehairError(Result.INVALID_INPUT)
                self._pool = int(pool)

            if use_external_output:
                ext_bytes = descriptor.block_count * descriptor.block_bytes
                ext_ptr = _LIB.wh3_py_aligned_alloc(ARENA_ALIGNMENT, ext_bytes)
                if not ext_ptr:
                    raise MemoryError("failed to allocate external output buffer")
                self._ext_buf = int(ext_ptr)
                self._ext_bytes = ext_bytes

            raw_opts = _make_decoder_options(
                max_extra_repairs,
                isa_override,
                self._pool,
                self._ext_buf or 0,
                self._ext_bytes,
            )
            raw_req = WirehairV3Requirements()
            _check(
                _LIB.wirehair_v3_decoder_requirements(
                    ctypes.byref(descriptor._raw),
                    ctypes.byref(raw_opts),
                    ctypes.byref(raw_req),
                )
            )
            self._req = Requirements._from_raw(raw_req)

            arena = _LIB.wh3_py_aligned_alloc(self._req.arena_alignment, self._req.arena_bytes)
            if not arena:
                raise MemoryError("failed to allocate Wirehair V3 decoder arena")
            self._arena = int(arena)

            dec_out = ctypes.c_void_p(0)
            _check(
                _LIB.wirehair_v3_decoder_init(
                    ctypes.byref(descriptor._raw),
                    ctypes.byref(raw_opts),
                    ctypes.c_void_p(self._arena),
                    self._req.arena_bytes,
                    ctypes.byref(dec_out),
                )
            )
            self._raw = int(dec_out.value or 0)
            if not self._raw:
                raise WirehairError(Result.INVALID_INPUT)
        except Exception:
            self.close()
            raise

    @classmethod
    def requirements(
        cls,
        descriptor: Descriptor,
        *,
        max_extra_repairs: int = 16,
        isa_override: IsaOverride = IsaOverride.AUTO,
        workers: int = 1,
        use_external_output: bool = False,
    ) -> Requirements:
        if workers < 0 or workers > MAX_WORKERS:
            raise WirehairError(Result.INVALID_INPUT)
        ext_ptr = ARENA_ALIGNMENT if use_external_output else 0
        ext_bytes = (
            descriptor.block_count * descriptor.block_bytes
            if use_external_output
            else 0
        )
        raw_opts = _make_decoder_options(
            max_extra_repairs, isa_override, None, ext_ptr, ext_bytes, probe_workers=workers
        )
        raw_req = WirehairV3Requirements()
        _check(
            _LIB.wirehair_v3_decoder_requirements(
                ctypes.byref(descriptor._raw),
                ctypes.byref(raw_opts),
                ctypes.byref(raw_req),
            )
        )
        return Requirements._from_raw(raw_req)

    def close(self) -> None:
        self._raw = None
        if self._arena:
            _LIB.wh3_py_aligned_free(ctypes.c_void_p(self._arena))
            self._arena = None
        if self._ext_buf:
            _LIB.wh3_py_aligned_free(ctypes.c_void_p(self._ext_buf))
            self._ext_buf = None
            self._ext_bytes = 0
        if self._pool:
            _LIB.wh3_py_pool_destroy(ctypes.c_void_p(self._pool))
            self._pool = None

    def __enter__(self) -> "Decoder":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    def _require_open(self) -> ctypes.c_void_p:
        if not self._raw:
            raise WirehairError(Result.INVALID_INPUT)
        return ctypes.c_void_p(self._raw)

    @property
    def descriptor(self) -> Descriptor:
        return self._desc

    @property
    def info(self) -> Requirements:
        return self._req

    def push_packet(self, packet_id: int, data: bytes | bytearray | memoryview) -> bool:
        pid = _check_u32(packet_id)
        ptr, n, _keep = _as_readable_buffer(data)
        if n > 0xFFFFFFFF:
            raise WirehairError(Result.INVALID_SIZE)
        rc = _LIB.wirehair_v3_decoder_push_packet(
            self._require_open(),
            pid,
            ptr,
            n,
        )
        if rc == Result.SUCCESS:
            return True
        if rc == Result.NEED_MORE:
            return False
        raise WirehairError(rc)

    def reserve_slot(self) -> ReservedSlot:
        slot = ctypes.c_uint32(0)
        buf = ctypes.c_void_p(0)
        cap = ctypes.c_uint32(0)
        _check(
            _LIB.wirehair_v3_decoder_reserve_slot(
                self._require_open(),
                ctypes.byref(slot),
                ctypes.byref(buf),
                ctypes.byref(cap),
            )
        )
        addr = int(buf.value or 0)
        if not addr:
            raise WirehairError(Result.INVALID_INPUT)
        return ReservedSlot(self, int(slot.value), addr, int(cap.value))

    def try_decode(self) -> bool:
        rc = _LIB.wirehair_v3_decoder_try_decode(self._require_open())
        if rc == Result.SUCCESS:
            return True
        if rc == Result.NEED_MORE:
            return False
        raise WirehairError(rc)

    def recover_into(self, out_buf: bytearray | memoryview) -> int:
        ptr, cap, _keep = _as_writable_buffer(out_buf)
        written = ctypes.c_uint64(0)
        _check(
            _LIB.wirehair_v3_decoder_recover(
                self._require_open(),
                ptr,
                cap,
                ctypes.byref(written),
            )
        )
        return int(written.value)

    def recover(self) -> bytes:
        buf = bytearray(self._desc.message_bytes)
        n = self.recover_into(buf)
        return bytes(buf[:n])

    def external_output_bytes(self) -> bytes:
        """Verify in-place external output decode and return the decoded bytes."""
        if not self._ext_buf:
            raise WirehairError(Result.INVALID_INPUT)
        written = ctypes.c_uint64(0)
        _check(
            _LIB.wirehair_v3_decoder_recover(
                self._require_open(),
                ctypes.c_void_p(self._ext_buf),
                self._ext_bytes,
                ctypes.byref(written),
            )
        )
        n = int(written.value)
        return ctypes.string_at(self._ext_buf, n)

    def recover_block_into(self, block_id: int, out_buf: bytearray | memoryview) -> int:
        bid = _check_u32(block_id)
        ptr, cap, _keep = _as_writable_buffer(out_buf)
        written = ctypes.c_uint32(0)
        _check(
            _LIB.wirehair_v3_decoder_recover_block(
                self._require_open(),
                bid,
                ptr,
                min(cap, 0xFFFFFFFF),
                ctypes.byref(written),
            )
        )
        return int(written.value)

    def recover_block(self, block_id: int) -> bytes:
        bid = _check_u32(block_id)
        cap = (
            self._req.final_block_bytes
            if bid == self._req.block_count - 1
            else self._req.block_bytes
        )
        buf = bytearray(cap)
        n = self.recover_block_into(bid, buf)
        return bytes(buf[:n])
