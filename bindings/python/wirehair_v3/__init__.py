"""Python bindings for Wirehair V3 (WIREHAIR_3.0) rateless erasure coding.

Supports K = 2..262,144 source blocks, 32-byte canonical "WHV3" descriptors,
Python-owned staging receive slots, optional external output buffers, precompiled
K-only EncoderPlans, and fork-safe GIL-free multi-threaded strip-parallel
execution (1..63 workers).
"""

from __future__ import annotations

import ctypes
import operator
import os
import sys
import threading
import weakref
from dataclasses import dataclass
from enum import IntEnum
from typing import Iterable, NoReturn, Optional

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


def _check_nonbool_int(value: int) -> int:
    if isinstance(value, bool):
        raise TypeError("boolean value is not a valid integer parameter")
    return operator.index(value)


def result_string(code: int) -> str:
    if isinstance(code, bool):
        return "WirehairV3_Unknown"
    try:
        ival = operator.index(code)
    except TypeError:
        return "WirehairV3_Unknown"
    if ival < int(Result.SUCCESS) or ival > int(Result.NOT_READY):
        return "WirehairV3_Unknown"
    raw = _LIB.wirehair_v3_result_string(ival)
    return raw.decode("ascii") if raw else "WirehairV3_Unknown"


def active_isa_name(isa_override: IsaOverride = IsaOverride.AUTO) -> Optional[str]:
    ival = _check_nonbool_int(isa_override)
    if ival < int(IsaOverride.AUTO) or ival > int(IsaOverride.NEON_PMULL):
        return None
    raw = _LIB.wirehair_v3_active_isa_name(ival)
    return raw.decode("ascii") if raw else None


class WirehairError(RuntimeError):
    """Exception raised for non-success WirehairV3Result status codes."""

    def __init__(self, code: int) -> None:
        self.code = _check_nonbool_int(code)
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
    ival = _check_nonbool_int(value)
    if ival < 0 or ival > 0xFFFFFFFF:
        raise WirehairError(Result.INVALID_INPUT)
    return ival


def _check_u64(value: int) -> int:
    ival = _check_nonbool_int(value)
    if ival < 0 or ival > 0xFFFFFFFFFFFFFFFF:
        raise WirehairError(Result.INVALID_INPUT)
    return ival


def _check_workers(workers: int) -> int:
    w = _check_nonbool_int(workers)
    if w < 0 or w > MAX_WORKERS:
        raise WirehairError(Result.INVALID_INPUT)
    return w


def _normalize_source_policy(value: SourcePolicy) -> SourcePolicy:
    ival = _check_nonbool_int(value)
    try:
        return SourcePolicy(ival)
    except ValueError as exc:
        raise WirehairError(Result.INVALID_INPUT) from exc


def _normalize_isa_override(value: IsaOverride) -> IsaOverride:
    ival = _check_nonbool_int(value)
    try:
        return IsaOverride(ival)
    except ValueError as exc:
        raise WirehairError(Result.INVALID_INPUT) from exc


def _as_readable_buffer(
    data: bytes | bytearray | memoryview,
) -> tuple[ctypes.c_void_p, int, object]:
    # P1-12: Immutable `bytes` can be passed zero-copy; mutable or sliced buffer
    # objects (`bytearray`, `memoryview`, etc.) are snapshotted atomically while
    # holding the GIL so concurrent Python mutators cannot race native code
    # executing with the GIL released.
    if isinstance(data, bytes):
        n = len(data)
        if n == 0:
            return ctypes.c_void_p(0), 0, data
        return ctypes.cast(ctypes.c_char_p(data), ctypes.c_void_p), n, data
    mv = memoryview(data)
    try:
        b = mv.tobytes()
    finally:
        mv.release()
    n = len(b)
    if n == 0:
        return ctypes.c_void_p(0), 0, b
    return ctypes.cast(ctypes.c_char_p(b), ctypes.c_void_p), n, b


def _check_owner_pid(owner_pid: int, cls_name: str) -> None:
    if os.getpid() != owner_pid:
        raise RuntimeError(
            f"{cls_name} inherited across os.fork() cannot be used in child process"
        )


def _as_writable_buffer(buf: bytearray | memoryview) -> tuple[ctypes.c_void_p, int, object]:
    """Pin a writable C-contiguous output buffer (preventing resize via ob_exports).
    Because ctypes releases the GIL during native FFI calls, callers must maintain
    exclusive access to `buf` (no concurrent Python thread reads/writes) until return."""
    if isinstance(buf, bytearray):
        n = len(buf)
        if n == 0:
            return ctypes.c_void_p(0), 0, buf
        arr = (ctypes.c_uint8 * n).from_buffer(buf)
        return ctypes.c_void_p(ctypes.addressof(arr)), n, arr
    mv = memoryview(buf)
    byte_mv: Optional[memoryview] = None
    try:
        if mv.readonly or not mv.c_contiguous:
            raise TypeError(
                "output buffer must be a writable C-contiguous buffer (e.g. bytearray)"
            )
        n = mv.nbytes
        if n == 0:
            return ctypes.c_void_p(0), 0, buf
        byte_mv = mv if (mv.ndim == 1 and mv.format == "B") else mv.cast("B")
        arr = (ctypes.c_uint8 * n).from_buffer(byte_mv)
        return ctypes.c_void_p(ctypes.addressof(arr)), n, arr
    finally:
        if byte_mv is not None and byte_mv is not mv:
            byte_mv.release()
        mv.release()


class _NonCopyableNativeMixin:
    """P0-08: Native resource owners must never be shallow-copied, deep-copied, or pickled."""

    def __copy__(self) -> NoReturn:
        raise TypeError(
            f"{type(self).__name__} owns native resources and cannot be shallow-copied"
        )

    def __deepcopy__(self, memo: object) -> NoReturn:
        raise TypeError(
            f"{type(self).__name__} owns native resources and cannot be deep-copied"
        )

    def __reduce__(self) -> NoReturn:
        raise TypeError(f"{type(self).__name__} owns native resources and cannot be pickled")

    def __reduce_ex__(self, protocol: int) -> NoReturn:
        raise TypeError(f"{type(self).__name__} owns native resources and cannot be pickled")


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
        seed: int = 0,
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
    sp = _normalize_source_policy(source_policy)
    isa = _normalize_isa_override(isa_override)
    opts = WirehairV3EncoderOptions()
    opts.struct_bytes = ctypes.sizeof(WirehairV3EncoderOptions)
    opts.options_version = API_VERSION
    opts.source_policy = int(sp)
    opts.isa_override = int(isa)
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
    extra = _check_u32(max_extra_repairs)
    isa = _normalize_isa_override(isa_override)
    opts = WirehairV3DecoderOptions()
    opts.struct_bytes = ctypes.sizeof(WirehairV3DecoderOptions)
    opts.options_version = API_VERSION
    opts.max_extra_repairs = extra
    opts.isa_override = int(isa)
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
    isa = _normalize_isa_override(isa_override)
    p_cache = _check_u32(prefix_repair_cache)
    opts = WirehairV3PlanOptions()
    opts.struct_bytes = ctypes.sizeof(WirehairV3PlanOptions)
    opts.options_version = API_VERSION
    opts.isa_override = int(isa)
    opts.prefix_repair_cache = p_cache
    if pool_ptr:
        _LIB.wh3_py_pool_exec(ctypes.c_void_p(pool_ptr), ctypes.byref(opts.exec))
    elif probe_workers > 1:
        _LIB.wh3_py_probe_exec(int(probe_workers), ctypes.byref(opts.exec))
    else:
        opts.exec = WirehairV3Exec(0, 0, 1, 0)
    opts.reserved = 0
    return opts


class EncoderPlan(_NonCopyableNativeMixin):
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
        self._owner_pid: int = os.getpid()
        self._lock = threading.RLock()
        self._raw: Optional[int] = None
        self._arena: Optional[int] = None
        self._refs: int = 1
        self._closed: bool = False

        w_val = _check_workers(workers)
        p_id = _check_u64(profile_id)
        k_val = _check_u32(block_count)
        s_val = _check_u32(seed)
        isa_val = _normalize_isa_override(isa_override)
        p_cache = _check_u32(prefix_repair_cache)

        pool_ptr: Optional[int] = None
        try:
            if w_val > 1:
                pool = _LIB.wh3_py_pool_create(w_val)
                if not pool:
                    raise WirehairError(Result.INVALID_INPUT)
                pool_ptr = int(pool)

            raw_opts = _make_plan_options(isa_val, p_cache, pool_ptr)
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
        w_val = _check_workers(workers)
        p_id = _check_u64(profile_id)
        k_val = _check_u32(block_count)
        s_val = _check_u32(seed)
        isa_val = _normalize_isa_override(isa_override)
        p_cache = _check_u32(prefix_repair_cache)
        raw_opts = _make_plan_options(isa_val, p_cache, None, probe_workers=w_val)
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
        _check_owner_pid(self._owner_pid, "EncoderPlan")
        with self._lock:
            if self._closed or not self._raw:
                raise WirehairError(Result.INVALID_INPUT)
            self._refs += 1
            return self._raw

    def _release_ref(self) -> None:
        _check_owner_pid(self._owner_pid, "EncoderPlan")
        arena_to_free: Optional[int] = None
        with self._lock:
            self._refs -= 1
            if self._refs <= 0 and self._arena:
                arena_to_free = self._arena
                self._arena = None
        if arena_to_free:
            _LIB.wh3_py_aligned_free(ctypes.c_void_p(arena_to_free))

    def close(self) -> None:
        _check_owner_pid(self._owner_pid, "EncoderPlan")
        do_release = False
        with self._lock:
            if not self._closed:
                self._closed = True
                self._raw = None
                do_release = True
        if do_release:
            self._release_ref()

    def __enter__(self) -> "EncoderPlan":
        _check_owner_pid(self._owner_pid, "EncoderPlan")
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            if getattr(self, "_owner_pid", None) != os.getpid():
                return
            self.close()
        except Exception:
            pass

    @property
    def info(self) -> PlanRequirements:
        _check_owner_pid(self._owner_pid, "EncoderPlan")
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
        _check_owner_pid(self._owner_pid, "EncoderPlan")
        return Encoder(
            descriptor,
            message,
            source_policy=source_policy,
            isa_override=isa_override,
            workers=workers,
            plan=self,
        )


def _free_encoder_native(
    borrowed_buf: Optional[int],
    arena: Optional[int],
    pool: Optional[int],
    plan_ref: Optional[EncoderPlan],
) -> None:
    if borrowed_buf:
        _LIB.wh3_py_aligned_free(ctypes.c_void_p(borrowed_buf))
    if arena:
        _LIB.wh3_py_aligned_free(ctypes.c_void_p(arena))
    if pool:
        _LIB.wh3_py_pool_destroy(ctypes.c_void_p(pool))
    if plan_ref is not None:
        plan_ref._release_ref()


class Encoder(_NonCopyableNativeMixin):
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
        self._owner_pid: int = os.getpid()
        self._cond = threading.Condition(threading.RLock())
        self._readers: int = 0
        self._mutating: bool = False
        self._mutating_thread: Optional[int] = None
        self._closing: bool = False
        self._freed: bool = False

        self._raw: Optional[int] = None
        self._arena: Optional[int] = None
        self._borrowed_buf: Optional[int] = None
        self._pool: Optional[int] = None
        self._plan_ref: Optional[EncoderPlan] = None
        self._desc = descriptor

        if not isinstance(descriptor, Descriptor):
            raise TypeError("descriptor must be a Descriptor")
        if plan is not None:
            if not isinstance(plan, EncoderPlan):
                raise TypeError("plan must be an EncoderPlan")
            _check_owner_pid(plan._owner_pid, "EncoderPlan")

        w_val = _check_workers(workers)
        sp_val = _normalize_source_policy(source_policy)
        isa_val = _normalize_isa_override(isa_override)

        msg_ptr, msg_len, _keep = _as_readable_buffer(message)
        if msg_len != descriptor.message_bytes:
            raise WirehairError(Result.INVALID_SIZE)

        try:
            if w_val > 1:
                pool = _LIB.wh3_py_pool_create(w_val)
                if not pool:
                    raise WirehairError(Result.INVALID_INPUT)
                self._pool = int(pool)

            plan_raw_ptr: Optional[int] = None
            if plan is not None:
                plan_raw_ptr = plan._retain()
                self._plan_ref = plan

            raw_opts = _make_encoder_options(sp_val, isa_val, self._pool)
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
            if sp_val is SourcePolicy.BORROWED_IMMUTABLE:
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
        if not isinstance(plan, EncoderPlan):
            raise TypeError("plan must be an EncoderPlan")
        _check_owner_pid(plan._owner_pid, "EncoderPlan")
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
        if not isinstance(descriptor, Descriptor):
            raise TypeError("descriptor must be a Descriptor")
        if plan is not None:
            if not isinstance(plan, EncoderPlan):
                raise TypeError("plan must be an EncoderPlan")
            _check_owner_pid(plan._owner_pid, "EncoderPlan")
        w_val = _check_workers(workers)
        sp_val = _normalize_source_policy(source_policy)
        isa_val = _normalize_isa_override(isa_override)
        raw_opts = _make_encoder_options(sp_val, isa_val, None, probe_workers=w_val)
        raw_req = WirehairV3Requirements()
        if plan is not None:
            # P0-04: Retain plan across GIL-free FFI call so concurrent plan.close() cannot free it.
            plan_ptr = plan._retain()
            try:
                _check(
                    _LIB.wirehair_v3_encoder_requirements_with_plan(
                        ctypes.c_void_p(plan_ptr),
                        ctypes.byref(descriptor._raw),
                        ctypes.byref(raw_opts),
                        ctypes.byref(raw_req),
                    )
                )
            finally:
                plan._release_ref()
        else:
            _check(
                _LIB.wirehair_v3_encoder_requirements(
                    ctypes.byref(descriptor._raw),
                    ctypes.byref(raw_opts),
                    ctypes.byref(raw_req),
                )
            )
        return Requirements._from_raw(raw_req)

    def _enter_shared(self) -> ctypes.c_void_p:
        _check_owner_pid(self._owner_pid, "Encoder")
        me = threading.get_ident()
        with self._cond:
            if self._mutating and self._mutating_thread == me:
                raise RuntimeError("re-entrant Encoder operation")
            while self._mutating and not self._closing:
                self._cond.wait()
            if self._closing or not self._raw:
                raise WirehairError(Result.INVALID_INPUT)
            self._readers += 1
            return ctypes.c_void_p(self._raw)

    def _exit_shared(self) -> None:
        _check_owner_pid(self._owner_pid, "Encoder")
        do_free = False
        borrowed = arena = pool = None
        plan_ref: Optional[EncoderPlan] = None
        with self._cond:
            self._readers -= 1
            if self._readers == 0:
                if self._closing and not self._mutating and not self._freed:
                    self._freed = True
                    borrowed, arena, pool, plan_ref = (
                        self._borrowed_buf,
                        self._arena,
                        self._pool,
                        self._plan_ref,
                    )
                    self._borrowed_buf = None
                    self._arena = None
                    self._pool = None
                    self._plan_ref = None
                    do_free = True
                self._cond.notify_all()
        if do_free:
            _free_encoder_native(borrowed, arena, pool, plan_ref)

    def _enter_exclusive(self) -> ctypes.c_void_p:
        _check_owner_pid(self._owner_pid, "Encoder")
        me = threading.get_ident()
        with self._cond:
            if self._mutating and self._mutating_thread == me:
                raise RuntimeError("re-entrant Encoder operation")
            while (self._mutating or self._readers > 0) and not self._closing:
                self._cond.wait()
            if self._closing or not self._raw:
                raise WirehairError(Result.INVALID_INPUT)
            self._mutating = True
            self._mutating_thread = me
            return ctypes.c_void_p(self._raw)

    def _exit_exclusive(self) -> None:
        _check_owner_pid(self._owner_pid, "Encoder")
        do_free = False
        borrowed = arena = pool = None
        plan_ref: Optional[EncoderPlan] = None
        with self._cond:
            self._mutating = False
            self._mutating_thread = None
            if self._closing and self._readers == 0 and not self._freed:
                self._freed = True
                borrowed, arena, pool, plan_ref = (
                    self._borrowed_buf,
                    self._arena,
                    self._pool,
                    self._plan_ref,
                )
                self._borrowed_buf = None
                self._arena = None
                self._pool = None
                self._plan_ref = None
                do_free = True
            self._cond.notify_all()
        if do_free:
            _free_encoder_native(borrowed, arena, pool, plan_ref)

    def close(self) -> None:
        _check_owner_pid(self._owner_pid, "Encoder")
        do_free = False
        borrowed = arena = pool = None
        plan_ref: Optional[EncoderPlan] = None
        with self._cond:
            self._closing = True
            self._raw = None
            if not self._mutating and self._readers == 0 and not self._freed:
                self._freed = True
                borrowed, arena, pool, plan_ref = (
                    self._borrowed_buf,
                    self._arena,
                    self._pool,
                    self._plan_ref,
                )
                self._borrowed_buf = None
                self._arena = None
                self._pool = None
                self._plan_ref = None
                do_free = True
            self._cond.notify_all()
        if do_free:
            _free_encoder_native(borrowed, arena, pool, plan_ref)

    def __enter__(self) -> "Encoder":
        _check_owner_pid(self._owner_pid, "Encoder")
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            if getattr(self, "_owner_pid", None) != os.getpid():
                return
            self.close()
        except Exception:
            pass

    @property
    def descriptor(self) -> Descriptor:
        _check_owner_pid(self._owner_pid, "Encoder")
        return self._desc

    @property
    def info(self) -> Requirements:
        _check_owner_pid(self._owner_pid, "Encoder")
        return self._req

    def encode_block(self) -> None:
        _check_owner_pid(self._owner_pid, "Encoder")
        raw_ptr = self._enter_exclusive()
        try:
            _check(_LIB.wirehair_v3_encoder_encode_block(raw_ptr))
        finally:
            self._exit_exclusive()

    def detach_input(self) -> None:
        _check_owner_pid(self._owner_pid, "Encoder")
        raw_ptr = self._enter_exclusive()
        borrowed_to_free: Optional[int] = None
        try:
            _check(_LIB.wirehair_v3_encoder_detach_input(raw_ptr))
            with self._cond:
                borrowed_to_free = self._borrowed_buf
                self._borrowed_buf = None
        finally:
            self._exit_exclusive()
            if borrowed_to_free:
                _LIB.wh3_py_aligned_free(ctypes.c_void_p(borrowed_to_free))

    def emit_packet_into(self, packet_id: int, out_buf: bytearray | memoryview) -> int:
        """Emit systematic or repair `packet_id` into `out_buf` (GIL-free; caller must hold exclusive access to `out_buf`)."""
        _check_owner_pid(self._owner_pid, "Encoder")
        pid = _check_u32(packet_id)
        ptr, cap, _keep = _as_writable_buffer(out_buf)
        written = ctypes.c_uint32(0)
        raw_ptr = self._enter_shared()
        try:
            _check(
                _LIB.wirehair_v3_encoder_emit_packet(
                    raw_ptr,
                    pid,
                    ptr,
                    min(cap, 0xFFFFFFFF),
                    ctypes.byref(written),
                )
            )
        finally:
            self._exit_shared()
        return int(written.value)

    def emit_packet(self, packet_id: int) -> bytes:
        _check_owner_pid(self._owner_pid, "Encoder")
        pid = _check_u32(packet_id)
        if self._closing or not self._raw:
            raise WirehairError(Result.INVALID_INPUT)
        cap = (
            self._req.final_block_bytes
            if pid == self._req.block_count - 1
            else self._req.block_bytes
        )
        buf = bytearray(cap)
        n = self.emit_packet_into(pid, buf)
        return bytes(buf[:n])

    def emit_repair_into(self, repair_id: int, out_buf: bytearray | memoryview) -> int:
        """Emit repair packet `repair_id >= K` into `out_buf` (GIL-free; caller must hold exclusive access to `out_buf`)."""
        _check_owner_pid(self._owner_pid, "Encoder")
        rid = _check_u32(repair_id)
        ptr, cap, _keep = _as_writable_buffer(out_buf)
        written = ctypes.c_uint32(0)
        raw_ptr = self._enter_shared()
        try:
            _check(
                _LIB.wirehair_v3_encoder_emit_repair(
                    raw_ptr,
                    rid,
                    ptr,
                    min(cap, 0xFFFFFFFF),
                    ctypes.byref(written),
                )
            )
        finally:
            self._exit_shared()
        return int(written.value)

    def emit_repair(self, repair_id: int) -> bytes:
        _check_owner_pid(self._owner_pid, "Encoder")
        rid = _check_u32(repair_id)
        if self._closing or not self._raw:
            raise WirehairError(Result.INVALID_INPUT)
        buf = bytearray(self._req.block_bytes)
        n = self.emit_repair_into(rid, buf)
        return bytes(buf[:n])

    def emit_repair_batch_into(
        self,
        repair_ids: Iterable[int],
        flat_out: bytearray | memoryview,
    ) -> int:
        """Emit a batch of repair packets into contiguous `flat_out` (GIL-free; caller must hold exclusive access to `flat_out`)."""
        _check_owner_pid(self._owner_pid, "Encoder")
        ids_list = [_check_u32(x) for x in repair_ids]
        count = len(ids_list)
        if count == 0:
            raw_ptr = self._enter_shared()
            self._exit_shared()
            return 0
        if count > 0xFFFFFFFF:
            raise WirehairError(Result.INVALID_SIZE)
        stride = self._req.block_bytes
        ptr, cap, _keep = _as_writable_buffer(flat_out)
        if cap < count * stride:
            raise WirehairError(Result.BUFFER_TOO_SMALL)
        ids_arr = (ctypes.c_uint32 * count)(*ids_list)
        raw_ptr = self._enter_shared()
        try:
            _check(
                _LIB.wh3_py_emit_repair_batch_flat(
                    raw_ptr,
                    ids_arr,
                    ptr,
                    count,
                    stride,
                )
            )
        finally:
            self._exit_shared()
        return count * stride

    def emit_repair_batch(self, repair_ids: Iterable[int]) -> list[bytes]:
        _check_owner_pid(self._owner_pid, "Encoder")
        ids_list = [_check_u32(x) for x in repair_ids]
        if self._closing or not self._raw:
            raise WirehairError(Result.INVALID_INPUT)
        count = len(ids_list)
        if count == 0:
            return []
        stride = self._req.block_bytes
        flat = bytearray(count * stride)
        self.emit_repair_batch_into(ids_list, flat)
        return [bytes(flat[i * stride : (i + 1) * stride]) for i in range(count)]


def _free_decoder_native(
    arena: Optional[int],
    ext_buf: Optional[int],
    pool: Optional[int],
) -> None:
    if arena:
        _LIB.wh3_py_aligned_free(ctypes.c_void_p(arena))
    if ext_buf:
        _LIB.wh3_py_aligned_free(ctypes.c_void_p(ext_buf))
    if pool:
        _LIB.wh3_py_pool_destroy(ctypes.c_void_p(pool))


class _SlotByteArray(bytearray):
    """Python-owned staging exporter with exact C-level `ob_exports` tracking, weakref support,
    and permanent Python-level resize guards (`P1-R4-03`)."""

    __slots__ = ("_initialized", "_revoked", "_resize_lock", "__weakref__")

    def __init__(self, capacity: int) -> None:
        if getattr(self, "_initialized", False):
            self._deny_resize()
        super().__init__(capacity)
        self._resize_lock = threading.Lock()
        self._revoked = False
        self._initialized = True

    @staticmethod
    def _deny_resize() -> NoReturn:
        raise BufferError("ReservedSlot staging buffer cannot be resized")

    def clear(self) -> None:
        self._deny_resize()

    def append(self, item: object) -> None:  # type: ignore[override]
        self._deny_resize()

    def extend(self, iterable: object) -> None:  # type: ignore[override]
        self._deny_resize()

    def insert(self, index: object, item: object) -> None:  # type: ignore[override]
        self._deny_resize()

    def pop(self, index: object = -1) -> int:  # type: ignore[override]
        self._deny_resize()

    def remove(self, value: object) -> None:  # type: ignore[override]
        self._deny_resize()

    def __iadd__(self, value: object) -> "_SlotByteArray":  # type: ignore[override]
        self._deny_resize()

    def __imul__(self, value: object) -> "_SlotByteArray":  # type: ignore[override]
        self._deny_resize()

    def __delitem__(self, key: object) -> None:  # type: ignore[override]
        self._deny_resize()

    def __setitem__(self, key: object, value: object) -> None:  # type: ignore[override]
        with self._resize_lock:
            if self._revoked:
                self._deny_resize()
            if isinstance(key, slice):
                expected_len = len(range(*key.indices(len(self))))
                try:
                    mv = memoryview(value)  # type: ignore[arg-type]
                except TypeError:
                    raw = bytes(value)  # type: ignore[arg-type]
                    if len(raw) != expected_len:
                        self._deny_resize()
                    super().__setitem__(key, raw)
                    return
                try:
                    if mv.nbytes != expected_len:
                        self._deny_resize()
                    if mv.ndim != 1 or mv.format != "B":
                        mv_b = mv.cast("B")
                        try:
                            super().__setitem__(key, mv_b)
                        finally:
                            mv_b.release()
                    else:
                        super().__setitem__(key, mv)
                finally:
                    mv.release()
            else:
                super().__setitem__(key, value)  # type: ignore[arg-type]

    def _revoke_views_atomic(
        self, mv: memoryview, pin: memoryview
    ) -> tuple[Optional[memoryview], Optional[memoryview]]:
        with self._resize_lock:
            mv.release()
            pin.release()
            try:
                super().clear()
            except BufferError:
                new_pin = memoryview(self)
                new_mv = memoryview(self)
                return new_mv, new_pin
            self._revoked = True
            return None, None


def _on_slot_arr_finalized(decoder: "Decoder", slot_id: int) -> None:
    """Non-blocking GC finalizer invoked only when an uncommitted ReservedSlot and
    all derived memoryview slices on its staging buffer have been collected."""
    decoder._on_abandoned_lease_finalized(slot_id)


class ReservedSlot(_NonCopyableNativeMixin):
    """Receive slot reserved from Decoder.reserve_slot() backed by Python-owned staging storage."""

    def __init__(self, decoder: "Decoder", slot_id: int, buf_addr: int, capacity: int) -> None:
        self._owner_pid: int = os.getpid()
        self._slot_lock = threading.Lock()
        self._decoder = decoder
        self._slot_id = slot_id
        self._buf_addr = buf_addr
        self._capacity = capacity
        self._committed = False
        # P0-R2-01 & P1-R2-06: Use Python-owned `_SlotByteArray` staging storage so:
        # 1) `slot.payload` never aliases native decoder buffers relocated during `try_decode()`,
        # 2) `bytearray.clear()` atomically enforces `ob_exports == 0` in C under the decoder
        #    exclusive lock and shrinks the exporter to 0 bytes (closing weakref reacquisition races),
        # 3) `atexit = False` prevents premature interpreter-shutdown finalization.
        # P0-R3-01: Hold a private unexposed `self._pin` memoryview export for the entire
        # slot lifetime so `slot.payload.release(); slot.payload.obj.clear()` (or any resize)
        # is rejected in C by `bytearray` (`ob_exports >= 1`), preventing short-slice heap over-reads.
        arr = _SlotByteArray(capacity)
        pin = memoryview(arr)
        mv = memoryview(arr)
        self._arr: Optional[_SlotByteArray] = arr
        self._pin: Optional[memoryview] = pin
        self._mv: Optional[memoryview] = mv
        self._finalizer = weakref.finalize(arr, _on_slot_arr_finalized, decoder, slot_id)
        self._finalizer.atexit = False

    @property
    def slot_id(self) -> int:
        _check_owner_pid(self._owner_pid, "ReservedSlot")
        return self._slot_id

    @property
    def capacity(self) -> int:
        _check_owner_pid(self._owner_pid, "ReservedSlot")
        return self._capacity

    @property
    def payload(self) -> memoryview:
        _check_owner_pid(self._owner_pid, "ReservedSlot")
        with self._slot_lock:
            if self._committed or self._mv is None or self._pin is None:
                raise WirehairError(Result.INVALID_INPUT)
            return self._mv

    def commit(self, packet_id: int, data_bytes: int) -> bool:
        # P1-11 & P0-R3-01: Validate arguments, owner PID, and backing array length before
        # revoking or mutating slot state so failed commit() calls remain cleanly retryable.
        _check_owner_pid(self._owner_pid, "ReservedSlot")
        pid = _check_u32(packet_id)
        dbytes = _check_nonbool_int(data_bytes)
        with self._slot_lock:
            if self._committed or self._mv is None or self._pin is None or self._arr is None:
                raise WirehairError(Result.INVALID_INPUT)
            if (
                dbytes < 0
                or dbytes > self._capacity
                or dbytes != self._decoder._expected_packet_bytes(pid)
            ):
                raise WirehairError(Result.INVALID_SIZE)
            raw_ptr = self._decoder._enter_exclusive()
            lease_released = False
            try:
                if len(self._arr) != self._capacity:
                    raise WirehairError(Result.INVALID_SIZE)
                staged = bytes(self._arr[:dbytes])
                if len(staged) != dbytes:
                    raise WirehairError(Result.INVALID_SIZE)
                restored_mv, restored_pin = self._arr._revoke_views_atomic(self._mv, self._pin)
                if restored_pin is not None:
                    self._pin = restored_pin
                    self._mv = restored_mv
                    raise BufferError(
                        "cannot commit ReservedSlot while derived buffer exports remain open"
                    )
                self._finalizer.detach()
                self._committed = True
                self._pin = None
                self._mv = None
                self._arr = None
                lease_released = True
                if dbytes > 0:
                    ctypes.memmove(self._buf_addr, staged, len(staged))
                rc = _LIB.wirehair_v3_decoder_commit_slot(
                    raw_ptr,
                    self._slot_id,
                    pid,
                    dbytes,
                )
                if rc == Result.SUCCESS:
                    return True
                if rc == Result.NEED_MORE:
                    return False
                raise WirehairError(rc)
            finally:
                self._decoder._exit_exclusive(lease_delta=-1 if lease_released else 0)

    def release(self) -> None:
        _check_owner_pid(self._owner_pid, "ReservedSlot")
        with self._slot_lock:
            if self._committed or self._mv is None or self._pin is None or self._arr is None:
                return
            raw_ptr = self._decoder._try_enter_exclusive_for_release()
            lease_released = False
            try:
                # P0-R2-01 & P0-R3-01: Release private pin + payload view and revoke exporter
                # atomically AFTER acquiring decoder exclusivity (or under _cond when closing).
                if raw_ptr is None:
                    with self._decoder._cond:
                        restored_mv, restored_pin = self._arr._revoke_views_atomic(self._mv, self._pin)
                        if restored_pin is not None:
                            self._pin = restored_pin
                            self._mv = restored_mv
                            raise BufferError(
                                "cannot release ReservedSlot while derived buffer exports remain open"
                            )
                        self._finalizer.detach()
                        self._committed = True
                        self._pin = None
                        self._mv = None
                        self._arr = None
                        lease_released = True
                else:
                    restored_mv, restored_pin = self._arr._revoke_views_atomic(self._mv, self._pin)
                    if restored_pin is not None:
                        self._pin = restored_pin
                        self._mv = restored_mv
                        raise BufferError(
                            "cannot release ReservedSlot while derived buffer exports remain open"
                        )
                    self._finalizer.detach()
                    self._committed = True
                    self._pin = None
                    self._mv = None
                    self._arr = None
                    lease_released = True
                    _LIB.wirehair_v3_decoder_commit_slot(raw_ptr, self._slot_id, 0, 0)
            finally:
                if raw_ptr is not None:
                    self._decoder._exit_exclusive(lease_delta=-1 if lease_released else 0)
                elif lease_released:
                    self._decoder._release_lease_only()

    def __enter__(self) -> "ReservedSlot":
        _check_owner_pid(self._owner_pid, "ReservedSlot")
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.release()


class Decoder(_NonCopyableNativeMixin):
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
        self._owner_pid: int = os.getpid()
        self._cond = threading.Condition(threading.RLock())
        self._mutating: bool = False
        self._mutating_thread: Optional[int] = None
        self._storage_leases: int = 0
        self._abandoned_slots: list[int] = []
        self._closing: bool = False
        self._freed: bool = False

        self._raw: Optional[int] = None
        self._arena: Optional[int] = None
        self._ext_buf: Optional[int] = None
        self._ext_bytes: int = 0
        self._pool: Optional[int] = None
        self._desc = descriptor

        if not isinstance(descriptor, Descriptor):
            raise TypeError("descriptor must be a Descriptor")
        w_val = _check_workers(workers)
        extra_val = _check_u32(max_extra_repairs)
        isa_val = _normalize_isa_override(isa_override)

        try:
            if w_val > 1:
                pool = _LIB.wh3_py_pool_create(w_val)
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
                extra_val,
                isa_val,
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
        if not isinstance(descriptor, Descriptor):
            raise TypeError("descriptor must be a Descriptor")
        w_val = _check_workers(workers)
        extra_val = _check_u32(max_extra_repairs)
        isa_val = _normalize_isa_override(isa_override)
        ext_ptr = ARENA_ALIGNMENT if use_external_output else 0
        ext_bytes = (
            descriptor.block_count * descriptor.block_bytes
            if use_external_output
            else 0
        )
        raw_opts = _make_decoder_options(
            extra_val, isa_val, None, ext_ptr, ext_bytes, probe_workers=w_val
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

    def _expected_packet_bytes(self, packet_id: int) -> int:
        if packet_id + 1 == self._req.block_count:
            return self._req.final_block_bytes
        return self._req.block_bytes

    def _enter_exclusive(self) -> ctypes.c_void_p:
        _check_owner_pid(self._owner_pid, "Decoder")
        me = threading.get_ident()
        abandoned: list[int] = []
        with self._cond:
            if self._mutating and self._mutating_thread == me:
                raise RuntimeError("re-entrant Decoder operation")
            while self._mutating and not self._closing:
                self._cond.wait()
            if self._closing or not self._raw:
                raise WirehairError(Result.INVALID_INPUT)
            self._mutating = True
            self._mutating_thread = me
            raw_val = self._raw
            if self._abandoned_slots:
                abandoned = self._abandoned_slots
                self._abandoned_slots = []
        raw_ptr = ctypes.c_void_p(raw_val)
        for sid in abandoned:
            _LIB.wirehair_v3_decoder_commit_slot(raw_ptr, sid, 0, 0)
        return raw_ptr

    def _try_enter_exclusive_for_release(self) -> Optional[ctypes.c_void_p]:
        _check_owner_pid(self._owner_pid, "Decoder")
        me = threading.get_ident()
        with self._cond:
            if self._mutating and self._mutating_thread == me:
                raise RuntimeError("re-entrant Decoder operation")
            while self._mutating and not self._closing:
                self._cond.wait()
            if self._closing or not self._raw:
                return None
            self._mutating = True
            self._mutating_thread = me
            return ctypes.c_void_p(self._raw)

    def _exit_exclusive(self, *, lease_delta: int = 0) -> None:
        _check_owner_pid(self._owner_pid, "Decoder")
        do_free = False
        arena = ext_buf = pool = None
        with self._cond:
            self._mutating = False
            self._mutating_thread = None
            if lease_delta:
                self._storage_leases += lease_delta
            if (
                self._closing
                and not self._mutating
                and self._storage_leases == 0
                and not self._freed
            ):
                self._freed = True
                arena, ext_buf, pool = self._arena, self._ext_buf, self._pool
                self._arena = None
                self._ext_buf = None
                self._ext_bytes = 0
                self._pool = None
                do_free = True
            self._cond.notify_all()
        if do_free:
            _free_decoder_native(arena, ext_buf, pool)

    def _release_lease_only(self) -> None:
        _check_owner_pid(self._owner_pid, "Decoder")
        do_free = False
        arena = ext_buf = pool = None
        with self._cond:
            self._storage_leases -= 1
            if (
                self._closing
                and not self._mutating
                and self._storage_leases == 0
                and not self._freed
            ):
                self._freed = True
                arena, ext_buf, pool = self._arena, self._ext_buf, self._pool
                self._arena = None
                self._ext_buf = None
                self._ext_bytes = 0
                self._pool = None
                do_free = True
            self._cond.notify_all()
        if do_free:
            _free_decoder_native(arena, ext_buf, pool)

    def _on_abandoned_lease_finalized(self, slot_id: int) -> None:
        if os.getpid() != self._owner_pid:
            return
        do_free = False
        arena = ext_buf = pool = None
        with self._cond:
            if not self._closing and self._raw:
                self._abandoned_slots.append(slot_id)
            self._storage_leases -= 1
            if (
                self._closing
                and not self._mutating
                and self._storage_leases == 0
                and not self._freed
            ):
                self._freed = True
                arena, ext_buf, pool = self._arena, self._ext_buf, self._pool
                self._arena = None
                self._ext_buf = None
                self._ext_bytes = 0
                self._pool = None
                do_free = True
            self._cond.notify_all()
        if do_free:
            _free_decoder_native(arena, ext_buf, pool)

    def close(self) -> None:
        _check_owner_pid(self._owner_pid, "Decoder")
        do_free = False
        arena = ext_buf = pool = None
        with self._cond:
            self._closing = True
            self._raw = None
            self._abandoned_slots.clear()
            if not self._mutating and self._storage_leases == 0 and not self._freed:
                self._freed = True
                arena, ext_buf, pool = self._arena, self._ext_buf, self._pool
                self._arena = None
                self._ext_buf = None
                self._ext_bytes = 0
                self._pool = None
                do_free = True
            self._cond.notify_all()
        if do_free:
            _free_decoder_native(arena, ext_buf, pool)

    def __enter__(self) -> "Decoder":
        _check_owner_pid(self._owner_pid, "Decoder")
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            if getattr(self, "_owner_pid", None) != os.getpid():
                return
            self.close()
        except Exception:
            pass

    @property
    def descriptor(self) -> Descriptor:
        _check_owner_pid(self._owner_pid, "Decoder")
        return self._desc

    @property
    def info(self) -> Requirements:
        _check_owner_pid(self._owner_pid, "Decoder")
        return self._req

    def push_packet(self, packet_id: int, data: bytes | bytearray | memoryview) -> bool:
        _check_owner_pid(self._owner_pid, "Decoder")
        pid = _check_u32(packet_id)
        ptr, n, _keep = _as_readable_buffer(data)
        if n > 0xFFFFFFFF:
            raise WirehairError(Result.INVALID_SIZE)
        raw_ptr = self._enter_exclusive()
        try:
            rc = _LIB.wirehair_v3_decoder_push_packet(
                raw_ptr,
                pid,
                ptr,
                n,
            )
        finally:
            self._exit_exclusive()
        if rc == Result.SUCCESS:
            return True
        if rc == Result.NEED_MORE:
            return False
        raise WirehairError(rc)

    def reserve_slot(self) -> ReservedSlot:
        raw_ptr = self._enter_exclusive()
        leased = False
        try:
            slot = ctypes.c_uint32(0)
            buf = ctypes.c_void_p(0)
            cap = ctypes.c_uint32(0)
            _check(
                _LIB.wirehair_v3_decoder_reserve_slot(
                    raw_ptr,
                    ctypes.byref(slot),
                    ctypes.byref(buf),
                    ctypes.byref(cap),
                )
            )
            addr = int(buf.value or 0)
            if not addr:
                raise WirehairError(Result.INVALID_INPUT)
            try:
                res = ReservedSlot(self, int(slot.value), addr, int(cap.value))
            except BaseException:
                _LIB.wirehair_v3_decoder_commit_slot(raw_ptr, int(slot.value), 0, 0)
                raise
            leased = True
            return res
        finally:
            self._exit_exclusive(lease_delta=1 if leased else 0)

    def try_decode(self) -> bool:
        raw_ptr = self._enter_exclusive()
        try:
            rc = _LIB.wirehair_v3_decoder_try_decode(raw_ptr)
        finally:
            self._exit_exclusive()
        if rc == Result.SUCCESS:
            return True
        if rc == Result.NEED_MORE:
            return False
        raise WirehairError(rc)

    def recover_into(self, out_buf: bytearray | memoryview) -> int:
        """Recover full decoded message into `out_buf` (GIL-free; caller must hold exclusive access to `out_buf`)."""
        _check_owner_pid(self._owner_pid, "Decoder")
        ptr, cap, _keep = _as_writable_buffer(out_buf)
        written = ctypes.c_uint64(0)
        raw_ptr = self._enter_exclusive()
        try:
            _check(
                _LIB.wirehair_v3_decoder_recover(
                    raw_ptr,
                    ptr,
                    cap,
                    ctypes.byref(written),
                )
            )
        finally:
            self._exit_exclusive()
        return int(written.value)

    def recover(self) -> bytes:
        _check_owner_pid(self._owner_pid, "Decoder")
        if self._closing or not self._raw:
            raise WirehairError(Result.INVALID_INPUT)
        buf = bytearray(self._desc.message_bytes)
        n = self.recover_into(buf)
        return bytes(buf[:n])

    def external_output_bytes(self) -> bytes:
        """Verify in-place external output decode and return the decoded bytes."""
        _check_owner_pid(self._owner_pid, "Decoder")
        written = ctypes.c_uint64(0)
        raw_ptr = self._enter_exclusive()
        try:
            if not self._ext_buf:
                raise WirehairError(Result.INVALID_INPUT)
            _check(
                _LIB.wirehair_v3_decoder_recover(
                    raw_ptr,
                    ctypes.c_void_p(self._ext_buf),
                    self._ext_bytes,
                    ctypes.byref(written),
                )
            )
            n = int(written.value)
            return ctypes.string_at(self._ext_buf, n)
        finally:
            self._exit_exclusive()

    def recover_block_into(self, block_id: int, out_buf: bytearray | memoryview) -> int:
        """Recover a single systematic block `block_id < K` into `out_buf` (GIL-free; caller must hold exclusive access to `out_buf`)."""
        _check_owner_pid(self._owner_pid, "Decoder")
        bid = _check_u32(block_id)
        ptr, cap, _keep = _as_writable_buffer(out_buf)
        written = ctypes.c_uint32(0)
        raw_ptr = self._enter_exclusive()
        try:
            _check(
                _LIB.wirehair_v3_decoder_recover_block(
                    raw_ptr,
                    bid,
                    ptr,
                    min(cap, 0xFFFFFFFF),
                    ctypes.byref(written),
                )
            )
        finally:
            self._exit_exclusive()
        return int(written.value)

    def recover_block(self, block_id: int) -> bytes:
        _check_owner_pid(self._owner_pid, "Decoder")
        bid = _check_u32(block_id)
        if self._closing or not self._raw:
            raise WirehairError(Result.INVALID_INPUT)
        cap = (
            self._req.final_block_bytes
            if bid == self._req.block_count - 1
            else self._req.block_bytes
        )
        buf = bytearray(cap)
        n = self.recover_block_into(bid, buf)
        return bytes(buf[:n])
