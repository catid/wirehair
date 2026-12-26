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
from typing import NoReturn, Optional

from ._slot_buffer import _SlotBuffer
from ._ffi import (
    WIREHAIR_V3_ARENA_ALIGNMENT as ARENA_ALIGNMENT,
    WIREHAIR_V3_DESCRIPTOR_BYTES as DESCRIPTOR_BYTES,
    WIREHAIR_V3_ENCODING_VERSION as ENCODING_VERSION,
    WIREHAIR_V3_MAX_BLOCK_BYTES as MAX_BLOCK_BYTES,
    WIREHAIR_V3_MAX_BLOCKS as MAX_BLOCKS,
    WIREHAIR_V3_MAX_WORKERS as MAX_WORKERS,
    WIREHAIR_V3_MIN_BLOCK_BYTES as MIN_BLOCK_BYTES,
    WIREHAIR_V3_MIN_BLOCKS as MIN_BLOCKS,
    WIREHAIR_V3_PROFILE_DEFAULT as PROFILE_DEFAULT,
    WirehairV3DecoderOptions,
    WirehairV3Descriptor,
    WirehairV3EncoderOptions,
    WirehairV3Exec,
    WirehairV3PlanOptions,
    WirehairV3PlanRequirements,
    WirehairV3Requirements,
    load_library,
    load_support,
)

__all__ = [
    "ARENA_ALIGNMENT",
    "DEFAULT_MAX_DECODER_MEMORY_BYTES",
    "DESCRIPTOR_BYTES",
    "ENCODING_VERSION",
    "MAX_BLOCK_BYTES",
    "MAX_BLOCKS",
    "MAX_WORKERS",
    "MIN_BLOCK_BYTES",
    "MIN_BLOCKS",
    "PROFILE_DEFAULT",
    "Result",
    "Regime",
    "ThreadPool",
    "external_output_bytes",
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
_SUPPORT = load_support()

DEFAULT_MAX_DECODER_MEMORY_BYTES: int = (
    (1 << 32) if ctypes.sizeof(ctypes.c_void_p) >= 8 else (1 << 30)
)


class Result(IntEnum):
    SUCCESS = 0
    NEED_MORE = 1
    INVALID_INPUT = 2
    INVALID_SIZE = 3
    UNSUPPORTED_VERSION = 4
    UNSUPPORTED_PROFILE = 5
    CORRUPT_PAYLOAD = 6
    BUFFER_TOO_SMALL = 7
    UNALIGNED_ARENA = 8
    POOL_FULL = 9
    DUPLICATE_CONFLICT = 10
    BAD_SEED = 11
    NOT_READY = 12
    UNSUPPORTED_ISA = 13


class Regime(IntEnum):
    PC16 = 0
    PC32 = 1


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
    NEON_SHA3 = 9
    WASM_SIMD128 = 10


def _check_nonbool_int(value: int) -> int:
    if isinstance(value, bool):
        raise TypeError("boolean value is not a valid integer parameter")
    idx = operator.index(value)
    return idx if type(idx) is int else int.__int__(idx)


def result_string(code: int) -> str:
    if isinstance(code, bool):
        return "WirehairV3_Unknown"
    try:
        idx = operator.index(code)
        ival = idx if type(idx) is int else int.__int__(idx)
    except TypeError:
        return "WirehairV3_Unknown"
    if ival < int(Result.SUCCESS) or ival > int(Result.UNSUPPORTED_ISA):
        return "WirehairV3_Unknown"
    raw = _LIB.wirehair_v3_result_string(ival)
    return raw.decode("ascii") if raw else "WirehairV3_Unknown"


def active_isa_name(isa_override: IsaOverride = IsaOverride.AUTO) -> Optional[str]:
    ival = _check_nonbool_int(isa_override)
    if ival < int(IsaOverride.AUTO) or ival > int(IsaOverride.WASM_SIMD128):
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


class _PoolHandle:
    """Each bound codec retains this handle through its last native call."""

    def __init__(self, workers: int):
        self.ptr = _SUPPORT.wh3_py_pool_create(workers) if workers > 1 else None
        if workers > 1 and not self.ptr:
            raise OSError("failed to create Wirehair V3 native worker pool")

    def __del__(self):
        if getattr(self, "ptr", None):
            _SUPPORT.wh3_py_pool_destroy(self.ptr)


class ThreadPool(_NonCopyableNativeMixin):
    """Shared synchronous worker pool. Close prevents new bindings."""

    def __init__(self, workers: int):
        self._owner_pid = os.getpid()
        self._workers = _check_workers(workers)
        if not self._workers:
            raise WirehairError(Result.INVALID_INPUT)
        self._handle: Optional[_PoolHandle] = _PoolHandle(self._workers)

    def close(self) -> None:
        _check_owner_pid(self._owner_pid, "ThreadPool")
        self._handle = None

    def __enter__(self) -> ThreadPool:
        _check_owner_pid(self._owner_pid, "ThreadPool")
        return self

    def __exit__(self, *args) -> None:
        self.close()


def _worker_count(workers: int, pool: Optional[ThreadPool]) -> int:
    workers = _check_workers(workers)
    if pool is None:
        return workers
    if not isinstance(pool, ThreadPool):
        raise TypeError("pool must be a ThreadPool")
    _check_owner_pid(pool._owner_pid, "ThreadPool")
    if workers not in (1, pool._workers):
        raise WirehairError(Result.INVALID_INPUT)
    return pool._workers


def _bind_pool(workers: int, pool: Optional[ThreadPool]) -> Optional[_PoolHandle]:
    if pool is None:
        return _PoolHandle(workers) if workers > 1 else None
    handle = pool._handle
    if handle is None:
        raise WirehairError(Result.INVALID_INPUT)
    return handle


def external_output_bytes(message_bytes: int, block_bytes: int) -> int:
    """Return padded output bytes, or zero for invalid geometry."""
    return _LIB.wirehair_v3_external_output_bytes(_check_u64(message_bytes), _check_u32(block_bytes))


def _make_encoder_options(
    isa_override: IsaOverride,
    pool_ptr: Optional[int],
    probe_workers: int = 1,
) -> WirehairV3EncoderOptions:
    isa = _normalize_isa_override(isa_override)
    opts = WirehairV3EncoderOptions()
    opts.isa_override = int(isa)
    if pool_ptr:
        _SUPPORT.wh3_py_pool_exec(ctypes.c_void_p(pool_ptr), ctypes.byref(opts.exec))
    elif probe_workers > 1:
        _SUPPORT.wh3_py_probe_exec(int(probe_workers), ctypes.byref(opts.exec))
    else:
        opts.exec = WirehairV3Exec(0, 0, 1)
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
    opts.max_extra_repairs = extra
    opts.isa_override = int(isa)
    opts.external_output_buf = ctypes.c_void_p(ext_ptr)
    opts.external_output_bytes = int(ext_bytes)
    if pool_ptr:
        _SUPPORT.wh3_py_pool_exec(ctypes.c_void_p(pool_ptr), ctypes.byref(opts.exec))
    elif probe_workers > 1:
        _SUPPORT.wh3_py_probe_exec(int(probe_workers), ctypes.byref(opts.exec))
    else:
        opts.exec = WirehairV3Exec(0, 0, 1)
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
    opts.isa_override = int(isa)
    opts.prefix_repair_cache = p_cache
    if pool_ptr:
        _SUPPORT.wh3_py_pool_exec(ctypes.c_void_p(pool_ptr), ctypes.byref(opts.exec))
    elif probe_workers > 1:
        _SUPPORT.wh3_py_probe_exec(int(probe_workers), ctypes.byref(opts.exec))
    else:
        opts.exec = WirehairV3Exec(0, 0, 1)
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
        pool: Optional[ThreadPool] = None,
    ) -> None:
        self._owner_pid: int = os.getpid()
        self._lock = threading.RLock()
        self._raw: Optional[int] = None
        self._arena: Optional[int] = None
        self._refs: int = 1
        self._closed: bool = False

        w_val = _worker_count(workers, pool)
        p_id = _check_u64(profile_id)
        k_val = _check_u32(block_count)
        s_val = _check_u32(seed)
        isa_val = _normalize_isa_override(isa_override)
        p_cache = _check_u32(prefix_repair_cache)

        pool_ref = _bind_pool(w_val, pool)
        try:
            pool_ptr = pool_ref.ptr if pool_ref else None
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

            arena = _SUPPORT.wh3_py_aligned_alloc(self._req.arena_alignment, self._req.arena_bytes)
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
            del pool_ref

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
        pool: Optional[ThreadPool] = None,
    ) -> PlanRequirements:
        w_val = _worker_count(workers, pool)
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
            _SUPPORT.wh3_py_aligned_free(ctypes.c_void_p(arena_to_free))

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
        isa_override: IsaOverride = IsaOverride.AUTO,
        workers: int = 1,
        pool: Optional[ThreadPool] = None,
    ) -> "Encoder":
        _check_owner_pid(self._owner_pid, "EncoderPlan")
        return Encoder(
            descriptor,
            message,
            isa_override=isa_override,
            workers=workers,
            pool=pool,
            plan=self,
        )


def _free_encoder_native(
    arena: Optional[int],
    pool: Optional[_PoolHandle],
    plan_ref: Optional[EncoderPlan],
) -> None:
    if arena:
        _SUPPORT.wh3_py_aligned_free(ctypes.c_void_p(arena))
    del pool
    if plan_ref is not None:
        plan_ref._release_ref()


class Encoder(_NonCopyableNativeMixin):
    """Wirehair V3 encoder backed by a 64-byte-aligned native arena."""

    def __init__(
        self,
        descriptor: Descriptor,
        message: bytes | bytearray | memoryview,
        *,
        isa_override: IsaOverride = IsaOverride.AUTO,
        workers: int = 1,
        pool: Optional[ThreadPool] = None,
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
        self._pool: Optional[_PoolHandle] = None
        self._plan_ref: Optional[EncoderPlan] = None
        self._desc = descriptor

        if not isinstance(descriptor, Descriptor):
            raise TypeError("descriptor must be a Descriptor")
        if plan is not None:
            if not isinstance(plan, EncoderPlan):
                raise TypeError("plan must be an EncoderPlan")
            _check_owner_pid(plan._owner_pid, "EncoderPlan")

        w_val = _worker_count(workers, pool)
        isa_val = _normalize_isa_override(isa_override)

        msg_ptr, msg_len, _keep = _as_readable_buffer(message)
        if msg_len != descriptor.message_bytes:
            raise WirehairError(Result.INVALID_SIZE)

        try:
            self._pool = _bind_pool(w_val, pool)

            plan_raw_ptr: Optional[int] = None
            if plan is not None:
                plan_raw_ptr = plan._retain()
                self._plan_ref = plan

            raw_opts = _make_encoder_options(isa_val, self._pool.ptr if self._pool else None)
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

            arena = _SUPPORT.wh3_py_aligned_alloc(self._req.arena_alignment, self._req.arena_bytes)
            if not arena:
                raise MemoryError("failed to allocate Wirehair V3 encoder arena")
            self._arena = int(arena)

            enc_out = ctypes.c_void_p(0)
            if plan_raw_ptr is not None:
                _check(
                    _LIB.wirehair_v3_encoder_init_with_plan(
                        ctypes.c_void_p(plan_raw_ptr),
                        ctypes.byref(descriptor._raw),
                        msg_ptr,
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
                        msg_ptr,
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
        isa_override: IsaOverride = IsaOverride.AUTO,
        workers: int = 1,
        pool: Optional[ThreadPool] = None,
    ) -> "Encoder":
        if not isinstance(plan, EncoderPlan):
            raise TypeError("plan must be an EncoderPlan")
        _check_owner_pid(plan._owner_pid, "EncoderPlan")
        return cls(
            descriptor,
            message,
            isa_override=isa_override,
            workers=workers,
            pool=pool,
            plan=plan,
        )

    @classmethod
    def requirements(
        cls,
        descriptor: Descriptor,
        *,
        isa_override: IsaOverride = IsaOverride.AUTO,
        workers: int = 1,
        pool: Optional[ThreadPool] = None,
        plan: Optional[EncoderPlan] = None,
    ) -> Requirements:
        if not isinstance(descriptor, Descriptor):
            raise TypeError("descriptor must be a Descriptor")
        if plan is not None:
            if not isinstance(plan, EncoderPlan):
                raise TypeError("plan must be an EncoderPlan")
            _check_owner_pid(plan._owner_pid, "EncoderPlan")
        w_val = _worker_count(workers, pool)
        isa_val = _normalize_isa_override(isa_override)
        raw_opts = _make_encoder_options(isa_val, None, probe_workers=w_val)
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
        arena = pool = None
        plan_ref: Optional[EncoderPlan] = None
        with self._cond:
            self._readers -= 1
            if self._readers == 0:
                if self._closing and not self._mutating and not self._freed:
                    self._freed = True
                    arena, pool, plan_ref = (
                        self._arena,
                        self._pool,
                        self._plan_ref,
                    )
                    self._arena = None
                    self._pool = None
                    self._plan_ref = None
                    do_free = True
                self._cond.notify_all()
        if do_free:
            _free_encoder_native(arena, pool, plan_ref)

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
        arena = pool = None
        plan_ref: Optional[EncoderPlan] = None
        with self._cond:
            self._mutating = False
            self._mutating_thread = None
            if self._closing and self._readers == 0 and not self._freed:
                self._freed = True
                arena, pool, plan_ref = (
                    self._arena,
                    self._pool,
                    self._plan_ref,
                )
                self._arena = None
                self._pool = None
                self._plan_ref = None
                do_free = True
            self._cond.notify_all()
        if do_free:
            _free_encoder_native(arena, pool, plan_ref)

    def close(self) -> None:
        _check_owner_pid(self._owner_pid, "Encoder")
        do_free = False
        arena = pool = None
        plan_ref: Optional[EncoderPlan] = None
        with self._cond:
            self._closing = True
            self._raw = None
            if not self._mutating and self._readers == 0 and not self._freed:
                self._freed = True
                arena, pool, plan_ref = (
                    self._arena,
                    self._pool,
                    self._plan_ref,
                )
                self._arena = None
                self._pool = None
                self._plan_ref = None
                do_free = True
            self._cond.notify_all()
        if do_free:
            _free_encoder_native(arena, pool, plan_ref)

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

    def emit_packet_into(self, packet_id: int, out_buf: bytearray | memoryview) -> int:
        """Emit systematic or repair `packet_id` into `out_buf` (GIL-free; caller must hold exclusive access to `out_buf`)."""
        _check_owner_pid(self._owner_pid, "Encoder")
        pid = _check_u32(packet_id)
        _keep: object = None
        raw_ptr = 0
        try:
            ptr, cap, _keep = _as_writable_buffer(out_buf)
            written = ctypes.c_uint32(0)
            raw_ptr = self._enter_shared()
            _check(
                _LIB.wirehair_v3_encoder_emit_packet(
                    raw_ptr,
                    pid,
                    ptr,
                    min(cap, 0xFFFFFFFF),
                    ctypes.byref(written),
                )
            )
            return int(written.value)
        finally:
            if raw_ptr:
                self._exit_shared()
            _keep = None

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
        return bytes(memoryview(buf)[:n])

    def emit_repair_into(self, repair_id: int, out_buf: bytearray | memoryview) -> int:
        """Emit repair packet `repair_id >= K` into `out_buf` (GIL-free; caller must hold exclusive access to `out_buf`)."""
        _check_owner_pid(self._owner_pid, "Encoder")
        rid = _check_u32(repair_id)
        _keep: object = None
        raw_ptr = 0
        try:
            ptr, cap, _keep = _as_writable_buffer(out_buf)
            written = ctypes.c_uint32(0)
            raw_ptr = self._enter_shared()
            _check(
                _LIB.wirehair_v3_encoder_emit_repair(
                    raw_ptr,
                    rid,
                    ptr,
                    min(cap, 0xFFFFFFFF),
                    ctypes.byref(written),
                )
            )
            return int(written.value)
        finally:
            if raw_ptr:
                self._exit_shared()
            _keep = None

    def emit_repair(self, repair_id: int) -> bytes:
        _check_owner_pid(self._owner_pid, "Encoder")
        rid = _check_u32(repair_id)
        if self._closing or not self._raw:
            raise WirehairError(Result.INVALID_INPUT)
        buf = bytearray(self._req.block_bytes)
        n = self.emit_repair_into(rid, buf)
        return bytes(memoryview(buf)[:n])

    def _emit_strided(self, first, ids, count, out_buf, stride_bytes):
        keep: object = None
        keep_ids: object = None
        raw = self._enter_shared()
        try:
            stride = _check_nonbool_int(stride_bytes) or self._desc.block_bytes
            if stride < self._desc.block_bytes or stride > ctypes.c_size_t(-1).value:
                raise WirehairError(Result.INVALID_SIZE)
            dst, n, keep = _as_writable_buffer(out_buf)
            if count and stride > ctypes.c_size_t(-1).value // count:
                raise WirehairError(Result.INVALID_SIZE)
            if count and stride > n // count:
                raise WirehairError(Result.BUFFER_TOO_SMALL)
            if ids is None:
                _check(_LIB.wirehair_v3_encoder_emit_range(raw, first, count, dst, stride))
            else:
                ptr, _, keep_ids = _as_readable_buffer(ids)
                if ptr.value and ptr.value % ctypes.alignment(ctypes.c_uint32):
                    raise WirehairError(Result.INVALID_INPUT)
                _check(_LIB.wirehair_v3_encoder_emit_repairs(raw, ptr, count, dst, stride))
        finally:
            self._exit_shared()
            keep = None
            keep_ids = None

    def emit_range_into(self, first_repair_id: int, count: int, out_buf, stride_bytes: int = 0) -> None:
        """Write consecutive repairs. Zero stride packs the blocks."""
        self._emit_strided(_check_u32(first_repair_id), None, _check_u32(count), out_buf, stride_bytes)

    def emit_repairs_into(self, repair_ids, out_buf, stride_bytes: int = 0) -> None:
        """Pass contiguous native uint32 IDs (array('I')) directly to C.

        Keep the ID and destination buffers exclusively accessible until return.
        """
        native_u32_fmts = (
            ("I", "@I", "=I", "<I", "L", "@L", "=L", "<L")
            if sys.byteorder == "little"
            else ("I", "@I", "=I", ">I", "L", "@L", "=L", ">L")
        )
        with memoryview(repair_ids) as ids:
            if (ids.ndim != 1 or not ids.c_contiguous or ids.itemsize != 4
                    or ids.format not in native_u32_fmts):
                raise TypeError("repair_ids must be a contiguous native uint32 buffer")
            self._emit_strided(0, ids, _check_u32(len(ids)), out_buf, stride_bytes)


def _free_decoder_native(
    arena: Optional[int],
    ext_buf: Optional[int],
    pool: Optional[_PoolHandle],
) -> None:
    if arena:
        _SUPPORT.wh3_py_aligned_free(ctypes.c_void_p(arena))
    if ext_buf:
        _SUPPORT.wh3_py_aligned_free(ctypes.c_void_p(ext_buf))
    del pool


def _on_slot_arr_finalized(
    decoder: "Decoder", slot_id: int, lease_state: list[bool]
) -> None:
    """Non-blocking GC finalizer invoked only when an uncommitted ReservedSlot and
    all derived memoryview slices on its staging buffer have been collected."""
    if lease_state[0]:
        return
    lease_state[0] = True
    decoder._on_abandoned_lease_finalized(slot_id)


class ReservedSlot(_NonCopyableNativeMixin):
    """Receive slot reserved from Decoder.reserve_slot() backed by fixed-size revocable staging storage."""

    def __init__(self, decoder: "Decoder", slot_id: int, buf_addr: int, capacity: int) -> None:
        self._owner_pid: int = os.getpid()
        self._slot_lock = threading.RLock()
        self._op_thread: Optional[int] = None
        self._decoder = decoder
        self._slot_id = slot_id
        self._buf_addr = buf_addr
        self._capacity = capacity
        self._committed = False
        # P0-R2-01, P0-R3-01, P1-R5-01 & P1-R5-02: Back `slot.payload` with a fixed-size,
        # non-resizable, capability-guarded C-API Py_buffer exporter (`_SlotBuffer`) so:
        # 1) `slot.payload` never aliases native decoder buffers relocated during `try_decode()`,
        # 2) no resize method exists anywhere in C or Python (immune to CPython 3.14 `bytearray.resize()`
        #    and unbound `bytearray.clear`/`pop` escapes both before and after revocation),
        # 3) `revoke_and_snapshot()` executes GIL-atomically in C with zero Python locks/callbacks,
        #    verifying `exports == 0`, snapshotting immutable `bytes`, and permanently revoking,
        # 4) `atexit = False` prevents premature interpreter-shutdown finalization.
        token = object()
        buf = _SlotBuffer(capacity, token)
        mv = memoryview(buf)
        lease_state = [False]
        self._token: Optional[object] = token
        self._buf: Optional[_SlotBuffer] = buf
        self._mv: Optional[memoryview] = mv
        self._lease_state: list[bool] = lease_state
        self._finalizer = weakref.finalize(
            buf, _on_slot_arr_finalized, decoder, slot_id, lease_state
        )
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
            if self._committed or self._mv is None or self._buf is None:
                raise WirehairError(Result.INVALID_INPUT)
            return self._mv

    def commit(self, packet_id: int, data_bytes: int) -> bool:
        # P1-11 & P0-R3-01: Normalize/validate arguments outside `_slot_lock` so reentrant
        # `__index__()` callbacks cannot self-deadlock during validation. A wrong length retires the slot.
        _check_owner_pid(self._owner_pid, "ReservedSlot")
        pid = _check_u32(packet_id)
        dbytes = _check_nonbool_int(data_bytes)
        with self._slot_lock:
            if (
                self._committed
                or self._mv is None
                or self._buf is None
                or self._token is None
                or self._decoder._closing
                or not self._decoder._raw
            ):
                raise WirehairError(Result.INVALID_INPUT)
        if dbytes != self._decoder._expected_packet_bytes(pid):
            self.abort()
            raise WirehairError(Result.INVALID_SIZE)
        # Keep references to revoked/replaced views & exporter until AFTER releasing `_slot_lock`
        # and decoder locks so user weakref callbacks on `slot.payload` or `slot.payload.obj`
        # calling `slot.abort()` / `slot.commit()` never self-deadlock.
        old_mv: Optional[memoryview] = None
        old_buf: Optional[_SlotBuffer] = None
        me = threading.get_ident()
        try:
            with self._slot_lock:
                if self._op_thread == me:
                    raise RuntimeError("re-entrant ReservedSlot operation")
                self._op_thread = me
                try:
                    if self._committed or self._mv is None or self._buf is None or self._token is None:
                        raise WirehairError(Result.INVALID_INPUT)
                    raw_ptr = self._decoder._enter_exclusive()
                    lease_released = False
                    try:
                        if len(self._buf) != self._capacity:
                            raise WirehairError(Result.INVALID_SIZE)
                        old_mv = self._mv
                        old_buf = self._buf
                        revoked, payload_or_mv = old_buf.revoke_and_snapshot(
                            self._token, old_mv, dbytes
                        )
                        if not revoked:
                            self._mv = payload_or_mv
                            raise BufferError(
                                "cannot commit ReservedSlot while derived buffer exports remain open"
                            )
                        # Zero allocations or fallible calls between C revocation and lease retirement (P2-R6-03).
                        # `_lease_state[0] = True` guarantees exactly-once retirement even if `detach()` hits MemoryError.
                        self._lease_state[0] = True
                        self._committed = True
                        self._mv = None
                        self._buf = None
                        self._token = None
                        lease_released = True
                        try:
                            self._finalizer.detach()
                        except BaseException:
                            pass
                        staged: bytes = payload_or_mv
                        if len(staged) != dbytes:
                            raise WirehairError(Result.INVALID_SIZE)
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
                finally:
                    self._op_thread = None
        finally:
            old_mv = None
            old_buf = None

    def abort(self) -> None:
        _check_owner_pid(self._owner_pid, "ReservedSlot")
        old_mv: Optional[memoryview] = None
        old_buf: Optional[_SlotBuffer] = None
        me = threading.get_ident()
        try:
            with self._slot_lock:
                if self._op_thread == me:
                    raise RuntimeError("re-entrant ReservedSlot operation")
                self._op_thread = me
                try:
                    if self._committed or self._mv is None or self._buf is None or self._token is None:
                        return
                    raw_ptr = self._decoder._try_enter_exclusive_for_release()
                    lease_released = False
                    try:
                        # P0-R2-01, P0-R3-01 & P1-R5-02: Revoke payload view and staging exporter
                        # GIL-atomically in C AFTER acquiring decoder exclusivity (or under _cond when closing).
                        old_mv = self._mv
                        old_buf = self._buf
                        if raw_ptr is None:
                            with self._decoder._cond:
                                revoked, restored_mv = old_buf.revoke_and_snapshot(
                                    self._token, old_mv, -1
                                )
                                if not revoked:
                                    self._mv = restored_mv
                                    raise BufferError(
                                        "cannot release ReservedSlot while derived buffer exports remain open"
                                    )
                                self._lease_state[0] = True
                                self._committed = True
                                self._mv = None
                                self._buf = None
                                self._token = None
                                lease_released = True
                                try:
                                    self._finalizer.detach()
                                except BaseException:
                                    pass
                        else:
                            revoked, restored_mv = old_buf.revoke_and_snapshot(
                                self._token, old_mv, -1
                            )
                            if not revoked:
                                self._mv = restored_mv
                                raise BufferError(
                                    "cannot release ReservedSlot while derived buffer exports remain open"
                                )
                            self._lease_state[0] = True
                            self._committed = True
                            self._mv = None
                            self._buf = None
                            self._token = None
                            lease_released = True
                            try:
                                self._finalizer.detach()
                            except BaseException:
                                pass
                            _LIB.wirehair_v3_decoder_abort_slot(raw_ptr, self._slot_id)
                    finally:
                        if raw_ptr is not None:
                            self._decoder._exit_exclusive(lease_delta=-1 if lease_released else 0)
                        elif lease_released:
                            self._decoder._release_lease_only()
                finally:
                    self._op_thread = None
        finally:
            old_mv = None
            old_buf = None

    def __enter__(self) -> "ReservedSlot":
        _check_owner_pid(self._owner_pid, "ReservedSlot")
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.abort()


class Decoder(_NonCopyableNativeMixin):
    """Wirehair V3 decoder backed by a 64-byte-aligned native arena."""

    def __init__(
        self,
        descriptor: Descriptor,
        *,
        max_extra_repairs: int = 16,
        isa_override: IsaOverride = IsaOverride.AUTO,
        workers: int = 1,
        pool: Optional[ThreadPool] = None,
        use_external_output: bool = False,
        max_memory_bytes: Optional[int] = DEFAULT_MAX_DECODER_MEMORY_BYTES,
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
        self._pool: Optional[_PoolHandle] = None
        self._desc = descriptor

        if not isinstance(descriptor, Descriptor):
            raise TypeError("descriptor must be a Descriptor")
        w_val = _worker_count(workers, pool)
        extra_val = _check_u32(max_extra_repairs)
        isa_val = _normalize_isa_override(isa_override)
        max_mem_val: Optional[int] = None
        if max_memory_bytes is not None:
            max_mem_val = _check_nonbool_int(max_memory_bytes)
            if max_mem_val < 0:
                raise WirehairError(Result.INVALID_SIZE)

        try:
            self._pool = _bind_pool(w_val, pool)
            ext_bytes_req = (descriptor.block_count * descriptor.block_bytes) if use_external_output else 0
            raw_opts = _make_decoder_options(
                extra_val,
                isa_val,
                self._pool.ptr if self._pool else None,
                0,
                0,
            )
            raw_opts.use_external_output = int(bool(use_external_output))
            raw_req = WirehairV3Requirements()
            _check(
                _LIB.wirehair_v3_decoder_requirements(
                    ctypes.byref(descriptor._raw),
                    ctypes.byref(raw_opts),
                    ctypes.byref(raw_req),
                )
            )
            self._req = Requirements._from_raw(raw_req)
            if max_mem_val is not None and (self._req.arena_bytes + ext_bytes_req) > max_mem_val:
                raise WirehairError(Result.INVALID_SIZE)
            if self._req.arena_bytes > ctypes.c_size_t(-1).value or ext_bytes_req > ctypes.c_size_t(-1).value:
                raise MemoryError("requested Wirehair V3 decoder memory exceeds address space")

            if use_external_output:
                ext_ptr = _SUPPORT.wh3_py_aligned_alloc(ARENA_ALIGNMENT, ext_bytes_req)
                if not ext_ptr:
                    raise MemoryError("failed to allocate external output buffer")
                self._ext_buf = int(ext_ptr)
                self._ext_bytes = ext_bytes_req
                raw_opts.external_output_buf = ctypes.c_void_p(self._ext_buf)
                raw_opts.external_output_bytes = self._ext_bytes

            arena = _SUPPORT.wh3_py_aligned_alloc(self._req.arena_alignment, self._req.arena_bytes)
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
        pool: Optional[ThreadPool] = None,
        use_external_output: bool = False,
    ) -> Requirements:
        if not isinstance(descriptor, Descriptor):
            raise TypeError("descriptor must be a Descriptor")
        w_val = _worker_count(workers, pool)
        extra_val = _check_u32(max_extra_repairs)
        isa_val = _normalize_isa_override(isa_override)
        raw_opts = _make_decoder_options(
            extra_val, isa_val, None, 0, 0, probe_workers=w_val
        )
        raw_opts.use_external_output = int(use_external_output)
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
            _LIB.wirehair_v3_decoder_abort_slot(raw_ptr, sid)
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
        if os.getpid() != self._owner_pid:
            return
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
                _LIB.wirehair_v3_decoder_abort_slot(raw_ptr, int(slot.value))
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

    def message_view(self) -> memoryview:
        """Read-only view. Derived views retain storage even after close()."""
        raw = self._enter_exclusive()
        leased = False
        try:
            ptr, size = ctypes.c_void_p(), ctypes.c_uint64()
            _check(_LIB.wirehair_v3_decoder_message_view(raw, ctypes.byref(ptr), ctypes.byref(size)))
            backing = (ctypes.c_ubyte * size.value).from_address(ptr.value)
            view = memoryview(backing).cast("B").toreadonly()
            fin = weakref.finalize(backing, self._release_lease_only)
            fin.atexit = False
            leased = True
            return view
        finally:
            self._exit_exclusive(lease_delta=int(leased))

    def recover_into(self, out_buf: bytearray | memoryview) -> int:
        """Recover full decoded message into `out_buf` (GIL-free; caller must hold exclusive access to `out_buf`)."""
        _check_owner_pid(self._owner_pid, "Decoder")
        _keep: object = None
        raw_ptr = 0
        try:
            ptr, cap, _keep = _as_writable_buffer(out_buf)
            written = ctypes.c_uint64(0)
            raw_ptr = self._enter_exclusive()
            _check(
                _LIB.wirehair_v3_decoder_recover(
                    raw_ptr,
                    ptr,
                    cap,
                    ctypes.byref(written),
                )
            )
            return int(written.value)
        finally:
            if raw_ptr:
                self._exit_exclusive()
            _keep = None

    def recover(self) -> bytes:
        _check_owner_pid(self._owner_pid, "Decoder")
        if self._closing or not self._raw:
            raise WirehairError(Result.INVALID_INPUT)
        buf = bytearray(self._desc.message_bytes)
        n = self.recover_into(buf)
        return bytes(memoryview(buf)[:n])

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
        _keep: object = None
        raw_ptr = 0
        try:
            ptr, cap, _keep = _as_writable_buffer(out_buf)
            written = ctypes.c_uint32(0)
            raw_ptr = self._enter_exclusive()
            _check(
                _LIB.wirehair_v3_decoder_recover_block(
                    raw_ptr,
                    bid,
                    ptr,
                    min(cap, 0xFFFFFFFF),
                    ctypes.byref(written),
                )
            )
            return int(written.value)
        finally:
            if raw_ptr:
                self._exit_exclusive()
            _keep = None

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
        return bytes(memoryview(buf)[:n])
