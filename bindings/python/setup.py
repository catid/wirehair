"""Zero-CMake setuptools build for Wirehair V3 (WIREHAIR_3.0) Python bindings.

Compiles codec/v3/ with strict per-TU baseline ISA isolation (-std=c++20
-fno-exceptions -fno-rtti -fno-lto) into wirehair_v3/_libwirehair_v3<ext>.
"""

from __future__ import annotations

import os
import platform
import struct
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext


def find_wirehair_root() -> Path:
    env_dir = os.environ.get("WIREHAIR_SRC_DIR")
    if env_dir:
        p = Path(env_dir).resolve()
        if (p / "include/wirehair/wirehair_v3.h").is_file() and (
            p / "codec/v3/wh3_c_api.cpp"
        ).is_file():
            return p
        raise RuntimeError(
            f"WIREHAIR_SRC_DIR={p} does not contain include/wirehair/wirehair_v3.h "
            "and codec/v3/wh3_c_api.cpp"
        )

    here = Path(__file__).resolve().parent
    for parent in (here.parent.parent, here.parent, here):
        if (parent / "include/wirehair/wirehair_v3.h").is_file() and (
            parent / "codec/v3/wh3_c_api.cpp"
        ).is_file():
            return parent

    raise RuntimeError(
        "Could not locate Wirehair V3 source root. Set WIREHAIR_SRC_DIR to the "
        "repository root containing include/wirehair/wirehair_v3.h and codec/v3/."
    )


def supports_flags(cxx: str, flags: list[str]) -> bool:
    cmd = [cxx, "-std=c++20", "-x", "c++", "-fsyntax-only", *flags, "-"]
    res = subprocess.run(
        cmd,
        input="int main(){return 0;}\n",
        text=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    return res.returncode == 0


class WirehairV3BuildExt(build_ext):
    def build_extension(self, ext: Extension) -> None:
        if ext.name != "wirehair_v3._libwirehair_v3":
            super().build_extension(ext)
            return

        src_root = find_wirehair_root()
        pkg_root = Path(__file__).resolve().parent
        v3_dir = src_root / "codec/v3"

        out_path = Path(self.get_ext_fullpath(ext.name)).resolve()
        out_path.parent.mkdir(parents=True, exist_ok=True)
        obj_dir = Path(self.build_temp).resolve() / "wh3_v3_objs"
        obj_dir.mkdir(parents=True, exist_ok=True)

        cxx = os.environ.get("CXX", "c++")
        arch = platform.machine().lower()

        common_flags = [
            "-std=c++20",
            "-O3",
            "-fPIC",
            "-fno-exceptions",
            "-fno-rtti",
            "-fno-lto",
            "-fvisibility=hidden",
            "-fvisibility-inlines-hidden",
            "-Wall",
            "-Wextra",
            "-Wvla",
            "-Werror=vla",
            "-DWIREHAIR_BUILDING=1",
            "-DWIREHAIR_DLL=1",
            f"-I{src_root / 'include'}",
            f"-I{v3_dir}",
        ]

        baseline_flags: list[str] = []
        core_defs: list[str] = []
        leaf_specs: list[tuple[str, Path, list[str]]] = []

        if arch in ("x86_64", "amd64", "i386", "i686", "x86"):
            for fl in (
                "-mno-sse3",
                "-mno-ssse3",
                "-mno-sse4.1",
                "-mno-sse4.2",
                "-mno-avx",
                "-mno-avx2",
                "-mno-avx512f",
                "-mno-pclmul",
                "-mno-vpclmulqdq",
                "-mno-gfni",
                "-mno-aes",
                "-mno-sha",
                "-mno-popcnt",
                "-mno-bmi",
                "-mno-bmi2",
                "-mno-lzcnt",
                "-mno-movbe",
                "-mno-adx",
                "-mno-f16c",
                "-mno-fma",
            ):
                if supports_flags(cxx, [fl]):
                    baseline_flags.append(fl)

            if arch in ("x86_64", "amd64") and struct.calcsize("P") == 8:
                candidates = [
                    (
                        "ssse3",
                        "WH3_COMPILED_SSSE3=1",
                        v3_dir / "kernels/wh3_kernels_ssse3.cpp",
                        ["-mssse3", "-msse4.1", "-mpclmul"],
                    ),
                    (
                        "avx2",
                        "WH3_COMPILED_AVX2=1",
                        v3_dir / "kernels/wh3_kernels_avx2.cpp",
                        ["-mavx2", "-mpclmul"],
                    ),
                    (
                        "avx2_gfni",
                        "WH3_COMPILED_AVX2_GFNI=1",
                        v3_dir / "kernels/wh3_kernels_avx2_gfni.cpp",
                        ["-mavx2", "-mgfni", "-mpclmul"],
                    ),
                    (
                        "avx512",
                        "WH3_COMPILED_AVX512=1",
                        v3_dir / "kernels/wh3_kernels_avx512.cpp",
                        [
                            "-mavx512f",
                            "-mavx512bw",
                            "-mavx512dq",
                            "-mavx512vl",
                            "-mavx2",
                            "-mpopcnt",
                            "-mpclmul",
                        ],
                    ),
                    (
                        "avx512_gfni",
                        "WH3_COMPILED_AVX512_GFNI=1",
                        v3_dir / "kernels/wh3_kernels_avx512_gfni.cpp",
                        [
                            "-mavx512f",
                            "-mavx512bw",
                            "-mavx512dq",
                            "-mavx512vl",
                            "-mavx2",
                            "-mpopcnt",
                            "-mgfni",
                            "-mpclmul",
                            "-mvpclmulqdq",
                        ],
                    ),
                ]
                for name, macro, src, flags in candidates:
                    if supports_flags(cxx, flags):
                        core_defs.append(f"-D{macro}")
                        leaf_specs.append((name, src, flags))
        elif arch in ("aarch64", "arm64"):
            if supports_flags(cxx, ["-mcpu=generic"]):
                baseline_flags.append("-mcpu=generic")
            for march in (
                "-march=armv8-a+simd+nosve+nosha3+nocrypto+nolse",
                "-march=armv8-a+simd+nosve+nosha3+nocrypto",
                "-march=armv8-a+simd",
            ):
                if supports_flags(cxx, [march]):
                    baseline_flags.append(march)
                    if march == "-march=armv8-a+simd":
                        ver = subprocess.run(
                            [cxx, "--version"],
                            text=True,
                            capture_output=True,
                            check=False,
                        )
                        if "clang" in (ver.stdout + ver.stderr).lower():
                            for feat in ("-sha3", "-crypto", "-sve", "-lse"):
                                baseline_flags.extend(["-Xclang", "-target-feature", "-Xclang", feat])
                    break
            core_defs.append("-DWH3_COMPILED_NEON=1")
            leaf_specs.append(("neon", v3_dir / "kernels/wh3_kernels_neon.cpp", []))
            for pmull_march in (
                "-march=armv8-a+simd+aes+nosve+nosha3+nolse",
                "-march=armv8-a+simd+aes+nosve+nosha3",
                "-march=armv8-a+simd+crypto",
            ):
                if supports_flags(cxx, [pmull_march]):
                    core_defs.append("-DWH3_COMPILED_NEON_PMULL=1")
                    leaf_specs.append(("neon_pmull", v3_dir / "kernels/wh3_kernels_neon_pmull.cpp", [pmull_march]))
                    break

        compile_jobs: list[tuple[list[str], Path]] = []
        core_sources = [
            ("wh3_c_api", v3_dir / "wh3_c_api.cpp", core_defs),
            ("wh3_prf", v3_dir / "wh3_prf.cpp", core_defs),
            ("wh3_pencil_solver", v3_dir / "wh3_pencil_solver.cpp", core_defs),
            ("wh3_kernels_scalar", v3_dir / "kernels/wh3_kernels_scalar.cpp", core_defs),
            ("wh3_py_helper", pkg_root / "native_src/wh3_py_helper.cpp", []),
        ]
        for stem, src, extra_defs in core_sources:
            obj = obj_dir / f"{stem}.o"
            cmd = [cxx, *common_flags, *baseline_flags, *extra_defs, "-c", str(src), "-o", str(obj)]
            compile_jobs.append((cmd, obj))

        for name, src, leaf_flags in leaf_specs:
            obj = obj_dir / f"wh3_isa_{name}.o"
            bflags = (["-mcpu=generic"] if (name == "neon_pmull" and "-mcpu=generic" in baseline_flags) else
                      ([] if name == "neon_pmull" else baseline_flags))
            cmd = [cxx, *common_flags, *bflags, *leaf_flags, "-c", str(src), "-o", str(obj)]
            compile_jobs.append((cmd, obj))

        def run_compile(job: tuple[list[str], Path]) -> Path:
            cmd, obj = job
            subprocess.run(cmd, check=True)
            return obj

        max_workers = min(16, max(1, os.cpu_count() or 1), len(compile_jobs))
        with ThreadPoolExecutor(max_workers=max_workers) as ex:
            objs = list(ex.map(run_compile, compile_jobs))

        link_cmd = [cxx, "-shared", "-fno-lto", "-o", str(out_path), *[str(o) for o in objs]]
        if sys.platform.startswith("linux"):
            link_cmd.append("-lpthread")
        subprocess.run(link_cmd, check=True)


setup(
    ext_modules=[Extension("wirehair_v3._libwirehair_v3", sources=[])],
    cmdclass={"build_ext": WirehairV3BuildExt},
)
