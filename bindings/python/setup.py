"""Zero-CMake setuptools build for Wirehair V3 (WIREHAIR_3.0) Python bindings.

Compiles codec/v3/ with strict per-TU baseline ISA isolation (-std=c++20
-fno-exceptions -fno-rtti -fno-lto) into wirehair_v3/_libwirehair_v3<ext>.
"""

from __future__ import annotations

import os
import platform
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext
from setuptools.command.sdist import sdist as _sdist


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
    for parent in (here / "_csrc", here.parent.parent, here.parent, here):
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


def compiles_snippet(cxx: str, flags: list[str], code: str) -> bool:
    cmd = [cxx, "-std=c++20", "-x", "c++", "-c", *flags, "-", "-o", os.devnull]
    res = subprocess.run(
        cmd,
        input=code,
        text=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=False,
    )
    return res.returncode == 0


def detect_target_arch_and_ptr_bits(cxx: str) -> tuple[str, int]:
    arch = platform.machine().lower()
    try:
        res = subprocess.run(
            [cxx, "-dumpmachine"],
            text=True,
            capture_output=True,
            check=False,
        )
        if res.returncode == 0 and res.stdout.strip():
            triple = res.stdout.strip().lower()
            cpu = triple.split("-", 1)[0]
            if cpu in ("aarch64", "arm64") or triple.startswith(("aarch64-", "arm64-")):
                arch = "aarch64"
            elif cpu in ("x86_64", "amd64"):
                arch = "x86_64"
            elif cpu in ("i386", "i486", "i586", "i686", "x86"):
                arch = "x86"
            else:
                arch = cpu
    except OSError:
        pass

    is_64 = compiles_snippet(
        cxx,
        [],
        "static_assert(sizeof(void*) == 8, \"not 64-bit\"); int x;\n",
    )
    return arch, (64 if is_64 else 32)


class WirehairV3BuildExt(build_ext):
    def build_extension(self, ext: Extension) -> None:
        if ext.name != "wirehair_v3._libwirehair_v3":
            if ext.name == "wirehair_v3._wh3_support":
                ext.include_dirs = [str(find_wirehair_root() / "include")]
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
        arch, ptr_bits = detect_target_arch_and_ptr_bits(cxx)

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
        mcpu_only: list[str] = []
        leaf_specs: list[tuple[str, Path, list[str]]] = []

        if arch in ("x86_64", "amd64", "i386", "i486", "i586", "i686", "x86"):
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

            if arch in ("x86_64", "amd64") and ptr_bits == 64:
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
            # P1-16: Fail closed unless we establish an explicit ARMv8.0-A baseline
            # disabling Crypto/PMULL, SVE, and SHA3 on baseline/core TUs.
            arm_baseline_candidates: list[list[str]] = [
                ["-march=armv8-a+simd+nosve+nosha3+nocrypto+nolse"],
                ["-march=armv8-a+simd+nosve+nosha3+nocrypto"],
                ["-march=armv8-a+simd+nocrypto"],
                [
                    "-march=armv8-a+simd",
                    "-Xclang",
                    "-target-feature",
                    "-Xclang",
                    "-sha3",
                    "-Xclang",
                    "-target-feature",
                    "-Xclang",
                    "-crypto",
                    "-Xclang",
                    "-target-feature",
                    "-Xclang",
                    "-sve",
                    "-Xclang",
                    "-target-feature",
                    "-Xclang",
                    "-lse",
                ],
                [
                    "-march=armv8-a+simd",
                    "-Xclang",
                    "-target-feature",
                    "-Xclang",
                    "-crypto",
                    "-Xclang",
                    "-target-feature",
                    "-Xclang",
                    "-sve",
                ],
            ]
            no_leak_probe = (
                "#if defined(__ARM_FEATURE_CRYPTO) || defined(__ARM_FEATURE_AES) || "
                "defined(__ARM_FEATURE_SVE) || defined(__ARM_FEATURE_SHA3)\n"
                "#error ARMv8.0-A baseline leaked optional crypto/SVE/SHA3 feature\n"
                "#endif\n"
                "int wh3_arm_base_ok;\n"
            )
            matched_arm_base = False
            for cand in arm_baseline_candidates:
                if supports_flags(cxx, cand) and compiles_snippet(
                    cxx, [*baseline_flags, *cand], no_leak_probe
                ):
                    baseline_flags.extend(cand)
                    matched_arm_base = True
                    break
            if not matched_arm_base:
                raise RuntimeError(
                    f"Compiler {cxx!r} on ARM64 does not support a verified +nocrypto/-crypto "
                    "ARMv8.0-A baseline flag set required for Wirehair V3 ISA isolation."
                )

            core_defs.append("-DWH3_COMPILED_NEON=1")
            leaf_specs.append(("neon", v3_dir / "kernels/wh3_kernels_neon.cpp", []))

            pmull_probe = (
                "#include <arm_neon.h>\n"
                "poly128_t wh3_probe(poly64_t a, poly64_t b, poly64x2_t c, poly64x2_t d) {\n"
                "    return vmull_p64(a, b) ^ vmull_high_p64(c, d);\n"
                "}\n"
            )
            mcpu_only = ["-mcpu=generic"] if "-mcpu=generic" in baseline_flags else []
            for pmull_march in (
                "-march=armv8-a+simd+aes+nosve+nosha3+nolse",
                "-march=armv8-a+simd+aes+nosve+nosha3",
                "-march=armv8-a+simd+crypto",
            ):
                if supports_flags(cxx, [pmull_march]) and compiles_snippet(
                    cxx, [*mcpu_only, pmull_march], pmull_probe
                ):
                    core_defs.append("-DWH3_COMPILED_NEON_PMULL=1")
                    leaf_specs.append(
                        (
                            "neon_pmull",
                            v3_dir / "kernels/wh3_kernels_neon_pmull.cpp",
                            [pmull_march],
                        )
                    )
                    sha3_probe = pmull_probe + (
                        "#if defined(__ARM_FEATURE_SVE) || defined(__ARM_FEATURE_ATOMICS)\n"
                        "#error Unexpected SVE or LSE\n#endif\n"
                        "uint8x16_t sha3(uint8x16_t a) { return veor3q_u8(a,a,a); }\n"
                    )
                    for sha3_march in (
                        "-march=armv8-a+simd+aes+sha3+nosve+nolse",
                        "-march=armv8-a+simd+aes+sha3",
                    ):
                        if compiles_snippet(cxx, [*mcpu_only, sha3_march], sha3_probe):
                            core_defs.append("-DWH3_COMPILED_NEON_SHA3=1")
                            leaf_specs.append((
                                "neon_sha3", v3_dir / "kernels/wh3_kernels_neon_sha3.cpp",
                                [sha3_march],
                            ))
                            break
                    break

        compile_jobs: list[tuple[list[str], Path]] = []
        core_sources = [
            ("wh3_c_api", v3_dir / "wh3_c_api.cpp", core_defs),
            ("wh3_prf", v3_dir / "wh3_prf.cpp", core_defs),
            ("wh3_pencil_solver", v3_dir / "wh3_pencil_solver.cpp", core_defs),
            ("wh3_kernels_scalar", v3_dir / "kernels/wh3_kernels_scalar.cpp", core_defs),
        ]
        arm_gpr_only = (
            ["-mgeneral-regs-only"]
            if (arch in ("aarch64", "arm64") and supports_flags(cxx, ["-mgeneral-regs-only"]))
            else []
        )
        for stem, src, extra_defs in core_sources:
            obj = obj_dir / f"{stem}.o"
            core_extra = arm_gpr_only
            cmd = [cxx, *common_flags, *baseline_flags, *core_extra, *extra_defs, "-c", str(src), "-o", str(obj)]
            compile_jobs.append((cmd, obj))

        for name, src, leaf_flags in leaf_specs:
            obj = obj_dir / f"wh3_isa_{name}.o"
            bflags = mcpu_only if name in ("neon_pmull", "neon_sha3") else baseline_flags
            cmd = [cxx, *common_flags, *bflags, *leaf_flags, "-c", str(src), "-o", str(obj)]
            compile_jobs.append((cmd, obj))

        def run_compile(job: tuple[list[str], Path]) -> Path:
            cmd, obj = job
            subprocess.run(cmd, check=True)
            return obj

        try:
            avail_cpus = len(os.sched_getaffinity(0))
        except (AttributeError, OSError):
            avail_cpus = os.cpu_count() or 1
        max_workers = min(16, max(1, avail_cpus), len(compile_jobs))
        with ThreadPoolExecutor(max_workers=max_workers) as ex:
            objs = list(ex.map(run_compile, compile_jobs))

        link_cmd = [cxx, "-shared", "-fno-lto", "-o", str(out_path), *[str(o) for o in objs]]
        if sys.platform.startswith("linux"):
            link_cmd.extend(["-lpthread", f"-Wl,--version-script={src_root / 'abi/wirehair.map'}"])
        subprocess.run(link_cmd, check=True)


def _stage_wirehair_csrc(src_root: Path, stage_dir: Path) -> None:
    if stage_dir.exists():
        shutil.rmtree(stage_dir)
    stage_dir.mkdir(parents=True, exist_ok=True)
    ignore = shutil.ignore_patterns("*.o", "*.obj", "*.a", "*.so", "*.dylib", "*.dll", "*.pyd", "*.pyc", "__pycache__")
    shutil.copytree(src_root / "include" / "wirehair", stage_dir / "include" / "wirehair", ignore=ignore)
    shutil.copytree(src_root / "codec" / "v3", stage_dir / "codec" / "v3", ignore=ignore)
    abi_map = src_root / "abi" / "wirehair.map"
    if abi_map.is_file():
        (stage_dir / "abi").mkdir(parents=True, exist_ok=True)
        shutil.copy2(abi_map, stage_dir / "abi" / "wirehair.map")


class WirehairV3Sdist(_sdist):
    def run(self) -> None:
        here = Path(__file__).resolve().parent
        stage_dir = here / "_csrc"
        created = False
        if not (stage_dir / "include" / "wirehair" / "wirehair_v3.h").is_file():
            root = find_wirehair_root()
            if root != stage_dir:
                _stage_wirehair_csrc(root, stage_dir)
                created = True
        try:
            super().run()
        finally:
            if created and stage_dir.exists():
                shutil.rmtree(stage_dir, ignore_errors=True)


setup(
    ext_modules=[
        Extension("wirehair_v3._libwirehair_v3", sources=[]),
        Extension("wirehair_v3._wh3_support",
                  sources=["native_src/wh3_py_helper.cpp"],
                  include_dirs=[],
                  define_macros=[("WIREHAIR_BUILDING", "1")],
                  extra_compile_args=["-std=c++20", "-fno-exceptions", "-fno-rtti",
                                      "-fno-lto", "-fvisibility=hidden"],
                  extra_link_args=["-fno-lto", "-pthread"]),
        Extension(
            "wirehair_v3._slot_buffer",
            sources=["native_src/wh3_slot_buffer.c"],
        ),
    ],
    cmdclass={"build_ext": WirehairV3BuildExt, "sdist": WirehairV3Sdist},
)
