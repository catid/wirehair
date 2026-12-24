use std::env;
use std::path::{Path, PathBuf};

fn find_wirehair_root() -> PathBuf {
    if let Some(dir) = env::var_os("WIREHAIR_SRC_DIR") {
        let p = PathBuf::from(dir);
        if is_wirehair_root(&p) {
            return p;
        }
        panic!(
            "WIREHAIR_SRC_DIR={} does not contain include/wirehair/wirehair_v3.h and codec/v3/wh3_c_api.cpp",
            p.display()
        );
    }

    let manifest_dir =
        PathBuf::from(env::var_os("CARGO_MANIFEST_DIR").expect("CARGO_MANIFEST_DIR not set"));

    let staged = manifest_dir.join("_csrc");
    if is_wirehair_root(&staged) {
        return staged;
    }
    if manifest_dir.parent().and_then(|p| p.file_name()) == Some(std::ffi::OsStr::new("package")) {
        panic!(
            "Bundled _csrc not found under {} during cargo package/publish verification. Run bindings/rust/stage_csrc.sh first.",
            manifest_dir.display()
        );
    }

    // Default relative search:
    // 1. <repo>/bindings/rust/wirehair-sys -> <repo> (3 levels up)
    // 2. <repo>/rust/wirehair-sys          -> <repo> (2 levels up)
    for up in [3usize, 2, 1] {
        let mut candidate = manifest_dir.clone();
        let mut ok = true;
        for _ in 0..up {
            if !candidate.pop() {
                ok = false;
                break;
            }
        }
        if ok && is_wirehair_root(&candidate) {
            return candidate;
        }
    }

    panic!(
        "Could not locate Wirehair V3 source root from {}. Set WIREHAIR_SRC_DIR to the repository root containing include/wirehair/wirehair_v3.h and codec/v3/.",
        manifest_dir.display()
    );
}

fn is_wirehair_root(p: &Path) -> bool {
    p.join("include/wirehair/wirehair_v3.h").is_file() && p.join("codec/v3/wh3_c_api.cpp").is_file()
}

fn base_cpp_build(root: &Path, is_msvc: bool) -> cc::Build {
    let mut b = cc::Build::new();
    b.cpp(true)
        .include(root.join("include"))
        .include(root.join("codec/v3"))
        .define("WIREHAIR_BUILDING", "1")
        .define("WIREHAIR_STATIC", "1")
        .warnings(true);

    // Keep debug test runs fast while preserving release -O3.
    if env::var("OPT_LEVEL").as_deref() == Ok("0") {
        b.opt_level(2);
    }

    let target_arch_for_link = env::var("CARGO_CFG_TARGET_ARCH").unwrap_or_default();
    if target_arch_for_link == "wasm32" || target_arch_for_link == "wasm64" {
        // Wirehair V3 is freestanding -fno-exceptions -fno-rtti with zero C++ stdlib runtime dependencies.
        b.cpp_link_stdlib(None);
    }

    if is_msvc {
        b.flag("/std:c++20")
            .flag("/W4")
            .flag("/GR-")
            .flag("/EHs-c-");
        let compiler = b.get_compiler();
        if compiler.is_like_clang() {
            b.flag("/clang:-fno-lto")
                .flag("/clang:-Wvla")
                .flag("/clang:-Werror=vla");
        } else {
            b.flag("/GL-").flag("/constexpr:steps1000000");
        }
    } else {
        b.std("c++20")
            .flag("-Wall")
            .flag("-Wextra")
            .flag("-Wvla")
            .flag("-Werror=vla")
            .flag("-fno-exceptions")
            .flag("-fno-rtti")
            .flag("-fno-lto");
    }
    b
}

fn probe_supported_flags(root: &Path, is_msvc: bool, candidates: &[&str]) -> Vec<String> {
    let probe = base_cpp_build(root, is_msvc);
    let mut out = Vec::new();
    for &flag in candidates {
        if probe.is_flag_supported(flag).unwrap_or(false) {
            out.push(flag.to_string());
        }
    }
    out
}

fn probe_pmull_intrinsic(root: &Path, is_msvc: bool, flags: &[&str]) -> bool {
    let out_dir = PathBuf::from(env::var_os("OUT_DIR").expect("OUT_DIR not set"));
    let src_path = out_dir.join("wh3_pmull_probe.cpp");
    let obj_path = out_dir.join("wh3_pmull_probe.o");
    let probe_src = r#"
#include <arm_neon.h>
#include <cstdint>
#if defined(WH3_PROBE_SHA3)
#if defined(__ARM_FEATURE_SVE) || defined(__ARM_FEATURE_ATOMICS)
#error Unexpected SVE or LSE
#endif
uint8x16_t wh3_sha3_probe(uint8x16_t a) { return veor3q_u8(a,a,a); }
#endif
uint64_t wh3_pmull_probe_fn(uint64_t a, uint64_t b) noexcept {
    poly64x2_t v = vdupq_n_p64(static_cast<poly64_t>(a));
    poly128_t p = vmull_p64(static_cast<poly64_t>(a), static_cast<poly64_t>(b));
    poly128_t h = vmull_high_p64(v, v);
    return vgetq_lane_u64(veorq_u64(vreinterpretq_u64_p128(p), vreinterpretq_u64_p128(h)), 0);
}
"#;
    if std::fs::write(&src_path, probe_src).is_err() {
        return false;
    }
    let mut b = base_cpp_build(root, is_msvc);
    for &f in flags {
        b.flag(f);
    }
    apply_opt_pgo(&mut b, is_msvc, false);
    let comp = b.get_compiler();
    let mut cmd = comp.to_command();
    if is_msvc {
        cmd.arg("/nologo")
            .arg("/c")
            .arg(&src_path)
            .arg(format!("/Fo{}", obj_path.display()));
    } else {
        cmd.arg("-c").arg(&src_path).arg("-o").arg(&obj_path);
    }
    let ok = match cmd.output()
    {
        Ok(o) => {
            if !o.status.success() {
                eprintln!(
                    "PMULL probe failed for {:?}: {}",
                    flags,
                    String::from_utf8_lossy(&o.stderr)
                );
            }
            o.status.success()
        }
        Err(e) => {
            eprintln!("PMULL probe spawn error: {}", e);
            false
        }
    };
    let _ = std::fs::remove_file(&src_path);
    let _ = std::fs::remove_file(&obj_path);
    ok
}

fn verify_arm64_baseline_no_leak(
    root: &Path,
    is_msvc: bool,
    baseline_flags: &[String],
    extra_flags: &[&str],
    defines: &[&str],
    is_core_tu: bool,
) -> bool {
    let out_dir = PathBuf::from(env::var_os("OUT_DIR").expect("OUT_DIR not set"));
    let src_path = out_dir.join("wh3_arm64_base_noleak_probe.cpp");
    let obj_path = out_dir.join("wh3_arm64_base_noleak_probe.o");
    let probe_src = r#"
#if defined(__ARM_FEATURE_CRYPTO) || defined(__ARM_FEATURE_AES) || defined(__ARM_FEATURE_PMULL) || \
    defined(__ARM_FEATURE_SHA2) || defined(__ARM_FEATURE_SHA3) || defined(__ARM_FEATURE_SHA512) || \
    defined(__ARM_FEATURE_SM3) || defined(__ARM_FEATURE_SM4) || \
    defined(__ARM_FEATURE_SVE) || defined(__ARM_FEATURE_SVE2) || \
    defined(__ARM_FEATURE_SME) || defined(__ARM_FEATURE_SME2) || \
    defined(__ARM_FEATURE_ATOMICS) || defined(__ARM_FEATURE_CRC32) || defined(__ARM_FEATURE_RCPC) || \
    defined(__ARM_FEATURE_DOTPROD) || defined(__ARM_FEATURE_MATMUL_INT8) || defined(__ARM_FEATURE_BF16) || \
    defined(__ARM_FEATURE_FP16_VECTOR_ARITHMETIC) || defined(__ARM_FEATURE_FP16_SCALAR_ARITHMETIC) || \
    defined(__ARM_FEATURE_FP16_FML) || defined(__ARM_FEATURE_QRDMX) || \
    defined(__ARM_FEATURE_JCVT) || defined(__ARM_FEATURE_COMPLEX) || defined(__ARM_FEATURE_FRINT) || \
    defined(__ARM_FEATURE_MOPS) || defined(__ARM_FEATURE_LS64)
#error "ARMv8.0-A baseline leaked optional post-v8.0/Crypto/SVE/SME/LSE/LS64/CRC32/RCPC/DotProd/FP16 feature macro"
#endif
int wh3_rust_arm64_base_ok = 0;
"#;
    if std::fs::write(&src_path, probe_src).is_err() {
        return false;
    }
    let mut b = base_cpp_build(root, is_msvc);
    for f in baseline_flags {
        b.flag(f);
    }
    for &ef in extra_flags {
        b.flag(ef);
    }
    for &d in defines {
        b.define(d, "1");
    }
    apply_opt_pgo(&mut b, is_msvc, is_core_tu);
    let comp = b.get_compiler();
    let mut cmd = comp.to_command();
    if is_msvc {
        cmd.arg("/nologo")
            .arg("/c")
            .arg(&src_path)
            .arg(format!("/Fo{}", obj_path.display()));
    } else {
        cmd.arg("-c").arg(&src_path).arg("-o").arg(&obj_path);
    }
    let ok = match cmd.output()
    {
        Ok(o) => {
            if !o.status.success() {
                eprintln!("{}", String::from_utf8_lossy(&o.stderr));
            }
            o.status.success()
        }
        Err(e) => {
            eprintln!("ARM64 baseline no-leak probe spawn error: {}", e);
            false
        }
    };
    let _ = std::fs::remove_file(&src_path);
    let _ = std::fs::remove_file(&obj_path);
    ok
}

fn all_flags_supported(root: &Path, is_msvc: bool, required: &[&str]) -> bool {
    let probe = base_cpp_build(root, is_msvc);
    required
        .iter()
        .all(|&f| probe.is_flag_supported(f).unwrap_or(false))
}

fn collect_gcda_files(dir: &Path, out: &mut Vec<PathBuf>) {
    if let Ok(entries) = std::fs::read_dir(dir) {
        for entry in entries.flatten() {
            let p = entry.path();
            if p.is_dir() {
                collect_gcda_files(&p, out);
            } else if p.extension().and_then(|e| e.to_str()) == Some("gcda") {
                out.push(p);
            }
        }
    }
}

fn require_nonempty_pgo_dir() -> String {
    let raw = env::var("WH_PGO_DIR").expect("WH_PGO_DIR must be set when WH_PGO_MODE != OFF");
    let trimmed = raw.trim().to_string();
    assert!(
        !trimmed.is_empty(),
        "WH_PGO_DIR must be a non-empty path when WH_PGO_MODE != OFF"
    );
    trimmed
}

fn apply_opt_pgo(b: &mut cc::Build, is_msvc: bool, emit_rerun: bool) {
    if is_msvc {
        return;
    }
    let mode = env::var("WH_PGO_MODE").unwrap_or_else(|_| "OFF".to_string());
    let mode_uc = mode.trim().to_ascii_uppercase();
    if mode_uc == "OFF" || mode_uc.is_empty() {
        return;
    }
    let pgo_dir = require_nonempty_pgo_dir();
    let comp = b.get_compiler();
    let is_clang = comp.is_like_clang();
    match mode_uc.as_str() {
        "GENERATE" => {
            std::fs::create_dir_all(&pgo_dir)
                .unwrap_or_else(|e| panic!("Failed to create WH_PGO_DIR '{}': {}", pgo_dir, e));
            b.flag(format!("-fprofile-generate={}", pgo_dir));
        }
        "USE" => {
            if is_clang {
                let p_path = Path::new(&pgo_dir);
                let prof_path = if p_path.is_dir() {
                    p_path.join("default.profdata")
                } else {
                    p_path.to_path_buf()
                };
                assert!(
                    prof_path.is_file(),
                    "WH_PGO_MODE=USE (Clang): profile file '{}' does not exist",
                    prof_path.display()
                );
                if emit_rerun {
                    println!("cargo:rerun-if-changed={}", prof_path.display());
                }
                b.flag(format!("-fprofile-use={}", prof_path.display()));
                b.flag("-Wno-profile-instr-out-of-date");
                b.flag("-Wno-profile-instr-unprofiled");
                b.flag("-Wno-backend-plugin");
            } else {
                let p_path = Path::new(&pgo_dir);
                assert!(
                    p_path.is_dir(),
                    "WH_PGO_MODE=USE (GCC): WH_PGO_DIR '{}' does not exist or is not a directory",
                    pgo_dir
                );
                let mut gcdas = Vec::new();
                collect_gcda_files(p_path, &mut gcdas);
                let out_dir = env::var("OUT_DIR").unwrap_or_default();
                let mangled_out: String = out_dir
                    .chars()
                    .map(|c| {
                        if c == '/' || c == '\\' || c == ':' {
                            '#'
                        } else {
                            c
                        }
                    })
                    .collect();
                let matching: Vec<&PathBuf> = gcdas
                    .iter()
                    .filter(|g| {
                        let s = g.to_string_lossy();
                        (!mangled_out.is_empty() && s.contains(&mangled_out))
                            || (!out_dir.is_empty() && s.contains(&out_dir))
                    })
                    .collect();
                assert!(
                    !matching.is_empty(),
                    "WH_PGO_MODE=USE (GCC): found 0 .gcda files matching OUT_DIR '{}' in WH_PGO_DIR '{}'.                      Run WH_PGO_MODE=GENERATE and WH_PGO_MODE=USE with the same CARGO_TARGET_DIR.",
                    out_dir,
                    pgo_dir
                );
                if emit_rerun {
                    println!("cargo:rerun-if-changed={}", pgo_dir);
                    for g in &matching {
                        println!("cargo:rerun-if-changed={}", g.display());
                    }
                }
                b.flag(format!("-fprofile-use={}", pgo_dir));
                b.flag("-fprofile-correction");
                b.flag("-fprofile-partial-training");
                b.flag("-Wno-missing-profile");
            }
        }
        other => panic!(
            "Unknown WH_PGO_MODE='{}' (expected OFF, GENERATE, or USE)",
            other
        ),
    }
}

fn find_clang_profile_runtime(
    comp: &cc::Tool,
    target_arch: &str,
    target_os: &str,
) -> Option<PathBuf> {
    let mut candidates: Vec<String> = Vec::new();
    if target_os == "macos" || target_os == "ios" {
        candidates.push("libclang_rt.profile_osx.a".to_string());
    }
    candidates.push("libclang_rt.profile.a".to_string());
    candidates.push(format!("libclang_rt.profile-{}.a", target_arch));
    if target_arch == "aarch64" {
        candidates.push("libclang_rt.profile-arm64.a".to_string());
    }

    // 1. Query `clang --print-runtime-dir` (multiarch layout on Clang 16..20, e.g. Linux aarch64 & macOS)
    if let Ok(out) = comp.to_command().arg("--print-runtime-dir").output() {
        if out.status.success() {
            let rt_dir = PathBuf::from(String::from_utf8_lossy(&out.stdout).trim());
            for name in &candidates {
                let p = rt_dir.join(name);
                if p.is_file() {
                    return Some(p);
                }
            }
        }
    }

    // 2. Query `clang --print-file-name=<candidate>`
    for name in &candidates {
        if let Ok(out) = comp
            .to_command()
            .arg(format!("--print-file-name={}", name))
            .output()
        {
            if out.status.success() {
                let p = PathBuf::from(String::from_utf8_lossy(&out.stdout).trim());
                if p.is_file() {
                    return Some(p);
                }
            }
        }
    }
    None
}

fn emit_pgo_link_flags(is_msvc: bool, target_arch: &str, target_os: &str) {
    if is_msvc {
        return;
    }
    let mode = env::var("WH_PGO_MODE").unwrap_or_else(|_| "OFF".to_string());
    if !mode.trim().eq_ignore_ascii_case("GENERATE") {
        return;
    }
    let _ = require_nonempty_pgo_dir();
    let comp = cc::Build::new().cpp(true).get_compiler();
    if comp.is_like_clang() {
        let rt_path = find_clang_profile_runtime(&comp, target_arch, target_os).unwrap_or_else(|| {
            panic!(
                "WH_PGO_MODE=GENERATE (Clang): failed to locate libclang_rt.profile archive for arch='{}' os='{}'.                  Install compiler-rt / libclang-rt-dev for your Clang toolchain.",
                target_arch, target_os
            )
        });
        let out_dir = PathBuf::from(env::var_os("OUT_DIR").expect("OUT_DIR"));
        let dst = out_dir.join("libwh3_clang_rt_profile.a");
        std::fs::copy(&rt_path, &dst).unwrap_or_else(|e| {
            panic!(
                "WH_PGO_MODE=GENERATE (Clang): failed to copy '{}' to '{}': {}",
                rt_path.display(),
                dst.display(),
                e
            )
        });
        println!("cargo:rustc-link-search=native={}", out_dir.display());
        println!("cargo:rustc-link-lib=static:+whole-archive=wh3_clang_rt_profile");
    } else if comp.is_like_gnu() {
        println!("cargo:rustc-link-lib=gcov");
    }
}

fn main() {
    println!("cargo:rerun-if-env-changed=WIREHAIR_SRC_DIR");
    println!("cargo:rerun-if-env-changed=WH_PGO_MODE");
    println!("cargo:rerun-if-env-changed=WH_PGO_DIR");
    println!("cargo:rerun-if-env-changed=CXX");

    let root = find_wirehair_root();
    let v3_dir = root.join("codec/v3");

    let watch_files = [
        "include/wirehair/wirehair_v3.h",
        "codec/v3/wh3_internal.hpp",
        "codec/v3/wh3_kernels.hpp",
        "codec/v3/wh3k002_seed_table.hpp",
        "codec/v3/wh3_c_api.cpp",
        "codec/v3/wh3_prf.cpp",
        "codec/v3/wh3_pencil_solver.cpp",
        "codec/v3/kernels/wh3_avx512_common.hpp",
        "codec/v3/kernels/wh3_direct_four.hpp",
        "codec/v3/kernels/wh3_direct_four_x86.hpp",
        "codec/v3/kernels/wh3_emit_prefetch.hpp",
        "codec/v3/kernels/wh3_multi_stripes.hpp",
        "codec/v3/kernels/wh3_pivot_four.hpp",
        "codec/v3/kernels/wh3_strip64_unpeel.hpp",
        "codec/v3/kernels/wh3_kernels_scalar.cpp",
        "codec/v3/kernels/wh3_kernels_ssse3.cpp",
        "codec/v3/kernels/wh3_kernels_avx2.cpp",
        "codec/v3/kernels/wh3_kernels_avx2_gfni.cpp",
        "codec/v3/kernels/wh3_kernels_avx512.cpp",
        "codec/v3/kernels/wh3_kernels_avx512_gfni.cpp",
        "codec/v3/kernels/wh3_kernels_neon.cpp",
        "codec/v3/kernels/wh3_kernels_neon_pmull.cpp",
        "codec/v3/kernels/wh3_kernels_neon_sha3.cpp",
        "codec/v3/kernels/wh3_kernels_wasm_simd128.cpp",
    ];
    for rel in watch_files {
        let p = root.join(rel);
        if p.exists() {
            println!("cargo:rerun-if-changed={}", p.display());
        }
    }

    let target_arch = env::var("CARGO_CFG_TARGET_ARCH").unwrap_or_default();
    let target_env = env::var("CARGO_CFG_TARGET_ENV").unwrap_or_default();
    let probe_compiler = cc::Build::new().cpp(true).get_compiler();
    let is_msvc = target_env == "msvc" || probe_compiler.is_like_msvc();

    let wasm_baseline_flags: Vec<String> =
        if !is_msvc && (target_arch == "wasm32" || target_arch == "wasm64") {
            probe_supported_flags(&root, is_msvc, &["-mno-simd128", "-mno-relaxed-simd"])
        } else {
            Vec::new()
        };

    let x86_baseline_flags: Vec<String> =
        if !is_msvc && (target_arch == "x86_64" || target_arch == "x86") {
            probe_supported_flags(
                &root,
                is_msvc,
                &[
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
                ],
            )
        } else {
            Vec::new()
        };

    let arm64_baseline_flags: Vec<String> = if !is_msvc && target_arch == "aarch64" {
        let mut flags = Vec::new();
        let probe = base_cpp_build(&root, is_msvc);
        let is_clang = probe.get_compiler().is_like_clang();
        if probe.is_flag_supported("-mcpu=generic").unwrap_or(false) {
            flags.push("-mcpu=generic".to_string());
        }
        if probe
            .is_flag_supported("-march=armv8-a+simd+nosve+nosha3+nocrypto+nolse")
            .unwrap_or(false)
        {
            flags.push("-march=armv8-a+simd+nosve+nosha3+nocrypto+nolse".to_string());
        } else if probe
            .is_flag_supported("-march=armv8-a+simd+nosve+nosha3+nocrypto")
            .unwrap_or(false)
        {
            flags.push("-march=armv8-a+simd+nosve+nosha3+nocrypto".to_string());
        } else if is_clang
            && probe
                .is_flag_supported("-march=armv8-a+simd")
                .unwrap_or(false)
        {
            flags.push("-march=armv8-a+simd".to_string());
            for feat in ["-sha3", "-crypto", "-sve", "-lse"] {
                flags.push("-Xclang".to_string());
                flags.push("-target-feature".to_string());
                flags.push("-Xclang".to_string());
                flags.push(feat.to_string());
            }
        } else {
            panic!(
                "Refusing to build AArch64 baseline without verified +nocrypto/+nosve/+nosha3 isolation"
            );
        }
        if probe
            .is_flag_supported("-mno-outline-atomics")
            .unwrap_or(false)
        {
            flags.push("-mno-outline-atomics".to_string());
        }
        if !verify_arm64_baseline_no_leak(&root, is_msvc, &flags, &[], &[], false) {
            panic!(
                "Effective AArch64 baseline NEON flags leaked post-v8.0/Crypto/SVE/LSE/CRC32/DotProd/FP16 macros (check CXXFLAGS / target-cpu overrides)"
            );
        }
        flags
    } else {
        Vec::new()
    };

    struct SimdLeaf {
        lib_name: &'static str,
        macro_name: &'static str,
        file: &'static str,
        flags: &'static [&'static str],
    }

    let mut active_leaves: Vec<SimdLeaf> = Vec::new();
    let mut arm64_pmull_base_flags: Vec<&str> = Vec::new();
    if target_arch == "x86_64" {
        let candidates = [
            SimdLeaf {
                lib_name: "wirehair_v3_isa_ssse3",
                macro_name: "WH3_COMPILED_SSSE3",
                file: "kernels/wh3_kernels_ssse3.cpp",
                flags: &["-mssse3", "-msse4.1", "-mpclmul"],
            },
            SimdLeaf {
                lib_name: "wirehair_v3_isa_avx2",
                macro_name: "WH3_COMPILED_AVX2",
                file: "kernels/wh3_kernels_avx2.cpp",
                flags: &["-mavx2", "-mpclmul"],
            },
            SimdLeaf {
                lib_name: "wirehair_v3_isa_avx2_gfni",
                macro_name: "WH3_COMPILED_AVX2_GFNI",
                file: "kernels/wh3_kernels_avx2_gfni.cpp",
                flags: &["-mavx2", "-mgfni", "-mpclmul"],
            },
            SimdLeaf {
                lib_name: "wirehair_v3_isa_avx512",
                macro_name: "WH3_COMPILED_AVX512",
                file: "kernels/wh3_kernels_avx512.cpp",
                flags: &[
                    "-mavx512f",
                    "-mavx512bw",
                    "-mavx512dq",
                    "-mavx512vl",
                    "-mavx2",
                    "-mpopcnt",
                    "-mpclmul",
                ],
            },
            SimdLeaf {
                lib_name: "wirehair_v3_isa_avx512_gfni",
                macro_name: "WH3_COMPILED_AVX512_GFNI",
                file: "kernels/wh3_kernels_avx512_gfni.cpp",
                flags: &[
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
            },
        ];

        for leaf in candidates {
            if is_msvc || all_flags_supported(&root, is_msvc, leaf.flags) {
                active_leaves.push(leaf);
            }
        }
    } else if is_msvc && target_arch == "aarch64" {
        active_leaves.push(SimdLeaf {
            lib_name: "wirehair_v3_isa_neon",
            macro_name: "WH3_COMPILED_NEON",
            file: "kernels/wh3_kernels_neon.cpp",
            flags: &[],
        });
        if probe_pmull_intrinsic(&root, is_msvc, &[]) {
            active_leaves.push(SimdLeaf {
                lib_name: "wirehair_v3_isa_neon_pmull",
                macro_name: "WH3_COMPILED_NEON_PMULL",
                file: "kernels/wh3_kernels_neon_pmull.cpp",
                flags: &[],
            });
            if probe_compiler.is_like_clang() {
                let sha3_flag = ["/clang:-march=armv8-a+simd+aes+sha3+nosve+nolse"];
                let probe_flags = [sha3_flag[0], "/DWH3_PROBE_SHA3"];
                if probe_pmull_intrinsic(&root, is_msvc, &probe_flags) {
                    active_leaves.push(SimdLeaf {
                        lib_name: "wirehair_v3_isa_neon_sha3",
                        macro_name: "WH3_COMPILED_NEON_SHA3",
                        file: "kernels/wh3_kernels_neon_sha3.cpp",
                        flags: &["/clang:-march=armv8-a+simd+aes+sha3+nosve+nolse"],
                    });
                }
            }
        }
    } else if !is_msvc && (target_arch == "wasm32" || target_arch == "wasm64") {
        println!("cargo:rerun-if-env-changed=WIREHAIR_ENABLE_WASM_SIMD128");
        let target_features = env::var("CARGO_CFG_TARGET_FEATURE").unwrap_or_default();
        let has_simd128_feature = target_features.split(',').any(|f| f.trim() == "simd128");
        let force_simd128 = match env::var("WIREHAIR_ENABLE_WASM_SIMD128") {
            Ok(v) => !matches!(v.trim().to_ascii_lowercase().as_str(), "0" | "off" | "false" | "no"),
            Err(_) => has_simd128_feature,
        };
        if force_simd128 && all_flags_supported(&root, is_msvc, &["-msimd128"]) {
            let wasm_leaf_flags: &'static [&'static str] =
                if all_flags_supported(&root, is_msvc, &["-msimd128", "-mno-relaxed-simd"]) {
                    &["-msimd128", "-mno-relaxed-simd"]
                } else {
                    &["-msimd128"]
                };
            active_leaves.push(SimdLeaf {
                lib_name: "wirehair_v3_isa_wasm_simd128",
                macro_name: "WH3_COMPILED_WASM_SIMD128",
                file: "kernels/wh3_kernels_wasm_simd128.cpp",
                flags: wasm_leaf_flags,
            });
        }
    } else if target_arch == "aarch64" {
        if all_flags_supported(&root, is_msvc, &["-mcpu=generic"]) {
            arm64_pmull_base_flags.push("-mcpu=generic");
        }
        if all_flags_supported(&root, is_msvc, &["-mno-outline-atomics"]) {
            arm64_pmull_base_flags.push("-mno-outline-atomics");
        }
        active_leaves.push(SimdLeaf {
            lib_name: "wirehair_v3_isa_neon",
            macro_name: "WH3_COMPILED_NEON",
            file: "kernels/wh3_kernels_neon.cpp",
            flags: &[],
        });
        let pmull_flag_sets: &[&[&str]] = &[
            &["-march=armv8-a+simd+aes+nosve+nosha3+nolse"],
            &["-march=armv8-a+simd+aes+nosve+nosha3"],
            &["-march=armv8-a+simd+crypto"],
        ];
        for &pf in pmull_flag_sets {
            let mut probe_flags: Vec<&str> = arm64_pmull_base_flags.clone();
            probe_flags.extend_from_slice(pf);
            if all_flags_supported(&root, is_msvc, &probe_flags)
                && probe_pmull_intrinsic(&root, is_msvc, &probe_flags)
            {
                active_leaves.push(SimdLeaf {
                    lib_name: "wirehair_v3_isa_neon_pmull",
                    macro_name: "WH3_COMPILED_NEON_PMULL",
                    file: "kernels/wh3_kernels_neon_pmull.cpp",
                    flags: pf,
                });
                let sha3_flag_sets: &[&[&str]] = &[
                    &["-march=armv8-a+simd+aes+sha3+nosve+nolse"],
                    &["-march=armv8-a+simd+aes+sha3"],
                ];
                for &sha3 in sha3_flag_sets {
                    let mut flags = arm64_pmull_base_flags.clone();
                    flags.extend_from_slice(sha3);
                    if !all_flags_supported(&root, is_msvc, &flags) {
                        continue;
                    }
                    flags.push("-DWH3_PROBE_SHA3");
                    if probe_pmull_intrinsic(&root, is_msvc, &flags) {
                        active_leaves.push(SimdLeaf {
                            lib_name: "wirehair_v3_isa_neon_sha3",
                            macro_name: "WH3_COMPILED_NEON_SHA3",
                            file: "kernels/wh3_kernels_neon_sha3.cpp",
                            flags: sha3,
                        });
                        break;
                    }
                }
                break;
            }
        }
    }

    // 1. Compile baseline core archive FIRST so GNU ld resolves its references to leaf archives.
    let mut core = base_cpp_build(&root, is_msvc);
    core.file(v3_dir.join("wh3_c_api.cpp"))
        .file(v3_dir.join("wh3_prf.cpp"))
        .file(v3_dir.join("wh3_pencil_solver.cpp"))
        .file(v3_dir.join("kernels/wh3_kernels_scalar.cpp"));

    for f in &wasm_baseline_flags {
        core.flag(f);
    }
    for f in &x86_baseline_flags {
        core.flag(f);
    }
    for f in &arm64_baseline_flags {
        core.flag(f);
    }
    let leaf_defs: Vec<&str> = active_leaves.iter().map(|l| l.macro_name).collect();
    for leaf in &active_leaves {
        core.define(leaf.macro_name, "1");
    }
    if !arm64_baseline_flags.is_empty() && !is_msvc {
        let mut arm64_core_extra: Vec<&str> = Vec::new();
        if all_flags_supported(&root, is_msvc, &["-mgeneral-regs-only"]) {
            core.flag("-mgeneral-regs-only");
            arm64_core_extra.push("-mgeneral-regs-only");
        }
        if !verify_arm64_baseline_no_leak(
            &root,
            is_msvc,
            &arm64_baseline_flags,
            &arm64_core_extra,
            &leaf_defs,
            true,
        ) {
            panic!(
                "Finalized AArch64 core baseline configuration leaked post-v8.0/Crypto/SVE/LSE/CRC32/DotProd/FP16 macros (check CXXFLAGS / target-cpu overrides)"
            );
        }
    }
    apply_opt_pgo(&mut core, is_msvc, true);
    core.compile("wirehair_v3_core");

    // 2. Compile each SIMD leaf in its own isolated TU/archive.
    for leaf in &active_leaves {
        let mut lb = base_cpp_build(&root, is_msvc);
        lb.file(v3_dir.join(leaf.file));
        for f in &wasm_baseline_flags {
            lb.flag(f);
        }
        for f in &x86_baseline_flags {
            lb.flag(f);
        }
        if !matches!(
            leaf.lib_name,
            "wirehair_v3_isa_neon_pmull" | "wirehair_v3_isa_neon_sha3"
        ) {
            for f in &arm64_baseline_flags {
                lb.flag(f);
            }
        } else {
            for &f in &arm64_pmull_base_flags {
                lb.flag(f);
            }
        }
        if is_msvc && target_arch == "x86_64" {
            if probe_compiler.is_like_clang() {
                for f in leaf.flags {
                    lb.flag(format!("/clang:{f}"));
                }
            } else {
                match leaf.flags[0] {
                    // Native x64 cl.exe exposes SSSE3/SSE4.1/PCLMULQDQ intrinsics without /arch:AVX.
                    "-mssse3" => {}
                    "-mavx2" => {
                        lb.flag("/arch:AVX2");
                    }
                    "-mavx512f" => {
                        lb.flag("/arch:AVX512");
                    }
                    _ => unreachable!(),
                }
            }
        } else {
            for &f in leaf.flags {
                lb.flag(f);
            }
        }
        apply_opt_pgo(&mut lb, is_msvc, false);
        lb.compile(leaf.lib_name);
    }

    let target_os = env::var("CARGO_CFG_TARGET_OS").unwrap_or_default();
    emit_pgo_link_flags(is_msvc, &target_arch, &target_os);
}
