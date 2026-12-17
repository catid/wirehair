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

    let manifest_dir = PathBuf::from(
        env::var_os("CARGO_MANIFEST_DIR").expect("CARGO_MANIFEST_DIR not set"),
    );

    // Default relative search:
    // 1. <repo>/bindings/rust/wirehair-sys -> <repo> (3 levels up)
    // 2. <repo>/rust/wirehair-sys          -> <repo> (2 levels up)
    for up in [3usize, 2, 4, 1] {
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
    p.join("include/wirehair/wirehair_v3.h").is_file()
        && p.join("codec/v3/wh3_c_api.cpp").is_file()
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

fn all_flags_supported(root: &Path, is_msvc: bool, required: &[&str]) -> bool {
    let probe = base_cpp_build(root, is_msvc);
    required
        .iter()
        .all(|&f| probe.is_flag_supported(f).unwrap_or(false))
}

fn apply_opt_pgo(b: &mut cc::Build, is_msvc: bool) {
    if is_msvc {
        return;
    }
    let mode = env::var("WH_PGO_MODE").unwrap_or_else(|_| "OFF".to_string());
    let mode_uc = mode.trim().to_ascii_uppercase();
    if mode_uc == "OFF" || mode_uc.is_empty() {
        return;
    }
    let pgo_dir = env::var("WH_PGO_DIR").expect("WH_PGO_DIR must be set when WH_PGO_MODE != OFF");
    let comp = b.get_compiler();
    let is_clang = comp.is_like_clang();
    match mode_uc.as_str() {
        "GENERATE" => {
            let _ = std::fs::create_dir_all(&pgo_dir);
            b.flag(&format!("-fprofile-generate={}", pgo_dir));
        }
        "USE" => {
            if is_clang {
                let prof_file = Path::new(&pgo_dir).join("default.profdata");
                let use_arg = if prof_file.is_file() {
                    prof_file.display().to_string()
                } else {
                    pgo_dir
                };
                b.flag(&format!("-fprofile-use={}", use_arg));
                b.flag("-Wno-profile-instr-out-of-date");
                b.flag("-Wno-profile-instr-unprofiled");
                b.flag("-Wno-backend-plugin");
            } else {
                b.flag(&format!("-fprofile-use={}", pgo_dir));
                b.flag("-fprofile-correction");
                b.flag("-fprofile-partial-training");
                b.flag("-Wno-missing-profile");
            }
        }
        other => panic!("Unknown WH_PGO_MODE='{}' (expected OFF, GENERATE, or USE)", other),
    }
}

fn emit_pgo_link_flags(is_msvc: bool, target_arch: &str) {
    if is_msvc {
        return;
    }
    let mode = env::var("WH_PGO_MODE").unwrap_or_else(|_| "OFF".to_string());
    if mode.trim().to_ascii_uppercase() != "GENERATE" {
        return;
    }
    let comp = cc::Build::new().cpp(true).get_compiler();
    if comp.is_like_clang() {
        let rt_name = format!("libclang_rt.profile-{}.a", target_arch);
        if let Ok(out) = comp.to_command().arg(format!("--print-file-name={}", rt_name)).output() {
            if out.status.success() {
                let p = String::from_utf8_lossy(&out.stdout).trim().to_string();
                if Path::new(&p).is_file() {
                    let out_dir = PathBuf::from(env::var_os("OUT_DIR").expect("OUT_DIR"));
                    let dst = out_dir.join("libwh3_clang_rt_profile.a");
                    let _ = std::fs::copy(&p, &dst);
                    println!("cargo:rustc-link-search=native={}", out_dir.display());
                    println!("cargo:rustc-link-lib=static:+whole-archive=wh3_clang_rt_profile");
                }
            }
        }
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
        "codec/v3/wh3_c_api.cpp",
        "codec/v3/wh3_prf.cpp",
        "codec/v3/wh3_pencil_solver.cpp",
        "codec/v3/kernels/wh3_kernels_scalar.cpp",
        "codec/v3/kernels/wh3_kernels_ssse3.cpp",
        "codec/v3/kernels/wh3_kernels_avx2.cpp",
        "codec/v3/kernels/wh3_kernels_avx2_gfni.cpp",
        "codec/v3/kernels/wh3_kernels_avx512.cpp",
        "codec/v3/kernels/wh3_kernels_avx512_gfni.cpp",
        "codec/v3/kernels/wh3_kernels_neon.cpp",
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
        } else if probe.is_flag_supported("-march=armv8-a+simd").unwrap_or(false) {
            flags.push("-march=armv8-a+simd".to_string());
            if probe.get_compiler().is_like_clang() {
                for feat in ["-sha3", "-crypto", "-sve", "-lse"] {
                    flags.push("-Xclang".to_string());
                    flags.push("-target-feature".to_string());
                    flags.push("-Xclang".to_string());
                    flags.push(feat.to_string());
                }
            }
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
    if !is_msvc && target_arch == "x86_64" {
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
            if all_flags_supported(&root, is_msvc, leaf.flags) {
                active_leaves.push(leaf);
            }
        }
    } else if !is_msvc && target_arch == "aarch64" {
        active_leaves.push(SimdLeaf {
            lib_name: "wirehair_v3_isa_neon",
            macro_name: "WH3_COMPILED_NEON",
            file: "kernels/wh3_kernels_neon.cpp",
            flags: &[],
        });
    }

    // 1. Compile baseline core archive FIRST so GNU ld resolves its references to leaf archives.
    let mut core = base_cpp_build(&root, is_msvc);
    core.file(v3_dir.join("wh3_c_api.cpp"))
        .file(v3_dir.join("wh3_prf.cpp"))
        .file(v3_dir.join("wh3_pencil_solver.cpp"))
        .file(v3_dir.join("kernels/wh3_kernels_scalar.cpp"));

    for f in &x86_baseline_flags {
        core.flag(f);
    }
    for f in &arm64_baseline_flags {
        core.flag(f);
    }
    for leaf in &active_leaves {
        core.define(leaf.macro_name, "1");
    }
    apply_opt_pgo(&mut core, is_msvc);
    core.compile("wirehair_v3_core");

    // 2. Compile each SIMD leaf in its own isolated TU/archive.
    for leaf in &active_leaves {
        let mut lb = base_cpp_build(&root, is_msvc);
        lb.file(v3_dir.join(leaf.file));
        for f in &x86_baseline_flags {
            lb.flag(f);
        }
        for f in &arm64_baseline_flags {
            lb.flag(f);
        }
        for &f in leaf.flags {
            lb.flag(f);
        }
        apply_opt_pgo(&mut lb, is_msvc);
        lb.compile(leaf.lib_name);
    }

    emit_pgo_link_flags(is_msvc, &target_arch);
}
