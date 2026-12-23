// swift-tools-version: 5.9
// Wirehair V3.0 Pure-Binary Matrix-Pencil Erasure Codec (Swift Package Manager)
// Zero unsafe compiler flags so remote Git URL dependencies work directly in Xcode & SwiftPM.

import PackageDescription

let package = Package(
    name: "Wirehair",
    platforms: [
        .iOS(.v14),
        .macOS(.v11),
        .tvOS(.v14),
        .watchOS(.v7),
        .visionOS(.v1),
    ],
    products: [
        .library(
            name: "Wirehair",
            targets: ["Wirehair"]
        ),
    ],
    targets: [
        .target(
            name: "Wirehair",
            path: ".",
            exclude: [
                "AGENTS.md",
                "BENCHMARKS.md",
                "CLAUDE.md",
                "CMakeLists.txt",
                "LICENSE",
                "PATENTS.md",
                "README.md",
                "abi",
                "bench",
                "bindings",
                "ci",
                "cmake",
                "codec/fuzz",
                "codec/v3/CMakeLists.txt",
                "codec/v3/kernels/wh3_kernels_wasm_simd128.cpp",
                "docs",
                "math.md",
                "math_details.md",
                "proofs",
                "results",
                "scripts",
                "test",
            ],
            sources: [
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
                "codec/v3/kernels/wh3_kernels_neon_pmull.cpp",
                "codec/v3/kernels/wh3_kernels_neon_sha3.cpp",
            ],
            publicHeadersPath: "include",
            cxxSettings: [
                .headerSearchPath("include"),
                .headerSearchPath("codec/v3"),
                .define("WIREHAIR_BUILDING", to: "1"),
                .define("WIREHAIR_STATIC", to: "1"),
                .define("WH3_SWIFTPM_BUILD", to: "1"),
            ]
        ),
    ],
    cLanguageStandard: .c99,
    cxxLanguageStandard: .cxx20
)
