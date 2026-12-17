use std::env;
use std::path::{Path, PathBuf};
use std::process::Command;

const NANORQ_REPO: &str = "https://github.com/ursoid-tech/nanorq.git";
const NANORQ_REV: &str = "873ce1827ab3c8941a37a2bb98a0f1ad19f129ed";

fn is_nanorq_root(p: &Path) -> bool {
    p.join("include/nanorq_core.h").is_file()
        && p.join("lib/nanorq_core.c").is_file()
        && p.join("deps/obl/oblas_lite.c").is_file()
}

fn ensure_nanorq_src(out_dir: &Path) -> PathBuf {
    if let Some(dir) = env::var_os("NANORQ_SRC_DIR") {
        let p = PathBuf::from(dir);
        assert!(
            is_nanorq_root(&p),
            "NANORQ_SRC_DIR={} is not a valid ursoid-tech/nanorq checkout",
            p.display()
        );
        return p;
    }

    let dst = out_dir.join("nanorq_src");
    if is_nanorq_root(&dst) {
        let head = Command::new("git")
            .args(["-C", dst.to_str().unwrap(), "rev-parse", "HEAD"])
            .output();
        if let Ok(out) = head {
            if out.status.success()
                && String::from_utf8_lossy(&out.stdout).trim() == NANORQ_REV
            {
                return dst;
            }
        }
        let _ = std::fs::remove_dir_all(&dst);
    }

    let status = Command::new("git")
        .args(["clone", "--quiet", NANORQ_REPO, dst.to_str().unwrap()])
        .status()
        .expect("failed to spawn git clone for ursoid-tech/nanorq");
    assert!(
        status.success(),
        "git clone {} failed (set NANORQ_SRC_DIR or NANORQ_DISABLE=1)",
        NANORQ_REPO
    );

    let status = Command::new("git")
        .args(["-C", dst.to_str().unwrap(), "checkout", "--quiet", NANORQ_REV])
        .status()
        .expect("failed to spawn git checkout for ursoid-tech/nanorq");
    assert!(
        status.success(),
        "git checkout {} failed in {}",
        NANORQ_REV,
        dst.display()
    );

    assert!(is_nanorq_root(&dst), "nanorq checkout incomplete");
    dst
}

fn main() {
    println!("cargo:rustc-check-cfg=cfg(has_nanorq)");
    println!("cargo:rerun-if-env-changed=NANORQ_DISABLE");
    println!("cargo:rerun-if-env-changed=NANORQ_SRC_DIR");
    println!("cargo:rerun-if-changed=csrc/nanorq_shim.c");

    if env::var("NANORQ_DISABLE").as_deref() == Ok("1") {
        return;
    }

    let out_dir = PathBuf::from(env::var_os("OUT_DIR").expect("OUT_DIR not set"));
    let nrq = ensure_nanorq_src(&out_dir);

    let mut b = cc::Build::new();
    b.include(&nrq)
        .include(nrq.join("include"))
        .include(nrq.join("deps"))
        .define("_DEFAULT_SOURCE", None)
        .define("_FILE_OFFSET_BITS", "64")
        .opt_level(3)
        .flag("-std=c11")
        .flag("-march=native")
        .flag("-funroll-loops")
        .flag("-ftree-vectorize")
        .flag("-fno-lto")
        .warnings(false);

    let core_files = [
        "lib/chooser.c",
        "lib/nanorq_core.c",
        "lib/ops.c",
        "lib/params.c",
        "lib/partition.c",
        "lib/sopi.c",
        "lib/precode.c",
        "lib/rand.c",
        "lib/tuple.c",
        "lib/uvec.c",
        "deps/obl/oblas_common.c",
        "deps/obl/oblas_lite.c",
    ];
    for rel in core_files {
        b.file(nrq.join(rel));
    }
    b.file("csrc/nanorq_shim.c");
    b.compile("nanorq_shootout");

    println!("cargo:rustc-cfg=has_nanorq");
}
