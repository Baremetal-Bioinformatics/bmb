//! Compiles `shim/*.cu` into a static library when the `cuda` feature is on,
//! or `shim/metal/` (Objective-C shim + embedded metallib) with `metal`.
//! Env overrides: BMB_NVCC (default /usr/local/cuda/bin/nvcc),
//! BMB_CUDA_ARCH (default sm_121, GB10), BMB_METALLIB (a prebuilt
//! metallib of the same source, for hosts without the Metal compiler).
//! With `hip` (which implies `cuda`) the same `shim/*.cu` are compiled by
//! hipcc instead, with shim/hip/ first on the include path (stand-ins for
//! <cuda_runtime.h> and <cub/cub.cuh>). Env: BMB_HIPCC (default
//! /opt/rocm/bin/hipcc), BMB_HIP_ARCH (default gfx1150, Radeon 890M).
use std::{
    env,
    path::{Path, PathBuf},
    process::Command,
};

const SOURCES: &[&str] = &[
    "shim/smoke.cu",
    "shim/stream.cu",
    "shim/seed.cu",
    "shim/star_seed.cu",
    "shim/pairhmm.cu",
    "shim/ksw.cu",
    "shim/extend.cu",
    "shim/fused.cu",
];

// CUDA-only shims (use cuBLASLt FP8 / Blackwell features not ported to HIP yet).
const CUDA_ONLY_SOURCES: &[&str] = &["shim/dv_minalign.cu", "shim/dv_infer.cu"];

fn main() {
    println!("cargo:rerun-if-changed=shim");
    println!("cargo:rerun-if-env-changed=BMB_NVCC");
    println!("cargo:rerun-if-env-changed=BMB_CUDA_ARCH");
    println!("cargo:rerun-if-env-changed=BMB_METALLIB");
    println!("cargo:rerun-if-env-changed=BMB_HIPCC");
    println!("cargo:rerun-if-env-changed=BMB_HIP_ARCH");
    let cuda = env::var_os("CARGO_FEATURE_CUDA").is_some();
    let metal = env::var_os("CARGO_FEATURE_METAL").is_some();
    assert!(
        !(cuda && metal),
        "features `cuda` and `metal` are exclusive"
    );
    if metal {
        build_metal();
    }
    if !cuda {
        return;
    }
    if env::var_os("CARGO_FEATURE_HIP").is_some() {
        build_hip();
        return;
    }
    let nvcc = env::var("BMB_NVCC").unwrap_or_else(|_| "/usr/local/cuda/bin/nvcc".into());
    let arch = env::var("BMB_CUDA_ARCH").unwrap_or_else(|_| "sm_121".into());
    let out = PathBuf::from(env::var("OUT_DIR").unwrap());
    let lib = out.join("libbmb_gpu_shim.a");
    let status = Command::new(&nvcc)
        .args([
            "-std=c++17",
            "-O3",
            "-lineinfo",
            "--fmad=false",
            "-lib",
            "-Xcompiler",
            "-fPIC",
        ])
        .arg(format!("-arch={arch}"))
        .arg("-I/usr/local/cuda/include/cccl")
        .arg("-o")
        .arg(&lib)
        .args(SOURCES)
        .args(CUDA_ONLY_SOURCES)
        .status()
        .unwrap_or_else(|e| panic!("failed to run {nvcc}: {e}; set BMB_NVCC"));
    assert!(status.success(), "nvcc failed");
    let cuda_root = PathBuf::from(&nvcc)
        .parent()
        .and_then(|p| p.parent())
        .unwrap()
        .to_path_buf();
    println!("cargo:rustc-link-search=native={}", out.display());
    println!(
        "cargo:rustc-link-search=native={}",
        cuda_root.join("lib64").display()
    );
    println!("cargo:rustc-link-lib=static=bmb_gpu_shim");
    println!("cargo:rustc-link-lib=dylib=cudart");
    println!("cargo:rustc-link-lib=dylib=cublasLt");
    println!("cargo:rustc-link-lib=dylib=stdc++");
}

/// `hip`: SOURCES through hipcc for AMD GPUs. The kernels assume 32-lane
/// warps, so only wave32 targets (RDNA, gfx10+) are accepted. Floating point
/// contraction is off, matching nvcc's `--fmad=false`: kernels must match the
/// CPU port bit for bit.
fn build_hip() {
    let hipcc = env::var("BMB_HIPCC").unwrap_or_else(|_| "/opt/rocm/bin/hipcc".into());
    let arch = env::var("BMB_HIP_ARCH").unwrap_or_else(|_| "gfx1150".into());
    assert!(
        arch.starts_with("gfx1"),
        "BMB_HIP_ARCH={arch}: the kernels need 32-lane warps (RDNA, gfx10+)"
    );
    let out = PathBuf::from(env::var("OUT_DIR").unwrap());
    let mut objects = Vec::new();
    for src in SOURCES {
        let obj = out.join(Path::new(src).with_extension("o").file_name().unwrap());
        let status = Command::new(&hipcc)
            .args([
                "-x",
                "hip",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-fPIC",
                // Set here, not only in shim/hip/cuda_runtime.h, so `#ifdef
                // BMB_HIP` holds in every source whatever its include order.
                "-DBMB_HIP=1",
                "-Wno-unused-result",
                "-Wno-unused-value",
                "-Ishim/hip",
                "-Ishim",
            ])
            .arg(format!("--offload-arch={arch}"))
            .arg("-c")
            .arg(src)
            .arg("-o")
            .arg(&obj)
            .status()
            .unwrap_or_else(|e| panic!("failed to run {hipcc}: {e}; set BMB_HIPCC"));
        assert!(status.success(), "hipcc failed on {src}");
        objects.push(obj);
    }
    let lib = out.join("libbmb_gpu_shim.a");
    let _ = std::fs::remove_file(&lib);
    let status = Command::new("ar")
        .arg("crs")
        .arg(&lib)
        .args(&objects)
        .status()
        .expect("failed to run ar");
    assert!(status.success(), "ar failed");
    let rocm = PathBuf::from(&hipcc)
        .parent()
        .and_then(|p| p.parent())
        .unwrap()
        .to_path_buf();
    println!("cargo:rustc-link-search=native={}", out.display());
    println!("cargo:rustc-link-search=native={}", rocm.join("lib").display());
    println!("cargo:rustc-link-lib=static=bmb_gpu_shim");
    println!("cargo:rustc-link-lib=dylib=amdhip64");
    println!("cargo:rustc-link-lib=dylib=stdc++");
}

const METAL_KERNELS: &[&str] = &[
    "shim/metal/smoke.metal",
    "shim/metal/ksw.metal",
    "shim/metal/seed.metal",
    "shim/metal/star_seed.metal",
    "shim/metal/fused.metal",
    "shim/metal/dv_minalign.metal",
];

/// `xcrun <args>`, panicking with the command line on failure.
fn xcrun(args: &[&str]) {
    let status = Command::new("xcrun")
        .args(args)
        .status()
        .unwrap_or_else(|e| panic!("failed to run xcrun: {e}"));
    assert!(status.success(), "xcrun {} failed", args.join(" "));
}

/// METAL_KERNELS → one metallib at `metallib`.
fn compile_kernels(out: &Path, metallib: &Path) {
    // Xcode can expose a placeholder metal executable in its default
    // toolchain even after the separate Metal component is installed.
    // Keep the default on hosts with a working bundled compiler.
    let bundled = Command::new("xcrun")
        .args(["-sdk", "macosx", "metal", "--version"])
        .output()
        .is_ok_and(|output| output.status.success());
    let run = |args: &[&str]| {
        if bundled {
            xcrun(args);
        } else {
            xcrun(&[&["--toolchain", "Metal"][..], args].concat());
        }
    };
    let mut airs = Vec::new();
    for src in METAL_KERNELS {
        let air = out.join(Path::new(src).with_extension("air").file_name().unwrap());
        // Fast math is off: kernels must match the CPU port bit for bit.
        run(&[
            "-sdk",
            "macosx",
            "metal",
            "-std=metal3.1",
            // The library records its minimum OS; without this it is the
            // build host's, and an older macOS refuses a prebuilt metallib.
            "-mmacosx-version-min=15.0",
            "-O3",
            "-fno-fast-math",
            "-c",
            src,
            "-o",
            air.to_str().unwrap(),
        ]);
        airs.push(air.to_str().unwrap().to_owned());
    }
    let mut args = vec!["-sdk", "macosx", "metallib", "-o", metallib.to_str().unwrap()];
    args.extend(airs.iter().map(String::as_str));
    run(&args);
}

/// The kernels' metallib in OUT_DIR: compiled from METAL_KERNELS, or copied
/// from BMB_METALLIB (built from the same source elsewhere: the Metal
/// compiler is a separate download that a host may lack).
fn metallib(out: &Path) -> PathBuf {
    let metallib = out.join("bmb.metallib");
    if let Some(prebuilt) = env::var_os("BMB_METALLIB") {
        println!("cargo:rerun-if-changed={}", Path::new(&prebuilt).display());
        std::fs::copy(&prebuilt, &metallib)
            .unwrap_or_else(|e| panic!("BMB_METALLIB {prebuilt:?}: {e}"));
    } else {
        compile_kernels(out, &metallib);
    }
    metallib
}

/// The metallib, embedded as a C byte array next to the ObjC shim, so the
/// binary carries its kernels (no runtime path lookup).
fn build_metal() {
    let out = PathBuf::from(env::var("OUT_DIR").unwrap());
    let path = |p: &PathBuf| p.to_str().unwrap().to_owned();
    let metallib = metallib(&out);
    let bytes = std::fs::read(&metallib).unwrap();
    let mut c = String::from("#include <stddef.h>\nconst unsigned char bmb_metallib[] = {");
    for (i, b) in bytes.iter().enumerate() {
        if i % 24 == 0 {
            c.push('\n');
        }
        c.push_str(&format!("{b},"));
    }
    c.push_str(&format!(
        "\n}};\nconst size_t bmb_metallib_len = {};\n",
        bytes.len()
    ));
    let data_c = out.join("metallib_data.c");
    std::fs::write(&data_c, c).unwrap();

    let shim_o = out.join("bmb_metal.o");
    let dv_o = out.join("dv_metal.o");
    let data_o = out.join("metallib_data.o");
    xcrun(&[
        "clang",
        "-c",
        "-O2",
        "-fobjc-arc",
        "-Wall",
        "-Werror",
        "shim/metal/bmb_metal.m",
        "-o",
        &path(&shim_o),
    ]);
    xcrun(&[
        "clang++",
        "-c",
        "-std=c++17",
        "-O3",
        "-fobjc-arc",
        "-Wall",
        "-Werror",
        "shim/metal/dv_metal.mm",
        "-o",
        &path(&dv_o),
    ]);
    xcrun(&["clang", "-c", "-O2", &path(&data_c), "-o", &path(&data_o)]);
    let lib = out.join("libbmb_gpu_shim.a");
    let _ = std::fs::remove_file(&lib);
    xcrun(&[
        "libtool",
        "-static",
        "-o",
        &path(&lib),
        &path(&shim_o),
        &path(&dv_o),
        &path(&data_o),
    ]);

    println!("cargo:rustc-link-search=native={}", out.display());
    println!("cargo:rustc-link-lib=static=bmb_gpu_shim");
    for framework in [
        "Metal",
        "MetalPerformanceShaders",
        "MetalPerformanceShadersGraph",
        "Foundation",
        "IOKit",
        "CoreFoundation",
    ] {
        println!("cargo:rustc-link-lib=framework={framework}");
    }
    println!("cargo:rustc-link-lib=dylib=c++");
}
