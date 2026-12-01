/*
 * Stand-in for Google cpu_features' cpuinfo_x86.h, for building Intel HEXL
 * to WebAssembly (wasm/build-deps.sh). HEXL reads these flags once, in
 * hexl/util/cpu-features.hpp, to choose its AVX-512 kernels at run time.
 * There is no x86 CPU to ask, and the AVX-512 sources are not compiled, so
 * every flag is 0 and HEXL takes its scalar code.
 */
#pragma once

namespace cpu_features {

struct X86Features {
    int avx512f = 0;
    int avx512dq = 0;
    int avx512vl = 0;
    int avx512ifma = 0;
    int avx512vbmi2 = 0;
};

struct X86Info {
    X86Features features;
};

inline X86Info GetX86Info() { return X86Info(); }

}  // namespace cpu_features
