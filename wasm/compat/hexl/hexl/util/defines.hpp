// Intel HEXL's hexl/util/defines.hpp, which its CMake generates from
// defines.hpp.in, as it would for clang (Emscripten). For wasm/build-deps.sh,
// which compiles HEXL without its CMake.
#pragma once

#define HEXL_USE_CLANG

// Avoid unused variable warnings
#define HEXL_UNUSED(x) (void)(x)
