#!/usr/bin/env bash
# Build what the voter's side needs for WebAssembly (wasm64), with Emscripten:
# GMP, MPFR and FLINT, then Intel HEXL and LaZer from the submodule. The
# result goes to wasm/deps64/prefix, which Makefile.wasm links against.
#
#   git submodule update --init third_party/lazer   # once, for LaZer
#   wasm/build-deps.sh                              # about ten minutes
#   JOBS=8 wasm/build-deps.sh                       # limit parallelism
#
# Each part is skipped when its library is already there; delete
# wasm/deps64/prefix/lib/lib<name>.a to rebuild one.
#
# Why wasm64 (-m64, the memory64 proposal): LaZer passes its 64-bit limbs
# straight to GMP's mpn functions, so GMP's limb must be 64 bits too. It is the
# size of a long, which is 32 bits on wasm32 and 64 on wasm64. wasm64 also
# lifts wasm32's 4 GB ceiling; the voter's proof needs about 1.2 GB at two
# servers and 2.5 GB natively at three.
#
# LaZer and HEXL are built from copies under wasm/deps64/src; the submodule and
# the native build are not touched:
#
#   - HEXL: only its portable sources (the NATIVE_SRC of hexl/CMakeLists.txt),
#     compiled directly rather than through its CMake. wasm/compat/hexl stands
#     in for Google's cpu_features, which only knows real CPUs: it reports no
#     AVX-512, so HEXL takes its scalar code everywhere.
#   - LaZer: patches/lazer/*.patch, in order (each says why), then lazer.h
#     generated as LaZer's Makefile does, and src/lazer.c, its HEXL wrapper and
#     Falcon (which LaZer's blind signatures use, and lazer.c includes) compiled.
#
# Requires emcc/em++/emconfigure/emmake on PATH (source emsdk_env.sh), curl,
# tar, unzip, patch, m4 (GMP's configure) and a host C compiler.
set -euo pipefail

GMP_VERSION=${GMP_VERSION:-6.3.0}
MPFR_VERSION=${MPFR_VERSION:-4.2.2}
FLINT_VERSION=${FLINT_VERSION:-3.6.0}

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/.." && pwd)
DEPS=$HERE/deps64
SRC=$DEPS/src
PREFIX=$DEPS/prefix
JOBS=${JOBS:-$(nproc 2>/dev/null || echo 4)}
LAZER=${LAZER_DIR:-$ROOT/third_party/lazer}

# -O3 for speed; no -msimd128 or -pthread, so the libraries need neither WASM
# SIMD nor SharedArrayBuffer. -m64 everywhere, the linker included: FLINT
# merges its objects with a bare `$(LD) -r`, which would otherwise read them
# as wasm32.
export CFLAGS="-O3 -m64"
export CXXFLAGS="-O3 -m64"
export LDFLAGS="-m64"
EMCC="emcc -m64"
EMXX="em++ -m64"

for tool in emcc em++ emconfigure emmake emar curl tar unzip patch m4; do
    command -v "$tool" >/dev/null || { echo "build-deps: '$tool' not found on PATH" >&2; exit 1; }
done
if [ ! -f "$LAZER/src/lazer.c" ]; then
    echo "build-deps: no LaZer at $LAZER; run 'git submodule update --init third_party/lazer'" >&2
    exit 1
fi

mkdir -p "$SRC" "$PREFIX/lib" "$PREFIX/include"

fetch() { # url file
    if [ ! -f "$SRC/$2" ]; then
        curl -fL --retry 3 -o "$SRC/$2.part" "$1"
        mv "$SRC/$2.part" "$SRC/$2"
    fi
}

# --- GMP -------------------------------------------------------------------
# --host=none selects the generic C limb code (no assembly); on wasm64 a limb
# is 64 bits. The build-time helpers (gen-fac, gen-bases, ...) must run on the
# build machine, so CC_FOR_BUILD points at the host compiler.
if [ ! -f "$PREFIX/lib/libgmp.a" ]; then
    fetch "https://gmplib.org/download/gmp/gmp-$GMP_VERSION.tar.xz" "gmp-$GMP_VERSION.tar.xz"
    rm -rf "$SRC/gmp-$GMP_VERSION"
    tar -C "$SRC" -xf "$SRC/gmp-$GMP_VERSION.tar.xz"
    (
        cd "$SRC/gmp-$GMP_VERSION"
        emconfigure ./configure --prefix="$PREFIX" --host=none --build="$(./config.guess)" \
            --disable-assembly --disable-shared --enable-static --disable-cxx \
            CC_FOR_BUILD="${CC_FOR_BUILD:-cc}"
        emmake make -j"$JOBS"
        emmake make install
    )
    grep -q "define GMP_LIMB_BITS *64" "$PREFIX/include/gmp.h" || {
        echo "build-deps: GMP was built with limbs other than 64 bits" >&2; exit 1; }
fi

# --- MPFR (FLINT >= 3 requires it) ------------------------------------------
if [ ! -f "$PREFIX/lib/libmpfr.a" ]; then
    fetch "https://www.mpfr.org/mpfr-$MPFR_VERSION/mpfr-$MPFR_VERSION.tar.xz" "mpfr-$MPFR_VERSION.tar.xz"
    rm -rf "$SRC/mpfr-$MPFR_VERSION"
    tar -C "$SRC" -xf "$SRC/mpfr-$MPFR_VERSION.tar.xz"
    (
        cd "$SRC/mpfr-$MPFR_VERSION"
        emconfigure ./configure --prefix="$PREFIX" --host=wasm64-unknown-emscripten \
            --disable-shared --enable-static --disable-thread-safe \
            --with-gmp="$PREFIX"
        emmake make -j"$JOBS"
        emmake make install
    )
fi

# --- FLINT -------------------------------------------------------------------
if [ ! -f "$PREFIX/lib/libflint.a" ]; then
    fetch "https://github.com/flintlib/flint/releases/download/v$FLINT_VERSION/flint-$FLINT_VERSION.tar.gz" "flint-$FLINT_VERSION.tar.gz"
    rm -rf "$SRC/flint-$FLINT_VERSION"
    tar -C "$SRC" -xf "$SRC/flint-$FLINT_VERSION.tar.gz"
    (
        cd "$SRC/flint-$FLINT_VERSION"
        emconfigure ./configure --prefix="$PREFIX" --host=wasm64-unknown-emscripten \
            --disable-shared --enable-static --disable-assembly --disable-pthread \
            --without-blas --without-ntl \
            --with-gmp="$PREFIX" --with-mpfr="$PREFIX"
        emmake make -j"$JOBS" library CC="$EMCC" LD="$EMCC"
        emmake make install CC="$EMCC" LD="$EMCC"
    )
fi

# --- Intel HEXL (LaZer's NTTs), portable sources only -------------------------
if [ ! -f "$PREFIX/lib/libhexl.a" ]; then
    rm -rf "$SRC/hexl-development" "$SRC/hexl-obj"
    unzip -q "$LAZER/third_party/hexl-development.zip" -d "$SRC"
    mkdir -p "$SRC/hexl-obj"
    (
        cd "$SRC/hexl-development/hexl"
        for f in eltwise/eltwise-mult-mod.cpp eltwise/eltwise-reduce-mod.cpp \
                 eltwise/eltwise-sub-mod.cpp eltwise/eltwise-add-mod.cpp \
                 eltwise/eltwise-fma-mod.cpp eltwise/eltwise-cmp-add.cpp \
                 eltwise/eltwise-cmp-sub-mod.cpp ntt/ntt-internal.cpp \
                 ntt/ntt-radix-2.cpp ntt/ntt-radix-4.cpp number-theory/number-theory.cpp; do
            $EMXX $CXXFLAGS -std=c++17 -I"$HERE/compat/hexl" -Iinclude -I. \
                -c "$f" -o "$SRC/hexl-obj/$(basename "$f" .cpp).o"
        done
    )
    emar rcs "$PREFIX/lib/libhexl.a" "$SRC"/hexl-obj/*.o
fi

# --- LaZer ---------------------------------------------------------------------
if [ ! -f "$PREFIX/lib/liblazer.a" ]; then
    L=$SRC/lazer
    rm -rf "$L"
    mkdir -p "$L/third_party" "$L/obj"
    cp -r "$LAZER/src" "$LAZER/config.h" "$L/"
    for p in "$ROOT"/patches/lazer/*.patch; do
        echo "build-deps: applying $(basename "$p")"
        patch -s -d "$L" -p1 < "$p"
    done
    # Falcon, unpacked and patched as LaZer's Makefile does.
    unzip -q "$LAZER/third_party/Falcon-impl-20211101.zip" -d "$L/third_party"
    patch -s -d "$L/third_party/Falcon-impl-20211101" -p1 < "$L/src/falcon.patch"
    # lazer.h, as LaZer's Makefile generates it.
    {
        cat "$L/src/lazer-in1.h"; echo
        echo "#ifndef LAZER_CONFIG_H"; echo "#define LAZER_CONFIG_H"; echo
        cat "$L/config.h"; echo
        echo "#endif"; echo
        cat "$L/src/lazer-in2.h"; echo
        cat "$L/src/moduli.h"
    } > "$L/lazer.h"
    (
        cd "$L"
        # LaZer's limbs go to GMP as they are: unsigned long long here, GMP's
        # unsigned long, both 64 bits on wasm64 (patches/lazer/0002 says why
        # limb_t stays as it is). Clang refuses one for the other without the
        # first flag; the second keeps -O3 from assuming they never alias.
        $EMCC $CFLAGS -DNDEBUG -Wno-incompatible-pointer-types -fno-strict-aliasing -I. \
            -Ithird_party/Falcon-impl-20211101 -I"$PREFIX/include" \
            -c src/lazer.c -o obj/lazer.o
        $EMXX $CXXFLAGS -std=c++17 -DNDEBUG -Isrc -I"$HERE/compat/hexl" \
            -I"$SRC/hexl-development/hexl/include" -c src/hexl.cpp -o obj/hexl.o
        for f in codec common falcon fft fpr keygen rng shake sign vrfy; do
            $EMCC $CFLAGS -Ithird_party/Falcon-impl-20211101 \
                -c "third_party/Falcon-impl-20211101/$f.c" -o "obj/falcon-$f.o"
        done
        emar rcs "$PREFIX/lib/liblazer.a" obj/*.o
    )
    # lazer.h includes "src/moduli.h"; natively -I$(LAZER_DIR) finds it.
    mkdir -p "$PREFIX/include/src"
    cp "$L/lazer.h" "$PREFIX/include/lazer.h"
    cp "$L/src/moduli.h" "$PREFIX/include/src/moduli.h"
fi

echo "build-deps: done, static libraries in $PREFIX/lib"
