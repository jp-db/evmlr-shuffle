# WebAssembly build (wasm64)

The voter's side of the protocol builds to WebAssembly with Emscripten:

| Binary | What it tests |
| --- | --- |
| `evmlr_mlpke`, `evmlr_otse`, `evmlr_hpke` | The encryption layers |
| `evmlr_ballot` | A k-layer ballot, and the secrets its proof needs |
| `evmlr_user_proof` | The voter's proof of correct encryption, with LaZer |

The servers' side stays native. The ZK⋆ proof of shuffle and decryption
(`evmlr_zk.c`) computes its NTT with AVX2 intrinsics, and the shuffle and
voting are built on it. There is no JavaScript API yet; these are the test
and benchmark binaries, run under Node.

## Building

You need [Emscripten](https://emscripten.org) on `PATH` (`source
emsdk_env.sh`; tested with 7.0.0), Node 24 or later, and curl, tar, unzip,
patch and m4.

```sh
git submodule update --init third_party/lazer
wasm/build-deps.sh             # once, about ten minutes
make -f Makefile.wasm test     # build, then run the test suites under Node
make -f Makefile.wasm bench    # the benchmarks
node wasm/build64/evmlr_user_proof.js test
```

`wasm/build-deps.sh` builds everything into `wasm/deps64/prefix`:

- GMP, MPFR and FLINT, cross-compiled.
- Intel HEXL, LaZer's NTT library. Only its portable sources are built,
  without its CMake. `wasm/compat/hexl` stands in for the CPU-detection
  library it reads its AVX-512 flags from; there is no x86 CPU, so it
  reports none.
- LaZer, from a copy of `third_party/lazer` with `patches/lazer/*.patch`
  applied in order. The submodule and the native build are not changed.

Objects go to `wasm/build64`. The `integration` branch's wasm32 build uses
`wasm/deps` and `wasm/build`, so the two do not mix when switching branches.

## Why wasm64

LaZer passes its 64-bit limbs to GMP's `mpn` functions as they are, so GMP's
limb has to be 64 bits as well. A GMP limb is the size of a `long`: 32 bits
on wasm32, 64 on wasm64 (`-m64`, WebAssembly's memory64). wasm64 also lifts
wasm32's 4 GB address limit.

The engine needs memory64: Node 24, Chrome 133 or Firefox 134 and later.

## What changes from the native build

| Native | WebAssembly |
| --- | --- |
| `getrandom`, `/dev/urandom` | `getentropy`: `crypto.getRandomValues` in browsers, `randomFillSync` in Node |
| `cpucycles` (rdtsc) | `performance.now()`, in nanoseconds |
| LaZer's prover on a thread with a 1 GiB stack | The main stack, 64 MB (`STACK_SIZE` in `Makefile.wasm`); no threads, so no `SharedArrayBuffer` |
| LaZer with AES-NI | LaZer's generic AES, made constant-time and fast by `patches/lazer/0001` |
| HEXL's AVX-512 kernels when the CPU has them | HEXL's scalar code |

LaZer is compiled with `-Wno-incompatible-pointer-types -fno-strict-aliasing`,
and so is `evmlr_user_proof.c`, which includes `lazer.h`. LaZer's limb type is
`uint64_t`, which Emscripten makes `unsigned long long`, while GMP's is
`unsigned long`. Both are 64 bits, but clang refuses to pass one for the
other. Retyping LaZer's limb to match GMP is not an option: clang then
miscompiles LaZer's add-with-carry at `-O3`, and the prover never finishes.
`patches/lazer/0002-emscripten.patch` explains this.

## Patches to LaZer

Each patch starts with an explanation of why it is needed and how it was
checked.

- `0001-generic-constant-time-aes.patch`: LaZer's generic AES-256-CTR, which
  every target except x86-64 uses, inverted each S-box byte bit by bit. The
  voter's proof took 50 s. The patch replaces it with BearSSL's bitsliced,
  constant-time AES. The keystream is the same as AES-NI's, so proofs verify
  across builds.
- `0002-emscripten.patch`: LaZer's `TARGET` becomes generic off x86-64, and
  Emscripten is added as a platform: headers, no x86 intrinsics, and add and
  subtract with carry through clang builtins.

## Timings

The voter's proof on a Ryzen 7 5700X, wasm64 under Node 26. Peak memory is
for proving alone, which is all a voter does. Verifying is the board's job,
and the board runs natively.

| Servers | Build | Prove | Verify | Peak memory (prover) | Proof |
| --- | --- | --- | --- | --- | --- |
| 2 | Native, AES-NI | 1.3 s | 0.85 s | 0.86 GB | 108.9 KiB |
| 2 | wasm64 | 3.75 s | 2.1 s | 1.0 GB (1.2 GB with the verifier) | 108.9 KiB |
| 3 | Native, AES-NI | 4.0 to 5.4 s | 2.35 to 3.3 s | 2.5 GB | 187.7 KiB |
| 3 | wasm64 | 9.1 to 11.1 s | 4.7 to 5.8 s | 2.6 GB (3.2 GB with the verifier) | 187.7 KiB |

The two-server wasm64 numbers come from `make -f Makefile.wasm bench`.
At either size, proofs made in wasm64 verify natively, and the other way
round.

The test suite is built for two servers. To run it at three:

```sh
make -f Makefile.wasm clean
make -f Makefile.wasm test EXTRA_CFLAGS=-DUSER_K=3   # about two minutes, 3.3 GB
make -f Makefile.wasm clean                          # back to the default
```

The 64 MB stack (`STACK_SIZE`) is enough at three servers. Natively, the
prover overflows an 8 MB stack there.

A browser voter at three servers therefore needs about 2.6 GB. That is
within wasm64's limits, and desktop browsers should allow it, but this has
not been tried. Mobile browsers often stop a page well before that. Two
servers, at about 1 GB, is the safer target for phones.
