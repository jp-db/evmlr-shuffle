# evmlr-shuffle

[![CI](https://github.com/dfaranha/evmlr-shuffle/actions/workflows/ci.yml/badge.svg)](https://github.com/dfaranha/evmlr-shuffle/actions/workflows/ci.yml)

Implementation of the Proof of Shuffle and primitives of the paper "Efficient Verifiable Mixnets from Lattices,
Revisited" by Jonathan Bootle, Vadim Lyubashevsky, and Antonio Merino-Gallardo (https://eprint.iacr.org/2025/658).

## Overview

This repository provides an implementation of the Proof of Shuffle protocol based on lattice-based cryptography. 
The implementation includes the necessary primitives and algorithms to create and verify shuffles of encrypted messages.

### Requirements

FLINT is required to run the code in this repository. 
We recommend installing FLINT via the package manager or directly from the [FLINT website](http://flintlib.org/).
The code has been tested with FLINT versions 3.3.1 and 3.6.0.

[LaZer](https://github.com/dfaranha/lazer), for the voters' proofs of
correct encryption, is the submodule `third_party/lazer`, on the `skip-zeros`
branch of a fork with fixes and speed-ups. Fetch it with
`git submodule update --init third_party/lazer` (not recursive); the first
`make` then builds it and HEXL, which takes a few minutes and needs cmake and
unzip. `make LAZER_DIR=/path/to/lazer` uses another checkout. Without LaZer
those proofs are skipped (`lazer/README.md`).

## Primitives

The implementation includes the following key primitives:

- **Commitment Scheme**: A lattice-based commitment scheme based on the instantiation by Ajtai.
- **MLPKE**: Module-Lattice Public Key Encryption scheme, this scheme also underlies Kyber's encryption.
- **OTSE**: A lattice-based One-Time Symmetric Encryption scheme.
- **HPKE**: A lattice-based Hybrid Public Key Encryption scheme, relies on **OTSE** and **MLPKE**.

And the proofs that make the mixnet verifiable (`PROOF-SYSTEM.md`, option A′):

- **ZK⋆** (`evmlr_zk_proof.c`, `SHUFFLE-ZK.md`): an LNP22-style proof system
  over FLINT, linear in time and memory in the number of messages. Each server
  proves its shuffle (Protocol 1) and its decryption of the layer it removes
  (Section 3.3) in one ZK⋆ statement.
- **The voter's proof of correct encryption** (`evmlr_user_proof.c`): one
  LaZer linear proof per ballot (`evmlr_ballot.c`), across all its layers,
  which also shows that the vote is X^j with j < NCAND, or 0 (one candidate,
  or a blank vote), bound to the election and the voter; servers check it
  before decrypting.
- **Voting** (`evmlr_voting.c`): each party's step on its own (keys,
  parameters, casting, the board's check, one server's mix, verification of
  the mix records), with the parameters derived from the election id.
- **Serialization and the byte API** (`evmlr_serialize.c`, `evmlr_api.c`):
  strict, platform-independent encodings of every object, and a C ABI on
  byte strings for an external application, also built as `libevmlr.so` and
  into WebAssembly.

## Running the Code

`make` compiles every binary; it no longer runs anything, so it is safe to use
as a quick syntax check. Parallel builds are supported: `make -j$(nproc)`.

| Command | What it does |
| --- | --- |
| `make` / `make build` | Compile every binary |
| `make test` | Run the test suites only — fast, this is the inner development loop |
| `make bench` | Run the benchmark suites only — slow |
| `make run` | Run tests and benchmarks for every binary (the old `make` behaviour) |
| `make <name>` | Build and run one binary, e.g. `make shuffle` or `make commit` |
| `make election` | Run an election end to end: 25 voters, 8 candidates, 3 servers (about 3 minutes and 3.1 GB) |
| `make shared` | Build `libevmlr.so`, the library behind `evmlr_api.h` |
| `make help` | List the available targets |
| `make clean` | Remove build artifacts |

The binaries themselves take an optional mode argument, so a single component
can be exercised directly:

```sh
./evmlr_shuffle.bin test    # tests only
./evmlr_shuffle.bin bench   # benchmarks only
./evmlr_shuffle.bin         # both (same as `all`)
```

Test failures are reported through the exit status, so `make test` fails loudly
and can be wired into CI.

`make election` runs the voting protocol end to end, each party with only what
it has (`evmlr_election.c`): the voters encrypt their votes, X^j for one of the
candidates, and prove their ballots; the board verifies them; each server in
turn takes the previous server's published outputs, removes its layer,
shuffles, and publishes a mix record, which is verified against its inputs
before the next server runs; the last outputs are tallied against the votes,
and the whole chain of records is verified again. It also checks that the board refuses a ballot
changed after its proof, and that a server's record fails for an output it
changed or a ballot it replaced, or with a byte appended, and that the board
refuses a ballot copied
under another voter's ID: each voter's proof is bound to the election and the
voter. Everything public goes through bytes: each ballot is published and read
back before the board sees it, and each server publishes its commitment D, its
outputs and its proof (P, W and u at 12 bits a coefficient, then ZK⋆'s own
encoding); the verifier builds the statement from the previous list and those
bytes alone, and the next server takes its input from the outputs as read. It
prints the measured sizes of the ballots, the voters' proofs and each server's
publication.
The size is set at build time, e.g.
`rm -f evmlr_election.bin && make election EXTRA_CFLAGS=-DELECTION_VOTERS=4`
(also `-DNCAND`, `-DELECTION_SERVERS`). It is not part of `make test`.

At 1000 voters casting takes about 4 of an election's 8.5 hours, so
`EVMLR_BALLOT_CACHE=file ./evmlr_election.bin` keeps the ballots between runs.
Without the file, the election is set up from a fresh seed, run as usual, and
the file gets the seed, the casting time, and every vote, ballot and proof.
With it, setup is replayed from the seed (the public matrices, the keys and the
election identifier, which each proof is bound to) and the ballots are read
instead of cast; the casting time reported is the one measured when the file
was made. Everything after casting runs as without it, the board's check of
every proof included. A file made for another size, or by an older version,
is refused.

### Continuous integration

`.github/workflows/ci.yml` builds and runs the test suites on every push and
pull request, in two configurations: the usual `-march=native` build and a
portable one (`ARCH=`) that checks the code still compiles without it.

The workflow pins `ubuntu-26.04` rather than `ubuntu-latest`, because this code
needs the FLINT >= 3.2 random-state API (`flint_rand_init`) and Ubuntu 24.04 —
which `ubuntu-latest` still resolves to — only packages FLINT 3.0.1.

Benchmarks are not run in CI; shared runners make the timings meaningless. To
treat compiler warnings as errors, add `EXTRA_CFLAGS=-Werror` to the build step.

Build flags can be overridden without editing the Makefile:

```sh
make ARCH=                      # portable build, without -march=native
make OPT=-O0                    # unoptimised, for debugging
make EXTRA_CFLAGS=-fsanitize=address
```

Even the portable build needs an x86-64 processor with AES-NI and AVX2:
`fastrandombytes.c` uses the former and the NTT in `evmlr_zk.c` the latter, and
both get the flags for them whatever `ARCH` is.

### WebAssembly

Everything also builds to WebAssembly with Emscripten, as wasm64 with
WebAssembly SIMD, through a separate makefile that leaves the native build
untouched: the voter's LaZer proof, the servers' ZK⋆ proof (its AVX2 NTT and
the SSE4.1 Gaussian sampler run on Emscripten's x86 SIMD emulation), voting,
serialization and the byte API, with a JavaScript wrapper:

```sh
git submodule update --init third_party/lazer
wasm/build-deps.sh          # once: GMP, MPFR, FLINT, HEXL and LaZer for wasm64
make -f Makefile.wasm test  # build, then run the test suites under Node
make -f Makefile.wasm demo  # an election through the JavaScript library
```

See [wasm/README.md](wasm/README.md) for what the build changes, the patches
it applies to LaZer (`patches/lazer/`), the JavaScript API, and timings.

### Running an election

Each party runs only its own step, and only bytes pass between them:

1. every mixing server generates its own key pair and publishes the public
   key (`evmlr_voting_keygen`);
2. the public parameters are built from the election id, the number of
   candidates and the k public keys (`evmlr_voting_pp_init`). The OTSE
   matrices, the shuffle's commitment key and the matrix A of each server's
   key are expanded from hashes, so nobody chooses them;
3. a voter casts a ballot, a vote for one candidate or a blank one, with one
   LaZer proof that it is a correct k-layer encryption of such a vote. The
   bulletin board accepts a ballot only if `evmlr_voting_check_ballot`
   holds. The proof is bound to the election id and the voter id and covers
   every byte of the ballot, so a ballot copied under another voter id,
   replayed in another election, or changed anywhere, is refused;
4. the ballots that count (the last valid one of each voter) are the first
   batch. Server j = 0, ..., k − 1 in turn checks the records of servers
   0..j − 1 (`evmlr_voting_verify_mixes`), then runs `evmlr_voting_mix_step`
   with its own key: it decrypts its layer, shuffles, and publishes a mix
   record, its outputs with one ZK⋆ proof of the shuffle and of correct
   decryption. Every ballot was proven well formed before any decryption,
   so no server ever has a ciphertext to drop. A single ciphertext left is
   mixed too, shuffled with a copy of itself;
5. anyone checks the k mix records against the board
   (`evmlr_voting_verify_counting`); the last server's outputs are the votes.

`evmlr_voting_setup` and `evmlr_voting_counting_transcript` still run all of
this in one process with every key, for tests and benchmarks only.

Voter authentication and eligibility are out of scope: they belong to the
application that uses the library. The library takes the voter id it is
given, binds it into the ballot's proof and applies the revote policy to it
(the last valid ballot of each id counts), but it does not check who may
post under an id. The bulletin board must authenticate voters before it
accepts a ballot; anyone it lets post under an id can replace that voter's
ballot with a valid one of their own.

### Integration with an application

`evmlr_api.h` is the entry point for an external application: a C ABI on
byte strings, with no FLINT types in the header, one function per party and
step (`evmlr_keygen`, `evmlr_params`, `evmlr_cast`, `evmlr_check_ballot`,
`evmlr_first_batch`, `evmlr_verify_mixes`, `evmlr_verify_mixes_from`,
`evmlr_mix`, `evmlr_mix_info`, `evmlr_transcript`, `evmlr_verify`, `evmlr_results`). A vote is a candidate
number or `EVMLR_BLANK`; voter ids are `int64_t` in every build, the
browser's included. `make shared` builds it into `libevmlr.so`; the
WebAssembly module exports the same functions (except
`evmlr_verify_mixes_from`, which only a board needs), and `wasm/evmlr.mjs` wraps
them for JavaScript. `make api` runs an election through it end to end.

`evmlr_serialize.h` defines the bytes: public parameters, a server's public
key and key pair, ballots, the batches servers hand on, mix records and
counting transcripts. They are platform-independent: a ballot cast in the
browser build verifies in the native one, and a mix record made by either
verifies in the other. Format version 6; earlier formats are
refused.

To tweak the parameters of the schemes, mainly the number of messages, you can
modify `evmlr_params.h` in the root directory. Header dependencies are tracked,
so editing it rebuilds everything that depends on it.

## TODO

- [x] Hide which vote is whose. Each ballot used to publish a proof for each
      of its k layers, and each could be matched to one server's output, which
      linked every voter to their vote through every shuffle. The voter now
      gives one LaZer proof over the whole ballot, whose inner layers are part
      of the witness, never public; it is checked before any decryption and
      not carried past it.
- [x] Check all of a ballot before it goes on the board. The voter's proof
      covers every layer and every byte, and binds the election and the voter.
- [x] Prove that a vote is well formed. The voter's proof shows the vote is
      X^j for one of the election's candidates, or 0 (blank), so the board
      refuses any other; `evmlr_cast` takes a candidate number. Ranked or
      n-out-of-m votes would need another statement.
- [x] Verify a partial chain of mix records (`evmlr_voting_verify_mixes`,
      `evmlr_verify_mixes`, `verifyMixes`), so server j refuses a bad chain
      before it mixes.
- [x] Mix a single remaining ciphertext, shuffled with a copy of itself.
- [x] Make voter ids the same size in every build (`int64_t`; BigInt in
      JavaScript).
- [x] Derive the OTSE matrices and the shuffle's commitment key from hashes
      of the election, so that a separate server or verifier recomputes them
      and nobody chooses them.
- [x] Expand the matrix A of each server's public key from a hash of a public
      seed. Servers used to choose A: one that published A = 0 and t = 0 had
      every short vector as a valid secret key, could pick one after seeing
      the ballots, and so destroy a vote in a count that still verified.
- [ ] Optimize the implementation for performance. Multiplication in R_q now
      uses the CRT decomposition (`evmlr_crt.c`); the remaining headroom is in
      keeping operands in the split representation between operations instead
      of converting per multiplication.
- [ ] Free the keypairs allocated inside the benchmark timing loops (`bench()`
      in `evmlr_mlpke.c` and `evmlr_hpke.c` regenerate a keypair per iteration
      without clearing the previous one). Harness-only, but it is why leak
      detection is disabled for the benchmark phase in CI.
- [ ] Add more detailed documentation and comments in the code.
- [ ] Separate the tests and benchmarks into their own files (they can already be run independently via `make test` / `make bench`, but still live behind `#ifdef MAIN` in the implementation files).
- [ ] Fix a bug where if a proof of shuffle is run multiple times it sometimes
      fails (this is likely due to a variable changing state unexpectedly).
      Not reproducible as of the memory-ownership fixes: 400 consecutive proofs
      (`./evmlr_shuffle.bin bench`, four runs of 100) completed without a
      failure, and the suites are clean under ASan, UBSan and valgrind. The
      ownership bugs fixed there -- outputs being re-initialised on top of a
      live allocation -- are a plausible cause, but this has not been confirmed,
      so the item stays open until someone reproduces it or agrees to close it.
- [x] Split ZK⋆'s carries into two blocks, Protocol 1's few large ones and the
      decryption's many small ones, each with its own projection and width.
- [x] Implement the proof of correct decryption that each mixing server owes
      (knowledge of the secret key, the bound on the seed decryption error, and
      correct rounding), with the shuffle in one ZK⋆ statement.
- [x] Prove the shuffle in zero-knowledge, soundly at q = 3109 (ZK⋆, which
      lifts to a proof modulus p = 2^52 - 395). The earlier linear and binary
      proofs over R_q could not be sound at that modulus (`PROOF-SYSTEM.md`)
      and are removed.
- [ ] The voter's proof needs about 0.9 GB at two servers, 2.5 GB at three and
      4.5 GB at four (LaZer's prover), natively and in WebAssembly alike; the
      voting test runs it at `VOTING_TEST_K` (2).
- [ ] In a count, each server re-checks every ballot's proof before it mixes
      (about 0.85 s each at two servers, 2.4 s at three). The board needs to
      only once, for the first batch: `evmlr_verify_mixes_from` checks the
      records from there. A board that publishes which
      ballots it accepted could let servers start from
      `evmlr_voting_batch_from_checked`, trading that for trusting the board.
- [x] Voters prove correct encryption of their whole ballot (LaZer), checked
      before any server decrypts.

**WARNING**: This is a prototype implementation for research purposes only. It is not optimized for performance or security.
