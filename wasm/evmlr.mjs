// JavaScript wrapper over the WebAssembly build of evmlr_api.h.
//
//   import { loadEvmlr, BLANK } from './evmlr.mjs';
//   const evmlr = await loadEvmlr();
//
//   // Each mixing server, on its own machine
//   const { publicKey, keyPair } = evmlr.keygen();      // publish publicKey, keep keyPair
//
//   // Election authority: public keys in, public parameters out
//   const id = await evmlr.electionId('Board election 2026');
//   const pp = evmlr.params(id, [pk0, pk1], 8);         // 2 servers, 8 candidates
//
//   // Voter page
//   const ballot = evmlr.cast(pp, voterId, candidate);  // 0..7, or BLANK
//
//   // Bulletin board
//   evmlr.checkBallot(pp, ballot);                       // throws EvmlrError if invalid
//
//   // Servers, in turn
//   let batch = evmlr.firstBatch(pp, board);             // server 0's input
//   const mixes = [];
//   for (let j = 0; j < k; j++) {                        // server j, with its own key only
//     evmlr.verifyMixes(pp, board, mixes);               // servers 0..j-1 checked first
//     const step = evmlr.mix(pp, keyPairOfServer[j], batch, mixes[j - 1] ?? null);
//     mixes.push(step.mix);                              // publish
//     batch = step.batch;                                // hand to server j + 1
//   }
//
//   // Anyone
//   const votes = evmlr.verify(pp, board, evmlr.transcript(pp, mixes));
//
// Every value is a Uint8Array in the format of evmlr_serialize.h, the same
// bytes the native library reads and writes. A vote is a candidate number,
// 0 to ncand - 1, or BLANK (-1); votes come back the same way. Voter ids are
// 64-bit signed integers, as in the native build: pass a BigInt or a
// safe-integer Number; they come back as BigInts.
//
// Casting takes seconds and a gigabyte or more of memory (about 4 s and 1 GB
// at two servers, 10 s and 2.6 GB at three), and checking a ballot a couple
// of seconds: in a page, run them in a Web Worker. The module is wasm64 with
// WebAssembly SIMD: Node 24, Chrome 133 or Firefox 134 and later.
import createEvmlrModule from './build64/evmlr.mjs';

export class EvmlrError extends Error {
  constructor(message, status) {
    super(message);
    this.name = 'EvmlrError';
    this.status = status;
  }
}

/** A blank vote. */
export const BLANK = -1;

export async function loadEvmlr(moduleArgs = {}) {
  const M = await createEvmlrModule(moduleArgs);
  const maxCandidates = M._evmlr_max_candidates();
  const ERR_INVALID = 12;
  const ERR_SPACE = 14;

  // wasm64: the library's pointers and size_t arguments and results cross as
  // BigInt; _malloc's are Numbers. Addresses stay well below 2^53.
  const P = (x) => BigInt(x);
  const u64 = (p) => M.HEAPU64[p / 8];
  const setU64 = (p, v) => { M.HEAPU64[p / 8] = BigInt(v); };

  // Runs fn with an allocator whose blocks are all freed afterwards. The heap
  // can grow during a call, so M.HEAPU8 and friends are re-read every time.
  function scoped(fn) {
    const blocks = [];
    const alloc = (size) => {
      // 8-byte aligned, for the 64-bit fields.
      const p = M._malloc(Math.max(8, size));
      if (!p) throw new EvmlrError('out of memory', 9);
      blocks.push(p);
      return p;
    };
    try {
      return fn(alloc);
    } finally {
      for (const p of blocks) M._free(p);
    }
  }

  function bytesIn(alloc, bytes) {
    if (!(bytes instanceof Uint8Array)) throw new TypeError('expected a Uint8Array');
    const p = alloc(bytes.length);
    M.HEAPU8.set(bytes, p);
    return p;
  }

  // An array of byte strings: [pointer array, length array], 8 bytes an entry.
  function listIn(alloc, list) {
    const ptrs = alloc(8 * list.length);
    const lens = alloc(8 * list.length);
    list.forEach((b, i) => {
      setU64(ptrs + 8 * i, bytesIn(alloc, b));
      setU64(lens + 8 * i, b.length);
    });
    return [ptrs, lens];
  }

  // An evmlr_bytes { uint8_t *data; size_t len; }: 16 bytes on wasm64.
  function bytesOut(alloc) {
    const p = alloc(16);
    setU64(p, 0);
    setU64(p + 8, 0);
    return p;
  }

  function takeBytes(p) {
    const data = Number(u64(p));
    const len = Number(u64(p + 8));
    const out = M.HEAPU8.slice(data, data + len);
    M._evmlr_bytes_free(P(p));
    return out;
  }

  function check(what, status) {
    if (status !== 0) {
      throw new EvmlrError(`${what}: ${M.UTF8ToString(Number(M._evmlr_strerror(status)))}`, status);
    }
  }

  function candidateIn(c) {
    if (!Number.isInteger(c) || c < BLANK || c >= maxCandidates) {
      throw new RangeError(`a vote is a candidate number from 0, or BLANK (${BLANK})`);
    }
    return c;
  }

  function votesOut(p, count) {
    return Array.from(M.HEAP32.subarray(p / 4, p / 4 + count));
  }

  function voterIdIn(id) {
    if (typeof id === 'number' && !Number.isSafeInteger(id)) {
      throw new RangeError('a voter id Number must be a safe integer; pass a BigInt for larger ids');
    }
    const big = BigInt(id);
    if (big !== BigInt.asIntN(64, big)) throw new RangeError('a voter id is a 64-bit signed integer');
    return big;
  }

  return {
    maxCandidates,
    module: M,

    /** Whether this build can make and check ballots for k servers (LaZer: 2 to 4). */
    serversSupported(k) {
      return M._evmlr_servers_supported(k) !== 0;
    },

    /** A 32-byte election id: SHA-256 of a description (string or bytes). */
    async electionId(description) {
      const data = typeof description === 'string' ? new TextEncoder().encode(description) : description;
      return new Uint8Array(await globalThis.crypto.subtle.digest('SHA-256', data));
    },

    /** A server's key pair: { publicKey (to publish), keyPair (to keep secret) }. */
    keygen() {
      return scoped((alloc) => {
        const pk = bytesOut(alloc), kp = bytesOut(alloc);
        check('keygen', M._evmlr_keygen(P(pk), P(kp)));
        return { publicKey: takeBytes(pk), keyPair: takeBytes(kp) };
      });
    },

    /**
     * Public parameters from the election id, the servers' public keys in
     * mixing order, and the number of candidates.
     */
    params(electionId, publicKeys, candidates) {
      if (!(electionId instanceof Uint8Array) || electionId.length !== 32) {
        throw new TypeError('the election id is 32 bytes (see electionId())');
      }
      if (!Number.isInteger(candidates) || candidates < 1 || candidates > maxCandidates) {
        throw new RangeError(`an election has 1 to ${maxCandidates} candidates`);
      }
      return scoped((alloc) => {
        const out = bytesOut(alloc);
        const [ptrs, lens] = listIn(alloc, publicKeys);
        check('params', M._evmlr_params(P(out), P(bytesIn(alloc, electionId)), publicKeys.length, candidates,
                                        P(ptrs), P(lens)));
        return takeBytes(out);
      });
    },

    /** { servers, candidates, electionId } of public parameters. */
    paramsInfo(pp) {
      return scoped((alloc) => {
        const k = alloc(4), nc = alloc(4), id = alloc(32);
        check('paramsInfo', M._evmlr_params_info(P(bytesIn(alloc, pp)), P(pp.length), P(k), P(nc), P(id)));
        return { servers: M.HEAPU32[k / 4], candidates: M.HEAPU32[nc / 4], electionId: M.HEAPU8.slice(id, id + 32) };
      });
    },

    /**
     * Encrypts a vote for candidate (0 to candidates - 1, or BLANK) for
     * voterId (a BigInt, or a safe-integer Number), with its proof. Returns
     * the ballot.
     */
    cast(pp, voterId, candidate) {
      return scoped((alloc) => {
        const out = bytesOut(alloc);
        check('cast', M._evmlr_cast(P(out), P(bytesIn(alloc, pp)), P(pp.length), voterIdIn(voterId),
                                    candidateIn(candidate)));
        return takeBytes(out);
      });
    },

    /**
     * The bulletin board's check: the ballot is for this election, unchanged
     * since it was cast, bound to its voter id, and a correct encryption of a
     * valid vote. Returns the voter id (a BigInt); throws EvmlrError if
     * invalid.
     */
    checkBallot(pp, ballot) {
      return scoped((alloc) => {
        const id = alloc(8);
        check('checkBallot', M._evmlr_check_ballot(P(bytesIn(alloc, pp)), P(pp.length), P(bytesIn(alloc, ballot)),
                                                   P(ballot.length), P(id)));
        return M.HEAP64[id / 8];
      });
    },

    /** checkBallot as a boolean, for filtering. */
    isValidBallot(pp, ballot) {
      try {
        this.checkBallot(pp, ballot);
        return true;
      } catch (e) {
        if (e instanceof EvmlrError && e.status === ERR_INVALID) return false;
        throw e;
      }
    },

    /** Server 0's input batch, from the ballots on the board (in board order). */
    firstBatch(pp, ballots) {
      return scoped((alloc) => {
        const out = bytesOut(alloc);
        const [ptrs, lens] = listIn(alloc, ballots);
        check('firstBatch', M._evmlr_first_batch(P(out), P(bytesIn(alloc, pp)), P(pp.length), P(ptrs), P(lens),
                                                 P(ballots.length)));
        return takeBytes(out);
      });
    },

    /**
     * One server's step, with its own key pair. prevMix is the previous
     * server's mix record (null for server 0). Returns { batch, mix }: the
     * batch for the next server, and the record to publish.
     */
    mix(pp, keyPair, batch, prevMix = null) {
      return scoped((alloc) => {
        const outBatch = bytesOut(alloc), outMix = bytesOut(alloc);
        const prev = prevMix ? bytesIn(alloc, prevMix) : 0;
        check('mix', M._evmlr_mix(P(outBatch), P(outMix), P(bytesIn(alloc, pp)), P(pp.length),
                                  P(bytesIn(alloc, keyPair)), P(keyPair.length), P(bytesIn(alloc, batch)),
                                  P(batch.length), P(prev), P(prevMix ? prevMix.length : 0)));
        return { batch: takeBytes(outBatch), mix: takeBytes(outMix) };
      });
    },

    /** What a mix record says: { server, mixed } (how many ciphertexts it took in and passed on). */
    mixInfo(pp, mix) {
      return scoped((alloc) => {
        const f = alloc(8); // server, n
        check('mixInfo', M._evmlr_mix_info(P(bytesIn(alloc, pp)), P(pp.length), P(bytesIn(alloc, mix)),
                                           P(mix.length), P(f), P(f + 4)));
        return { server: M.HEAPU32[f / 4], mixed: M.HEAPU32[f / 4 + 1] };
      });
    },

    /**
     * Checks the first mixes.length records (server 0's first) against the
     * ballots on the board, as verify would. Server j calls it with the j
     * records before its own, before mixing. Returns how many ciphertexts
     * the last of them passed on (with no records: how many ballots count);
     * throws EvmlrError (status 12) if any fails.
     */
    verifyMixes(pp, ballots, mixes) {
      return scoped((alloc) => {
        const n = alloc(4);
        const [bp, bl] = listIn(alloc, ballots);
        const [mp, ml] = listIn(alloc, mixes);
        check('verifyMixes', M._evmlr_verify_mixes(P(n), P(bytesIn(alloc, pp)), P(pp.length), P(bp), P(bl),
                                                   P(ballots.length), P(mp), P(ml), P(mixes.length)));
        return M.HEAPU32[n / 4];
      });
    },

    /** The k mix records, in server order, as one transcript. */
    transcript(pp, mixes) {
      return scoped((alloc) => {
        const out = bytesOut(alloc);
        const [ptrs, lens] = listIn(alloc, mixes);
        check('transcript', M._evmlr_transcript(P(out), P(bytesIn(alloc, pp)), P(pp.length), P(ptrs), P(lens),
                                                P(mixes.length)));
        return takeBytes(out);
      });
    },

    /**
     * Checks a count from public data: every ballot on the board, in board
     * order, and the transcript. Returns the votes (candidates, or BLANK);
     * throws EvmlrError (status 12) if the count does not verify.
     */
    verify(pp, ballots, transcript) {
      return scoped((alloc) => {
        const cap = Math.max(1, ballots.length);
        const votes = alloc(4 * cap), n = alloc(8);
        const [ptrs, lens] = listIn(alloc, ballots);
        check('verify', M._evmlr_verify(P(votes), P(cap), P(n), P(bytesIn(alloc, pp)), P(pp.length), P(ptrs),
                                        P(lens), P(ballots.length), P(bytesIn(alloc, transcript)),
                                        P(transcript.length)));
        return votesOut(votes, Number(u64(n)));
      });
    },

    /** The votes in the last server's output batch (candidates, or BLANK). */
    results(pp, finalBatch) {
      return scoped((alloc) => {
        const ppPtr = bytesIn(alloc, pp), b = bytesIn(alloc, finalBatch), n = alloc(8);
        let st = M._evmlr_results(0n, 0n, P(n), P(ppPtr), P(pp.length), P(b), P(finalBatch.length));
        const count = Number(u64(n));
        if (st === ERR_SPACE) {
          const votes = alloc(4 * count);
          check('results', M._evmlr_results(P(votes), P(count), P(n), P(ppPtr), P(pp.length), P(b),
                                            P(finalBatch.length)));
          return votesOut(votes, count);
        }
        check('results', st);
        return [];
      });
    },
  };
}
