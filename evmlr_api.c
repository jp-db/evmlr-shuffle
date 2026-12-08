#include "evmlr_api.h"

#include <stdlib.h>
#include <string.h>

#include "evmlr_serialize.h"
#include "evmlr_utils.h"

#ifdef MAIN
#include "test.h"
#include "bench.h"
#endif

/* The decoding errors are evmlr_serialize.h's, with the same numbers. */
_Static_assert((int) EVMLR_ERR_TRUNCATED == (int) EVMLR_SER_ERR_TRUNCATED, "status codes");
_Static_assert((int) EVMLR_ERR_ARG == (int) EVMLR_SER_ERR_ARG, "status codes");
_Static_assert((int) EVMLR_ERR_KEY == (int) EVMLR_SER_ERR_KEY, "status codes");
_Static_assert((int) EVMLR_ERR_INVALID == (int) EVMLR_SER_ERR_INVALID, "status codes");
_Static_assert(EVMLR_ELECTION_ID_BYTES == EVMLR_ELECTION_ID_LEN, "election id length");

void evmlr_bytes_free(evmlr_bytes *b) {
    if (b != NULL) {
        free(b->data);
        b->data = NULL;
        b->len = 0;
    }
}

const char *evmlr_strerror(int status) {
    switch (status) {
        case EVMLR_ERR_SPACE:       return "output array too small";
        case EVMLR_ERR_UNSUPPORTED: return "no voter's proof for this many servers in this build";
        default:                    return evmlr_ser_strerror(status);
    }
}

uint32_t evmlr_max_candidates(void) {
    return DEGREE_N;
}

int evmlr_servers_supported(uint32_t k) {
    return k >= 1 && k <= 64 && evmlr_user_proof_available((slong) k);
}

/* ---------------------------------------------------------------------------
 * Helpers
 * ------------------------------------------------------------------------- */

static void empty(evmlr_bytes *b) {
    if (b != NULL) {
        b->data = NULL;
        b->len = 0;
    }
}

/* Hands a finished buffer to the caller, or frees it if anything failed. */
static int take(evmlr_bytes *out, evmlr_buf_t *b, int st) {
    if (st == EVMLR_OK && b->failed) {
        st = EVMLR_ERR_NOMEM;
    }
    if (st != EVMLR_OK) {
        evmlr_buf_clear(b);
        return st;
    }
    out->data = b->data;
    out->len = b->len;
    return EVMLR_OK;
}

static int from_voting(int st) {
    switch (st) {
        case EVMLR_VOTING_OK:          return EVMLR_OK;
        case EVMLR_VOTING_ERR_KEY:     return EVMLR_ERR_KEY;
        case EVMLR_VOTING_ERR_NOMEM:   return EVMLR_ERR_NOMEM;
        case EVMLR_VOTING_ERR_PROOF:   return EVMLR_ERR_UNSUPPORTED;
        default:                       return EVMLR_ERR_ARG;
    }
}

static void rand_init(flint_rand_t state) {
    ulong seed[2];

    evmlr_utils_random(seed, sizeof(seed));
    flint_rand_init(state);
    flint_rand_set_seed(state, seed[0], seed[1]);
}

/* Decodes n ballots into a fresh array; on failure nothing is left to free. */
static int decode_ballots(evmlr_voting_submission_struct **out, const evmlr_voting_pp_t pp,
                          const uint8_t *const *ballots, const size_t *lens, size_t n) {
    evmlr_voting_submission_struct *subs;

    *out = NULL;
    if (n > 0 && (ballots == NULL || lens == NULL)) {
        return EVMLR_ERR_ARG;
    }
    if (n > (size_t) WORD_MAX || (subs = (evmlr_voting_submission_struct *) malloc((n ? n : 1) * sizeof(*subs))) == NULL) {
        return EVMLR_ERR_NOMEM;
    }
    for (size_t i = 0; i < n; i++) {
        int st = evmlr_deserialize_submission(&subs[i], pp, ballots[i], lens[i]);
        if (st != EVMLR_OK) {
            for (size_t l = 0; l < i; l++) {
                evmlr_voting_submission_clear(&subs[l], pp);
            }
            free(subs);
            return st;
        }
    }
    *out = subs;
    return EVMLR_OK;
}

static void free_ballots(evmlr_voting_submission_struct *subs, size_t n, const evmlr_voting_pp_t pp) {
    for (size_t i = 0; i < n; i++) {
        evmlr_voting_submission_clear(&subs[i], pp);
    }
    free(subs);
}

/* Writes the n votes (1 x 1 matrices) as candidates, EVMLR_BLANK for 0.
 * EVMLR_ERR_INVALID if one is not a vote of this election, which a verified
 * count never has. */
static int write_votes(int32_t *votes, size_t cap, size_t *n_votes, const nmod_poly_mat_struct *v, slong n,
                       const evmlr_voting_pp_t pp) {
    if (n_votes != NULL) {
        *n_votes = (size_t) n;
    }
    if ((size_t) n > cap || (n > 0 && votes == NULL)) {
        return EVMLR_ERR_SPACE;
    }
    for (slong i = 0; i < n; i++) {
        slong c = evmlr_voting_vote_candidate(&v[i], pp);
        if (c < EVMLR_VOTING_BLANK) {
            return EVMLR_ERR_INVALID;
        }
        votes[i] = (int32_t) c;
    }
    return EVMLR_OK;
}

/* ---------------------------------------------------------------------------
 * Keys and parameters
 * ------------------------------------------------------------------------- */

int evmlr_keygen(evmlr_bytes *pk, evmlr_bytes *keypair) {
    evmlr_mlpke_keypair_t kp;
    evmlr_buf_t b_pk, b_kp;
    flint_rand_t state;
    int st;

    empty(pk);
    empty(keypair);
    if (pk == NULL || keypair == NULL) {
        return EVMLR_ERR_ARG;
    }
    rand_init(state);
    evmlr_voting_keygen(kp, state);
    evmlr_buf_init(&b_pk);
    evmlr_buf_init(&b_kp);
    st = take(pk, &b_pk, evmlr_serialize_pk(&b_pk, kp->pk));
    if (st == EVMLR_OK) {
        st = take(keypair, &b_kp, evmlr_serialize_keypair(&b_kp, kp));
        if (st != EVMLR_OK) {
            evmlr_bytes_free(pk);
        }
    }
    /* The secret is in keypair now (or nowhere); wipe the working copy. */
    nmod_poly_mat_zero(kp->sk->s);
    evmlr_mlpke_keypair_clear(kp);
    flint_rand_clear(state);
    return st;
}

int evmlr_params(evmlr_bytes *pp_out, const uint8_t election_id[EVMLR_ELECTION_ID_BYTES], uint32_t k,
                 uint32_t ncand, const uint8_t *const *pks, const size_t *pk_lens) {
    evmlr_mlpke_pk_t *keys;
    evmlr_voting_pp_t pp;
    evmlr_buf_t b;
    uint32_t done = 0;
    int st = EVMLR_OK;

    empty(pp_out);
    if (pp_out == NULL || election_id == NULL || k < 1 || pks == NULL || pk_lens == NULL || ncand < 1
        || ncand > evmlr_max_candidates()) {
        return EVMLR_ERR_ARG;
    }
    if (!evmlr_servers_supported(k)) {
        return EVMLR_ERR_UNSUPPORTED;
    }
    if ((keys = (evmlr_mlpke_pk_t *) malloc((size_t) k * sizeof(evmlr_mlpke_pk_t))) == NULL) {
        return EVMLR_ERR_NOMEM;
    }
    for (; done < k && st == EVMLR_OK; done++) {
        st = evmlr_deserialize_pk(keys[done], pks[done], pk_lens[done]);
        if (st != EVMLR_OK) {
            break;
        }
    }
    if (st == EVMLR_OK) {
        evmlr_voting_pp_init(pp, election_id, (slong) k, (slong) ncand, (const evmlr_mlpke_pk_t *) keys);
        evmlr_buf_init(&b);
        st = take(pp_out, &b, evmlr_serialize_pp(&b, pp));
        evmlr_voting_pp_clear(pp);
    }
    for (uint32_t j = 0; j < done; j++) {
        nmod_poly_mat_clear(keys[j]->A);
        nmod_poly_mat_clear(keys[j]->t);
    }
    free(keys);
    return st;
}

int evmlr_params_info(const uint8_t *pp_in, size_t pp_len, uint32_t *k, uint32_t *ncand,
                      uint8_t election_id[EVMLR_ELECTION_ID_BYTES]) {
    evmlr_voting_pp_t pp;
    int st = evmlr_deserialize_pp(pp, pp_in, pp_len);

    if (st != EVMLR_OK) {
        return st;
    }
    if (k != NULL) {
        *k = (uint32_t) pp->k;
    }
    if (ncand != NULL) {
        *ncand = (uint32_t) pp->ncand;
    }
    if (election_id != NULL) {
        memcpy(election_id, pp->election_id, EVMLR_ELECTION_ID_BYTES);
    }
    evmlr_voting_pp_clear(pp);
    return EVMLR_OK;
}

/* ---------------------------------------------------------------------------
 * Ballots
 * ------------------------------------------------------------------------- */

int evmlr_cast(evmlr_bytes *ballot, const uint8_t *pp_in, size_t pp_len, int64_t voter_id, int32_t candidate) {
    evmlr_voting_submission_t sub;
    evmlr_voting_pp_t pp;
    nmod_poly_mat_t v;
    flint_rand_t state;
    evmlr_buf_t b;
    int st;

    empty(ballot);
    if (ballot == NULL) {
        return EVMLR_ERR_ARG;
    }
    if ((st = evmlr_deserialize_pp(pp, pp_in, pp_len)) != EVMLR_OK) {
        return st;
    }
    if (!evmlr_voting_vote_init(v, candidate, pp)) {
        evmlr_voting_pp_clear(pp);
        return EVMLR_ERR_ARG;
    }
    rand_init(state);
    evmlr_voting_submission_init(sub, pp);
    st = from_voting(evmlr_voting_casting(sub, voter_id, v, pp, state));
    if (st == EVMLR_OK) {
        evmlr_buf_init(&b);
        st = take(ballot, &b, evmlr_serialize_submission(&b, sub, pp));
    }
    evmlr_voting_submission_clear(sub, pp);
    nmod_poly_mat_clear(v);
    flint_rand_clear(state);
    evmlr_voting_pp_clear(pp);
    return st;
}

int evmlr_check_ballot(const uint8_t *pp_in, size_t pp_len, const uint8_t *ballot, size_t ballot_len,
                       int64_t *voter_id) {
    evmlr_voting_submission_t sub;
    evmlr_voting_pp_t pp;
    int st;

    if ((st = evmlr_deserialize_pp(pp, pp_in, pp_len)) != EVMLR_OK) {
        return st;
    }
    st = evmlr_deserialize_submission(sub, pp, ballot, ballot_len);
    if (st == EVMLR_OK) {
        if (voter_id != NULL) {
            *voter_id = sub->voter_id;
        }
        st = evmlr_voting_check_ballot(pp, sub) ? EVMLR_OK : EVMLR_ERR_INVALID;
        evmlr_voting_submission_clear(sub, pp);
    }
    evmlr_voting_pp_clear(pp);
    return st;
}

/* ---------------------------------------------------------------------------
 * Mixing
 * ------------------------------------------------------------------------- */

int evmlr_first_batch(evmlr_bytes *batch_out, const uint8_t *pp_in, size_t pp_len,
                      const uint8_t *const *ballots, const size_t *ballot_lens, size_t n) {
    evmlr_voting_submission_struct *subs;
    evmlr_voting_batch_t batch;
    evmlr_voting_pp_t pp;
    evmlr_buf_t b;
    int st;

    empty(batch_out);
    if (batch_out == NULL) {
        return EVMLR_ERR_ARG;
    }
    if ((st = evmlr_deserialize_pp(pp, pp_in, pp_len)) != EVMLR_OK) {
        return st;
    }
    if ((st = decode_ballots(&subs, pp, ballots, ballot_lens, n)) == EVMLR_OK) {
        st = from_voting(evmlr_voting_batch_from_submissions(batch, (const evmlr_voting_submission_t *) subs,
                                                             (slong) n, pp));
        if (st == EVMLR_OK) {
            evmlr_buf_init(&b);
            st = take(batch_out, &b, evmlr_serialize_batch(&b, batch, pp));
            evmlr_voting_batch_clear(batch);
        }
        free_ballots(subs, n, pp);
    }
    evmlr_voting_pp_clear(pp);
    return st;
}

int evmlr_mix(evmlr_bytes *out_batch, evmlr_bytes *mix_out, const uint8_t *pp_in, size_t pp_len,
              const uint8_t *keypair, size_t keypair_len, const uint8_t *in_batch, size_t in_len,
              const uint8_t *prev_mix, size_t prev_len) {
    evmlr_voting_pp_t pp;
    evmlr_mlpke_keypair_t kp;
    evmlr_voting_batch_t in, out;
    evmlr_voting_mix_t mix;
    int st, have_kp = 0, have_in = 0;

    empty(out_batch);
    empty(mix_out);
    if (out_batch == NULL || mix_out == NULL) {
        return EVMLR_ERR_ARG;
    }
    if ((st = evmlr_deserialize_pp(pp, pp_in, pp_len)) != EVMLR_OK) {
        return st;
    }
    if ((st = evmlr_deserialize_keypair(kp, keypair, keypair_len)) == EVMLR_OK) {
        have_kp = 1;
        st = evmlr_deserialize_batch(in, pp, in_batch, in_len);
    }
    if (st == EVMLR_OK) {
        have_in = 1;
        if (in->layer >= pp->k) {
            st = EVMLR_ERR_ARG; /* the votes: nothing left to mix */
        } else if (in->layer == 0) {
            st = prev_mix == NULL ? EVMLR_OK : EVMLR_ERR_ARG;
        } else if (prev_mix == NULL) {
            st = EVMLR_ERR_ARG;
        } else {
            evmlr_voting_mix_t prev;

            st = evmlr_deserialize_mix(prev, pp, prev_mix, prev_len);
            if (st == EVMLR_OK) {
                if (prev->j != in->layer - 1 || !evmlr_voting_batch_matches_mix(in, prev, pp)) {
                    st = EVMLR_ERR_INVALID;
                }
                evmlr_voting_mix_clear(prev);
            }
        }
    }
    if (st == EVMLR_OK) {
        flint_rand_t state;

        rand_init(state);
        st = from_voting(evmlr_voting_mix_step(out, mix, in, kp, pp, state));
        flint_rand_clear(state);
        if (st == EVMLR_OK) {
            evmlr_buf_t b_out, b_mix;

            evmlr_buf_init(&b_out);
            evmlr_buf_init(&b_mix);
            st = take(out_batch, &b_out, evmlr_serialize_batch(&b_out, out, pp));
            if (st == EVMLR_OK) {
                st = take(mix_out, &b_mix, evmlr_serialize_mix(&b_mix, mix, pp));
                if (st != EVMLR_OK) {
                    evmlr_bytes_free(out_batch);
                }
            }
            evmlr_voting_batch_clear(out);
            evmlr_voting_mix_clear(mix);
        }
    }
    if (have_in) {
        evmlr_voting_batch_clear(in);
    }
    if (have_kp) {
        nmod_poly_mat_zero(kp->sk->s);
        evmlr_mlpke_keypair_clear(kp);
    }
    evmlr_voting_pp_clear(pp);
    return st;
}

int evmlr_mix_info(const uint8_t *pp_in, size_t pp_len, const uint8_t *mix_in, size_t mix_len,
                   uint32_t *server, uint32_t *n) {
    evmlr_voting_pp_t pp;
    evmlr_voting_mix_t mix;
    int st;

    if ((st = evmlr_deserialize_pp(pp, pp_in, pp_len)) != EVMLR_OK) {
        return st;
    }
    if ((st = evmlr_deserialize_mix(mix, pp, mix_in, mix_len)) == EVMLR_OK) {
        if (server != NULL) *server = (uint32_t) mix->j;
        if (n != NULL) *n = (uint32_t) mix->n;
        evmlr_voting_mix_clear(mix);
    }
    evmlr_voting_pp_clear(pp);
    return st;
}

/* ---------------------------------------------------------------------------
 * The count
 * ------------------------------------------------------------------------- */

int evmlr_transcript(evmlr_bytes *transcript, const uint8_t *pp_in, size_t pp_len,
                     const uint8_t *const *mixes, const size_t *mix_lens, size_t k) {
    evmlr_voting_transcript_t tr;
    evmlr_voting_pp_t pp;
    evmlr_buf_t b;
    int st;

    empty(transcript);
    if (transcript == NULL || mixes == NULL || mix_lens == NULL) {
        return EVMLR_ERR_ARG;
    }
    if ((st = evmlr_deserialize_pp(pp, pp_in, pp_len)) != EVMLR_OK) {
        return st;
    }
    if (k != (size_t) pp->k) {
        evmlr_voting_pp_clear(pp);
        return EVMLR_ERR_ARG;
    }
    tr->k = pp->k;
    tr->mixes = (evmlr_voting_mix_struct *) calloc(k, sizeof(evmlr_voting_mix_struct));
    if (tr->mixes == NULL) {
        evmlr_voting_pp_clear(pp);
        return EVMLR_ERR_NOMEM;
    }
    for (size_t j = 0; j < k && st == EVMLR_OK; j++) {
        st = evmlr_deserialize_mix(&tr->mixes[j], pp, mixes[j], mix_lens[j]);
        if (st == EVMLR_OK && tr->mixes[j].j != (slong) j) {
            st = EVMLR_ERR_ARG; /* out of order */
        }
    }
    if (st == EVMLR_OK) {
        evmlr_buf_init(&b);
        st = take(transcript, &b, evmlr_serialize_transcript(&b, tr, pp));
    }
    evmlr_voting_transcript_clear(tr);
    evmlr_voting_pp_clear(pp);
    return st;
}

int evmlr_verify(int32_t *votes, size_t cap, size_t *n_votes, const uint8_t *pp_in, size_t pp_len,
                 const uint8_t *const *ballots, const size_t *ballot_lens, size_t n,
                 const uint8_t *transcript, size_t transcript_len) {
    evmlr_voting_submission_struct *subs;
    evmlr_voting_transcript_t tr;
    evmlr_voting_pp_t pp;
    nmod_poly_mat_t *results;
    slong counted;
    int st;

    if (n_votes != NULL) {
        *n_votes = 0;
    }
    if ((st = evmlr_deserialize_pp(pp, pp_in, pp_len)) != EVMLR_OK) {
        return st;
    }
    if ((st = evmlr_deserialize_transcript(tr, pp, transcript, transcript_len)) != EVMLR_OK) {
        evmlr_voting_pp_clear(pp);
        return st;
    }
    if ((st = decode_ballots(&subs, pp, ballots, ballot_lens, n)) == EVMLR_OK) {
        results = (nmod_poly_mat_t *) malloc((n ? n : 1) * sizeof(nmod_poly_mat_t));
        if (results == NULL) {
            st = EVMLR_ERR_NOMEM;
        } else {
            counted = evmlr_voting_verify_counting(results, tr, (const evmlr_voting_submission_t *) subs, (slong) n, pp);
            if (counted < 0) {
                st = EVMLR_ERR_INVALID;
            } else {
                st = write_votes(votes, cap, n_votes, (const nmod_poly_mat_struct *) results, counted, pp);
                for (slong i = 0; i < counted; i++) {
                    nmod_poly_mat_clear(results[i]);
                }
            }
            free(results);
        }
        free_ballots(subs, n, pp);
    }
    evmlr_voting_transcript_clear(tr);
    evmlr_voting_pp_clear(pp);
    return st;
}

static void free_mixes(evmlr_voting_mix_struct *mx, size_t m) {
    for (size_t j = 0; mx != NULL && j < m; j++) {
        evmlr_voting_mix_clear(&mx[j]); /* calloc'd: records never read are empty */
    }
    free(mx);
}

/* The records of servers 0..m - 1, in that order. Free *mx with free_mixes
 * on EVMLR_OK; on failure it is NULL. */
static int decode_mixes(evmlr_voting_mix_struct **mx, const evmlr_voting_pp_t pp,
                        const uint8_t *const *mixes, const size_t *mix_lens, size_t m) {
    int st = EVMLR_OK;

    *mx = NULL;
    if (m > (size_t) pp->k || (m > 0 && (mixes == NULL || mix_lens == NULL))) {
        return EVMLR_ERR_ARG;
    }
    if ((*mx = (evmlr_voting_mix_struct *) calloc(m ? m : 1, sizeof(**mx))) == NULL) {
        return EVMLR_ERR_NOMEM;
    }
    for (size_t j = 0; st == EVMLR_OK && j < m; j++) {
        st = evmlr_deserialize_mix(&(*mx)[j], pp, mixes[j], mix_lens[j]); /* a failed decode leaves it empty */
        if (st == EVMLR_OK && (*mx)[j].j != (slong) j) {
            st = EVMLR_ERR_ARG; /* out of order */
        }
    }
    if (st != EVMLR_OK) {
        free_mixes(*mx, m);
        *mx = NULL;
    }
    return st;
}

int evmlr_verify_mixes(uint32_t *n_out, const uint8_t *pp_in, size_t pp_len,
                       const uint8_t *const *ballots, const size_t *ballot_lens, size_t n,
                       const uint8_t *const *mixes, const size_t *mix_lens, size_t m) {
    evmlr_voting_submission_struct *subs;
    evmlr_voting_mix_struct *mx;
    evmlr_voting_pp_t pp;
    slong out;
    int st;

    if (n_out != NULL) {
        *n_out = 0;
    }
    if ((st = evmlr_deserialize_pp(pp, pp_in, pp_len)) != EVMLR_OK) {
        return st;
    }
    if ((st = decode_mixes(&mx, pp, mixes, mix_lens, m)) == EVMLR_OK) {
        if ((st = decode_ballots(&subs, pp, ballots, ballot_lens, n)) == EVMLR_OK) {
            out = evmlr_voting_verify_mixes(mx, (slong) m, (const evmlr_voting_submission_t *) subs, (slong) n, pp);
            if (out < 0) {
                st = EVMLR_ERR_INVALID;
            } else if (n_out != NULL) {
                *n_out = (uint32_t) out;
            }
            free_ballots(subs, n, pp);
        }
        free_mixes(mx, m);
    }
    evmlr_voting_pp_clear(pp);
    return st;
}

int evmlr_verify_mixes_from(evmlr_bytes *out_batch, const uint8_t *pp_in, size_t pp_len,
                            const uint8_t *first_in, size_t first_len,
                            const uint8_t *const *mixes, const size_t *mix_lens, size_t m) {
    evmlr_voting_mix_struct *mx;
    evmlr_voting_batch_t first, out;
    evmlr_voting_pp_t pp;
    int st;

    empty(out_batch);
    if (out_batch == NULL) {
        return EVMLR_ERR_ARG;
    }
    if ((st = evmlr_deserialize_pp(pp, pp_in, pp_len)) != EVMLR_OK) {
        return st;
    }
    if ((st = decode_mixes(&mx, pp, mixes, mix_lens, m)) == EVMLR_OK) {
        if ((st = evmlr_deserialize_batch(first, pp, first_in, first_len)) == EVMLR_OK) {
            if (first->layer != 0) {
                st = EVMLR_ERR_ARG;
            } else if (evmlr_voting_verify_mixes_from(out, mx, (slong) m, first, pp) < 0) {
                st = EVMLR_ERR_INVALID;
            } else {
                evmlr_buf_t b;

                evmlr_buf_init(&b);
                st = take(out_batch, &b, evmlr_serialize_batch(&b, out, pp));
                evmlr_voting_batch_clear(out);
            }
            evmlr_voting_batch_clear(first);
        }
        free_mixes(mx, m);
    }
    evmlr_voting_pp_clear(pp);
    return st;
}

int evmlr_results(int32_t *votes, size_t cap, size_t *n_votes, const uint8_t *pp_in, size_t pp_len,
                  const uint8_t *batch_in, size_t batch_len) {
    evmlr_voting_batch_t batch;
    evmlr_voting_pp_t pp;
    int st;

    if (n_votes != NULL) {
        *n_votes = 0;
    }
    if ((st = evmlr_deserialize_pp(pp, pp_in, pp_len)) != EVMLR_OK) {
        return st;
    }
    if ((st = evmlr_deserialize_batch(batch, pp, batch_in, batch_len)) == EVMLR_OK) {
        st = batch->layer == pp->k
           ? write_votes(votes, cap, n_votes, (const nmod_poly_mat_struct *) batch->msgs, batch->n, pp)
           : EVMLR_ERR_ARG;
        evmlr_voting_batch_clear(batch);
    }
    evmlr_voting_pp_clear(pp);
    return st;
}

#ifdef MAIN
#include "evmlr_main.h"

#define K 2
#define NCAND 4

/* An election run end to end through the byte API, each party seeing only
 * what it would receive: k servers, an authority, voters, a bulletin board
 * and an auditor. */
static void test(void) {
    evmlr_bytes pk[K], kp[K], pp = { 0 }, ballots[6], batch[K + 1], mixes[K], tr = { 0 };
    const uint8_t *pk_ptr[K], *ballot_ptr[6], *mix_ptr[K];
    size_t pk_len[K], ballot_len[6], mix_len[K], n_votes = 0;
    uint8_t id[EVMLR_ELECTION_ID_BYTES];
    /* Voter big's id needs more than 32 bits, as it may in any build; it
     * votes twice, and only the second counts. */
    const int64_t big = INT64_C(0x123456789a);
    const int64_t voters[6] = { 11, big, 13, big, 14, 15 };
    const int32_t choice[6] = { 1, 2, 3, 3, EVMLR_BLANK, 1 };
    int32_t votes[6];
    int n_ballots = 0, n_batches = 0, n_mixes = 0;

    memset(pk, 0, sizeof(pk));
    memset(kp, 0, sizeof(kp));
    memset(ballots, 0, sizeof(ballots));
    memset(batch, 0, sizeof(batch));
    memset(mixes, 0, sizeof(mixes));
    for (int i = 0; i < EVMLR_ELECTION_ID_BYTES; i++) {
        id[i] = (uint8_t) (0xa0 + i);
    }
    if (!evmlr_servers_supported(K)) {
        printf("(LaZer not built in: the API tests are skipped)\n");
        return;
    }

    TEST_ONCE("api: servers generate their keys and the authority the parameters") {
        uint32_t k = 0, ncand = 0;
        uint8_t id2[EVMLR_ELECTION_ID_BYTES];
        evmlr_bytes x = { 0 };

        for (int j = 0; j < K; j++) {
            TEST_ASSERT(evmlr_keygen(&pk[j], &kp[j]) == EVMLR_OK, end);
            pk_ptr[j] = pk[j].data;
            pk_len[j] = pk[j].len;
        }
        TEST_ASSERT(evmlr_params(&pp, id, K, NCAND, pk_ptr, pk_len) == EVMLR_OK, end);
        TEST_ASSERT(evmlr_params_info(pp.data, pp.len, &k, &ncand, id2) == EVMLR_OK && k == K && ncand == NCAND
                    && memcmp(id, id2, sizeof(id)) == 0, end);
        /* One server: no voter's proof exists for it. No candidates, or too many. */
        TEST_ASSERT(evmlr_params(&x, id, 1, NCAND, pk_ptr, pk_len) == EVMLR_ERR_UNSUPPORTED, end);
        TEST_ASSERT(evmlr_params(&x, id, K, 0, pk_ptr, pk_len) == EVMLR_ERR_ARG
                    && evmlr_params(&x, id, K, evmlr_max_candidates() + 1, pk_ptr, pk_len) == EVMLR_ERR_ARG, end);
    } TEST_END;

    TEST_ONCE("api: voters cast, and the board checks every ballot") {
        for (int i = 0; i < 6; i++) {
            int64_t who = 0;
            TEST_ASSERT(evmlr_cast(&ballots[i], pp.data, pp.len, voters[i], choice[i]) == EVMLR_OK, end);
            n_ballots = i + 1;
            TEST_ASSERT(evmlr_check_ballot(pp.data, pp.len, ballots[i].data, ballots[i].len, &who) == EVMLR_OK, end);
            TEST_ASSERT(who == voters[i], end);
            ballot_ptr[i] = ballots[i].data;
            ballot_len[i] = ballots[i].len;
        }
    } TEST_END;

    TEST_ONCE("api: no ballot is made for a candidate that does not exist") {
        evmlr_bytes x = { 0 };
        TEST_ASSERT(evmlr_cast(&x, pp.data, pp.len, 99, NCAND) == EVMLR_ERR_ARG
                    && evmlr_cast(&x, pp.data, pp.len, 99, -2) == EVMLR_ERR_ARG && x.data == NULL, end);
    } TEST_END;

    TEST_ONCE("api: the board refuses a ballot copied under another voter id") {
        uint8_t *copy = (uint8_t *) malloc(ballots[0].len);
        int st;
        memcpy(copy, ballots[0].data, ballots[0].len);
        copy[EVMLR_SER_HEADER_LEN] ^= 0x40; /* the voter id, a u64 right after the header */
        st = evmlr_check_ballot(pp.data, pp.len, copy, ballots[0].len, NULL);
        free(copy);
        TEST_ASSERT(st == EVMLR_ERR_INVALID, end);
    } TEST_END;

    TEST_ONCE("api: the board refuses a ballot changed anywhere") {
        uint8_t *copy = (uint8_t *) malloc(ballots[0].len);
        int refused = 1;
        /* Positions across the ballot: ciphertext and proof. */
        for (int t = 1; t < 16; t++) {
            size_t at = EVMLR_SER_HEADER_LEN + 8 + (ballots[0].len - EVMLR_SER_HEADER_LEN - 8) * (size_t) t / 16;
            int st;
            memcpy(copy, ballots[0].data, ballots[0].len);
            copy[at] ^= 0x01;
            st = evmlr_check_ballot(pp.data, pp.len, copy, ballots[0].len, NULL);
            refused = refused && st != EVMLR_OK;
        }
        free(copy);
        TEST_ASSERT(refused, end);
    } TEST_END;

    TEST_ONCE("api: the servers mix in turn, each with its own key") {
        TEST_ASSERT(evmlr_first_batch(&batch[0], pp.data, pp.len, ballot_ptr, ballot_len, 6) == EVMLR_OK, end);
        n_batches = 1;
        /* Wrong key, and a previous record where there is none. */
        TEST_ASSERT(evmlr_mix(&batch[1], &mixes[0], pp.data, pp.len, kp[1].data, kp[1].len,
                              batch[0].data, batch[0].len, NULL, 0) == EVMLR_ERR_KEY, end);
        for (int j = 0; j < K; j++) {
            const uint8_t *prev = j ? mixes[j - 1].data : NULL;
            size_t prev_len = j ? mixes[j - 1].len : 0;
            uint32_t chain_out = 0;
            /* Server j checks servers 0..j-1 before it mixes. */
            TEST_ASSERT(evmlr_verify_mixes(&chain_out, pp.data, pp.len, ballot_ptr, ballot_len, 6,
                                           mix_ptr, mix_len, (size_t) j) == EVMLR_OK && chain_out == 5, end);
            TEST_ASSERT(evmlr_mix(&batch[j + 1], &mixes[j], pp.data, pp.len, kp[j].data, kp[j].len,
                                  batch[j].data, batch[j].len, prev, prev_len) == EVMLR_OK, end);
            n_batches = j + 2;
            n_mixes = j + 1;
            mix_ptr[j] = mixes[j].data;
            mix_len[j] = mixes[j].len;
        }
        /* The last server refuses the first server's outputs with no record,
         * and with a record that did not output them. */
        evmlr_bytes x = { 0 }, y = { 0 };
        TEST_ASSERT(evmlr_mix(&x, &y, pp.data, pp.len, kp[1].data, kp[1].len,
                              batch[1].data, batch[1].len, NULL, 0) == EVMLR_ERR_ARG, end);
        uint32_t server = 9, n = 0;
        TEST_ASSERT(evmlr_mix_info(pp.data, pp.len, mixes[1].data, mixes[1].len, &server, &n) == EVMLR_OK
                    && server == 1 && n == 5, end);
    } TEST_END;

    TEST_ONCE("api: a bad record is found before the next server mixes") {
        uint8_t *bad = (uint8_t *) malloc(mixes[0].len);
        const uint8_t *ptrs[K];
        size_t lens[K];
        int st;
        memcpy(bad, mixes[0].data, mixes[0].len);
        bad[mixes[0].len - 100] ^= 0x01; /* inside the proof */
        memcpy(ptrs, mix_ptr, sizeof(ptrs));
        ptrs[0] = bad;
        st = evmlr_verify_mixes(NULL, pp.data, pp.len, ballot_ptr, ballot_len, 6, ptrs, mix_len, 1);
        free(bad);
        TEST_ASSERT(st == EVMLR_ERR_INVALID, end);
        TEST_ASSERT(evmlr_verify_mixes(NULL, pp.data, pp.len, ballot_ptr, ballot_len, 6, mix_ptr, mix_len, K) == EVMLR_OK, end);
        /* Out of order, and more records than servers. */
        ptrs[0] = mix_ptr[1];
        ptrs[1] = mix_ptr[0];
        lens[0] = mix_len[1];
        lens[1] = mix_len[0];
        TEST_ASSERT(evmlr_verify_mixes(NULL, pp.data, pp.len, ballot_ptr, ballot_len, 6, ptrs, lens, 2) == EVMLR_ERR_ARG, end);
        TEST_ASSERT(evmlr_verify_mixes(NULL, pp.data, pp.len, ballot_ptr, ballot_len, 6, mix_ptr, mix_len, K + 1) == EVMLR_ERR_ARG, end);
    } TEST_END;

    TEST_ONCE("api: records verify from the first batch, which gives each server's output") {
        const uint8_t *ptrs[K];
        uint8_t *bad;
        evmlr_bytes out;
        int st;
        for (size_t m = 0; m <= K; m++) {
            TEST_ASSERT(evmlr_verify_mixes_from(&out, pp.data, pp.len, batch[0].data, batch[0].len, mix_ptr, mix_len, m) == EVMLR_OK, end);
            st = out.len == batch[m].len && memcmp(out.data, batch[m].data, out.len) == 0;
            evmlr_bytes_free(&out);
            TEST_ASSERT(st, end);
        }
        bad = (uint8_t *) malloc(mixes[K - 1].len);
        memcpy(bad, mixes[K - 1].data, mixes[K - 1].len);
        bad[mixes[K - 1].len - 100] ^= 0x01; /* inside the last proof */
        memcpy(ptrs, mix_ptr, sizeof(ptrs));
        ptrs[K - 1] = bad;
        st = evmlr_verify_mixes_from(&out, pp.data, pp.len, batch[0].data, batch[0].len, ptrs, mix_len, K);
        free(bad);
        TEST_ASSERT(st == EVMLR_ERR_INVALID && out.data == NULL, end);
        /* Not server 0's batch, and a first batch of other ballots. */
        TEST_ASSERT(evmlr_verify_mixes_from(&out, pp.data, pp.len, batch[1].data, batch[1].len, mix_ptr, mix_len, 1) == EVMLR_ERR_ARG, end);
        {
            evmlr_bytes other;
            TEST_ASSERT(evmlr_first_batch(&other, pp.data, pp.len, ballot_ptr, ballot_len, 5) == EVMLR_OK, end);
            st = evmlr_verify_mixes_from(&out, pp.data, pp.len, other.data, other.len, mix_ptr, mix_len, 1);
            evmlr_bytes_free(&other);
            TEST_ASSERT(st == EVMLR_ERR_INVALID, end);
        }
    } TEST_END;

    TEST_ONCE("api: the last batch holds the votes, and the auditor gets the same") {
        int32_t check[6];
        size_t n_check = 0;
        int ones = 0, threes = 0, blanks = 0;
        TEST_ASSERT(evmlr_results(votes, 6, &n_votes, pp.data, pp.len, batch[K].data, batch[K].len) == EVMLR_OK, end);
        TEST_ASSERT(n_votes == 5, end);
        for (size_t i = 0; i < n_votes; i++) {
            ones += votes[i] == 1;
            threes += votes[i] == 3;
            blanks += votes[i] == EVMLR_BLANK;
        }
        TEST_ASSERT(ones == 2 && threes == 2 && blanks == 1, end); /* voter big changed 2 -> 3 */
        TEST_ASSERT(evmlr_transcript(&tr, pp.data, pp.len, mix_ptr, mix_len, K) == EVMLR_OK, end);
        TEST_ASSERT(evmlr_verify(check, 6, &n_check, pp.data, pp.len, ballot_ptr, ballot_len, 6, tr.data, tr.len) == EVMLR_OK, end);
        TEST_ASSERT(n_check == n_votes && memcmp(check, votes, n_votes * sizeof(int32_t)) == 0, end);
        TEST_ASSERT(evmlr_verify(check, 1, &n_check, pp.data, pp.len, ballot_ptr, ballot_len, 6, tr.data, tr.len) == EVMLR_ERR_SPACE
                    && n_check == 5, end);
        /* Not the ballots that were counted. */
        TEST_ASSERT(evmlr_verify(check, 6, &n_check, pp.data, pp.len, ballot_ptr, ballot_len, 5, tr.data, tr.len) == EVMLR_ERR_INVALID, end);
    } TEST_END;

    TEST_ONCE("api: an election with a single ballot is counted and verified") {
        evmlr_bytes b[K + 1], m[K], t = { 0 };
        const uint8_t *mp[K];
        size_t ml[K], n1 = 0;
        int32_t v1[1], c1[1];
        int ok = 1, nb = 0;
        memset(b, 0, sizeof(b));
        memset(m, 0, sizeof(m));
        ok = evmlr_first_batch(&b[0], pp.data, pp.len, ballot_ptr, ballot_len, 1) == EVMLR_OK;
        nb = ok;
        for (int j = 0; ok && j < K; j++) {
            ok = evmlr_mix(&b[j + 1], &m[j], pp.data, pp.len, kp[j].data, kp[j].len, b[j].data, b[j].len,
                           j ? m[j - 1].data : NULL, j ? m[j - 1].len : 0) == EVMLR_OK;
            if (ok) {
                nb = j + 2;
                mp[j] = m[j].data;
                ml[j] = m[j].len;
            }
        }
        ok = ok && evmlr_results(v1, 1, &n1, pp.data, pp.len, b[K].data, b[K].len) == EVMLR_OK && n1 == 1 && v1[0] == choice[0];
        ok = ok && evmlr_transcript(&t, pp.data, pp.len, mp, ml, K) == EVMLR_OK;
        ok = ok && evmlr_verify(c1, 1, &n1, pp.data, pp.len, ballot_ptr, ballot_len, 1, t.data, t.len) == EVMLR_OK
                && n1 == 1 && c1[0] == choice[0];
        for (int i = 0; i < nb; i++) evmlr_bytes_free(&b[i]);
        for (int i = 0; i + 1 < nb; i++) evmlr_bytes_free(&m[i]);
        evmlr_bytes_free(&t);
        TEST_ASSERT(ok, end);
    } TEST_END;

end:
    for (int j = 0; j < K; j++) {
        evmlr_bytes_free(&pk[j]);
        evmlr_bytes_free(&kp[j]);
    }
    for (int i = 0; i < n_ballots; i++) evmlr_bytes_free(&ballots[i]);
    for (int i = 0; i < n_batches; i++) evmlr_bytes_free(&batch[i]);
    for (int i = 0; i < n_mixes; i++) evmlr_bytes_free(&mixes[i]);
    evmlr_bytes_free(&pp);
    evmlr_bytes_free(&tr);
}

int main(int argc, char *argv[]) {
    evmlr_mode_t mode = evmlr_mode(argc, argv);

    if (evmlr_runs_tests(mode)) test();
    return test_status();
}
#endif
