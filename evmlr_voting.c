#include "evmlr_voting.h"
#include "evmlr_utils.h"
#include "evmlr_challenge.h"
#include "fastrandombytes.h"
#include <string.h>

#ifdef MAIN
#include "test.h"
#include "bench.h"
#include "cpucycles.h"
#endif

/* The ML-PKE part of one layer, in ring elements. */
#define HDR (K_LWR * (K_LWE + 1))

/* ---------------------------------------------------------------------------
 * Layers as messages
 * ------------------------------------------------------------------------- */

// A layer (u, v, c*) flattened to the message the outer layer encrypts, the
// serialisation evmlr_ballot_encrypt uses. msg is initialised by the caller.
static void serialize_layer(nmod_poly_mat_t msg, const evmlr_voting_layer_struct *ct, slong next_layer_len) {
    slong idx = 0;
    for (int i = 0; i < K_LWR; i++) {
        for (int j = 0; j < K_LWE; j++) {
            nmod_poly_set(nmod_poly_mat_entry(msg, idx++, 0), nmod_poly_mat_entry(ct->enc_cipher[i]->uT, 0, j));
        }
        nmod_poly_set(nmod_poly_mat_entry(msg, idx++, 0), ct->enc_cipher[i]->v);
    }
    for (slong i = 0; i < next_layer_len; i++) {
        nmod_poly_set(nmod_poly_mat_entry(msg, idx++, 0), nmod_poly_mat_entry(ct->otse_cipher->c, i, 0));
    }
}

// The inverse: an inner layer (u, v, c*) from the message that the outer
// layer decrypts to. Initialises ct.
static void deserialize_layer(evmlr_voting_layer_struct *ct, const nmod_poly_mat_t msg, slong next_layer_len) {
    slong idx = 0;
    for (int i = 0; i < K_LWR; i++) {
        nmod_poly_mat_init(ct->enc_cipher[i]->uT, 1, K_LWE, MOD_Q);
        nmod_poly_init(ct->enc_cipher[i]->v, MOD_Q);
        for (int j = 0; j < K_LWE; j++) {
            nmod_poly_set(nmod_poly_mat_entry(ct->enc_cipher[i]->uT, 0, j), nmod_poly_mat_entry(msg, idx++, 0));
        }
        nmod_poly_set(ct->enc_cipher[i]->v, nmod_poly_mat_entry(msg, idx++, 0));
    }
    nmod_poly_mat_init(ct->otse_cipher->c, next_layer_len, 1, MOD_Q);
    for (slong i = 0; i < next_layer_len; i++) {
        nmod_poly_set(nmod_poly_mat_entry(ct->otse_cipher->c, i, 0), nmod_poly_mat_entry(msg, idx++, 0));
    }
}

extern void calc_a(nmod_poly_mat_t a, nmod_poly_mat_t d_dagger, const evmlr_otse_key_t key, const evmlr_otse_ctx_t ctx);

// Removes one layer with sk: msg (initialised here, the length of the layer's
// OTSE part) is the inner layer, a (initialised here, L_max) the OTSE pad and
// d_dagger (initialised by the caller) the bits it came from.
static void voting_decrypt_layer(nmod_poly_mat_t msg, nmod_poly_mat_t d_dagger, nmod_poly_mat_t a,
                                 const evmlr_voting_layer_struct *ct, const evmlr_mlpke_sk_t sk,
                                 const evmlr_voting_pp_t pp) {
    slong L_in = ct->otse_cipher->c->r;
    evmlr_otse_key_t key;
    nmod_poly_t key_poly;

    // The OTSE seed, from the ML-PKE ciphertexts.
    nmod_poly_init(key_poly, MOD_Q);
    nmod_poly_mat_init(key->s, K_LWR, 1, MOD_Q);
    for (int i = 0; i < K_LWR; i++) {
        evmlr_mlpke_dec(key_poly, ct->enc_cipher[i], sk, pp->hpke_ctx->enc_ctx);
        nmod_poly_set(nmod_poly_mat_entry(key->s, i, 0), key_poly);
    }
    nmod_poly_clear(key_poly);

    // The pad a and its bits d_dagger, then m = c - a (truncated to L_in).
    nmod_poly_mat_init(a, pp->hpke_ctx->otse_ctx->L, 1, MOD_Q);
    calc_a(a, d_dagger, key, pp->hpke_ctx->otse_ctx);
    nmod_poly_mat_init(msg, L_in, 1, MOD_Q);
    for (slong i = 0; i < L_in; i++) {
        nmod_poly_sub(nmod_poly_mat_entry(msg, i, 0), nmod_poly_mat_entry(ct->otse_cipher->c, i, 0),
                      nmod_poly_mat_entry(a, i, 0));
    }
    evmlr_otse_keyclear(key);
}

slong evmlr_voting_otse_len(slong k, slong layer) {
    return (k - layer - 1) * HDR + 1;
}

slong evmlr_voting_msg_len(slong k, slong layer) {
    return (k - layer) * HDR + 1;
}

slong evmlr_voting_shuffle_len(slong N) {
    return N == 1 ? 2 : N;
}

/* ---------------------------------------------------------------------------
 * Keys and parameters
 * ------------------------------------------------------------------------- */

static void absorb_u64(evmlr_challenge_t chal, uint64_t v) {
    uint8_t b[8];
    for (int i = 0; i < 8; i++) {
        b[i] = (uint8_t) (v >> (8 * i));
    }
    evmlr_challenge_add_bytes(chal, b, sizeof(b));
}

/* The OTSE matrices H and H'' used to be sampled by whoever ran setup, the
 * same party that generated every key. Every party now expands them from a
 * hash of the election id and k, so they can be recomputed by anyone and
 * chosen by nobody. */
static void derive_hpke_ctx(evmlr_hpke_ctx_t ctx, const uint8_t id[EVMLR_ELECTION_ID_LEN], slong k, slong L) {
    static const char domain[] = "evmlr otse matrices v1";
    uint8_t seed[SHA256HashSize];
    evmlr_challenge_t chal;
    nmod_poly_mat_t Hpp;
    prg_t prg;

    evmlr_challenge_init(chal);
    evmlr_challenge_add_bytes(chal, (const uint8_t *) domain, sizeof(domain) - 1);
    evmlr_challenge_add_bytes(chal, id, EVMLR_ELECTION_ID_LEN);
    absorb_u64(chal, (uint64_t) k);
    absorb_u64(chal, (uint64_t) L);
    evmlr_challenge_get_hash(seed, chal);

    evmlr_hpke_ctx_init_empty(ctx, L);
    prg_setseed(&prg, seed);
    evmlr_expand_uniform_mat(ctx->otse_ctx->H, &prg);
    nmod_poly_mat_init(Hpp, L, K_LWE, MOD_Q);
    evmlr_expand_uniform_mat(Hpp, &prg);
    for (slong r = 0; r < L; r++) {
        for (slong c = 0; c < K_LWE; c++) {
            nmod_poly_set(nmod_poly_mat_entry(ctx->otse_ctx->H_prime, r, c), nmod_poly_mat_entry(Hpp, r, c));
        }
    }
    nmod_poly_mat_clear(Hpp);
    memset(&prg, 0, sizeof(prg));
}

/* The shuffle's commitment key used to be sampled by whoever ran setup or
 * counting. The counting servers are the provers of the shuffle, and a
 * prover who picks the commitment key can pick one with a trapdoor, which
 * breaks binding and with it the soundness of the shuffle. The key is
 * expanded from a hash of the public parameters and N: nobody chooses it,
 * and every verifier recomputes it. */
void evmlr_voting_shuffle_ctx_init(evmlr_shuffle_ctx_t ctx, const evmlr_voting_pp_t pp, slong N) {
    static const char domain[] = "evmlr-shuffle commitment key v1";
    uint8_t seed[SHA256HashSize];
    evmlr_challenge_t chal;

    evmlr_challenge_init(chal);
    evmlr_challenge_add_bytes(chal, (const uint8_t *) domain, sizeof(domain) - 1);
    absorb_u64(chal, (uint64_t) pp->k);
    absorb_u64(chal, (uint64_t) N);
    evmlr_challenge_add_matrix(chal, pp->hpke_ctx->otse_ctx->H);
    evmlr_challenge_add_matrix(chal, pp->hpke_ctx->otse_ctx->H_prime);
    for (slong j = 0; j < pp->k; j++) {
        evmlr_challenge_add_matrix(chal, pp->pks[j]->A);
        evmlr_challenge_add_matrix(chal, pp->pks[j]->t);
    }
    evmlr_challenge_get_hash(seed, chal);
    evmlr_shuffle_ctx_init_seeded(ctx, N, pp->hpke_ctx, seed);
}

void evmlr_voting_keygen(evmlr_mlpke_keypair_t kp, flint_rand_t state) {
    evmlr_mlpke_ctx_t ctx;

    evmlr_mlpke_ctx_init(ctx);
    evmlr_mlpke_keypair_gen(kp, state, ctx);
    evmlr_mlpke_ctx_clear(ctx);
}

int evmlr_voting_pp_init(evmlr_voting_pp_t pp, const uint8_t election_id[EVMLR_ELECTION_ID_LEN],
                         slong k, slong ncand, const evmlr_mlpke_pk_t* pks) {
    if (k < 1 || ncand < 1 || ncand > DEGREE_N) {
        return EVMLR_VOTING_ERR_ARG;
    }
    pp->k = k;
    pp->ncand = ncand;
    // Outer message input has length k * K_LWR * (K_LWE + 1) + 1.
    // Decrypting layer 1 yields length (k - 1) * K_LWR * (K_LWE + 1) + 1.
    // This is the maximum length of the messages being shuffled.
    pp->L_max = evmlr_voting_otse_len(k, 0);
    memcpy(pp->election_id, election_id, EVMLR_ELECTION_ID_LEN);
    derive_hpke_ctx(pp->hpke_ctx, election_id, k, pp->L_max);

    pp->pks = (evmlr_mlpke_pk_t*) malloc(k * sizeof(evmlr_mlpke_pk_t));
    for (slong j = 0; j < k; j++) {
        nmod_poly_mat_init(pp->pks[j]->A, K_LWE, K_LWE, MOD_Q);
        nmod_poly_mat_init(pp->pks[j]->t, K_LWE, 1, MOD_Q);
        // A is expanded here from the server's seed, whatever pks[j]->A
        // holds: a server that chose A could have several secret keys.
        memcpy(pp->pks[j]->seed, pks[j]->seed, EVMLR_MLPKE_SEED_LEN);
        evmlr_mlpke_expand_A(pp->pks[j]->A, pp->pks[j]->seed);
        nmod_poly_mat_set(pp->pks[j]->t, pks[j]->t);
    }
    return EVMLR_VOTING_OK;
}

// setup(k, ncand, state) -> (pp, sk), with a random election id
void evmlr_voting_setup(evmlr_voting_pp_t pp, evmlr_voting_sk_t sk, slong k, slong ncand, flint_rand_t state) {
    uint8_t id[EVMLR_ELECTION_ID_LEN];
    evmlr_mlpke_keypair_t* kps = (evmlr_mlpke_keypair_t*) malloc(k * sizeof(evmlr_mlpke_keypair_t));
    evmlr_mlpke_pk_t* pks = (evmlr_mlpke_pk_t*) malloc(k * sizeof(evmlr_mlpke_pk_t));

    evmlr_utils_random(id, sizeof(id));
    sk->k = k;
    sk->sks = (evmlr_mlpke_sk_t*) malloc(k * sizeof(evmlr_mlpke_sk_t));
    for (slong j = 0; j < k; j++) {
        evmlr_voting_keygen(kps[j], state);
        pks[j][0] = kps[j]->pk[0]; // shallow: pp_init copies
        nmod_poly_mat_init(sk->sks[j]->s, K_LWE, 1, MOD_Q);
        nmod_poly_mat_set(sk->sks[j]->s, kps[j]->sk->s);
    }
    evmlr_voting_pp_init(pp, id, k, ncand, (const evmlr_mlpke_pk_t*) pks);
    for (slong j = 0; j < k; j++) {
        evmlr_mlpke_keypair_clear(kps[j]);
    }
    free(pks);
    free(kps);
}

/* ---------------------------------------------------------------------------
 * Votes, casting and the board's check
 * ------------------------------------------------------------------------- */

int evmlr_voting_vote_init(nmod_poly_mat_t vote, slong candidate, const evmlr_voting_pp_t pp) {
    if (candidate != EVMLR_VOTING_BLANK && (candidate < 0 || candidate >= pp->ncand)) {
        return 0;
    }
    nmod_poly_mat_init(vote, M_LEN, 1, MOD_Q);
    if (candidate != EVMLR_VOTING_BLANK) {
        nmod_poly_set_coeff_ui(nmod_poly_mat_entry(vote, 0, 0), candidate, 1);
    }
    return 1;
}

slong evmlr_voting_vote_candidate(const nmod_poly_mat_t vote, const evmlr_voting_pp_t pp) {
    const nmod_poly_struct *p;
    slong j = EVMLR_VOTING_BLANK;

    if (nmod_poly_mat_nrows(vote) != 1 || nmod_poly_mat_ncols(vote) != 1) {
        return -2;
    }
    p = nmod_poly_mat_entry(vote, 0, 0);
    for (slong i = 0; i < nmod_poly_length(p); i++) {
        ulong c = nmod_poly_get_coeff_ui(p, i);
        if (c == 1 && i < pp->ncand && j == EVMLR_VOTING_BLANK) {
            j = i;
        } else if (c != 0) {
            return -2;
        }
    }
    return j;
}

/* What a voter's proof is bound to: the election and the voter. The
 * statement itself fixes k, the candidates, the servers' keys and the OTSE
 * matrices, which are derived from the election id. */
#define VOTE_CTX_BYTES (16 + EVMLR_ELECTION_ID_LEN + 8)

static void vote_ctx(uint8_t ctx[VOTE_CTX_BYTES], const evmlr_voting_pp_t pp, int64_t voter_id) {
    memcpy(ctx, "evmlr/vote v2\0\0\0", 16);
    memcpy(ctx + 16, pp->election_id, EVMLR_ELECTION_ID_LEN);
    for (int b = 0; b < 8; b++) {
        ctx[16 + EVMLR_ELECTION_ID_LEN + b] = (uint8_t) ((uint64_t) voter_id >> (8 * b));
    }
}

int evmlr_voting_casting(evmlr_voting_submission_t submission, int64_t voter_id, const nmod_poly_mat_t vote,
                         const evmlr_voting_pp_t pp, flint_rand_t state) {
    const slong k = pp->k;
    evmlr_ballot_layer_struct *layers;
    evmlr_ballot_struct ballot;
    uint8_t ctx[VOTE_CTX_BYTES];
    int ok;
    (void) state;

    submission->voter_id = voter_id;
    evmlr_user_proof_clear(submission->proof);
    if (!evmlr_user_proof_available(k) || evmlr_voting_vote_candidate(vote, pp) < EVMLR_VOTING_BLANK) {
        return EVMLR_VOTING_ERR_PROOF;
    }
    layers = malloc(k * sizeof(evmlr_ballot_layer_struct));
    if (layers == NULL) {
        return EVMLR_VOTING_ERR_NOMEM;
    }
    evmlr_ballot_layers_init(layers, k, pp->L_max);
    evmlr_ballot_init(&ballot, k);
    evmlr_ballot_encrypt(&ballot, layers, vote, k, (const evmlr_mlpke_pk_t *) pp->pks, pp->hpke_ctx);
    for (int i = 0; i < K_LWR; i++) {
        nmod_poly_mat_set(submission->ballot->layer->enc_cipher[i]->uT, ballot.enc[i]->uT);
        nmod_poly_set(submission->ballot->layer->enc_cipher[i]->v, ballot.enc[i]->v);
    }
    nmod_poly_mat_set(submission->ballot->layer->otse_cipher->c, ballot.cstar);
    // The prover checks that the secrets satisfy the statement before it
    // proves, so a proof is only made for a ballot every server can decrypt.
    vote_ctx(ctx, pp, voter_id);
    ok = evmlr_user_proof_prove(submission->proof, &ballot, layers, vote, k, pp->ncand,
                                (const evmlr_mlpke_pk_t *) pp->pks, pp->hpke_ctx->otse_ctx, ctx, sizeof(ctx));
    evmlr_ballot_clear(&ballot);
    evmlr_ballot_layers_clear(layers, k);
    free(layers);
    return ok ? EVMLR_VOTING_OK : EVMLR_VOTING_ERR_PROOF;
}

int evmlr_voting_check_ballot(const evmlr_voting_pp_t pp, const evmlr_voting_submission_t sub) {
    const slong k = pp->k;
    evmlr_ballot_struct ballot;
    uint8_t ctx[VOTE_CTX_BYTES];
    int ok;

    if (!evmlr_user_proof_available(k) || sub->proof->data == NULL
        || nmod_poly_mat_nrows(sub->ballot->layer->otse_cipher->c) != pp->L_max) {
        return 0;
    }
    evmlr_ballot_init(&ballot, k);
    for (int i = 0; i < K_LWR; i++) {
        nmod_poly_mat_set(ballot.enc[i]->uT, sub->ballot->layer->enc_cipher[i]->uT);
        nmod_poly_set(ballot.enc[i]->v, sub->ballot->layer->enc_cipher[i]->v);
    }
    nmod_poly_mat_set(ballot.cstar, sub->ballot->layer->otse_cipher->c);
    vote_ctx(ctx, pp, sub->voter_id);
    ok = evmlr_user_proof_verify(sub->proof, &ballot, k, pp->ncand, (const evmlr_mlpke_pk_t *) pp->pks,
                                 pp->hpke_ctx->otse_ctx, ctx, sizeof(ctx));
    evmlr_ballot_clear(&ballot);
    return ok;
}

static size_t ballot_bytes(const evmlr_voting_submission_t sub) {
    slong elems = HDR + sub->ballot->layer->otse_cipher->c->r;
    return ((size_t) elems * DEGREE_N * LOG_Q_CEIL + 7) / 8;
}

size_t evmlr_voting_ballot_encode(uint8_t **out, const evmlr_voting_submission_t sub) {
    const evmlr_voting_layer_struct *l = sub->ballot->layer;
    size_t len = ballot_bytes(sub);
    evmlr_packer_t pk = { calloc(len, 1), len, 0, 0 };

    for (int i = 0; i < K_LWR; i++) {
        for (int j = 0; j < K_LWE; j++) evmlr_utils_pack_poly(&pk, nmod_poly_mat_entry(l->enc_cipher[i]->uT, 0, j));
        evmlr_utils_pack_poly(&pk, l->enc_cipher[i]->v);
    }
    evmlr_utils_pack_mat(&pk, l->otse_cipher->c);
    *out = pk.buf;
    return len;
}

int evmlr_voting_ballot_decode(evmlr_voting_submission_t sub, const uint8_t *buf, size_t len) {
    evmlr_voting_layer_struct *l = sub->ballot->layer;
    evmlr_packer_t pk = { (uint8_t *) buf, len, 0, 0 };

    for (int i = 0; i < K_LWR; i++) {
        for (int j = 0; j < K_LWE; j++) evmlr_utils_unpack_poly(&pk, nmod_poly_mat_entry(l->enc_cipher[i]->uT, 0, j));
        evmlr_utils_unpack_poly(&pk, l->enc_cipher[i]->v);
    }
    evmlr_utils_unpack_mat(&pk, l->otse_cipher->c);
    return !pk.bad && len == ballot_bytes(sub) && (pk.bit + 7) / 8 == len && evmlr_utils_pad_ok(&pk);
}

/* The submissions that count: of those whose proof holds (or all, if not
 * check), the last one of each voter, in the order cast. Returns their
 * number, in active. */
static slong active_submissions(evmlr_voting_submission_struct** active_subs,
                                const evmlr_voting_submission_t* submissions, slong num_submissions,
                                const evmlr_voting_pp_t pp, int check) {
    slong N = 0;
    for (slong i = num_submissions - 1; i >= 0; i--) {
        int64_t voter_id = submissions[i]->voter_id;
        int found = 0;
        for (slong j = 0; j < N; j++) {
            if (active_subs[j]->voter_id == voter_id) {
                found = 1;
                break;
            }
        }
        if (!found && (!check || evmlr_voting_check_ballot(pp, submissions[i]))) {
            active_subs[N++] = (evmlr_voting_submission_struct*) submissions[i];
        }
    }
    // Reverse active_subs to maintain chronological order
    for (slong i = 0; i < N / 2; i++) {
        evmlr_voting_submission_struct* tmp = active_subs[i];
        active_subs[i] = active_subs[N - 1 - i];
        active_subs[N - 1 - i] = tmp;
    }
    return N;
}

/* ---------------------------------------------------------------------------
 * Batches and mix steps
 * ------------------------------------------------------------------------- */

int evmlr_voting_batch_init(evmlr_voting_batch_t b, slong k, slong layer, slong n) {
    memset(b, 0, sizeof(evmlr_voting_batch_struct));
    b->k = k;
    b->layer = layer;
    if (k < 1 || layer < 0 || layer > k || n < 0) {
        return EVMLR_VOTING_ERR_ARG;
    }
    if (n == 0) {
        return EVMLR_VOTING_OK;
    }
    b->msgs = (nmod_poly_mat_t*) malloc(n * sizeof(nmod_poly_mat_t));
    if (b->msgs == NULL) {
        return EVMLR_VOTING_ERR_NOMEM;
    }
    b->n = n;
    for (slong i = 0; i < n; i++) {
        nmod_poly_mat_init(b->msgs[i], evmlr_voting_msg_len(k, layer), 1, MOD_Q);
    }
    return EVMLR_VOTING_OK;
}

void evmlr_voting_batch_clear(evmlr_voting_batch_t b) {
    for (slong i = 0; i < b->n; i++) {
        nmod_poly_mat_clear(b->msgs[i]);
    }
    free(b->msgs);
    b->msgs = NULL;
    b->n = 0;
}

static int first_batch(evmlr_voting_batch_t batch, const evmlr_voting_submission_t* submissions,
                       slong num_submissions, const evmlr_voting_pp_t pp, int check) {
    evmlr_voting_submission_struct** active;
    slong N;
    int st;

    if (num_submissions < 0) {
        return EVMLR_VOTING_ERR_ARG;
    }
    active = (evmlr_voting_submission_struct**) malloc((num_submissions ? num_submissions : 1) * sizeof(*active));
    if (active == NULL) {
        return EVMLR_VOTING_ERR_NOMEM;
    }
    N = active_submissions(active, submissions, num_submissions, pp, check);
    st = evmlr_voting_batch_init(batch, pp->k, 0, N);
    for (slong i = 0; i < N && st == EVMLR_VOTING_OK; i++) {
        serialize_layer(batch->msgs[i], active[i]->ballot->layer, pp->L_max);
    }
    free(active);
    return st;
}

int evmlr_voting_batch_from_submissions(evmlr_voting_batch_t batch, const evmlr_voting_submission_t* submissions,
                                        slong num_submissions, const evmlr_voting_pp_t pp) {
    return first_batch(batch, submissions, num_submissions, pp, 1);
}

int evmlr_voting_batch_from_checked(evmlr_voting_batch_t batch, const evmlr_voting_submission_t* submissions,
                                    slong num_submissions, const evmlr_voting_pp_t pp) {
    return first_batch(batch, submissions, num_submissions, pp, 0);
}

void evmlr_voting_mix_clear(evmlr_voting_mix_t mix) {
    free(mix->pub);
    mix->pub = NULL;
    mix->len = 0;
    mix->n = 0;
}

/* The dimensions of a shuffle of N messages of length L, without the
 * matrices: what reading a publication's outputs needs. */
static void shape_ctx(evmlr_shuffle_ctx_struct* shape, slong N, slong L) {
    memset(shape, 0, sizeof(*shape));
    shape->N = N;
    shape->L = L;
    shape->com_ctx->N = evmlr_shuffle_com_len(N, L);
}

/* The public statement of server j's shuffle of the n ciphertexts cts (all
 * n, or the one of n = 1 twice): its key, and each input's OTSE ciphertext,
 * padded to L_max, and seed ciphertext. D and c_hat are the server's: set
 * by the prover, or read from its bytes by evmlr_shuffle_verify_bytes. */
static void statement_inputs(evmlr_shuffle_pp_struct *st, const evmlr_voting_layer_struct *cts, slong n,
                             slong j, const evmlr_voting_pp_t pp) {
    const slong Ns = evmlr_voting_shuffle_len(n);
    evmlr_mlpke_cipher_struct *cp = flint_malloc(Ns * sizeof(evmlr_mlpke_cipher_struct));

    st->pk = pp->pks[j];
    st->c_star = (evmlr_otse_ciphertext_t *) malloc(Ns * sizeof(evmlr_otse_ciphertext_t));
    for (slong m = 0; m < Ns; m++) {
        const evmlr_voting_layer_struct *ct = &cts[m < n ? m : 0];

        cp[m] = *ct->enc_cipher[0];
        nmod_poly_mat_init(st->c_star[m]->c, pp->L_max, 1, MOD_Q);
        for (slong r = 0; r < nmod_poly_mat_nrows(ct->otse_cipher->c); r++) {
            nmod_poly_set(nmod_poly_mat_entry(st->c_star[m]->c, r, 0), nmod_poly_mat_entry(ct->otse_cipher->c, r, 0));
        }
    }
    st->c_prime = cp;
    st->c_hat = NULL;
}

/* Frees what statement_inputs set, and D and c_hat if have_out. */
static void statement_clear(evmlr_shuffle_pp_struct *st, slong n, int have_out) {
    const slong Ns = evmlr_voting_shuffle_len(n);

    for (slong m = 0; m < Ns; m++) {
        nmod_poly_mat_clear(st->c_star[m]->c);
        if (have_out) nmod_poly_mat_clear(st->c_hat[m]);
    }
    free(st->c_star);
    flint_free((void *) st->c_prime);
    if (have_out) {
        free(st->c_hat);
        evmlr_commit_clear(st->D);
    }
}

/* The ciphertexts of a batch of layer j, as layers. Initialises cts. */
static void batch_layers(evmlr_voting_layer_struct *cts, const evmlr_voting_batch_struct *b) {
    for (slong i = 0; i < b->n; i++) {
        deserialize_layer(&cts[i], b->msgs[i], evmlr_voting_otse_len(b->k, b->layer));
    }
}

int evmlr_voting_mix_step(evmlr_voting_batch_t out, evmlr_voting_mix_t mix, const evmlr_voting_batch_t in,
                          const evmlr_mlpke_keypair_t kp, const evmlr_voting_pp_t pp, flint_rand_t state) {
    const slong k = pp->k, j = in->layer, n = in->n, L_max = pp->L_max;
    const slong L_ct = evmlr_voting_otse_len(k, j); // OTSE length of the inputs = length of the outputs
    const slong Ns = evmlr_voting_shuffle_len(n);
    evmlr_voting_layer_struct* cts;
    nmod_poly_mat_t *dec, *dd, *a;
    evmlr_shuffle_ctx_t sctx;
    evmlr_shuffle_sp_t sp;
    evmlr_shuffle_pp_t stmt;
    evmlr_shuffle_proof_t proof;
    nmod_poly_mat_t d_flat;
    const slong row_len = (2 * ETA) * (K_LWE + L_max);
    int st;

    if (in->k != k || j < 0 || j >= k || n < 0) {
        return EVMLR_VOTING_ERR_ARG;
    }
    if (!nmod_poly_mat_equal(kp->pk->A, pp->pks[j]->A) || !nmod_poly_mat_equal(kp->pk->t, pp->pks[j]->t)) {
        return EVMLR_VOTING_ERR_KEY;
    }
    for (slong i = 0; i < n; i++) {
        if (nmod_poly_mat_nrows(in->msgs[i]) != evmlr_voting_msg_len(k, j) || nmod_poly_mat_ncols(in->msgs[i]) != 1) {
            return EVMLR_VOTING_ERR_ARG;
        }
    }

    memset(mix, 0, sizeof(evmlr_voting_mix_struct));
    mix->k = k;
    mix->j = j;
    mix->n = n;
    if (n == 0) {
        return evmlr_voting_batch_init(out, k, j + 1, 0);
    }
    st = evmlr_voting_batch_init(out, k, j + 1, n);
    if (st != EVMLR_VOTING_OK) {
        return st;
    }

    // Room for Ns decryptions: a single ciphertext is shuffled twice.
    cts = (evmlr_voting_layer_struct*) malloc(n * sizeof(*cts));
    dec = (nmod_poly_mat_t*) malloc(Ns * sizeof(nmod_poly_mat_t));
    dd = (nmod_poly_mat_t*) malloc(Ns * sizeof(nmod_poly_mat_t));
    a = (nmod_poly_mat_t*) malloc(Ns * sizeof(nmod_poly_mat_t));
    sp->pi = (size_t*) malloc(Ns * sizeof(size_t));
    if (!cts || !dec || !dd || !a || !sp->pi) {
        free(cts); free(dec); free(dd); free(a); free(sp->pi);
        evmlr_voting_batch_clear(out);
        return EVMLR_VOTING_ERR_NOMEM;
    }

    // Decrypt every ciphertext. Its proof was checked before the first
    // server started, and every server's decryption is proven, so there is
    // nothing to reject.
    batch_layers(cts, in);
    for (slong i = 0; i < n; i++) {
        // d_dagger is owned by the caller; decryption only fills it in.
        nmod_poly_mat_init(dd[i], 2 * ETA * (K_LWE + L_max), 1, MOD_Q);
        voting_decrypt_layer(dec[i], dd[i], a[i], &cts[i], kp->sk, pp);
    }
    /* The proof of shuffle needs two ciphertexts. One left is shuffled with
     * a copy of itself: the statement holds it twice (inputs and outputs),
     * the verifier checks that the two outputs are equal, and only one is
     * passed on. That proves what a shuffle of two proves about each, and
     * hides nothing, as no shuffle of one could. */
    if (n == 1) {
        nmod_poly_mat_init_set(dec[1], dec[0]);
        nmod_poly_mat_init_set(dd[1], dd[0]);
        nmod_poly_mat_init_set(a[1], a[0]);
    }

    // The witness: the permutation, the OTSE bits, the opening of D, the key.
    evmlr_voting_shuffle_ctx_init(sctx, pp, Ns);
    evmlr_utils_new_perm(sp->pi, Ns);
    sp->d_dagger = dd;
    sp->sk = kp->sk;
    nmod_poly_mat_init(sp->r_D, 2 * K_SIS, 1, MOD_Q);
    evmlr_commit_sample_r(sp->r_D);

    // The statement: the inputs, D, and the outputs in shuffled order.
    statement_inputs(stmt, cts, n, j, pp);
    nmod_poly_mat_init(d_flat, sctx->com_ctx->N, 1, MOD_Q);
    for (slong m = 0; m < Ns; m++) {
        for (slong r = 0; r < row_len; r++) {
            nmod_poly_set(nmod_poly_mat_entry(d_flat, m * row_len + r, 0), nmod_poly_mat_entry(dd[m], r, 0));
        }
    }
    evmlr_commit_init(stmt->D);
    evmlr_commit(stmt->D, d_flat, sp->r_D, sctx->com_ctx);
    nmod_poly_mat_clear(d_flat);
    stmt->c_hat = (nmod_poly_mat_t*) malloc(Ns * sizeof(nmod_poly_mat_t));
    for (slong m = 0; m < Ns; m++) {
        const slong p = (slong) sp->pi[m];

        // The decryption, then the pad's tail negated: what the proof relates.
        nmod_poly_mat_init(stmt->c_hat[m], L_max, 1, MOD_Q);
        for (slong r = 0; r < L_max; r++) {
            if (r < L_ct) {
                nmod_poly_set(nmod_poly_mat_entry(stmt->c_hat[m], r, 0), nmod_poly_mat_entry(dec[p], r, 0));
            } else {
                nmod_poly_neg(nmod_poly_mat_entry(stmt->c_hat[m], r, 0), nmod_poly_mat_entry(a[p], r, 0));
            }
        }
    }

    evmlr_proof_init(proof, sctx);
    evmlr_shuffle_prove(proof, sp, stmt, sctx, state);
    mix->len = evmlr_shuffle_encode(&mix->pub, proof, sctx, stmt);

    // The next batch: the outputs, one of the two copies when n = 1.
    for (slong m = 0; m < n; m++) {
        nmod_poly_mat_set(out->msgs[m], dec[sp->pi[m]]);
    }

    evmlr_proof_clear(proof, sctx);
    statement_clear(stmt, n, 1);
    nmod_poly_mat_clear(sp->r_D);
    free(sp->pi);
    evmlr_shuffle_ctx_clear(sctx);
    for (slong m = 0; m < Ns; m++) {
        nmod_poly_mat_clear(dec[m]);
        nmod_poly_mat_clear(dd[m]);
        nmod_poly_mat_clear(a[m]);
    }
    for (slong i = 0; i < n; i++) {
        evmlr_voting_layer_clear(&cts[i]);
    }
    free(cts); free(dec); free(dd); free(a);
    if (mix->pub == NULL) {
        evmlr_voting_batch_clear(out);
        evmlr_voting_mix_clear(mix);
        return EVMLR_VOTING_ERR_NOMEM;
    }
    return EVMLR_VOTING_OK;
}

int evmlr_voting_batch_from_mix(evmlr_voting_batch_t batch, const evmlr_voting_mix_t mix,
                                const evmlr_voting_pp_t pp) {
    const slong k = pp->k, j = mix->j, n = mix->n;
    evmlr_shuffle_ctx_struct shape;
    nmod_poly_mat_t *c_hat;
    int st, ok;

    if (mix->k != k || j < 0 || j >= k || n < 0) {
        return EVMLR_VOTING_ERR_ARG;
    }
    st = evmlr_voting_batch_init(batch, k, j + 1, n);
    if (st != EVMLR_VOTING_OK || n == 0) {
        return st;
    }
    shape_ctx(&shape, evmlr_voting_shuffle_len(n), pp->L_max);
    c_hat = (nmod_poly_mat_t *) malloc(shape.N * sizeof(nmod_poly_mat_t));
    ok = evmlr_shuffle_read_outputs(c_hat, mix->pub, mix->len, &shape);
    for (slong m = 0; m < n && ok; m++) {
        for (slong r = 0; r < evmlr_voting_msg_len(k, j + 1); r++) {
            nmod_poly_set(nmod_poly_mat_entry(batch->msgs[m], r, 0), nmod_poly_mat_entry(c_hat[m], r, 0));
        }
    }
    for (slong m = 0; m < shape.N; m++) {
        nmod_poly_mat_clear(c_hat[m]);
    }
    free(c_hat);
    if (!ok) {
        evmlr_voting_batch_clear(batch);
        return EVMLR_VOTING_ERR_ARG;
    }
    return EVMLR_VOTING_OK;
}

int evmlr_voting_batch_matches_mix(const evmlr_voting_batch_t batch, const evmlr_voting_mix_t mix,
                                   const evmlr_voting_pp_t pp) {
    evmlr_voting_batch_t pub;
    int ok;

    if (batch->k != pp->k || batch->layer != mix->j + 1 || batch->n != mix->n
        || evmlr_voting_batch_from_mix(pub, mix, pp) != EVMLR_VOTING_OK) {
        return 0;
    }
    ok = 1;
    for (slong m = 0; m < batch->n && ok; m++) {
        ok = nmod_poly_mat_equal(batch->msgs[m], pub->msgs[m]);
    }
    evmlr_voting_batch_clear(pub);
    return ok;
}

/* ---------------------------------------------------------------------------
 * Counting and its verification
 * ------------------------------------------------------------------------- */

slong evmlr_voting_counting_transcript(nmod_poly_mat_t* results, evmlr_voting_transcript_t tr,
                                       const evmlr_voting_submission_t* submissions, slong num_submissions,
                                       const evmlr_voting_pp_t pp, const evmlr_voting_sk_t sk, flint_rand_t state) {
    const slong k = pp->k;
    evmlr_voting_batch_struct cur, next;
    slong N;

    tr->k = k;
    tr->mixes = (evmlr_voting_mix_struct*) calloc(k, sizeof(evmlr_voting_mix_struct));
    if (tr->mixes == NULL || sk->k != k
        || evmlr_voting_batch_from_submissions(&cur, submissions, num_submissions, pp) != EVMLR_VOTING_OK) {
        free(tr->mixes);
        tr->mixes = NULL;
        tr->k = 0;
        return -1;
    }
    for (slong j = 0; j < k; j++) {
        evmlr_mlpke_keypair_struct kp; // server j's key, borrowed

        kp.sk[0] = sk->sks[j][0];
        kp.pk[0] = pp->pks[j][0];
        if (evmlr_voting_mix_step(&next, &tr->mixes[j], &cur, &kp, pp, state) != EVMLR_VOTING_OK) {
            evmlr_voting_batch_clear(&cur);
            for (slong l = 0; l < j; l++) {
                evmlr_voting_mix_clear(&tr->mixes[l]);
            }
            free(tr->mixes);
            tr->mixes = NULL;
            tr->k = 0;
            return -1;
        }
        evmlr_voting_batch_clear(&cur);
        cur = next;
    }
    N = cur.n;
    for (slong i = 0; i < N; i++) {
        nmod_poly_mat_init(results[i], 1, 1, MOD_Q);
        nmod_poly_mat_set(results[i], cur.msgs[i]);
    }
    evmlr_voting_batch_clear(&cur);
    return N;
}

void evmlr_voting_transcript_clear(evmlr_voting_transcript_t tr) {
    for (slong j = 0; tr->mixes != NULL && j < tr->k; j++) {
        evmlr_voting_mix_clear(&tr->mixes[j]);
    }
    free(tr->mixes);
    tr->mixes = NULL;
    tr->k = 0;
}

/* Whether record mx, of server j, verifies against its inputs cur (a batch of
 * layer j); if so, sets next (initialised here) to its outputs. */
static int verify_mix(evmlr_voting_batch_t next, const evmlr_voting_mix_struct *mx,
                      const evmlr_voting_batch_struct *cur, slong j, const evmlr_voting_pp_t pp) {
    const slong k = pp->k, n = cur->n, Ns = evmlr_voting_shuffle_len(n);
    evmlr_voting_layer_struct *cts;
    evmlr_shuffle_ctx_t ctx;
    evmlr_shuffle_pp_t st;
    int ok;

    if (mx->k != k || mx->j != j || mx->n != n || cur->k != k || cur->layer != j) {
        return 0;
    }
    if (n == 0) {
        return mx->len == 0 && evmlr_voting_batch_init(next, k, j + 1, 0) == EVMLR_VOTING_OK;
    }
    if (mx->pub == NULL) {
        return 0;
    }
    cts = (evmlr_voting_layer_struct *) malloc(n * sizeof(*cts));
    batch_layers(cts, cur);
    statement_inputs(st, cts, n, j, pp);
    evmlr_voting_shuffle_ctx_init(ctx, pp, Ns);
    ok = evmlr_shuffle_verify_bytes(st, mx->pub, mx->len, ctx);
    // A single ciphertext is shuffled with its copy (see the mix step).
    if (ok && n == 1) {
        ok = nmod_poly_mat_equal(st->c_hat[0], st->c_hat[1]);
    }
    if (ok) {
        ok = evmlr_voting_batch_init(next, k, j + 1, n) == EVMLR_VOTING_OK;
        for (slong m = 0; ok && m < n; m++) {
            for (slong r = 0; r < evmlr_voting_msg_len(k, j + 1); r++) {
                nmod_poly_set(nmod_poly_mat_entry(next->msgs[m], r, 0), nmod_poly_mat_entry(st->c_hat[m], r, 0));
            }
        }
    }
    evmlr_shuffle_ctx_clear(ctx);
    statement_clear(st, n, 1);
    for (slong i = 0; i < n; i++) {
        evmlr_voting_layer_clear(&cts[i]);
    }
    free(cts);
    return ok;
}

int evmlr_voting_verify_mix(evmlr_voting_batch_t outputs, const evmlr_voting_mix_t mix,
                            const evmlr_voting_batch_t inputs, const evmlr_voting_pp_t pp) {
    evmlr_voting_batch_t next;
    int ok;

    if (inputs->layer < 0 || inputs->layer >= pp->k) {
        return 0;
    }
    ok = verify_mix(next, mix, inputs, inputs->layer, pp);
    if (ok && outputs != NULL) {
        *outputs = *next;
    } else if (ok) {
        evmlr_voting_batch_clear(next);
    }
    return ok;
}

slong evmlr_voting_verify_mixes_from(evmlr_voting_batch_t outputs, const evmlr_voting_mix_struct* mixes, slong m,
                                     const evmlr_voting_batch_t first, const evmlr_voting_pp_t pp) {
    const slong k = pp->k;
    evmlr_voting_batch_struct cur, next;
    int ok;

    if (m < 0 || m > k || (m > 0 && mixes == NULL) || first->k != k || first->layer != 0) {
        return -1;
    }
    // A copy of the first batch, which each record in turn replaces.
    ok = evmlr_voting_batch_init(&cur, k, 0, first->n) == EVMLR_VOTING_OK;
    for (slong i = 0; ok && i < first->n; i++) {
        if (nmod_poly_mat_nrows(first->msgs[i]) != evmlr_voting_msg_len(k, 0)) {
            ok = 0;
        } else {
            nmod_poly_mat_set(cur.msgs[i], first->msgs[i]);
        }
    }
    for (slong j = 0; ok && j < m; j++) {
        ok = verify_mix(&next, &mixes[j], &cur, j, pp);
        evmlr_voting_batch_clear(&cur);
        if (ok) {
            cur = next;
        }
    }
    if (!ok) {
        evmlr_voting_batch_clear(&cur);
        return -1;
    }
    slong n = cur.n;
    if (outputs != NULL) {
        *outputs = cur;
    } else {
        evmlr_voting_batch_clear(&cur);
    }
    return n;
}

slong evmlr_voting_verify_mixes(const evmlr_voting_mix_struct* mixes, slong m,
                                const evmlr_voting_submission_t* submissions, slong num_submissions,
                                const evmlr_voting_pp_t pp) {
    evmlr_voting_batch_t first;
    slong n;

    if (evmlr_voting_batch_from_submissions(first, submissions, num_submissions, pp) != EVMLR_VOTING_OK) {
        return -1;
    }
    n = evmlr_voting_verify_mixes_from(NULL, mixes, m, first, pp);
    evmlr_voting_batch_clear(first);
    return n;
}

slong evmlr_voting_verify_counting(nmod_poly_mat_t* results, const evmlr_voting_transcript_t tr,
                                   const evmlr_voting_submission_t* submissions, slong num_submissions,
                                   const evmlr_voting_pp_t pp) {
    evmlr_voting_batch_t first, votes;
    slong N;

    if (tr->k != pp->k || tr->mixes == NULL
        || evmlr_voting_batch_from_submissions(first, submissions, num_submissions, pp) != EVMLR_VOTING_OK) {
        return -1;
    }
    N = evmlr_voting_verify_mixes_from(votes, tr->mixes, pp->k, first, pp);
    evmlr_voting_batch_clear(first);
    if (N < 0) {
        return -1;
    }
    // The last server's outputs are the votes (1 x 1 messages).
    for (slong i = 0; i < N && results != NULL; i++) {
        nmod_poly_mat_init(results[i], 1, 1, MOD_Q);
        nmod_poly_mat_set(results[i], votes->msgs[i]);
    }
    evmlr_voting_batch_clear(votes);
    return N;
}

/* ---------------------------------------------------------------------------
 * Memory
 * ------------------------------------------------------------------------- */

void evmlr_voting_layer_init(evmlr_voting_layer_t layer, slong otse_len) {
    for (int i = 0; i < K_LWR; i++) {
        nmod_poly_mat_init(layer->enc_cipher[i]->uT, 1, K_LWE, MOD_Q);
        nmod_poly_init(layer->enc_cipher[i]->v, MOD_Q);
    }
    nmod_poly_mat_init(layer->otse_cipher->c, otse_len, 1, MOD_Q);
}

void evmlr_voting_layer_clear(evmlr_voting_layer_t layer) {
    for (int i = 0; i < K_LWR; i++) {
        nmod_poly_mat_clear(layer->enc_cipher[i]->uT);
        nmod_poly_clear(layer->enc_cipher[i]->v);
    }
    nmod_poly_mat_clear(layer->otse_cipher->c);
}

void evmlr_voting_submission_init(evmlr_voting_submission_t sub, const evmlr_voting_pp_t pp) {
    sub->voter_id = 0;
    evmlr_voting_layer_init(sub->ballot->layer, pp->L_max);
    evmlr_user_proof_init(sub->proof);
}

void evmlr_voting_submission_clear(evmlr_voting_submission_t sub, const evmlr_voting_pp_t pp) {
    (void) pp;
    evmlr_voting_layer_clear(sub->ballot->layer);
    evmlr_user_proof_clear(sub->proof);
}

void evmlr_voting_pp_clear(evmlr_voting_pp_t pp) {
    for (slong j = 0; j < pp->k; j++) {
        nmod_poly_mat_clear(pp->pks[j]->A);
        nmod_poly_mat_clear(pp->pks[j]->t);
    }
    free(pp->pks);
    evmlr_hpke_ctx_clear(pp->hpke_ctx);
}

void evmlr_voting_sk_clear(evmlr_voting_sk_t sk) {
    for (slong j = 0; j < sk->k; j++) {
        nmod_poly_mat_clear(sk->sks[j]->s);
    }
    free(sk->sks);
}

#ifdef MAIN
#include "evmlr_main.h"

#ifndef VOTING_TEST_K
#define VOTING_TEST_K 2 // with LaZer, a voter's proof needs about 0.9 GB at 2 servers, 2.5 GB at 3
#endif
#define TEST_NCAND 100

/* Whether results[0..n-1] are, in some order, the candidates want[0..n-1]. */
static int same_votes(nmod_poly_mat_t *results, slong n, const slong *want, const evmlr_voting_pp_t pp) {
    int *used = calloc(n, sizeof(int));
    int ok = 1;

    for (slong i = 0; i < n && ok; i++) {
        slong c = evmlr_voting_vote_candidate(results[i], pp);
        int found = 0;

        for (slong j = 0; j < n && !found; j++) {
            if (!used[j] && want[j] == c) {
                used[j] = found = 1;
            }
        }
        ok = found;
    }
    free(used);
    return ok;
}

static void cast_candidate(evmlr_voting_submission_t sub, int64_t id, slong candidate,
                           const evmlr_voting_pp_t pp, flint_rand_t state) {
    nmod_poly_mat_t v;

    evmlr_voting_vote_init(v, candidate, pp);
    evmlr_voting_casting(sub, id, v, pp, state);
    nmod_poly_mat_clear(v);
}

static void test_voting_parties(flint_rand_t state) {
    const slong k = 2;
    evmlr_mlpke_keypair_t kp[2];
    evmlr_mlpke_pk_t pks[2];
    evmlr_voting_pp_t pp1, pp2, pp3;
    uint8_t id[EVMLR_ELECTION_ID_LEN] = { 1, 2, 3 }, other[EVMLR_ELECTION_ID_LEN] = { 1, 2, 4 };

    for (slong j = 0; j < k; j++) {
        evmlr_voting_keygen(kp[j], state);
        pks[j][0] = kp[j]->pk[0];
    }
    evmlr_voting_pp_init(pp1, id, k, 8, (const evmlr_mlpke_pk_t *) pks);
    evmlr_voting_pp_init(pp2, id, k, 8, (const evmlr_mlpke_pk_t *) pks);
    evmlr_voting_pp_init(pp3, other, k, 8, (const evmlr_mlpke_pk_t *) pks);

    TEST_ONCE("voting: every party derives the same parameters from the same inputs") {
        evmlr_shuffle_ctx_t c1, c2;
        int ok;

        evmlr_voting_shuffle_ctx_init(c1, pp1, 3);
        evmlr_voting_shuffle_ctx_init(c2, pp2, 3);
        ok = nmod_poly_mat_equal(pp1->hpke_ctx->otse_ctx->H, pp2->hpke_ctx->otse_ctx->H)
          && nmod_poly_mat_equal(pp1->hpke_ctx->otse_ctx->H_prime, pp2->hpke_ctx->otse_ctx->H_prime)
          && nmod_poly_mat_equal(c1->com_ctx->A_1, c2->com_ctx->A_1)
          && nmod_poly_mat_equal(c1->com_ctx->A_2, c2->com_ctx->A_2);
        evmlr_shuffle_ctx_clear(c1);
        evmlr_shuffle_ctx_clear(c2);
        TEST_ASSERT(ok, end);
    } TEST_END;

    TEST_ONCE("voting: another election id gives other OTSE matrices") {
        TEST_ASSERT(!nmod_poly_mat_equal(pp1->hpke_ctx->otse_ctx->H, pp3->hpke_ctx->otse_ctx->H), end);
    } TEST_END;

    TEST_ONCE("voting: a server cannot choose the matrix of its public key") {
        // With A = 0 and t = 0, any short s would be a secret key, and the
        // server could pick one after seeing the ballots.
        evmlr_mlpke_keypair_t bad;
        evmlr_voting_batch_t in, out;
        evmlr_voting_mix_t mx;
        evmlr_voting_pp_t pp;
        int same, st;

        evmlr_voting_keygen(bad, state);
        nmod_poly_mat_zero(bad->pk->A);
        nmod_poly_mat_zero(bad->pk->t);
        nmod_poly_mat_zero(bad->sk->s);
        pks[0][0] = bad->pk[0];
        evmlr_voting_pp_init(pp, id, k, 8, (const evmlr_mlpke_pk_t *) pks);
        pks[0][0] = kp[0]->pk[0];
        same = nmod_poly_mat_equal(pp->pks[0]->A, bad->pk->A);
        evmlr_voting_batch_init(in, k, 0, 2);
        st = evmlr_voting_mix_step(out, mx, in, bad, pp, state);
        evmlr_voting_batch_clear(in);
        evmlr_voting_pp_clear(pp);
        evmlr_mlpke_keypair_clear(bad);
        TEST_ASSERT(!same && st == EVMLR_VOTING_ERR_KEY
                    && nmod_poly_mat_equal(pp1->pks[0]->A, kp[0]->pk->A), end);
    } TEST_END;

    TEST_ONCE("voting: parameters are refused for k = 0 or a number of candidates out of range") {
        evmlr_voting_pp_t bad;
        TEST_ASSERT(evmlr_voting_pp_init(bad, id, 0, 8, (const evmlr_mlpke_pk_t *) pks) == EVMLR_VOTING_ERR_ARG
                    && evmlr_voting_pp_init(bad, id, k, 0, (const evmlr_mlpke_pk_t *) pks) == EVMLR_VOTING_ERR_ARG
                    && evmlr_voting_pp_init(bad, id, k, DEGREE_N + 1, (const evmlr_mlpke_pk_t *) pks)
                       == EVMLR_VOTING_ERR_ARG, end);
    } TEST_END;

    TEST_ONCE("voting: votes are made and read back as candidates") {
        nmod_poly_mat_t v;
        int ok = 1;

        for (slong c = EVMLR_VOTING_BLANK; c < 8; c++) {
            ok &= evmlr_voting_vote_init(v, c, pp1);
            ok &= evmlr_voting_vote_candidate(v, pp1) == c;
            nmod_poly_mat_clear(v);
        }
        ok &= !evmlr_voting_vote_init(v, 8, pp1) && !evmlr_voting_vote_init(v, -2, pp1);
        TEST_ASSERT(ok, end);
    } TEST_END;

end:
    evmlr_voting_pp_clear(pp1);
    evmlr_voting_pp_clear(pp2);
    evmlr_voting_pp_clear(pp3);
    for (slong j = 0; j < k; j++) {
        evmlr_mlpke_keypair_clear(kp[j]);
    }
}

static void test_voting_protocol(flint_rand_t state) {
    const slong k = VOTING_TEST_K;
    evmlr_voting_pp_t pp;
    evmlr_voting_sk_t sk;
    evmlr_voting_transcript_t tr = {{ 0, NULL }};
    evmlr_voting_batch_t first = {{ 0 }};
    // Five voters, voter 2 twice; ids up to 2^62, so above 32 bits.
    const int64_t ids[6] = { 1, 2, 3, 2, (int64_t) 1 << 40, (int64_t) 1 << 62 };
    const slong cand[6] = { 10, 99, 30, 20, EVMLR_VOTING_BLANK, 0 };
    const slong want[5] = { 10, 30, 20, EVMLR_VOTING_BLANK, 0 };
    evmlr_voting_submission_t subs[8];
    nmod_poly_mat_t results[5], verified[5];
    slong n_results = -1, n_verified = -1;
    int cast_ok = 1;

    evmlr_voting_setup(pp, sk, k, TEST_NCAND, state);
    if (!evmlr_user_proof_available(k)) {
        printf("(LaZer not built in, or no parameters for k = %ld: the voting tests are skipped)\n", (long) k);
        evmlr_voting_pp_clear(pp);
        evmlr_voting_sk_clear(sk);
        return;
    }
    for (slong i = 0; i < 8; i++) {
        evmlr_voting_submission_init(subs[i], pp);
    }
    for (slong i = 0; i < 6; i++) {
        nmod_poly_mat_t v;
        evmlr_voting_vote_init(v, cand[i], pp);
        cast_ok &= evmlr_voting_casting(subs[i], ids[i], v, pp, state) == EVMLR_VOTING_OK;
        nmod_poly_mat_clear(v);
    }
    // Two that must not count: ballot 6 is changed after its proof, ballot 7
    // is voter 3's copied under another id.
    cast_candidate(subs[6], 7, 5, pp, state);
    {
        nmod_poly_struct *c = nmod_poly_mat_entry(subs[6]->ballot->layer->otse_cipher->c, 0, 0);
        nmod_poly_set_coeff_ui(c, 0, nmod_add(nmod_poly_get_coeff_ui(c, 0), 1, c->mod));
    }
    cast_candidate(subs[7], 3, 30, pp, state);
    subs[7]->voter_id = 8;

    TEST_ONCE("voting: every honest ballot is cast and passes the board's check") {
        int ok = cast_ok;
        for (slong i = 0; i < 6; i++) ok &= evmlr_voting_check_ballot(pp, subs[i]);
        TEST_ASSERT(ok, end);
    } TEST_END;

    TEST_ONCE("voting: the board refuses a ballot changed after its proof, or copied under another id") {
        TEST_ASSERT(!evmlr_voting_check_ballot(pp, subs[6]) && !evmlr_voting_check_ballot(pp, subs[7]), end);
    } TEST_END;

    TEST_ONCE("voting: no ballot is made for a vote that is not a candidate or blank") {
        nmod_poly_mat_t v;
        evmlr_voting_submission_t s;
        int st;

        evmlr_voting_submission_init(s, pp);
        nmod_poly_mat_init(v, 1, 1, MOD_Q);
        nmod_poly_set_coeff_ui(nmod_poly_mat_entry(v, 0, 0), TEST_NCAND, 1); // past the last
        st = evmlr_voting_casting(s, 9, v, pp, state);
        nmod_poly_mat_clear(v);
        evmlr_voting_submission_clear(s, pp);
        TEST_ASSERT(st == EVMLR_VOTING_ERR_PROOF, end);
    } TEST_END;

    n_results = evmlr_voting_counting_transcript(results, tr, (const evmlr_voting_submission_t *) subs, 8, pp, sk,
                                                  state);
    evmlr_voting_batch_from_submissions(first, (const evmlr_voting_submission_t *) subs, 8, pp);

    TEST_ONCE("voting: the count has the last valid vote of each voter") {
        TEST_ASSERT(n_results == 5 && first->n == 5 && same_votes(results, 5, want, pp), end);
    } TEST_END;

    TEST_ONCE("voting: the count verifies from public data, with the same votes") {
        n_verified = evmlr_voting_verify_counting(verified, tr, (const evmlr_voting_submission_t *) subs, 8, pp);
        TEST_ASSERT(n_verified == 5 && same_votes(verified, 5, want, pp), end);
    } TEST_END;

    TEST_ONCE("voting: every prefix of the chain of mix records verifies") {
        int ok = 1;
        for (slong m = 0; m <= k; m++) {
            ok &= evmlr_voting_verify_mixes_from(NULL, tr->mixes, m, first, pp) == 5;
        }
        TEST_ASSERT(ok, end);
    } TEST_END;

    TEST_ONCE("voting: each record's outputs are the next server's inputs") {
        evmlr_voting_batch_t b, v;
        int ok = 1;

        for (slong j = 0; j < k && ok; j++) {
            ok = evmlr_voting_batch_from_mix(b, &tr->mixes[j], pp) == EVMLR_VOTING_OK
              && evmlr_voting_batch_matches_mix(b, &tr->mixes[j], pp)
              && evmlr_voting_verify_mixes_from(v, tr->mixes, j + 1, first, pp) == 5;
            for (slong i = 0; ok && i < 5; i++) ok = nmod_poly_mat_equal(b->msgs[i], v->msgs[i]);
            evmlr_voting_batch_clear(b);
            evmlr_voting_batch_clear(v);
        }
        TEST_ASSERT(ok, end);
    } TEST_END;

    TEST_ONCE("voting: a changed byte in any record, or records out of order, fail") {
        int ok = 1;

        for (slong j = 0; j < k; j++) {
            uint8_t *p = tr->mixes[j].pub;
            size_t at[3] = { 0, tr->mixes[j].len / 2, tr->mixes[j].len - 1 };

            for (int t = 0; t < 3; t++) {
                p[at[t]] ^= 1;
                ok &= evmlr_voting_verify_mixes_from(NULL, tr->mixes, k, first, pp) < 0;
                p[at[t]] ^= 1;
            }
        }
        if (k > 1) {
            evmlr_voting_mix_struct swapped[2] = { tr->mixes[1], tr->mixes[0] };
            ok &= evmlr_voting_verify_mixes_from(NULL, swapped, 2, first, pp) < 0;
        }
        TEST_ASSERT(ok, end);
    } TEST_END;

    TEST_ONCE("voting: a count does not verify against other ballots") {
        // Without voter 5's ballot, server 0's inputs are not the board's.
        TEST_ASSERT(evmlr_voting_verify_mixes(tr->mixes, 1, (const evmlr_voting_submission_t *) subs, 5, pp) < 0, end);
    } TEST_END;

    TEST_ONCE("voting: a server cannot mix with another server's key") {
        evmlr_voting_batch_t out;
        evmlr_voting_mix_t mx;
        evmlr_mlpke_keypair_struct wrong;

        wrong.sk[0] = sk->sks[1][0];
        wrong.pk[0] = pp->pks[1][0];
        TEST_ASSERT(evmlr_voting_mix_step(out, mx, first, &wrong, pp, state) == EVMLR_VOTING_ERR_KEY, end);
    } TEST_END;

end:
    for (slong i = 0; i < 5; i++) {
        if (i < n_results) nmod_poly_mat_clear(results[i]);
        if (i < n_verified) nmod_poly_mat_clear(verified[i]);
    }
    evmlr_voting_batch_clear(first);
    evmlr_voting_transcript_clear(tr);
    for (slong i = 0; i < 8; i++) {
        evmlr_voting_submission_clear(subs[i], pp);
    }
    evmlr_voting_pp_clear(pp);
    evmlr_voting_sk_clear(sk);
}

static void test_voting_single(flint_rand_t state) {
    const slong k = VOTING_TEST_K;
    evmlr_voting_pp_t pp;
    evmlr_voting_sk_t sk;
    evmlr_voting_transcript_t tr = {{ 0, NULL }};
    evmlr_voting_submission_t sub;
    nmod_poly_mat_t results[1], verified[1];
    slong n = -1, nv = -1;

    evmlr_voting_setup(pp, sk, k, 8, state);
    if (!evmlr_user_proof_available(k)) {
        evmlr_voting_pp_clear(pp);
        evmlr_voting_sk_clear(sk);
        return;
    }
    evmlr_voting_submission_init(sub, pp);
    cast_candidate(sub, 42, 3, pp, state);
    n = evmlr_voting_counting_transcript(results, tr, (const evmlr_voting_submission_t *) &sub, 1, pp, sk, state);

    TEST_ONCE("voting: a single ballot is mixed, and its count verifies") {
        nv = evmlr_voting_verify_counting(verified, tr, (const evmlr_voting_submission_t *) &sub, 1, pp);
        TEST_ASSERT(n == 1 && nv == 1 && evmlr_voting_vote_candidate(results[0], pp) == 3
                    && evmlr_voting_vote_candidate(verified[0], pp) == 3, end);
    } TEST_END;

    TEST_ONCE("voting: an empty election counts no votes, and verifies") {
        evmlr_voting_transcript_t t0 = {{ 0, NULL }};
        slong n0 = evmlr_voting_counting_transcript(NULL, t0, NULL, 0, pp, sk, state);
        slong v0 = evmlr_voting_verify_counting(NULL, t0, NULL, 0, pp);
        evmlr_voting_transcript_clear(t0);
        TEST_ASSERT(n0 == 0 && v0 == 0, end);
    } TEST_END;

end:
    if (n == 1) nmod_poly_mat_clear(results[0]);
    if (nv == 1) nmod_poly_mat_clear(verified[0]);
    evmlr_voting_transcript_clear(tr);
    evmlr_voting_submission_clear(sub, pp);
    evmlr_voting_pp_clear(pp);
    evmlr_voting_sk_clear(sk);
}

void bench_voting_protocol(flint_rand_t state) {
    const slong k = 2, N = 100;
    evmlr_voting_pp_t pp;
    evmlr_voting_sk_t sk;
    evmlr_voting_submission_t *subs = malloc(N * sizeof(evmlr_voting_submission_t));
    evmlr_voting_batch_struct cur, next;
    evmlr_voting_mix_struct mixes[2];
    uint64_t t0, t_cast, t_check, t_mix[2], t_verify;

    printf("\n=== Voting Protocol Benchmark (N = %ld voters, k = %ld servers) ===\n", N, k);
    evmlr_voting_setup(pp, sk, k, N, state);
    if (!evmlr_user_proof_available(k)) {
        printf("(LaZer not built in: no ballots can be cast)\n");
        evmlr_voting_pp_clear(pp);
        evmlr_voting_sk_clear(sk);
        free(subs);
        return;
    }
    t0 = cpucycles();
    for (slong i = 0; i < N; i++) {
        evmlr_voting_submission_init(subs[i], pp);
        cast_candidate(subs[i], i + 1, i % N, pp, state);
    }
    t_cast = cpucycles() - t0;

    t0 = cpucycles();
    evmlr_voting_batch_from_submissions(&cur, (const evmlr_voting_submission_t *) subs, N, pp);
    t_check = cpucycles() - t0;
    evmlr_voting_batch_struct first = cur;
    for (slong j = 0; j < k; j++) {
        evmlr_mlpke_keypair_struct kp;

        kp.sk[0] = sk->sks[j][0];
        kp.pk[0] = pp->pks[j][0];
        t0 = cpucycles();
        evmlr_voting_mix_step(&next, &mixes[j], &cur, &kp, pp, state);
        t_mix[j] = cpucycles() - t0;
        if (j > 0) evmlr_voting_batch_clear(&cur);
        cur = next;
    }
    t0 = cpucycles();
    slong nv = evmlr_voting_verify_mixes_from(NULL, mixes, k, &first, pp);
    t_verify = cpucycles() - t0;

    printf("Casting, with the voter's proof: %llu cycles per voter\n", (unsigned long long) (t_cast / N));
    printf("Board's check of every ballot: %llu cycles per ballot\n", (unsigned long long) (t_check / N));
    for (slong j = 0; j < k; j++) {
        printf("Server %ld's mix step (decryption, shuffle and proof): %llu cycles, publication %.1f KiB\n",
               j, (unsigned long long) t_mix[j], mixes[j].len / 1024.0);
    }
    printf("Verification of the %ld records: %llu cycles (%ld votes)\n", k, (unsigned long long) t_verify, nv);
    printf("User proof: %zu bytes (%.1f KiB) per voter\n", subs[0]->proof->len, subs[0]->proof->len / 1024.0);

    evmlr_voting_batch_clear(&first);
    evmlr_voting_batch_clear(&cur);
    for (slong j = 0; j < k; j++) {
        evmlr_voting_mix_clear(&mixes[j]);
    }
    for (slong i = 0; i < N; i++) {
        evmlr_voting_submission_clear(subs[i], pp);
    }
    free(subs);
    evmlr_voting_pp_clear(pp);
    evmlr_voting_sk_clear(sk);
}

int main(int argc, char *argv[]) {
    evmlr_mode_t mode = evmlr_mode(argc, argv);

    flint_rand_t state;
    evmlr_rand_init(state);

    if (evmlr_runs_tests(mode)) {
        test_voting_parties(state);
        test_voting_protocol(state);
        test_voting_single(state);
    }
    if (evmlr_runs_benches(mode)) bench_voting_protocol(state);

    flint_rand_clear(state);
    return test_status();
}

#endif
