#ifndef EVMLR_SHUFFLE_EVMLR_MLPKE_H
#define EVMLR_SHUFFLE_EVMLR_MLPKE_H
#include <stdint.h>
#include "evmlr_params.h"

#define EVMLR_MLPKE_SEED_LEN 32

typedef struct {
    nmod_poly_t cyclo_poly; // x^N + 1
} evmlr_mlpke_ctx_struct;
typedef evmlr_mlpke_ctx_struct evmlr_mlpke_ctx_t[1];

typedef struct {
    nmod_poly_mat_t s; // secret key s \in R_q^{K_LWE}
} evmlr_mlpke_sk_struct;
typedef evmlr_mlpke_sk_struct evmlr_mlpke_sk_t[1];

// What a key's owner publishes is (seed, t): A is always expanded from the
// seed with evmlr_mlpke_expand_A, never taken from the owner.
typedef struct {
    uint8_t seed[EVMLR_MLPKE_SEED_LEN];
    nmod_poly_mat_t A; // public matrix A \in R_q^{K_LWE x K_LWE}, from seed
    // t = A*s + e
    nmod_poly_mat_t t; // public vector t \in R_q^{K_LWE}
} evmlr_mlpke_pk_struct;
typedef evmlr_mlpke_pk_struct evmlr_mlpke_pk_t[1];

typedef struct {
    evmlr_mlpke_sk_t sk;
    evmlr_mlpke_pk_t pk;
} evmlr_mlpke_keypair_struct;
typedef evmlr_mlpke_keypair_struct evmlr_mlpke_keypair_t[1];

typedef struct {
    nmod_poly_mat_t uT; // vector of K_LWE polynomials
    nmod_poly_t v;
} evmlr_mlpke_cipher_struct;
typedef evmlr_mlpke_cipher_struct evmlr_mlpke_cipher_t[1];

void evmlr_mlpke_ctx_init(evmlr_mlpke_ctx_t ctx);

void evmlr_mlpke_ctx_clear(evmlr_mlpke_ctx_t ctx);

// Expands A (K_LWE x K_LWE, initialised by the caller) from a hash of seed.
//
// The proof of correct decryption shows that a server used some short (s, e)
// with A s + e = t. For a random A there is only one. A server that could
// choose A could choose one with many (A = 0, t = 0 allows any s), wait for
// the ballots, and pick an s that decrypts one of them wrongly, in a count
// that still verifies. With a hash in between, it can choose the seed but
// not the structure of A.
void evmlr_mlpke_expand_A(nmod_poly_mat_t A, const uint8_t seed[EVMLR_MLPKE_SEED_LEN]);

void evmlr_mlpke_keypair_gen(evmlr_mlpke_keypair_t keypair, flint_rand_t state, const evmlr_mlpke_ctx_t ctx);

void evmlr_mlpke_keypair_clear(evmlr_mlpke_keypair_t keypair);

// Initialises a ciphertext. The caller owns it and must clear it with
// evmlr_mlpke_cipher_clear; the encryption routines only fill it in.
void evmlr_mlpke_cipher_init(evmlr_mlpke_cipher_t cipher);

void evmlr_mlpke_enc(evmlr_mlpke_cipher_t cipher, const nmod_poly_t msg, const evmlr_mlpke_pk_t pk, const evmlr_mlpke_ctx_t ctx);

void evmlr_mlpke_enc_with_secrets(evmlr_mlpke_cipher_t cipher, nmod_poly_mat_t r, nmod_poly_mat_t e2, nmod_poly_t e3, const nmod_poly_t msg, const evmlr_mlpke_pk_t pk, const evmlr_mlpke_ctx_t ctx);

void evmlr_mlpke_dec(nmod_poly_t msg, const evmlr_mlpke_cipher_t cipher, const evmlr_mlpke_sk_t sk, const evmlr_mlpke_ctx_t ctx);

void evmlr_mlpke_cipher_clear(evmlr_mlpke_cipher_t cipher);

#endif