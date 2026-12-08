#ifndef EVMLR_VOTING_H
#define EVMLR_VOTING_H

#include <stdint.h>
#include "evmlr_shuffle.h"
#include "evmlr_user_proof.h"
#include "sha.h"

/*
 * The voting protocol, as separate parties run it:
 *
 *   1. every mixing server j generates its own key pair (evmlr_voting_keygen)
 *      and publishes the public key;
 *   2. anyone builds the public parameters from the election id, the number
 *      of candidates and the k public keys (evmlr_voting_pp_init); the OTSE
 *      matrices are derived from a hash, so nobody chooses them;
 *   3. a voter casts a ballot (evmlr_voting_casting): the vote, a candidate
 *      or blank, encrypted in k layers, with one LaZer proof that the whole
 *      ballot is a correct k-layer encryption of a valid vote, bound to the
 *      election and the voter. The bulletin board accepts a ballot only if
 *      evmlr_voting_check_ballot holds;
 *   4. the ballots that count (the last valid one of each voter) become the
 *      first batch (evmlr_voting_batch_from_submissions), and server
 *      j = 0, ..., k - 1 in turn runs evmlr_voting_mix_step on server
 *      j - 1's outputs, with its own secret key only: it removes its layer,
 *      shuffles, and publishes a mix record, its outputs with one ZK* proof
 *      of the shuffle and of correct decryption;
 *   5. anyone checks the mix records against the ballots
 *      (evmlr_voting_verify_counting); the last server's outputs are the
 *      votes.
 *
 * Every ballot's proof is checked before anything is decrypted (Section 3.3
 * of the paper), and the servers' proofs show their decryption correct, so
 * no server ever has a ciphertext to reject: a mix step outputs as many
 * ciphertexts as it takes in.
 *
 * evmlr_voting_setup and evmlr_voting_counting_transcript run all of this in
 * one process with every secret key. They are for tests and benchmarks: in
 * an election, whoever holds all k keys can decrypt every ballot.
 */

#define EVMLR_ELECTION_ID_LEN 32

// Public parameters for the voting protocol
typedef struct {
    slong k;                    // Number of mixnet servers (k >= 1)
    slong L_max;                // Maximum vector length for the outermost layer
    slong ncand;                // Number of candidates: a vote is X^j, j < ncand, or 0 (blank)
    uint8_t election_id[EVMLR_ELECTION_ID_LEN];
    evmlr_hpke_ctx_t hpke_ctx;  // HPKE context; its OTSE matrices are derived from (election_id, k)
    evmlr_mlpke_pk_t* pks;      // Public keys for servers 0 to k - 1
} evmlr_voting_pp_struct;
typedef evmlr_voting_pp_struct evmlr_voting_pp_t[1];

// Secret keys of all the servers, as evmlr_voting_setup deals them (tests only)
typedef struct {
    slong k;
    evmlr_mlpke_sk_t* sks;      // Secret keys for servers 0 to k - 1
} evmlr_voting_sk_struct;
typedef evmlr_voting_sk_struct evmlr_voting_sk_t[1];

// A ciphertext layer (holds a single HPKE cipher representation)
typedef struct {
    evmlr_mlpke_cipher_t enc_cipher[K_LWR];
    evmlr_otse_ciphertext_t otse_cipher;
} evmlr_voting_layer_struct;
typedef evmlr_voting_layer_struct evmlr_voting_layer_t[1];

// Ballot ciphertext containing the outermost encrypted layer
typedef struct {
    evmlr_voting_layer_t layer; // The outermost ciphertext layer
} evmlr_voting_ciphertext_struct;
typedef evmlr_voting_ciphertext_struct evmlr_voting_ciphertext_t[1];

// Submission from a voter: voter ID, the ballot's outermost layer, which is the
// only public one, and the voter's proof that it is a correct k-layer
// encryption of a valid vote (evmlr_user_proof.h). Without LaZer there is no
// proof (proof->data == NULL), and no ballot passes evmlr_voting_check_ballot.
typedef struct {
    int64_t voter_id;                 // the same width in every build
    evmlr_voting_ciphertext_t ballot;
    evmlr_user_proof_t proof;
} evmlr_voting_submission_struct;
typedef evmlr_voting_submission_struct evmlr_voting_submission_t[1];

typedef enum {
    EVMLR_VOTING_OK = 0,
    EVMLR_VOTING_ERR_ARG = -1,        // invalid argument, or an object of another election or step
    EVMLR_VOTING_ERR_KEY = -2,        // the key pair is not server j's in pp
    EVMLR_VOTING_ERR_NOMEM = -3,
    EVMLR_VOTING_ERR_PROOF = -4       // no proof could be made (no LaZer for this k, or a bad vote)
} evmlr_voting_status_t;

/* ---------------------------------------------------------------------------
 * Keys and parameters
 * ------------------------------------------------------------------------- */

// A mixing server's key pair. It depends on nothing but the scheme
// parameters, so each server generates its own; kp is initialised here and
// cleared with evmlr_mlpke_keypair_clear.
void evmlr_voting_keygen(evmlr_mlpke_keypair_t kp, flint_rand_t state);

// The public parameters of an election with k servers whose public keys are
// pks[0..k-1] (copied), in mixing order, and ncand candidates (1 to
// DEGREE_N). The OTSE matrices are expanded from a hash of the election id
// and k, and each server's A from a hash of its key's seed: pks[j]->A is not
// read. Returns EVMLR_VOTING_OK, or EVMLR_VOTING_ERR_ARG (and initialises
// nothing) if k or ncand is out of range.
int evmlr_voting_pp_init(evmlr_voting_pp_t pp, const uint8_t election_id[EVMLR_ELECTION_ID_LEN],
                         slong k, slong ncand, const evmlr_mlpke_pk_t* pks);

// Generates all k key pairs and the parameters of an election with a random
// id in one call. Tests and benchmarks only: the caller learns every key.
void evmlr_voting_setup(evmlr_voting_pp_t pp, evmlr_voting_sk_t sk, slong k, slong ncand, flint_rand_t state);

// The shuffle context of a mix of N ciphertexts. Its commitment key is
// expanded from a hash of pp and N, so every party derives the same one, and
// the prover, who would gain from choosing it, cannot.
void evmlr_voting_shuffle_ctx_init(evmlr_shuffle_ctx_t ctx, const evmlr_voting_pp_t pp, slong N);

/* ---------------------------------------------------------------------------
 * Votes, casting and the board's check
 * ------------------------------------------------------------------------- */

#define EVMLR_VOTING_BLANK (-1)

// Initialises vote as the vote for candidate (0 <= candidate < pp->ncand),
// X^candidate, or a blank vote, 0, for EVMLR_VOTING_BLANK. Returns 0, and
// initialises nothing, for any other value.
int evmlr_voting_vote_init(nmod_poly_mat_t vote, slong candidate, const evmlr_voting_pp_t pp);

// The candidate a decrypted vote (1 x 1) is for, EVMLR_VOTING_BLANK for 0,
// or -2 if it is not a vote of this election. Votes from a verified count
// are always one of the first two.
slong evmlr_voting_vote_candidate(const nmod_poly_mat_t vote, const evmlr_voting_pp_t pp);

// Encrypts vote (as evmlr_voting_vote_init makes it) in k layers and proves,
// in one LaZer proof, that the ballot is a correct k-layer encryption of a
// vote for one of the candidates or a blank one, bound to the election id
// and voter_id: a ballot copied under another voter id or into another
// election, or changed anywhere, fails evmlr_voting_check_ballot. The
// submission must have been initialised with evmlr_voting_submission_init.
// Returns EVMLR_VOTING_OK, or EVMLR_VOTING_ERR_PROOF (and no proof) if the
// vote is not of that form or LaZer has no parameters for k servers.
int evmlr_voting_casting(evmlr_voting_submission_t submission, int64_t voter_id, const nmod_poly_mat_t vote,
                         const evmlr_voting_pp_t pp, flint_rand_t state);

// What a bulletin board checks before accepting a ballot, and what every
// count checks again: that the ballot's proof holds for its voter id. It
// covers the whole ballot, all k layers, so the servers never decrypt a
// malformed ciphertext. Returns 1 if it holds.
int evmlr_voting_check_ballot(const evmlr_voting_pp_t pp, const evmlr_voting_submission_t sub);

// A submission's ballot as bytes, without the voter id or the proof: the
// outermost layer's ML-PKE ciphertexts (uT, v) and its OTSE ciphertext c,
// LOG_Q_CEIL bits a coefficient. encode allocates *out, which the caller
// frees, and returns its length; decode fills an initialised submission's
// ballot and returns 1 only for a canonical encoding of exactly len bytes.
// evmlr_serialize.h encodes the whole submission.
size_t evmlr_voting_ballot_encode(uint8_t **out, const evmlr_voting_submission_t sub);
int evmlr_voting_ballot_decode(evmlr_voting_submission_t sub, const uint8_t *buf, size_t len);

/* ---------------------------------------------------------------------------
 * Mixing, one server at a time
 * ------------------------------------------------------------------------- */

// What a server takes in: n ciphertexts of layer `layer`, each flattened to a
// msg_len(k, layer) x 1 message. Server j consumes the batch of layer j and
// outputs the batch of layer j + 1; the batch of layer k holds the votes
// (1 x 1 messages).
typedef struct {
    slong k;
    slong layer;
    slong n;
    nmod_poly_mat_t* msgs;            // n messages
} evmlr_voting_batch_struct;
typedef evmlr_voting_batch_struct evmlr_voting_batch_t[1];

// What server j publishes about its step on n ciphertexts: the bytes of its
// publication (evmlr_shuffle_encode), its outputs followed by one ZK* proof
// that they are its inputs, decrypted with its key and shuffled. With n = 0
// there is nothing to prove and pub is empty. A single ciphertext is shuffled
// with a copy of itself: the publication then has evmlr_voting_shuffle_len(1)
// = 2 outputs, which must be equal, and only one is passed on.
typedef struct {
    slong k;
    slong j;
    slong n;
    uint8_t* pub;
    size_t len;
} evmlr_voting_mix_struct;
typedef evmlr_voting_mix_struct evmlr_voting_mix_t[1];

// The first batch: of the ballots that pass evmlr_voting_check_ballot, the
// last one of each voter, in the order given (the board's). Checks every
// ballot's proof, so it takes a LaZer verification per ballot.
int evmlr_voting_batch_from_submissions(evmlr_voting_batch_t batch, const evmlr_voting_submission_t* submissions,
                                        slong num_submissions, const evmlr_voting_pp_t pp);

// The same without checking the proofs, for ballots the caller has checked
// already (a board that checked each as it accepted it): of the submissions,
// the last one of each voter, in the order given. Every ballot must pass
// evmlr_voting_check_ballot, or the count will not verify.
int evmlr_voting_batch_from_checked(evmlr_voting_batch_t batch, const evmlr_voting_submission_t* submissions,
                                    slong num_submissions, const evmlr_voting_pp_t pp);

// Server in->layer's step, with its key pair kp only: decrypts every
// ciphertext, shuffles them and proves both. Initialises out (the batch of
// the next layer) and mix (to publish) on EVMLR_VOTING_OK; on an error,
// neither.
int evmlr_voting_mix_step(evmlr_voting_batch_t out, evmlr_voting_mix_t mix, const evmlr_voting_batch_t in,
                          const evmlr_mlpke_keypair_t kp, const evmlr_voting_pp_t pp, flint_rand_t state);

// The batch a mix record says its server output, read from its publication
// without verifying it (evmlr_voting_verify_mixes does). The next server can
// take its input from the public record instead of from the previous server.
// Initialises batch on EVMLR_VOTING_OK.
int evmlr_voting_batch_from_mix(evmlr_voting_batch_t batch, const evmlr_voting_mix_t mix,
                                const evmlr_voting_pp_t pp);

// Whether batch is what mix says its server output: same layer and count,
// and every message equal to the published output.
int evmlr_voting_batch_matches_mix(const evmlr_voting_batch_t batch, const evmlr_voting_mix_t mix,
                                   const evmlr_voting_pp_t pp);

// Allocates a batch of n zero messages of layer `layer`, for the caller to
// fill in.
int evmlr_voting_batch_init(evmlr_voting_batch_t batch, slong k, slong layer, slong n);
void evmlr_voting_batch_clear(evmlr_voting_batch_t batch);
void evmlr_voting_mix_clear(evmlr_voting_mix_t mix);

/* ---------------------------------------------------------------------------
 * The count and its verification
 * ------------------------------------------------------------------------- */

// The k mix records of a count, in server order.
typedef struct {
    slong k;
    evmlr_voting_mix_struct* mixes;   // k records
} evmlr_voting_transcript_struct;
typedef evmlr_voting_transcript_struct evmlr_voting_transcript_t[1];

// All k mix steps in one process, with every secret key (tests only).
// Initialises results[0..N-1] with the votes and tr with the mix records;
// returns N, the number of votes, or -1 on an error.
slong evmlr_voting_counting_transcript(nmod_poly_mat_t* results, evmlr_voting_transcript_t tr,
                                       const evmlr_voting_submission_t* submissions, slong num_submissions,
                                       const evmlr_voting_pp_t pp, const evmlr_voting_sk_t sk, flint_rand_t state);

// Whether mix, a record of server inputs->layer, verifies against inputs, the
// batch it took in: its proof of shuffle and decryption holds under the
// derived commitment key for those inputs. If so and outputs is non-NULL,
// initialises outputs with what it output. Returns 1 if it verifies.
int evmlr_voting_verify_mix(evmlr_voting_batch_t outputs, const evmlr_voting_mix_t mix,
                            const evmlr_voting_batch_t inputs, const evmlr_voting_pp_t pp);

// Checks the first m (0..k) mix records, mixes[j] being server j's, against
// first, the first batch (evmlr_voting_batch_from_submissions of the
// ballots): that each server's inputs are the batch (j = 0) or what server
// j - 1 published (j > 0), and that its proof of shuffle and decryption
// verifies under the derived commitment key. Server m runs this before it
// mixes, to refuse a bad chain instead of extending it, and the board can
// run it after every step. Returns the number of ciphertexts record m - 1
// says it output (for m = 0: first->n), or -1 if anything fails. If
// outputs is non-NULL and the records verify, initialises it with the
// batch record m - 1 output (for m = 0: a copy of first).
slong evmlr_voting_verify_mixes_from(evmlr_voting_batch_t outputs, const evmlr_voting_mix_struct* mixes, slong m,
                                     const evmlr_voting_batch_t first, const evmlr_voting_pp_t pp);

// The same from the ballots: evmlr_voting_batch_from_submissions, then the
// above. It checks every ballot's proof again.
slong evmlr_voting_verify_mixes(const evmlr_voting_mix_struct* mixes, slong m,
                                const evmlr_voting_submission_t* submissions, slong num_submissions,
                                const evmlr_voting_pp_t pp);

// Checks a whole count without any secret: evmlr_voting_verify_mixes of all
// k records. Returns the number of votes and, if results is non-NULL,
// initialises results[0..N-1] with them (in the published order); returns
// -1, leaving results alone, if anything fails.
slong evmlr_voting_verify_counting(nmod_poly_mat_t* results, const evmlr_voting_transcript_t tr,
                                   const evmlr_voting_submission_t* submissions, slong num_submissions,
                                   const evmlr_voting_pp_t pp);

void evmlr_voting_transcript_clear(evmlr_voting_transcript_t tr);

// Memory Management
void evmlr_voting_pp_clear(evmlr_voting_pp_t pp);
void evmlr_voting_sk_clear(evmlr_voting_sk_t sk);
void evmlr_voting_submission_init(evmlr_voting_submission_t sub, const evmlr_voting_pp_t pp);
void evmlr_voting_submission_clear(evmlr_voting_submission_t sub, const evmlr_voting_pp_t pp);
void evmlr_voting_layer_init(evmlr_voting_layer_t layer, slong otse_len);
void evmlr_voting_layer_clear(evmlr_voting_layer_t layer);

// Lengths fixed by the protocol: the OTSE part of a layer-`layer` ciphertext,
// and the flattened message server `layer` takes in (1 for layer k: a vote).
slong evmlr_voting_otse_len(slong k, slong layer);
slong evmlr_voting_msg_len(slong k, slong layer);
// The number of ciphertexts a shuffle of N proves (N, or 2 when N = 1).
slong evmlr_voting_shuffle_len(slong N);

#endif // EVMLR_VOTING_H
