/**
 * @file
 *
 * An election end to end, with ELECTION_VOTERS voters, NCAND candidates and
 * ELECTION_SERVERS mix servers, each party using only what it has:
 *
 *   1. Setup: the public parameters and every server's key pair.
 *   2. Voting: each voter encrypts its vote, X^j for one of NCAND candidates,
 *      in k layers, and proves the ballot a correct k-layer encryption
 *      (LaZer).
 *   3. The board verifies every ballot's proof.
 *   4. Each server in turn takes the previous server's published outputs
 *      (the ballots, for the first), removes its layer, shuffles, and
 *      publishes a mix record: its outputs with a proof of shuffle and of
 *      correct decryption (ZK*). Anyone verifies the record against its
 *      inputs before the next server starts.
 *   5. The last server's outputs are the votes, which anyone tallies, and
 *      anyone can verify the whole count again from the ballots and the k
 *      records.
 *
 * Then the pipeline is attacked: a ballot changed after its proof must be
 * refused by the board, and a server's record must not verify for an output
 * it changed, nor for a ballot it replaced by a copy of another, nor with a
 * byte appended; and a ballot copied by another voter must be refused, since
 * each voter's proof is bound to the election and the voter.
 *
 * Unlike evmlr_voting.bin, there is no revoting here: every voter casts one
 * ballot.
 */

#include "evmlr_voting.h"
#include "evmlr_utils.h"
#include "evmlr_main.h"
#include "fastrandombytes.h"
#include <stdio.h>
#include <string.h>
#include <time.h>

/* Wall-clock seconds, for the phase timings the election reports. */
static double now_s(void) {
    struct timespec t;

    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + t.tv_nsec / 1e9;
}

/* The election's size. The codebases benchmarked against this one share the
 * knobs MSGS (voters), NCAND (candidates), MIXERS (mix servers) and PARTIES
 * (trustees); MSGS and MIXERS are this file's ELECTION_VOTERS and
 * ELECTION_SERVERS, which still work. The servers decrypt, so there are no
 * trustees and PARTIES can only be 0. */
#if defined(MSGS) && !defined(ELECTION_VOTERS)
#define ELECTION_VOTERS MSGS
#endif
#if defined(MIXERS) && !defined(ELECTION_SERVERS)
#define ELECTION_SERVERS MIXERS
#endif
#if defined(PARTIES) && PARTIES != 0
#error "evmlr-shuffle: the mix servers decrypt, so there are no trustees and PARTIES can only be 0"
#endif
#ifndef ELECTION_VOTERS
#define ELECTION_VOTERS 25
#endif
#ifndef NCAND
#define NCAND 8
#endif
/* With LaZer, each voter's proof needs about 2.5 GB at 3 servers. Its
 * parameters exist for 2 to 4 servers (evmlr_user_proof.c). */
#ifndef ELECTION_SERVERS
#define ELECTION_SERVERS 3
#endif
#if ELECTION_SERVERS < 2 || ELECTION_SERVERS > 4
#error "evmlr-shuffle: the voters' proof has parameters for 2 to 4 servers (MIXERS)"
#endif

/* The ballot cache. Casting is most of an election's time at 1000 voters (the
 * voters' LaZer proofs), so with EVMLR_BALLOT_CACHE=file an election keeps its
 * ballots: if the file does not exist, the election is set up from a fresh
 * seed and the file gets the seed, the casting time, and each voter's vote,
 * ballot bytes and proof; if it does, setup is replayed from its seed, which
 * gives the same keys and election identifier the proofs are bound to, and the
 * ballots are read from it instead of cast. Everything after casting runs as
 * without the cache, the board's check of every proof included. A file made
 * for another size, or by an older version, is refused. The votes are the
 * tests' oracle only. */
#define CACHE_MAGIC "evmlr-ballots-3"

typedef struct {
    slong n, ncand, k;
    double t_cast;
    uint8_t seed[32];
} cache_header_t;

static void cache_prg(void *ctx, void *buf, size_t len) {
    prg_bytes((prg_t *) ctx, (unsigned char *) buf, len);
}

/* Setup with every random draw from the seed: evmlr_utils_random, for the
 * keys and the election identifier, and a flint state. */
static void cache_setup(evmlr_voting_pp_t pp, evmlr_voting_sk_t sk, slong k,
        const uint8_t seed[32]) {
    prg_t prg;
    flint_rand_t st;
    ulong s[2];

    prg_setseed(&prg, seed);
    prg_bytes(&prg, (unsigned char *) s, sizeof(s));
    flint_rand_init(st);
    flint_rand_set_seed(st, s[0], s[1]);
    evmlr_utils_random_source(cache_prg, &prg);
    evmlr_voting_setup(pp, sk, k, NCAND, st);
    evmlr_utils_random_source(NULL, NULL);
    flint_rand_clear(st);
}

static int read_all(FILE *f, void *p, size_t len) {
    return fread(p, 1, len, f) == len;
}

/* Reads voter i's record into an initialised submission. */
static int cache_read_voter(FILE *f, evmlr_voting_submission_t sub, slong i, slong *vote) {
    uint64_t bl, pl;
    uint8_t *b;
    int ok;

    if (!read_all(f, vote, sizeof(*vote)) || !read_all(f, &bl, sizeof(bl)) || bl > (1u << 30)) {
        return 0;
    }
    b = malloc(bl);
    ok = read_all(f, b, bl) && evmlr_voting_ballot_decode(sub, b, bl);
    free(b);
    if (!ok || !read_all(f, &pl, sizeof(pl)) || pl > (1u << 30)) {
        return 0;
    }
    sub->voter_id = i;
    free(sub->proof->data);
    sub->proof->data = pl ? malloc(pl) : NULL;
    sub->proof->len = pl;
    return read_all(f, sub->proof->data, pl);
}

static void cache_write_voter(FILE *f, slong vote, const uint8_t *b, uint64_t bl,
        const evmlr_voting_submission_t sub) {
    uint64_t pl = sub->proof->len;

    fwrite(&vote, sizeof(vote), 1, f);
    fwrite(&bl, sizeof(bl), 1, f);
    fwrite(b, 1, bl, f);
    fwrite(&pl, sizeof(pl), 1, f);
    fwrite(sub->proof->data, 1, pl, f);
}

static int cmp_slong(const void *a, const void *b) {
    slong x = *(const slong *) a, y = *(const slong *) b;
    return (x > y) - (x < y);
}

/* Bytes of one ring element mod q as published. */
#define POLY_BYTES (DEGREE_N * LOG_Q_CEIL / 8)

/* Whether record mx verifies against inputs once its bytes are replaced by
 * buf (len bytes). */
static int verifies_as(const uint8_t *buf, size_t len, const evmlr_voting_mix_t mx,
                       const evmlr_voting_batch_t inputs, const evmlr_voting_pp_t pp) {
    evmlr_voting_mix_t alt;

    *alt = *mx;
    alt->pub = (uint8_t *) buf;
    alt->len = len;
    return evmlr_voting_verify_mix(NULL, alt, inputs, pp);
}

static void test_election(flint_rand_t state) {
    const slong n = ELECTION_VOTERS, k = ELECTION_SERVERS;
    evmlr_voting_pp_t pp;
    evmlr_voting_sk_t sk;
    evmlr_voting_submission_t *subs = malloc(n * sizeof(evmlr_voting_submission_t));
    evmlr_voting_mix_struct *mixes = calloc(k, sizeof(evmlr_voting_mix_struct));
    evmlr_voting_batch_t first = {{ 0 }}, cur = {{ 0 }};
    slong *votes = malloc(n * sizeof(slong)), *tally = malloc(n * sizeof(slong));
    slong count[NCAND] = { 0 }, blank = 0;
    int with_proofs, board_ok = 1, servers_ok = 1, valid = 1, read_ok = 1, have_first = 0, have_cur = 0;
    size_t ballot_bytes = 0, proof_bytes = 0;
    /* Wall-clock times of the phases, reported at the end; the attack tests
     * are not counted. */
    double t0, t_setup, t_cast, t_board = 0, t_recount = 0;
    double *t_mix = calloc(k, sizeof(double)), *t_ver = calloc(k, sizeof(double));

    const char *cache = getenv("EVMLR_BALLOT_CACHE");
    FILE *cache_in = NULL, *cache_out = NULL;
    char cache_tmp[4096];
    cache_header_t hdr;

    if (cache != NULL && *cache != '\0') {
        char magic[sizeof(CACHE_MAGIC)];

        cache_in = fopen(cache, "rb");
        if (cache_in != NULL) {
            if (!read_all(cache_in, magic, sizeof(magic)) || memcmp(magic, CACHE_MAGIC, sizeof(magic)) != 0
                    || !read_all(cache_in, &hdr, sizeof(hdr))) {
                fprintf(stderr, "evmlr: %s is not a ballot cache of this version\n", cache);
                exit(1);
            }
            if (hdr.n != n || hdr.ncand != NCAND || hdr.k != k) {
                fprintf(stderr, "evmlr: %s holds %ld voters, %ld candidates and %ld servers, "
                        "not %ld, %d and %ld\n", cache, hdr.n, hdr.ncand, hdr.k, n, NCAND, k);
                exit(1);
            }
        } else {
            memset(&hdr, 0, sizeof(hdr));
            hdr.n = n;
            hdr.ncand = NCAND;
            hdr.k = k;
            evmlr_utils_random(hdr.seed, sizeof(hdr.seed));
        }
    }

    t0 = now_s();
    if (cache != NULL && *cache != '\0') {
        cache_setup(pp, sk, k, hdr.seed);
    } else {
        evmlr_voting_setup(pp, sk, k, NCAND, state);
    }
    with_proofs = evmlr_user_proof_available(k);
    t_setup = now_s() - t0;
    if (!with_proofs) {
        printf("(built without LaZer: no ballot can be cast, the election is skipped)\n");
        goto end;
    }

    /* Voting. The votes are the test oracle, kept apart from what the board,
     * the servers and the verifier use. */
    t0 = now_s();
    for (slong i = 0; i < n; i++) {
        nmod_poly_mat_t v;
        evmlr_voting_submission_init(subs[i], pp);
        if (cache_in != NULL) {
            if (!cache_read_voter(cache_in, subs[i], i, &votes[i])) {
                fprintf(stderr, "evmlr: %s ends or is damaged at voter %ld\n", cache, i);
                exit(1);
            }
            continue;
        }
        votes[i] = evmlr_utils_uniform_below(NCAND);
        evmlr_voting_vote_init(v, votes[i], pp);
        evmlr_voting_casting(subs[i], i, v, pp, state);
        nmod_poly_mat_clear(v);
    }
    t_cast = now_s() - t0;
    if (cache_in != NULL) {
        fclose(cache_in);
        printf("    (ballots read from %s in %.2f s; the casting time reported is the one "
               "measured when it was made)\n", cache, t_cast);
        t_cast = hdr.t_cast;
    } else if (cache != NULL && *cache != '\0') {
        hdr.t_cast = t_cast;
        /* Written whole to a temporary file, then renamed: a run stopped
         * part way leaves no cache to be read as damaged. */
        snprintf(cache_tmp, sizeof(cache_tmp), "%s.tmp", cache);
        cache_out = fopen(cache_tmp, "wb");
        if (cache_out == NULL) {
            perror(cache_tmp);
        } else {
            fwrite(CACHE_MAGIC, 1, sizeof(CACHE_MAGIC), cache_out);
            fwrite(&hdr, sizeof(hdr), 1, cache_out);
        }
    }

    /* Publication: each ballot goes to the board as bytes and is read back in
     * place, so that the board and the servers use only what they read. The
     * voter's proof is bytes already. */
    for (slong i = 0; i < n; i++) {
        uint8_t *b;
        size_t bl = evmlr_voting_ballot_encode(&b, subs[i]);

        ballot_bytes += bl;
        proof_bytes += subs[i]->proof->len;
        if (cache_out != NULL) {
            cache_write_voter(cache_out, votes[i], b, bl, subs[i]);
        }
        read_ok &= evmlr_voting_ballot_decode(subs[i], b, bl);
        free(b);
    }
    if (cache_out != NULL && (fclose(cache_out) != 0 || rename(cache_tmp, cache) != 0)) {
        perror(cache);
    }

    TEST_ONCE("election: every ballot reads back from its published bytes") {
        TEST_ASSERT(read_ok, end);
    } TEST_END;

    TEST_ONCE("election: the board accepts every voter's ballot") {
        t0 = now_s();
        for (slong i = 0; i < n; i++) {
            board_ok &= evmlr_voting_check_ballot(pp, subs[i]);
        }
        t_board = now_s() - t0;
        TEST_ASSERT(board_ok, end);
    } TEST_END;

    TEST_ONCE("election: the board refuses a ballot changed after its proof") {
        nmod_poly_struct *c = nmod_poly_mat_entry(subs[0]->ballot->layer->otse_cipher->c, 0, 0);
        ulong keep = nmod_poly_get_coeff_ui(c, 0);
        nmod_poly_set_coeff_ui(c, 0, nmod_add(keep, 1, c->mod));
        int ok = evmlr_voting_check_ballot(pp, subs[0]);
        nmod_poly_set_coeff_ui(c, 0, keep);
        TEST_ASSERT(ok == 0, end);
    } TEST_END;

    TEST_ONCE("election: the board refuses a ballot copied by another voter") {
        /* The proof is bound to the election and the voter: the same
         * submission under another voter's ID does not verify. */
        int64_t id = subs[0]->voter_id;
        subs[0]->voter_id = n;
        int ok = evmlr_voting_check_ballot(pp, subs[0]);
        subs[0]->voter_id = id;
        TEST_ASSERT(ok == 0, end);
    } TEST_END;

    /* The first batch, from the ballots the board accepted (it checked each
     * one's proof just above). */
    evmlr_voting_batch_from_checked(first, (const evmlr_voting_submission_t *) subs, n, pp);
    have_first = 1;
    *cur = *first;

    /* Mixing: server j takes the published inputs, publishes its record;
     * anyone verifies the record against those inputs. */
    for (slong j = 0; j < k; j++) {
        evmlr_voting_batch_t out, next;
        evmlr_mlpke_keypair_struct kp; // server j's own key, from the dealer

        kp.sk[0] = sk->sks[j][0];
        kp.pk[0] = pp->pks[j][0];
        t0 = now_s();
        evmlr_voting_mix_step(out, &mixes[j], cur, &kp, pp, state);
        t_mix[j] = now_s() - t0;
        /* The server publishes its record and keeps nothing else. */
        evmlr_voting_batch_clear(out);

        /* Anyone: the record against the inputs they hold. */
        t0 = now_s();
        servers_ok &= evmlr_voting_verify_mix(next, &mixes[j], cur, pp);
        t_ver[j] = now_s() - t0;

        if (j == 0) {
            uint8_t *pub = mixes[j].pub;
            size_t len = mixes[j].len, L_next = evmlr_voting_msg_len(k, 1);

            TEST_ONCE("election: a server's record fails for an output it changed") {
                pub[K_SIS * POLY_BYTES] ^= 1;
                int ok = verifies_as(pub, len, &mixes[j], cur, pp);
                pub[K_SIS * POLY_BYTES] ^= 1;
                TEST_ASSERT(ok == 0, end);
            } TEST_END;

            TEST_ONCE("election: a server's record fails for a ballot it replaced") {
                /* Output 0 replaced by a copy of output 1: one ballot dropped,
                 * another counted twice. */
                size_t at0 = K_SIS * POLY_BYTES, at1 = (K_SIS + pp->L_max) * POLY_BYTES;
                uint8_t *keep = malloc(L_next * POLY_BYTES);
                memcpy(keep, pub + at0, L_next * POLY_BYTES);
                memcpy(pub + at0, pub + at1, L_next * POLY_BYTES);
                int ok = verifies_as(pub, len, &mixes[j], cur, pp);
                memcpy(pub + at0, keep, L_next * POLY_BYTES);
                free(keep);
                TEST_ASSERT(ok == 0, end);
            } TEST_END;

            TEST_ONCE("election: a server's record with a byte appended is refused") {
                uint8_t *longer = malloc(len + 1);
                memcpy(longer, pub, len);
                longer[len] = 0;
                int ok = verifies_as(longer, len + 1, &mixes[j], cur, pp);
                free(longer);
                TEST_ASSERT(ok == 0, end);
            } TEST_END;
        }

        /* The next server's inputs: what the record says was output. */
        if (j > 0) evmlr_voting_batch_clear(cur);
        if (servers_ok) {
            *cur = *next;
        } else {
            have_cur = 0;
            break;
        }
        have_cur = 1;
    }

    TEST_ONCE("election: every server's record verifies") {
        TEST_ASSERT(servers_ok, end);
    } TEST_END;

    /* The tally, of the last server's outputs. */
    for (slong i = 0; i < n; i++) {
        nmod_poly_mat_t v;

        nmod_poly_mat_init(v, 1, 1, MOD_Q);
        nmod_poly_mat_set(v, cur->msgs[i]);
        tally[i] = evmlr_voting_vote_candidate(v, pp);
        nmod_poly_mat_clear(v);
        valid &= tally[i] >= EVMLR_VOTING_BLANK;
        if (tally[i] >= 0) count[tally[i]]++;
        if (tally[i] == EVMLR_VOTING_BLANK) blank++;
    }

    TEST_ONCE("election: every output is a valid vote") {
        TEST_ASSERT(valid, end);
    } TEST_END;

    TEST_ONCE("election: the tally is the votes cast") {
        qsort(tally, n, sizeof(slong), cmp_slong);
        qsort(votes, n, sizeof(slong), cmp_slong);
        TEST_ASSERT(memcmp(tally, votes, n * sizeof(slong)) == 0, end);
    } TEST_END;

    TEST_ONCE("election: the whole count verifies again from the first batch and the records") {
        t0 = now_s();
        slong nv = evmlr_voting_verify_mixes_from(NULL, mixes, k, first, pp);
        t_recount = now_s() - t0;
        TEST_ASSERT(nv == n, end);
    } TEST_END;

    printf("\n    %ld voters, %d candidates, %ld servers; tally:", n, NCAND, k);
    for (int j = 0; j < NCAND; j++) {
        printf(" %ld", count[j]);
    }
    printf(" (blank %ld)\n", blank);
    printf("    timing, wall clock: setup %.2f s; casting %.2f s, %.2f ms per "
           "ballot; board check %.2f s, %.2f ms per ballot\n", t_setup,
           t_cast, 1e3 * t_cast / n, t_board, 1e3 * t_board / n);
    printf("    sizes: ballot %.1f KiB and its proof %.1f KiB on average; per server, "
           "record KiB per ballot:", ballot_bytes / 1024.0 / n, proof_bytes / 1024.0 / n);
    for (slong j = 0; j < k; j++) printf(" %.1f", mixes[j].len / 1024.0 / n);
    printf("\n");
    for (slong j = 0; j < k; j++) {
        printf("    timing, server %ld: mix %.2f s, verify %.2f s\n", j + 1, t_mix[j], t_ver[j]);
    }
    printf("    timing: the %ld records verified again in %.2f s\n", k, t_recount);

end:
    if (have_cur) evmlr_voting_batch_clear(cur);
    if (have_first) evmlr_voting_batch_clear(first);
    for (slong j = 0; j < k; j++) {
        evmlr_voting_mix_clear(&mixes[j]);
    }
    for (slong i = 0; with_proofs && i < n; i++) {
        evmlr_voting_submission_clear(subs[i], pp);
    }
    free(mixes);
    free(subs);
    free(votes);
    free(tally);
    free(t_mix);
    free(t_ver);
    evmlr_voting_pp_clear(pp);
    evmlr_voting_sk_clear(sk);
}

#ifdef MAIN
int main(int argc, char *argv[]) {
    flint_rand_t state;

    (void) argc;
    (void) argv;
    setvbuf(stdout, NULL, _IONBF, 0);
    evmlr_rand_init(state);
    test_election(state);
    flint_rand_clear(state);
    return test_status();
}
#endif
