#include "evmlr_serialize.h"
#include "evmlr_utils.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifdef MAIN
#include "test.h"
#include "bench.h"
#endif

/* Polynomial lengths are written as u16; elements of R_q never exceed n. */
_Static_assert(DEGREE_N <= 65535, "polynomial lengths are encoded in 16 bits");

/* Upper bounds on the counts read from untrusted input, so that the size
 * arithmetic below cannot overflow; the input length is the real bound. */
#define MAX_SERVERS  (1 << 16)
#define MAX_MESSAGES (1 << 24)
/* A voter's LaZer proof is about 110 KiB at two servers and 190 at three; a
 * server's publication about 130 KiB per ciphertext. */
#define MAX_PROOF_BYTES ((uint64_t) 1 << 26)
#define MAX_PUB_BYTES   ((uint64_t) 1 << 40)

static const uint8_t MAGIC[4] = { 'E', 'V', 'M', 'L' };

/* ---------------------------------------------------------------------------
 * Output buffer
 * ------------------------------------------------------------------------- */

void evmlr_buf_init(evmlr_buf_t *buf) {
    memset(buf, 0, sizeof(*buf));
}

void evmlr_buf_clear(evmlr_buf_t *buf) {
    free(buf->data);
    memset(buf, 0, sizeof(*buf));
}

typedef struct {
    evmlr_buf_t *buf;
    int err;
} writer_t;

static void put_bytes(writer_t *w, const void *p, size_t n) {
    evmlr_buf_t *b = w->buf;

    if (w->err || n == 0) {
        return;
    }
    if (b->failed || n > SIZE_MAX - b->len) {
        w->err = EVMLR_SER_ERR_NOMEM;
        b->failed = 1;
        return;
    }
    if (b->len + n > b->cap) {
        size_t cap = b->cap ? b->cap : 4096;
        uint8_t *d;

        while (cap < b->len + n) {
            cap = (cap > SIZE_MAX / 2) ? b->len + n : 2 * cap;
        }
        d = (uint8_t *) realloc(b->data, cap);
        if (d == NULL) {
            w->err = EVMLR_SER_ERR_NOMEM;
            b->failed = 1;
            return;
        }
        b->data = d;
        b->cap = cap;
    }
    memcpy(b->data + b->len, p, n);
    b->len += n;
}

static void put_uint(writer_t *w, uint64_t v, int nbytes) {
    uint8_t b[8];

    for (int i = 0; i < nbytes; i++) {
        b[i] = (uint8_t) (v >> (8 * i));
    }
    put_bytes(w, b, (size_t) nbytes);
}

static void put_u16(writer_t *w, uint64_t v) { put_uint(w, v, 2); }
static void put_u32(writer_t *w, uint64_t v) { put_uint(w, v, 4); }
static void put_u64(writer_t *w, uint64_t v) { put_uint(w, v, 8); }

/* Bits per coefficient for a modulus: enough for mod - 1. */
static unsigned coeff_bits(ulong mod) {
    unsigned bits = 0;

    for (ulong m = mod - 1; m != 0; m >>= 1) {
        bits++;
    }
    return bits ? bits : 1;
}

static void put_poly(writer_t *w, const nmod_poly_struct *poly) {
    const ulong mod = poly->mod.n;
    const unsigned bits = coeff_bits(mod);
    const slong len = poly->length;
    uint8_t tmp[256];
    size_t t = 0;
    uint64_t acc = 0;
    unsigned nacc = 0;

    if (w->err) {
        return;
    }
    if (len > DEGREE_N) {
        w->err = EVMLR_SER_ERR_ARG;
        return;
    }
    put_u16(w, (uint64_t) len);
    for (slong i = 0; i < len; i++) {
        acc |= (uint64_t) poly->coeffs[i] << nacc;
        nacc += bits;
        while (nacc >= 8) {
            tmp[t++] = (uint8_t) acc;
            acc >>= 8;
            nacc -= 8;
            if (t == sizeof(tmp)) {
                put_bytes(w, tmp, t);
                t = 0;
            }
        }
    }
    if (nacc > 0) {
        tmp[t++] = (uint8_t) acc;
    }
    put_bytes(w, tmp, t);
}

/* rows x cols entries of mat starting at (r0, c0), with their dimensions. */
static void put_mat_block(writer_t *w, const nmod_poly_mat_t mat, slong r0, slong c0, slong rows, slong cols) {
    put_u32(w, (uint64_t) rows);
    put_u32(w, (uint64_t) cols);
    for (slong i = 0; i < rows && !w->err; i++) {
        for (slong j = 0; j < cols && !w->err; j++) {
            put_poly(w, nmod_poly_mat_entry(mat, r0 + i, c0 + j));
        }
    }
}

static void put_mat(writer_t *w, const nmod_poly_mat_t mat) {
    put_mat_block(w, mat, 0, 0, nmod_poly_mat_nrows(mat), nmod_poly_mat_ncols(mat));
}

static void header_bytes(uint8_t h[EVMLR_SER_HEADER_LEN], uint8_t type) {
    uint8_t *p = h;

    memcpy(p, MAGIC, 4);
    p += 4;
    *p++ = EVMLR_SER_VERSION;
    *p++ = type;
    *p++ = (uint8_t) MOD_Q;
    *p++ = (uint8_t) (MOD_Q >> 8);
    *p++ = (uint8_t) DEGREE_N;
    *p++ = (uint8_t) (DEGREE_N >> 8);
    /* ZK*'s commitment rows and projection rows, which its encoding of a
     * server's proof depends on (where the old proofs' ALPHA and NONZERO
     * were, before version 5). */
    *p++ = (uint8_t) ZK_KAPPA;
    *p++ = (uint8_t) (ZK_KAPPA >> 8);
    *p++ = (uint8_t) ZK_PROJ;
    *p++ = (uint8_t) (ZK_PROJ >> 8);
    *p++ = K_LWE;
    *p++ = K_LWR;
    *p++ = K_SIS;
    *p++ = ETA;
    *p++ = ZETA;
    *p++ = LOG_Q_CEIL;
}

static void put_header(writer_t *w, uint8_t type) {
    uint8_t h[EVMLR_SER_HEADER_LEN];

    header_bytes(h, type);
    put_bytes(w, h, sizeof(h));
}

/* ---------------------------------------------------------------------------
 * Input
 * ------------------------------------------------------------------------- */

typedef struct {
    const uint8_t *p;
    size_t left;
    int err;
} reader_t;

static int need(reader_t *r, size_t n) {
    if (r->err) {
        return 0;
    }
    if (r->left < n) {
        r->err = EVMLR_SER_ERR_TRUNCATED;
        return 0;
    }
    return 1;
}

static uint64_t get_uint(reader_t *r, int nbytes) {
    uint64_t v = 0;

    if (!need(r, (size_t) nbytes)) {
        return 0;
    }
    for (int i = 0; i < nbytes; i++) {
        v |= (uint64_t) r->p[i] << (8 * i);
    }
    r->p += nbytes;
    r->left -= (size_t) nbytes;
    return v;
}

static uint64_t get_u16(reader_t *r) { return get_uint(r, 2); }
static uint64_t get_u32(reader_t *r) { return get_uint(r, 4); }
static uint64_t get_u64(reader_t *r) { return get_uint(r, 8); }

/* Reads a polynomial into poly, which carries the expected modulus. */
static void get_poly(reader_t *r, nmod_poly_struct *poly) {
    const ulong mod = poly->mod.n;
    const unsigned bits = coeff_bits(mod);
    const uint64_t mask = (bits >= 64) ? UINT64_MAX : ((uint64_t) 1 << bits) - 1;
    uint64_t len, acc = 0;
    size_t nbytes, k = 0;
    unsigned nacc = 0;

    len = get_u16(r);
    if (r->err) {
        return;
    }
    if (len > DEGREE_N) {
        r->err = EVMLR_SER_ERR_SHAPE;
        return;
    }
    nbytes = (size_t) ((len * bits + 7) / 8);
    if (!need(r, nbytes)) {
        return;
    }

    nmod_poly_fit_length(poly, (slong) len);
    for (uint64_t i = 0; i < len; i++) {
        uint64_t c;

        while (nacc < bits) {
            acc |= (uint64_t) r->p[k++] << nacc;
            nacc += 8;
        }
        c = acc & mask;
        acc >>= bits;
        nacc -= bits;
        if (c >= mod) {
            r->err = EVMLR_SER_ERR_VALUE;
            break;
        }
        poly->coeffs[i] = (ulong) c;
    }
    /* Canonical: zero padding bits, nonzero leading coefficient. */
    if (!r->err && (acc != 0 || (len > 0 && poly->coeffs[len - 1] == 0))) {
        r->err = EVMLR_SER_ERR_VALUE;
    }
    if (r->err) {
        poly->length = 0;
        return;
    }
    poly->length = (slong) len;
    r->p += nbytes;
    r->left -= nbytes;
}

/* Reads rows x cols entries into mat at (r0, c0); the dimensions written in
 * the input must be exactly rows x cols. */
static void get_mat_block(reader_t *r, nmod_poly_mat_t mat, slong r0, slong c0, slong rows, slong cols) {
    uint64_t rr = get_u32(r), cc = get_u32(r);

    if (r->err) {
        return;
    }
    if (rr != (uint64_t) rows || cc != (uint64_t) cols) {
        r->err = EVMLR_SER_ERR_SHAPE;
        return;
    }
    for (slong i = 0; i < rows && !r->err; i++) {
        for (slong j = 0; j < cols && !r->err; j++) {
            get_poly(r, nmod_poly_mat_entry(mat, r0 + i, c0 + j));
        }
    }
}

static void get_mat(reader_t *r, nmod_poly_mat_t mat) {
    get_mat_block(r, mat, 0, 0, nmod_poly_mat_nrows(mat), nmod_poly_mat_ncols(mat));
}

static int check_header(const uint8_t *in, size_t len, int type) {
    uint8_t h[EVMLR_SER_HEADER_LEN];

    if (in == NULL || len < EVMLR_SER_HEADER_LEN) {
        return (in != NULL && len >= 4 && memcmp(in, MAGIC, 4) != 0)
            ? EVMLR_SER_ERR_MAGIC : EVMLR_SER_ERR_TRUNCATED;
    }
    header_bytes(h, in[5]);
    if (memcmp(in, h, 4) != 0) return EVMLR_SER_ERR_MAGIC;
    if (in[4] != h[4]) return EVMLR_SER_ERR_VERSION;
    if (memcmp(in + 6, h + 6, EVMLR_SER_HEADER_LEN - 6) != 0) return EVMLR_SER_ERR_PARAMS;
    if (type >= 0 && in[5] != type) return EVMLR_SER_ERR_TYPE;
    return EVMLR_SER_OK;
}

static reader_t open_reader(const uint8_t *in, size_t len, int type) {
    reader_t r = { in, len, check_header(in, len, type) };

    if (!r.err) {
        r.p += EVMLR_SER_HEADER_LEN;
        r.left -= EVMLR_SER_HEADER_LEN;
    }
    return r;
}

static int close_reader(reader_t *r) {
    if (!r->err && r->left != 0) {
        r->err = EVMLR_SER_ERR_TRAILING;
    }
    return r->err;
}

int evmlr_ser_peek_type(const uint8_t *in, size_t len) {
    int st = check_header(in, len, -1);

    return st ? -st : in[5];
}

const char *evmlr_ser_strerror(int status) {
    switch (status) {
        case EVMLR_SER_OK:             return "ok";
        case EVMLR_SER_ERR_TRUNCATED:  return "input is truncated";
        case EVMLR_SER_ERR_MAGIC:      return "not an evmlr encoding";
        case EVMLR_SER_ERR_VERSION:    return "unsupported format version";
        case EVMLR_SER_ERR_TYPE:       return "encoding of a different object type";
        case EVMLR_SER_ERR_PARAMS:     return "encoded with different scheme parameters";
        case EVMLR_SER_ERR_SHAPE:      return "unexpected dimension";
        case EVMLR_SER_ERR_VALUE:      return "unreduced or non-canonical value";
        case EVMLR_SER_ERR_TRAILING:   return "trailing bytes after the object";
        case EVMLR_SER_ERR_NOMEM:      return "out of memory";
        case EVMLR_SER_ERR_ARG:        return "invalid argument";
        case EVMLR_SER_ERR_KEY:        return "key does not match";
        case EVMLR_SER_ERR_INVALID:    return "does not verify";
        default:                       return "unknown error";
    }
}


/* Raw bytes of known length into a fresh allocation (*out), or an error. */
static uint8_t *get_blob(reader_t *r, uint64_t n) {
    uint8_t *p;

    if (r->err || !need(r, (size_t) n)) {
        return NULL;
    }
    p = (uint8_t *) malloc(n ? (size_t) n : 1);
    if (p == NULL) {
        r->err = EVMLR_SER_ERR_NOMEM;
        return NULL;
    }
    memcpy(p, r->p, (size_t) n);
    r->p += n;
    r->left -= n;
    return p;
}

/* ---------------------------------------------------------------------------
 * Sizes fixed by the protocol
 * ------------------------------------------------------------------------- */

static uint64_t voting_L_max(uint64_t k) {
    return (k - 1) * K_LWR * (K_LWE + 1) + 1;
}

/* ---------------------------------------------------------------------------
 * Public parameters
 * ------------------------------------------------------------------------- */

int evmlr_serialize_pp(evmlr_buf_t *out, const evmlr_voting_pp_t pp) {
    writer_t w = { out, 0 };

    if (pp->k < 1 || pp->L_max != (slong) voting_L_max((uint64_t) pp->k) || pp->ncand < 1
        || pp->ncand > DEGREE_N) {
        return EVMLR_SER_ERR_ARG;
    }
    put_header(&w, EVMLR_SER_PP);
    put_bytes(&w, pp->election_id, EVMLR_ELECTION_ID_LEN);
    put_u32(&w, (uint64_t) pp->k);
    put_u32(&w, (uint64_t) pp->ncand);
    for (slong j = 0; j < pp->k; j++) {
        put_bytes(&w, pp->pks[j]->seed, EVMLR_MLPKE_SEED_LEN);
        put_mat(&w, pp->pks[j]->t);
    }
    /* The OTSE matrices are derived from the election id and k, and each
     * server's A from its seed (see evmlr_voting_pp_init), so they are not
     * encoded. */
    return w.err;
}

static void pk_init(evmlr_mlpke_pk_struct *pk) {
    nmod_poly_mat_init(pk->A, K_LWE, K_LWE, MOD_Q);
    nmod_poly_mat_init(pk->t, K_LWE, 1, MOD_Q);
}

static void pk_clear(evmlr_mlpke_pk_struct *pk) {
    nmod_poly_mat_clear(pk->A);
    nmod_poly_mat_clear(pk->t);
}

/* The seed and t; A is expanded from the seed. */
static void get_pk(reader_t *r, evmlr_mlpke_pk_struct *pk) {
    if (need(r, EVMLR_MLPKE_SEED_LEN)) {
        memcpy(pk->seed, r->p, EVMLR_MLPKE_SEED_LEN);
        r->p += EVMLR_MLPKE_SEED_LEN;
        r->left -= EVMLR_MLPKE_SEED_LEN;
        evmlr_mlpke_expand_A(pk->A, pk->seed);
    }
    get_mat(r, pk->t);
}

int evmlr_deserialize_pp(evmlr_voting_pp_t pp, const uint8_t *in, size_t len) {
    reader_t r = open_reader(in, len, EVMLR_SER_PP);
    uint8_t id[EVMLR_ELECTION_ID_LEN];
    evmlr_mlpke_pk_t *pks;
    uint64_t k, ncand;

    if (need(&r, sizeof(id))) {
        memcpy(id, r.p, sizeof(id));
        r.p += sizeof(id);
        r.left -= sizeof(id);
    }
    k = get_u32(&r);
    ncand = get_u32(&r);
    if (r.err) {
        return r.err;
    }
    if (k < 1 || k > MAX_SERVERS || ncand < 1 || ncand > DEGREE_N) {
        return EVMLR_SER_ERR_SHAPE;
    }
    /* Every polynomial takes at least its 2-byte length. */
    if (k * (EVMLR_MLPKE_SEED_LEN + 2 * K_LWE) > r.left) {
        return EVMLR_SER_ERR_TRUNCATED;
    }
    pks = (evmlr_mlpke_pk_t *) malloc((size_t) k * sizeof(evmlr_mlpke_pk_t));
    if (pks == NULL) {
        return EVMLR_SER_ERR_NOMEM;
    }
    for (uint64_t j = 0; j < k; j++) {
        pk_init(pks[j]);
    }
    for (uint64_t j = 0; j < k && !r.err; j++) {
        get_pk(&r, pks[j]);
    }
    if (!close_reader(&r)) {
        evmlr_voting_pp_init(pp, id, (slong) k, (slong) ncand, (const evmlr_mlpke_pk_t *) pks);
    }
    for (uint64_t j = 0; j < k; j++) {
        pk_clear(pks[j]);
    }
    free(pks);
    return r.err;
}

/* ---------------------------------------------------------------------------
 * A server's keys
 * ------------------------------------------------------------------------- */

int evmlr_serialize_pk(evmlr_buf_t *out, const evmlr_mlpke_pk_t pk) {
    writer_t w = { out, 0 };

    put_header(&w, EVMLR_SER_PK);
    put_bytes(&w, pk->seed, EVMLR_MLPKE_SEED_LEN);
    put_mat(&w, pk->t);
    return w.err;
}

int evmlr_deserialize_pk(evmlr_mlpke_pk_t pk, const uint8_t *in, size_t len) {
    reader_t r = open_reader(in, len, EVMLR_SER_PK);

    if (r.err) {
        return r.err;
    }
    pk_init(pk);
    get_pk(&r, pk);
    if (close_reader(&r)) {
        pk_clear(pk);
    }
    return r.err;
}

int evmlr_serialize_keypair(evmlr_buf_t *out, const evmlr_mlpke_keypair_t kp) {
    writer_t w = { out, 0 };

    put_header(&w, EVMLR_SER_KEYPAIR);
    put_mat(&w, kp->sk->s);
    put_bytes(&w, kp->pk->seed, EVMLR_MLPKE_SEED_LEN);
    put_mat(&w, kp->pk->t);
    return w.err;
}

/* Whether s is the secret of (A, t): e = t - A s, and s itself, must be
 * small, as keygen samples them from B_ETA. */
static int keypair_consistent(const evmlr_mlpke_keypair_struct *kp) {
    evmlr_mlpke_ctx_t ctx;
    nmod_poly_mat_t e;
    int ok = 1;

    evmlr_mlpke_ctx_init(ctx);
    nmod_poly_mat_init(e, K_LWE, 1, MOD_Q);
    nmod_poly_mat_mulmod(e, kp->pk->A, kp->sk->s, ctx->cyclo_poly);
    nmod_poly_mat_sub(e, kp->pk->t, e);
    for (slong i = 0; i < K_LWE && ok; i++) {
        const nmod_poly_struct *ei = nmod_poly_mat_entry(e, i, 0), *si = nmod_poly_mat_entry(kp->sk->s, i, 0);
        for (slong c = 0; c < DEGREE_N && ok; c++) {
            ulong x = nmod_poly_get_coeff_ui(ei, c), y = nmod_poly_get_coeff_ui(si, c);
            ok = (x <= ETA || x >= MOD_Q - ETA) && (y <= ETA || y >= MOD_Q - ETA);
        }
    }
    nmod_poly_mat_clear(e);
    evmlr_mlpke_ctx_clear(ctx);
    return ok;
}

int evmlr_deserialize_keypair(evmlr_mlpke_keypair_t kp, const uint8_t *in, size_t len) {
    reader_t r = open_reader(in, len, EVMLR_SER_KEYPAIR);

    if (r.err) {
        return r.err;
    }
    nmod_poly_mat_init(kp->sk->s, K_LWE, 1, MOD_Q);
    pk_init(kp->pk);
    get_mat(&r, kp->sk->s);
    get_pk(&r, kp->pk);
    if (!close_reader(&r) && !keypair_consistent(kp)) {
        r.err = EVMLR_SER_ERR_KEY;
    }
    if (r.err) {
        evmlr_mlpke_keypair_clear(kp);
    }
    return r.err;
}

/* ---------------------------------------------------------------------------
 * Secret keys
 * ------------------------------------------------------------------------- */

int evmlr_serialize_sk(evmlr_buf_t *out, const evmlr_voting_sk_t sk) {
    writer_t w = { out, 0 };

    if (sk->k < 1) {
        return EVMLR_SER_ERR_ARG;
    }
    put_header(&w, EVMLR_SER_SK);
    put_u32(&w, (uint64_t) sk->k);
    for (slong j = 0; j < sk->k; j++) {
        put_mat(&w, sk->sks[j]->s);
    }
    return w.err;
}

int evmlr_deserialize_sk(evmlr_voting_sk_t sk, const uint8_t *in, size_t len) {
    reader_t r = open_reader(in, len, EVMLR_SER_SK);
    uint64_t k = get_u32(&r);

    if (r.err) {
        return r.err;
    }
    if (k < 1 || k > MAX_SERVERS) {
        return EVMLR_SER_ERR_SHAPE;
    }
    if (k * K_LWE > r.left / 2) {
        return EVMLR_SER_ERR_TRUNCATED;
    }
    sk->sks = (evmlr_mlpke_sk_t *) malloc((size_t) k * sizeof(evmlr_mlpke_sk_t));
    if (sk->sks == NULL) {
        return EVMLR_SER_ERR_NOMEM;
    }
    sk->k = (slong) k;
    for (uint64_t j = 0; j < k; j++) {
        nmod_poly_mat_init(sk->sks[j]->s, K_LWE, 1, MOD_Q);
    }
    for (uint64_t j = 0; j < k && !r.err; j++) {
        get_mat(&r, sk->sks[j]->s);
    }
    if (close_reader(&r)) {
        evmlr_voting_sk_clear(sk);
        return r.err;
    }
    return EVMLR_SER_OK;
}

/* ---------------------------------------------------------------------------
 * Submissions
 * ------------------------------------------------------------------------- */

int evmlr_serialize_submission(evmlr_buf_t *out, const evmlr_voting_submission_t sub,
                               const evmlr_voting_pp_t pp) {
    writer_t w = { out, 0 };
    const evmlr_voting_layer_struct *layer = sub->ballot->layer;

    if (layer->otse_cipher->c->r != pp->L_max || sub->proof->data == NULL || sub->proof->len == 0
        || (uint64_t) sub->proof->len > MAX_PROOF_BYTES) {
        return EVMLR_SER_ERR_ARG;
    }
    put_header(&w, EVMLR_SER_SUBMISSION);
    put_u64(&w, (uint64_t) sub->voter_id);
    for (int i = 0; i < K_LWR; i++) {
        put_mat(&w, layer->enc_cipher[i]->uT);
        put_poly(&w, layer->enc_cipher[i]->v);
    }
    put_mat(&w, layer->otse_cipher->c);
    put_u32(&w, (uint64_t) sub->proof->len);
    put_bytes(&w, sub->proof->data, sub->proof->len);
    return w.err;
}

int evmlr_deserialize_submission(evmlr_voting_submission_t sub, const evmlr_voting_pp_t pp,
                                 const uint8_t *in, size_t len) {
    reader_t r = open_reader(in, len, EVMLR_SER_SUBMISSION);
    evmlr_voting_layer_struct *layer;
    int64_t voter_id;
    uint64_t plen;

    voter_id = (int64_t) get_u64(&r);
    if (r.err) {
        return r.err;
    }
    evmlr_voting_submission_init(sub, pp);
    sub->voter_id = voter_id;
    layer = sub->ballot->layer;
    for (int i = 0; i < K_LWR; i++) {
        get_mat(&r, layer->enc_cipher[i]->uT);
        get_poly(&r, layer->enc_cipher[i]->v);
    }
    get_mat(&r, layer->otse_cipher->c);
    plen = get_u32(&r);
    if (!r.err && (plen == 0 || plen > MAX_PROOF_BYTES)) {
        r.err = EVMLR_SER_ERR_VALUE;
    }
    if (!r.err) {
        sub->proof->data = get_blob(&r, plen);
        sub->proof->len = sub->proof->data != NULL ? (size_t) plen : 0;
    }
    if (close_reader(&r)) {
        evmlr_voting_submission_clear(sub, pp);
        return r.err;
    }
    return EVMLR_SER_OK;
}

/* ---------------------------------------------------------------------------
 * Batches, mix records and transcripts
 * ------------------------------------------------------------------------- */

int evmlr_serialize_batch(evmlr_buf_t *out, const evmlr_voting_batch_t batch, const evmlr_voting_pp_t pp) {
    writer_t w = { out, 0 };
    const slong k = pp->k;

    if (batch->k != k || batch->layer < 0 || batch->layer > k || batch->n < 0) {
        return EVMLR_SER_ERR_ARG;
    }
    put_header(&w, EVMLR_SER_BATCH);
    put_u32(&w, (uint64_t) k);
    put_u32(&w, (uint64_t) batch->layer);
    put_u32(&w, (uint64_t) batch->n);
    for (slong i = 0; i < batch->n && !w.err; i++) {
        put_mat(&w, batch->msgs[i]);
    }
    return w.err;
}

int evmlr_deserialize_batch(evmlr_voting_batch_t batch, const evmlr_voting_pp_t pp, const uint8_t *in, size_t len) {
    reader_t r = open_reader(in, len, EVMLR_SER_BATCH);
    uint64_t k, layer, n;

    k = get_u32(&r);
    layer = get_u32(&r);
    n = get_u32(&r);
    if (r.err) {
        return r.err;
    }
    if (k != (uint64_t) pp->k || layer > k || n > MAX_MESSAGES) {
        return EVMLR_SER_ERR_SHAPE;
    }
    if (n * (uint64_t) evmlr_voting_msg_len((slong) k, (slong) layer) > r.left / 2) {
        return EVMLR_SER_ERR_TRUNCATED;
    }
    if (evmlr_voting_batch_init(batch, (slong) k, (slong) layer, (slong) n) != EVMLR_VOTING_OK) {
        return EVMLR_SER_ERR_NOMEM;
    }
    for (slong i = 0; i < (slong) n && !r.err; i++) {
        get_mat(&r, batch->msgs[i]);
    }
    if (close_reader(&r)) {
        evmlr_voting_batch_clear(batch);
    }
    return r.err;
}

static int check_mix(const evmlr_voting_mix_struct *mix, const evmlr_voting_pp_t pp) {
    if (mix->k != pp->k || mix->j < 0 || mix->j >= pp->k || mix->n < 0 || (uint64_t) mix->n > MAX_MESSAGES
        || (mix->n == 0) != (mix->len == 0) || (mix->len > 0 && mix->pub == NULL)
        || (uint64_t) mix->len > MAX_PUB_BYTES) {
        return EVMLR_SER_ERR_ARG;
    }
    return EVMLR_SER_OK;
}

static void put_mix_body(writer_t *w, const evmlr_voting_mix_struct *mix) {
    put_u32(w, (uint64_t) mix->k);
    put_u32(w, (uint64_t) mix->j);
    put_u32(w, (uint64_t) mix->n);
    put_u64(w, (uint64_t) mix->len);
    put_bytes(w, mix->pub, mix->len);
}

/* Reads a mix record into mix (zeroed first; on failure nothing is left to
 * free). Its publication is only checked for being long enough to hold the
 * outputs: whether it verifies is for evmlr_voting_verify_mix. */
static int read_mix_body(reader_t *r, evmlr_voting_mix_struct *mix, const evmlr_voting_pp_t pp) {
    uint64_t k, j, n, plen;

    memset(mix, 0, sizeof(*mix));
    k = get_u32(r);
    j = get_u32(r);
    n = get_u32(r);
    plen = get_u64(r);
    if (r->err) {
        return r->err;
    }
    if (k != (uint64_t) pp->k || j >= k || n > MAX_MESSAGES || plen > MAX_PUB_BYTES) {
        return r->err = EVMLR_SER_ERR_SHAPE;
    }
    if (n > 0) {
        evmlr_shuffle_ctx_struct shape;

        memset(&shape, 0, sizeof(shape));
        shape.N = evmlr_voting_shuffle_len((slong) n);
        shape.L = pp->L_max;
        if (plen < evmlr_shuffle_bytes_min(&shape)) {
            return r->err = EVMLR_SER_ERR_SHAPE;
        }
    } else if (plen != 0) {
        return r->err = EVMLR_SER_ERR_SHAPE;
    }
    if (plen > 0) {
        mix->pub = get_blob(r, plen);
        if (mix->pub == NULL) {
            return r->err;
        }
    }
    mix->k = (slong) k;
    mix->j = (slong) j;
    mix->n = (slong) n;
    mix->len = (size_t) plen;
    return EVMLR_SER_OK;
}

int evmlr_serialize_mix(evmlr_buf_t *out, const evmlr_voting_mix_t mix, const evmlr_voting_pp_t pp) {
    writer_t w = { out, 0 };
    int st = check_mix(mix, pp);

    if (st) {
        return st;
    }
    put_header(&w, EVMLR_SER_MIX);
    put_mix_body(&w, mix);
    return w.err;
}

int evmlr_deserialize_mix(evmlr_voting_mix_t mix, const evmlr_voting_pp_t pp, const uint8_t *in, size_t len) {
    reader_t r = open_reader(in, len, EVMLR_SER_MIX);

    if (r.err) {
        return r.err;
    }
    if (read_mix_body(&r, mix, pp) || close_reader(&r)) {
        evmlr_voting_mix_clear(mix);
    }
    return r.err;
}

int evmlr_serialize_transcript(evmlr_buf_t *out, const evmlr_voting_transcript_t tr,
                               const evmlr_voting_pp_t pp) {
    writer_t w = { out, 0 };

    if (tr->k != pp->k || tr->mixes == NULL) {
        return EVMLR_SER_ERR_ARG;
    }
    for (slong j = 0; j < tr->k; j++) {
        int st = check_mix(&tr->mixes[j], pp);
        if (st) {
            return st;
        }
    }
    put_header(&w, EVMLR_SER_TRANSCRIPT);
    put_u32(&w, (uint64_t) tr->k);
    for (slong j = 0; j < tr->k; j++) {
        put_mix_body(&w, &tr->mixes[j]);
    }
    return w.err;
}

int evmlr_deserialize_transcript(evmlr_voting_transcript_t tr, const evmlr_voting_pp_t pp,
                                 const uint8_t *in, size_t len) {
    reader_t r = open_reader(in, len, EVMLR_SER_TRANSCRIPT);
    uint64_t k = get_u32(&r);

    if (r.err) {
        return r.err;
    }
    if (k != (uint64_t) pp->k) {
        return EVMLR_SER_ERR_SHAPE;
    }
    tr->k = (slong) k;
    tr->mixes = (evmlr_voting_mix_struct *) calloc((size_t) k, sizeof(evmlr_voting_mix_struct));
    if (tr->mixes == NULL) {
        return EVMLR_SER_ERR_NOMEM;
    }
    for (slong j = 0; j < tr->k && !r.err; j++) {
        read_mix_body(&r, &tr->mixes[j], pp);
    }
    if (close_reader(&r)) {
        evmlr_voting_transcript_clear(tr);
    }
    return r.err;
}

#ifdef MAIN
#include "evmlr_main.h"

#define SER_TEST_K 2

/* Whether two buffers hold the same bytes. */
static int same_bytes(const evmlr_buf_t *a, const evmlr_buf_t *b) {
    return a->len == b->len && memcmp(a->data, b->data, a->len) == 0;
}

static void test(flint_rand_t state) {
    const slong k = SER_TEST_K;
    evmlr_voting_pp_t pp, pp2;
    evmlr_voting_sk_t sk;
    evmlr_voting_submission_t subs[2], back;
    evmlr_voting_transcript_t tr = {{ 0, NULL }}, tr2 = {{ 0, NULL }};
    evmlr_buf_t b1, b2;
    nmod_poly_mat_t results[2];
    slong n = -1;
    int have_pp2 = 0, have_back = 0, have_tr2 = 0;

    evmlr_buf_init(&b1);
    evmlr_buf_init(&b2);
    evmlr_voting_setup(pp, sk, k, 8, state);
    if (!evmlr_user_proof_available(k)) {
        printf("(LaZer not built in: the serialization tests are skipped)\n");
        evmlr_voting_pp_clear(pp);
        evmlr_voting_sk_clear(sk);
        return;
    }

    TEST_ONCE("parameters read back as the same parameters, with the same derived matrices") {
        TEST_ASSERT(evmlr_serialize_pp(&b1, pp) == EVMLR_SER_OK, end);
        TEST_ASSERT(evmlr_deserialize_pp(pp2, b1.data, b1.len) == EVMLR_SER_OK, end);
        have_pp2 = 1;
        TEST_ASSERT(evmlr_serialize_pp(&b2, pp2) == EVMLR_SER_OK && same_bytes(&b1, &b2), end);
        TEST_ASSERT(pp2->ncand == 8 && memcmp(pp2->election_id, pp->election_id, EVMLR_ELECTION_ID_LEN) == 0
                    && nmod_poly_mat_equal(pp2->hpke_ctx->otse_ctx->H, pp->hpke_ctx->otse_ctx->H)
                    && nmod_poly_mat_equal(pp2->hpke_ctx->otse_ctx->H_prime, pp->hpke_ctx->otse_ctx->H_prime), end);
    } TEST_END;

    TEST_ONCE("an encoding is refused if truncated, extended, or of another version, type or build") {
        evmlr_voting_pp_t x;
        int ok = 1;
        uint8_t *c = malloc(b1.len + 1);

        memcpy(c, b1.data, b1.len);
        c[b1.len] = 0;
        ok &= evmlr_deserialize_pp(x, c, b1.len - 1) == EVMLR_SER_ERR_TRUNCATED;
        ok &= evmlr_deserialize_pp(x, c, b1.len + 1) == EVMLR_SER_ERR_TRAILING;
        c[4] ^= 1;
        ok &= evmlr_deserialize_pp(x, c, b1.len) == EVMLR_SER_ERR_VERSION;
        c[4] ^= 1;
        c[5] = EVMLR_SER_MIX;
        ok &= evmlr_deserialize_pp(x, c, b1.len) == EVMLR_SER_ERR_TYPE;
        c[5] = EVMLR_SER_PP;
        c[6] ^= 1;
        ok &= evmlr_deserialize_pp(x, c, b1.len) == EVMLR_SER_ERR_PARAMS;
        c[6] ^= 1;
        c[0] = 'X';
        ok &= evmlr_deserialize_pp(x, c, b1.len) == EVMLR_SER_ERR_MAGIC;
        free(c);
        TEST_ASSERT(ok, end);
    } TEST_END;

    TEST_ONCE("a key pair reads back, and one whose halves differ is refused") {
        evmlr_mlpke_keypair_t kp, kp2, mixed;
        int ok;

        evmlr_voting_keygen(kp, state);
        evmlr_buf_clear(&b1);
        evmlr_serialize_keypair(&b1, kp);
        ok = evmlr_deserialize_keypair(kp2, b1.data, b1.len) == EVMLR_SER_OK
          && nmod_poly_mat_equal(kp2->sk->s, kp->sk->s) && nmod_poly_mat_equal(kp2->pk->t, kp->pk->t)
          && nmod_poly_mat_equal(kp2->pk->A, kp->pk->A);
        evmlr_mlpke_keypair_clear(kp2);
        // kp's secret with server 0's public key
        *mixed->sk = *kp->sk;
        *mixed->pk = *pp->pks[0];
        evmlr_buf_clear(&b1);
        evmlr_serialize_keypair(&b1, mixed);
        ok &= evmlr_deserialize_keypair(kp2, b1.data, b1.len) == EVMLR_SER_ERR_KEY;
        evmlr_mlpke_keypair_clear(kp);
        TEST_ASSERT(ok, end);
    } TEST_END;

    for (slong i = 0; i < 2; i++) {
        nmod_poly_mat_t v;

        evmlr_voting_submission_init(subs[i], pp);
        evmlr_voting_vote_init(v, i == 0 ? 3 : EVMLR_VOTING_BLANK, pp);
        evmlr_voting_casting(subs[i], ((int64_t) 1 << 40) + i, v, pp, state);
        nmod_poly_mat_clear(v);
    }

    TEST_ONCE("a ballot reads back, byte for byte, and still passes the board's check") {
        evmlr_buf_clear(&b1);
        evmlr_buf_clear(&b2);
        TEST_ASSERT(evmlr_serialize_submission(&b1, subs[0], pp) == EVMLR_SER_OK, end);
        TEST_ASSERT(evmlr_deserialize_submission(back, pp, b1.data, b1.len) == EVMLR_SER_OK, end);
        have_back = 1;
        TEST_ASSERT(back->voter_id == ((int64_t) 1 << 40) && evmlr_voting_check_ballot(pp, back), end);
        TEST_ASSERT(evmlr_serialize_submission(&b2, back, pp) == EVMLR_SER_OK && same_bytes(&b1, &b2), end);
    } TEST_END;

    TEST_ONCE("a ballot with a bit changed anywhere is refused, by the decoder or by the board") {
        evmlr_voting_submission_t s;
        int ok = 1;
        /* Positions across the voter id, the ciphertexts and the proof; each
         * check is a LaZer verification, so a sample. */
        for (int t = 0; t < 16 && ok; t++) {
            size_t at = EVMLR_SER_HEADER_LEN + (size_t) t * (b1.len - EVMLR_SER_HEADER_LEN) / 16;
            uint8_t bit = (uint8_t) (1u << (t % 8));

            b1.data[at] ^= bit;
            if (evmlr_deserialize_submission(s, pp, b1.data, b1.len) == EVMLR_SER_OK) {
                ok = !evmlr_voting_check_ballot(pp, s);
                evmlr_voting_submission_clear(s, pp);
            }
            b1.data[at] ^= bit;
        }
        TEST_ASSERT(ok, end);
    } TEST_END;

    n = evmlr_voting_counting_transcript(results, tr, (const evmlr_voting_submission_t *) subs, 2, pp, sk, state);

    TEST_ONCE("batches and mix records read back as they were") {
        evmlr_voting_batch_t b, bb;
        evmlr_voting_mix_t m;
        int ok;

        evmlr_voting_batch_from_mix(b, &tr->mixes[0], pp);
        evmlr_buf_clear(&b1);
        evmlr_buf_clear(&b2);
        ok = evmlr_serialize_batch(&b1, b, pp) == EVMLR_SER_OK
          && evmlr_deserialize_batch(bb, pp, b1.data, b1.len) == EVMLR_SER_OK;
        if (ok) {
            ok = evmlr_serialize_batch(&b2, bb, pp) == EVMLR_SER_OK && same_bytes(&b1, &b2)
              && evmlr_voting_batch_matches_mix(bb, &tr->mixes[0], pp);
            evmlr_voting_batch_clear(bb);
        }
        evmlr_voting_batch_clear(b);
        evmlr_buf_clear(&b1);
        evmlr_buf_clear(&b2);
        ok = ok && evmlr_serialize_mix(&b1, &tr->mixes[1], pp) == EVMLR_SER_OK
          && evmlr_deserialize_mix(m, pp, b1.data, b1.len) == EVMLR_SER_OK;
        if (ok) {
            ok = m->j == 1 && m->n == 2 && m->len == tr->mixes[1].len
              && memcmp(m->pub, tr->mixes[1].pub, m->len) == 0;
            evmlr_voting_mix_clear(m);
        }
        TEST_ASSERT(ok, end);
    } TEST_END;

    TEST_ONCE("a count read back from bytes verifies, with the same votes") {
        nmod_poly_mat_t votes[2];
        slong nv;

        evmlr_buf_clear(&b1);
        TEST_ASSERT(n == 2 && evmlr_serialize_transcript(&b1, tr, pp) == EVMLR_SER_OK, end);
        TEST_ASSERT(evmlr_deserialize_transcript(tr2, pp2, b1.data, b1.len) == EVMLR_SER_OK, end);
        have_tr2 = 1;
        nv = evmlr_voting_verify_counting(votes, tr2, (const evmlr_voting_submission_t *) subs, 2, pp2);
        TEST_ASSERT(nv == 2, end);
        int ok = 1;
        for (slong i = 0; i < 2; i++) {
            slong c = evmlr_voting_vote_candidate(votes[i], pp2);
            ok &= c == 3 || c == EVMLR_VOTING_BLANK;
            nmod_poly_mat_clear(votes[i]);
        }
        TEST_ASSERT(ok, end);
    } TEST_END;

    TEST_ONCE("a mix record whose length does not fit its count is refused") {
        evmlr_voting_mix_t m;
        int ok;
        evmlr_buf_clear(&b1);
        evmlr_serialize_mix(&b1, &tr->mixes[0], pp);
        // The u32 count: 2 -> 100 ciphertexts, which the publication is too short for.
        b1.data[EVMLR_SER_HEADER_LEN + 8] = 100;
        ok = evmlr_deserialize_mix(m, pp, b1.data, b1.len) == EVMLR_SER_ERR_SHAPE;
        TEST_ASSERT(ok, end);
    } TEST_END;

end:
    if (have_tr2) evmlr_voting_transcript_clear(tr2);
    for (slong i = 0; i < n; i++) nmod_poly_mat_clear(results[i]);
    evmlr_voting_transcript_clear(tr);
    if (have_back) evmlr_voting_submission_clear(back, pp);
    for (slong i = 0; i < 2; i++) evmlr_voting_submission_clear(subs[i], pp);
    if (have_pp2) evmlr_voting_pp_clear(pp2);
    evmlr_voting_pp_clear(pp);
    evmlr_voting_sk_clear(sk);
    evmlr_buf_clear(&b1);
    evmlr_buf_clear(&b2);
}

int main(int argc, char *argv[]) {
    evmlr_mode_t mode = evmlr_mode(argc, argv);
    flint_rand_t state;

    evmlr_rand_init(state);
    if (evmlr_runs_tests(mode)) test(state);
    flint_rand_clear(state);
    return test_status();
}
#endif
