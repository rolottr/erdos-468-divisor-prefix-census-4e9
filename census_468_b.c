/*
 * Erdős Problem #468 — Implementation B (Factorization + Explicit Sorted Divisors + Fixed-RAM Slab Sort)
 *
 * Architecturally independent from Implementation A:
 *   - Explicit prime-power factorization + explicit divisor generation + Shell/insertion sort
 *     of all divisors > 1, computing literal prefix sums directly from the definition of D_n
 *   - Checks ALL cuts (even d < Q(n)) for n <= 10^6 as a built-in Lemma 1 sanity test
 *   - Different block width (1.5M), different window (2^16), different slab width (512 KiB)
 *   - Fixed-RAM flat staging + O(M) slab counting sort (~3.2 GiB peak RSS for N = 4e9)
 *
 * Compile: gcc -O3 -march=native -fopenmp census_468_b.c -o census_468_b -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>

typedef struct {
    uint32_t h[8];
    uint64_t len_bits;
    uint8_t buf[64];
    size_t idx;
} Sha256;

static const uint32_t K256[64] = {
    0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
    0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
    0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
    0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
    0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
    0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
    0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
    0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2
};

static inline uint32_t rotr32(uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }

static void sha256_init(Sha256 *s) {
    s->h[0]=0x6a09e667; s->h[1]=0xbb67ae85; s->h[2]=0x3c6ef372; s->h[3]=0xa54ff53a;
    s->h[4]=0x510e527f; s->h[5]=0x9b05688c; s->h[6]=0x1f83d9ab; s->h[7]=0x5be0cd19;
    s->len_bits = 0; s->idx = 0;
}

static void sha256_compress(Sha256 *s, const uint8_t blk[64]) {
    uint32_t w[64];
    for (int i = 0; i < 16; i++)
        w[i] = ((uint32_t)blk[4*i]<<24)|((uint32_t)blk[4*i+1]<<16)|((uint32_t)blk[4*i+2]<<8)|blk[4*i+3];
    for (int i = 16; i < 64; i++) {
        uint32_t s0 = rotr32(w[i-15],7)^rotr32(w[i-15],18)^(w[i-15]>>3);
        uint32_t s1 = rotr32(w[i-2],17)^rotr32(w[i-2],19)^(w[i-2]>>10);
        w[i] = w[i-16] + s0 + w[i-7] + s1;
    }
    uint32_t a=s->h[0],b=s->h[1],c=s->h[2],d=s->h[3],e=s->h[4],f=s->h[5],g=s->h[6],h=s->h[7];
    for (int i = 0; i < 64; i++) {
        uint32_t S1 = rotr32(e,6)^rotr32(e,11)^rotr32(e,25);
        uint32_t ch = (e&f)^((~e)&g);
        uint32_t t1 = h + S1 + ch + K256[i] + w[i];
        uint32_t S0 = rotr32(a,2)^rotr32(a,13)^rotr32(a,22);
        uint32_t maj = (a&b)^(a&c)^(b&c);
        uint32_t t2 = S0 + maj;
        h=g; g=f; f=e; e=d+t1; d=c; c=b; b=a; a=t1+t2;
    }
    s->h[0]+=a; s->h[1]+=b; s->h[2]+=c; s->h[3]+=d;
    s->h[4]+=e; s->h[5]+=f; s->h[6]+=g; s->h[7]+=h;
}

static void sha256_update(Sha256 *s, const uint8_t *data, size_t n) {
    s->len_bits += (uint64_t)n * 8;
    while (n > 0) {
        size_t take = 64 - s->idx;
        if (take > n) take = n;
        memcpy(s->buf + s->idx, data, take);
        s->idx += take; data += take; n -= take;
        if (s->idx == 64) { sha256_compress(s, s->buf); s->idx = 0; }
    }
}

static void sha256_peek_hex(const Sha256 *orig, char out_hex[65]) {
    Sha256 s = *orig;
    uint64_t bits = s.len_bits;
    uint8_t pad = 0x80;
    sha256_update(&s, &pad, 1);
    uint8_t zero = 0;
    while (s.idx != 56) sha256_update(&s, &zero, 1);
    uint8_t len_be[8];
    for (int i = 0; i < 8; i++) len_be[7-i] = (uint8_t)(bits >> (8*i));
    sha256_update(&s, len_be, 8);
    for (int i = 0; i < 8; i++) sprintf(out_hex + 8*i, "%08x", s.h[i]);
    out_hex[64] = '\0';
}

static uint32_t *sieve_primes(uint32_t lim, size_t *out_n) {
    uint8_t *c = (uint8_t *)calloc(lim + 1, 1);
    for (uint32_t p = 2; (uint64_t)p * p <= lim; p++)
        if (!c[p]) for (uint32_t j = p * p; j <= lim; j += p) c[j] = 1;
    size_t cnt = 0;
    for (uint32_t p = 2; p <= lim; p++) if (!c[p]) cnt++;
    uint32_t *a = (uint32_t *)malloc(cnt * sizeof(uint32_t));
    size_t k = 0;
    for (uint32_t p = 2; p <= lim; p++) if (!c[p]) a[k++] = p;
    free(c);
    *out_n = cnt;
    return a;
}

typedef struct { uint64_t s; uint32_t off; } Cand;

static const uint64_t SLAB_SHIFT = 22; /* 512 KiB slabs */
static const uint32_t WIN_SIZE = 65536;

typedef struct {
    size_t n_slabs;
    uint32_t *slab_cnt;
    uint32_t *slab_pos;
    Cand *raw;
    size_t raw_len, raw_cap;
    Cand *grouped;
    size_t grp_cap;
    Cand *survivors;
    size_t surv_len, surv_cap;
    uint64_t max_sum;
    uint8_t *is_prime;
} WorkerB;

static void wb_init(WorkerB *ws, size_t n_slabs, uint32_t blk_len) {
    ws->n_slabs = n_slabs;
    ws->slab_cnt = (uint32_t *)malloc(n_slabs * sizeof(uint32_t));
    ws->slab_pos = (uint32_t *)malloc(n_slabs * sizeof(uint32_t));
    ws->raw_cap = 9000000;
    ws->raw = (Cand *)malloc(ws->raw_cap * sizeof(Cand));
    ws->grp_cap = ws->raw_cap;
    ws->grouped = (Cand *)malloc(ws->grp_cap * sizeof(Cand));
    ws->surv_cap = 3500000;
    ws->survivors = (Cand *)malloc(ws->surv_cap * sizeof(Cand));
    ws->raw_len = ws->surv_len = 0;
    ws->max_sum = 0;
    ws->is_prime = (uint8_t *)malloc(blk_len);
    if (!ws->raw || !ws->grouped || !ws->survivors) { fprintf(stderr, "OOM wb\n"); exit(1); }
}

static void wb_free(WorkerB *ws) {
    free(ws->slab_cnt); free(ws->slab_pos);
    free(ws->raw); free(ws->grouped); free(ws->survivors); free(ws->is_prime);
}

static inline void wb_raw_push(WorkerB *ws, uint64_t s, uint32_t off) {
    if (ws->raw_len == ws->raw_cap) {
        ws->raw_cap = ws->raw_cap * 3 / 2;
        ws->raw = (Cand *)realloc(ws->raw, ws->raw_cap * sizeof(Cand));
        if (!ws->raw) { fprintf(stderr, "OOM raw\n"); exit(1); }
    }
    ws->raw[ws->raw_len].s = s;
    ws->raw[ws->raw_len].off = off;
    ws->raw_len++;
}

static inline void wb_surv_push(WorkerB *ws, uint64_t s, uint32_t off) {
    if (ws->surv_len == ws->surv_cap) {
        ws->surv_cap = ws->surv_cap * 3 / 2;
        ws->survivors = (Cand *)realloc(ws->survivors, ws->surv_cap * sizeof(Cand));
        if (!ws->survivors) { fprintf(stderr, "OOM surv\n"); exit(1); }
    }
    ws->survivors[ws->surv_len].s = s;
    ws->survivors[ws->surv_len].off = off;
    ws->surv_len++;
}

static inline void sort_u64(uint64_t *a, int n) {
    if (n <= 1) return;
    if (n > 32) {
        static const int gaps[] = {701, 301, 132, 57, 23, 10, 4, 1};
        for (int g = 0; g < 8; g++) {
            int gap = gaps[g];
            if (gap >= n) continue;
            for (int i = gap; i < n; i++) {
                uint64_t v = a[i]; int j = i;
                while (j >= gap && a[j - gap] > v) { a[j] = a[j - gap]; j -= gap; }
                a[j] = v;
            }
        }
        return;
    }
    for (int i = 1; i < n; i++) {
        uint64_t v = a[i]; int j = i - 1;
        while (j >= 0 && a[j] > v) { a[j + 1] = a[j]; j--; }
        a[j + 1] = v;
    }
}

typedef struct { uint32_t p[12]; uint8_t e[12]; uint8_t nf; } FacRec;

static void process_block_b(
    uint64_t blk_lo, uint64_t blk_hi,
    const uint32_t *primes, size_t n_primes,
    const uint64_t *bitmap, uint64_t bitmap_bits,
    WorkerB *ws
) {
    ws->raw_len = 0;
    ws->surv_len = 0;
    uint32_t blk_len = (uint32_t)(blk_hi - blk_lo + 1);
    memset(ws->is_prime, 0, blk_len);

    uint64_t *rem = (uint64_t *)malloc(WIN_SIZE * sizeof(uint64_t));
    FacRec *facs = (FacRec *)malloc(WIN_SIZE * sizeof(FacRec));
    uint64_t divs[4096];

    for (uint64_t u = blk_lo; u <= blk_hi; u += WIN_SIZE) {
        uint64_t v = u + WIN_SIZE - 1;
        if (v > blk_hi) v = blk_hi;
        uint32_t wlen = (uint32_t)(v - u + 1);
        uint64_t sqv = (uint64_t)sqrt((double)v);
        while ((sqv + 1) * (sqv + 1) <= v) sqv++;
        while (sqv * sqv > v) sqv--;

        for (uint32_t i = 0; i < wlen; i++) { rem[i] = u + i; facs[i].nf = 0; }
        for (size_t pi = 0; pi < n_primes; pi++) {
            uint32_t p = primes[pi];
            if (p > sqv) break;
            uint64_t st = ((u + p - 1) / p) * p;
            for (uint64_t n = st; n <= v; n += p) {
                uint32_t i = (uint32_t)(n - u);
                uint64_t x = rem[i]; uint8_t e = 0;
                while (x % p == 0) { x /= p; e++; }
                rem[i] = x;
                uint8_t k = facs[i].nf++;
                facs[i].p[k] = p; facs[i].e[k] = e;
            }
        }

        for (uint32_t i = 0; i < wlen; i++) {
            uint64_t n = u + i;
            uint32_t off = (uint32_t)(n - blk_lo);
            uint64_t bigp = rem[i];
            uint8_t nf = facs[i].nf;

            if (nf == 0 || (nf == 1 && bigp == 1 && facs[i].e[0] == 1)) {
                ws->is_prime[off] = 1;
                uint64_t s = n;
                if (s > ws->max_sum) ws->max_sum = s;
                wb_raw_push(ws, s, off);
                continue;
            }
            if (nf == 1 && bigp == 1 && n > 1000000ULL) {
                uint64_t p = facs[i].p[0]; uint8_t e = facs[i].e[0];
                uint64_t s = 0, pw = 1;
                for (uint8_t t = 0; t < e; t++) { pw *= p; s += pw; }
                if (s >= bitmap_bits) { fprintf(stderr, "FATAL overflow\n"); exit(2); }
                if (s > ws->max_sum) ws->max_sum = s;
                wb_raw_push(ws, s, off);
                continue;
            }

            uint64_t Q = (bigp > 1) ? bigp : 1;
            int nd = 1; divs[0] = 1;
            for (uint8_t k = 0; k < nf; k++) {
                uint64_t p = facs[i].p[k]; uint8_t e = facs[i].e[k];
                uint64_t pe = 1; int prev_nd = nd;
                for (uint8_t t = 1; t <= e; t++) {
                    pe *= p;
                    for (int j = 0; j < prev_nd; j++) divs[nd++] = divs[j] * pe;
                }
                if (pe > Q) Q = pe;
            }
            if (bigp > 1) {
                int prev_nd = nd;
                for (int j = 0; j < prev_nd; j++) divs[nd++] = divs[j] * bigp;
            }
            sort_u64(divs, nd);

            uint64_t acc = 0;
            uint64_t cutoff = (n <= 1000000ULL) ? 2 : Q;
            for (int j = 1; j < nd; j++) {
                acc += divs[j];
                if (divs[j] >= cutoff) {
                    if (acc >= bitmap_bits) {
                        fprintf(stderr, "FATAL: s=%llu >= bitmap_bits=%llu at n=%llu\n",
                                (unsigned long long)acc, (unsigned long long)bitmap_bits, (unsigned long long)n);
                        exit(2);
                    }
                    if (acc > ws->max_sum) ws->max_sum = acc;
                    wb_raw_push(ws, acc, off);
                }
            }
        }
    }
    free(rem); free(facs);

    size_t rlen = ws->raw_len;
    if (rlen > ws->grp_cap) {
        ws->grp_cap = ws->raw_cap;
        ws->grouped = (Cand *)realloc(ws->grouped, ws->grp_cap * sizeof(Cand));
        if (!ws->grouped) { fprintf(stderr, "OOM grouped\n"); exit(1); }
    }
    memset(ws->slab_cnt, 0, ws->n_slabs * sizeof(uint32_t));
    for (size_t i = 0; i < rlen; i++) ws->slab_cnt[ws->raw[i].s >> SLAB_SHIFT]++;
    uint32_t acc = 0;
    for (size_t sl = 0; sl < ws->n_slabs; sl++) { ws->slab_pos[sl] = acc; acc += ws->slab_cnt[sl]; }
    for (size_t i = 0; i < rlen; i++) {
        size_t sl = ws->raw[i].s >> SLAB_SHIFT;
        ws->grouped[ws->slab_pos[sl]++] = ws->raw[i];
    }
    for (size_t i = 0; i < rlen; i++) {
        uint64_t s = ws->grouped[i].s;
        if (!((bitmap[s >> 6] >> (s & 63)) & 1ULL)) {
            wb_surv_push(ws, s, ws->grouped[i].off);
        }
    }
}

static void commit_block_b(
    uint64_t blk_lo, uint64_t blk_hi,
    WorkerB *ws, uint64_t *bitmap,
    uint8_t *a_buf, uint32_t *counts, uint32_t *pos, Cand *sorted_buf
) {
    uint32_t blk_len = (uint32_t)(blk_hi - blk_lo + 1);
    memset(a_buf, 0, blk_len);
    memset(counts, 0, blk_len * sizeof(uint32_t));
    size_t slen = ws->surv_len;
    for (size_t i = 0; i < slen; i++) counts[ws->survivors[i].off]++;
    uint32_t acc = 0;
    for (uint32_t i = 0; i < blk_len; i++) { pos[i] = acc; acc += counts[i]; }
    for (size_t i = 0; i < slen; i++) {
        uint32_t off = ws->survivors[i].off;
        sorted_buf[pos[off]++] = ws->survivors[i];
    }
    for (size_t i = 0; i < slen; i++) {
        uint64_t s = sorted_buf[i].s;
        uint64_t word = s >> 6;
        uint64_t mask = 1ULL << (s & 63);
        if (!(bitmap[word] & mask)) {
            bitmap[word] |= mask;
            uint32_t off = sorted_buf[i].off;
            if (a_buf[off] == 255) { fprintf(stderr, "FATAL a(n)>=255\n"); exit(3); }
            a_buf[off]++;
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "Usage: %s <N> [out_prefix]\n", argv[0]); return 1; }
    uint64_t N = strtoull(argv[1], NULL, 10);
    const char *out_prefix = (argc >= 3) ? argv[2] : "out_468_b";

    uint64_t bitmap_bits = (uint64_t)(5.7 * (double)N) + (1ULL << SLAB_SHIFT);
    if (bitmap_bits < (1ULL << 24)) bitmap_bits = (1ULL << 24);
    size_t n_slabs = (size_t)((bitmap_bits + (1ULL << SLAB_SHIFT) - 1) >> SLAB_SHIFT);
    bitmap_bits = (uint64_t)n_slabs << SLAB_SHIFT;

    double t0 = omp_get_wtime();
    uint64_t *bitmap = (uint64_t *)calloc(bitmap_bits >> 6, sizeof(uint64_t));
    if (!bitmap) { fprintf(stderr, "OOM bitmap\n"); return 1; }

    uint32_t sqN = (uint32_t)sqrt((double)N) + 10;
    size_t n_primes = 0;
    uint32_t *primes = sieve_primes(sqN, &n_primes);

    const uint32_t BLK = 1500000;
    WorkerB ws[2];
    for (int t = 0; t < 2; t++) wb_init(&ws[t], n_slabs, BLK);

    uint8_t *a_buf = (uint8_t *)malloc(BLK);
    uint32_t *counts = (uint32_t *)malloc(BLK * sizeof(uint32_t));
    uint32_t *pos = (uint32_t *)malloc(BLK * sizeof(uint32_t));
    size_t sorted_cap = (1ULL << 22);
    Cand *sorted_buf = (Cand *)malloc(sorted_cap * sizeof(Cand));

    Sha256 sha; sha256_init(&sha);
    uint64_t U = 0, Z = 0, Zp = 0, pi_cnt = 0;
    uint32_t max_a = 0; uint64_t max_a_n = 0;
    uint64_t hist[256] = {0}; uint64_t max_sum_seen = 0;
    uint64_t rec_n[256]; uint32_t rec_a[256]; int n_rec = 0;

    uint64_t ckpts[] = {10000, 100000, 1000000, 10000000, 100000000, 1000000000ULL,
                        2000000000ULL, 3000000000ULL, 4000000000ULL, 5000000000ULL};
    int n_ck = 10, ck_idx = 0;
    while (ck_idx < n_ck && ckpts[ck_idx] > N) ck_idx++;

    char sum_path[256];
    snprintf(sum_path, sizeof(sum_path), "%s_summary.txt", out_prefix);
    FILE *fsum = fopen(sum_path, "w");

    fprintf(stderr, "[468-B] N=%llu bitmap=%llu MiB slabs=%zu primes=%zu\n",
            (unsigned long long)N, (unsigned long long)(bitmap_bits >> 23), n_slabs, n_primes);

    { uint8_t zero = 0; sha256_update(&sha, &zero, 1); Z++; hist[0]++; }

    for (uint64_t round_lo = 2; round_lo <= N; round_lo += (uint64_t)2 * BLK) {
        uint64_t blo[2], bhi[2]; int active = 0;
        for (int t = 0; t < 2; t++) {
            blo[t] = round_lo + (uint64_t)t * BLK;
            if (blo[t] > N) break;
            bhi[t] = blo[t] + BLK - 1;
            if (bhi[t] > N) bhi[t] = N;
            active++;
        }
        #pragma omp parallel for num_threads(2) schedule(static, 1)
        for (int t = 0; t < active; t++) {
            process_block_b(blo[t], bhi[t], primes, n_primes, bitmap, bitmap_bits, &ws[t]);
        }
        for (int t = 0; t < active; t++) {
            if (ws[t].max_sum > max_sum_seen) max_sum_seen = ws[t].max_sum;
            if (ws[t].surv_len > sorted_cap) {
                sorted_cap = ws[t].surv_len * 2;
                sorted_buf = (Cand *)realloc(sorted_buf, sorted_cap * sizeof(Cand));
            }
            commit_block_b(blo[t], bhi[t], &ws[t], bitmap, a_buf, counts, pos, sorted_buf);
            uint32_t blen = (uint32_t)(bhi[t] - blo[t] + 1);
            uint32_t i = 0;
            while (i < blen) {
                uint64_t next_ck = (ck_idx < n_ck && ckpts[ck_idx] <= bhi[t]) ? ckpts[ck_idx] : bhi[t];
                uint32_t end_i = (uint32_t)(next_ck - blo[t] + 1);
                sha256_update(&sha, a_buf + i, end_i - i);
                for (uint32_t j = i; j < end_i; j++) {
                    uint64_t n = blo[t] + j;
                    uint8_t av = a_buf[j];
                    U += av; hist[av]++;
                    if (av == 0) Z++;
                    if (ws[t].is_prime[j]) { pi_cnt++; if (av == 0) Zp++; }
                    if (av > max_a) {
                        max_a = av; max_a_n = n;
                        if (n_rec < 256) { rec_n[n_rec] = n; rec_a[n_rec] = av; n_rec++; }
                    }
                }
                if (ck_idx < n_ck && next_ck == ckpts[ck_idx]) {
                    char hex[65]; sha256_peek_hex(&sha, hex);
                    fprintf(fsum, "ckpt\tN=%llu\tU=%llu\tZ=%llu\tZp=%llu\tpi=%llu\tmax_a=%u\tmax_n=%llu\tmax_sum=%llu\tsha256=%s\n",
                            (unsigned long long)next_ck, (unsigned long long)U,
                            (unsigned long long)Z, (unsigned long long)Zp, (unsigned long long)pi_cnt,
                            (unsigned)max_a, (unsigned long long)max_a_n, (unsigned long long)max_sum_seen, hex);
                    fflush(fsum);
                    fprintf(stderr, "[468-B] ckpt N=%llu (%.1fs) U=%llu Z=%llu pi=%llu max=%u@%llu sha=%s\n",
                            (unsigned long long)next_ck, omp_get_wtime() - t0,
                            (unsigned long long)U, (unsigned long long)Z, (unsigned long long)pi_cnt,
                            (unsigned)max_a, (unsigned long long)max_a_n, hex);
                    ck_idx++;
                }
                i = end_i;
            }
        }
        if (((round_lo - 2) / ((uint64_t)2 * BLK)) % 65 == 0) {
            fprintf(stderr, "[468-B] progress n=%llu/%llu (%.1fs) U=%llu Z=%llu max=%u@%llu\n",
                    (unsigned long long)bhi[active - 1], (unsigned long long)N, omp_get_wtime() - t0,
                    (unsigned long long)U, (unsigned long long)Z, (unsigned)max_a, (unsigned long long)max_a_n);
        }
    }

    char final_hex[65]; sha256_peek_hex(&sha, final_hex);
    fprintf(fsum, "FINAL\tN=%llu\tU=%llu\tZ=%llu\tZp=%llu\tpi=%llu\tmax_a=%u\tmax_n=%llu\tmax_sum=%llu\tsha256=%s\n",
            (unsigned long long)N, (unsigned long long)U, (unsigned long long)Z,
            (unsigned long long)Zp, (unsigned long long)pi_cnt,
            (unsigned)max_a, (unsigned long long)max_a_n, (unsigned long long)max_sum_seen, final_hex);
    fprintf(fsum, "RECORDS\t");
    for (int i = 0; i < n_rec; i++)
        fprintf(fsum, "%s%llu:%u", i ? "," : "", (unsigned long long)rec_n[i], (unsigned)rec_a[i]);
    fprintf(fsum, "\nHIST\t");
    for (int v = 0; v <= (int)max_a; v++)
        fprintf(fsum, "%s%d:%llu", v ? "," : "", v, (unsigned long long)hist[v]);
    fprintf(fsum, "\n");
    fclose(fsum);
    fprintf(stderr, "[468-B] DONE in %.2fs. sha256=%s\n", omp_get_wtime() - t0, final_hex);
    free(sorted_buf); free(counts); free(pos); free(a_buf);
    for (int t = 0; t < 2; t++) wb_free(&ws[t]);
    free(primes); free(bitmap);
    return 0;
}
