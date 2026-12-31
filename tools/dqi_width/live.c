// Bit-packed value simulator for dqi KMB files with liveness tracking.
// usage: live circuit.kmb qinit.bin binit.bin W bucket out_prefix [snap_list_file]
// Writes <out>.timeline (per bucket: op_start, max_live, min_live, toffolis_per_shot, hmr_per_shot)
// and <out>.qlife (per qubit: number of nonzero intervals, total live ops), and checks the end state.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
typedef uint64_t u64;
static int W;
static u64 rs = 0x9E3779B97F4A7C15ULL;
static inline u64 rnd(void){ rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
int main(int argc, char **argv){
  if (argc < 7) { fprintf(stderr, "usage\n"); return 1; }
  int fd = open(argv[1], O_RDONLY); struct stat st; fstat(fd, &st);
  uint8_t *M = mmap(0, st.st_size, PROT_READ, MAP_PRIVATE, fd, 0);
  uint32_t nq = *(uint32_t*)(M + 20), nb = *(uint32_t*)(M + 24), nreg = *(uint32_t*)(M + 28);
  size_t p = 104;
  for (uint32_t i = 0; i < nreg; i++) { u64 n = *(u64*)(M + p + 8); p += 16 + n; }
  uint8_t *col[12]; u64 clen[12];
  for (int j = 1; j <= 11; j++) { u64 t = *(u64*)(M + p), n = *(u64*)(M + p + 8); if ((int)t != j) { fprintf(stderr, "bad col %d\n", j); return 1; } col[j] = M + p + 16; clen[j] = n; p += 16 + n; }
  uint8_t *ops = col[1]; u64 nops = clen[1];
  uint32_t *c2 = (uint32_t*)col[2], *c3 = (uint32_t*)col[3], *c4 = (uint32_t*)col[4], *c5 = (uint32_t*)col[5], *c6 = (uint32_t*)col[6], *c7 = (uint32_t*)col[7], *c8 = (uint32_t*)col[8], *c9 = (uint32_t*)col[9];
  W = atoi(argv[4]); long bucket = atol(argv[5]);
  u64 *Q = calloc((size_t)nq * W, 8), *B = calloc((size_t)nb * W, 8);
  FILE *f = fopen(argv[2], "rb"); fread(Q, 8, (size_t)nq * W, f); fclose(f);
  f = fopen(argv[3], "rb"); fread(B, 8, (size_t)nb * W, f); fclose(f);
  u64 *stk = calloc((size_t)4096 * W, 8); int depth = 0; u64 *cond = stk; for (int w = 0; w < W; w++) cond[w] = ~0ULL;
  u64 *m = calloc(W, 8);
  int *nz = calloc(nq, sizeof(int)); long live = 0;
  long *nint = calloc(nq, sizeof(long)), *since = calloc(nq, sizeof(long)), *tot = calloc(nq, sizeof(long));
  for (uint32_t q = 0; q < nq; q++) { for (int w = 0; w < W; w++) if (Q[(size_t)q*W+w]) { nz[q] = 1; break; } if (nz[q]) { live++; nint[q]++; since[q] = 0; } }
  char fn[512]; snprintf(fn, sizeof fn, "%s.timeline", argv[6]); FILE *tl = fopen(fn, "w");
  // snapshots: list of op indices at which to dump the live qubit set
  long *snaps = 0; int nsn = 0, isn = 0; FILE *sf = 0;
  if (argc > 7) { FILE *g = fopen(argv[7], "r"); snaps = malloc(8 * 100000); while (fscanf(g, "%ld", &snaps[nsn]) == 1) nsn++; fclose(g); snprintf(fn, sizeof fn, "%s.snaps", argv[6]); sf = fopen(fn, "w"); }
  int L = getenv("THRESH") ? atoi(getenv("THRESH")) : 0; FILE *wf = 0; long wstart = -1, wpeak = 0; double wtof = 0; long hist[1024] = {0};
  if (L) { snprintf(fn, sizeof fn, "%s.win%d", argv[6], L); wf = fopen(fn, "w"); }
  FILE *ivf = getenv("INTERVALS") ? fopen(getenv("INTERVALS"), "wb") : 0;
  FILE *ff = getenv("FRESH") ? fopen(getenv("FRESH"), "wb") : 0;
  long bmax = live, bmin = live; double btof = 0, bhmr = 0; double shots = 64.0 * W; double ttof = 0;
  u64 i2 = 0, i5 = 0, i7 = 0, i8 = 0, i9 = 0;
#define QW(q) (Q + (size_t)(q) * W)
#define BW(b) (B + (size_t)(b) * W)
#define UPD(q) do { int z_ = 0; u64 *a_ = QW(q); for (int w = 0; w < W; w++) if (a_[w]) { z_ = 1; break; } \
    if (z_ != nz[q]) { if (z_) { live++; nint[q]++; since[q] = k; } else { live--; tot[q] += k - since[q]; if (ivf) { int64_t r_[3] = {q, since[q], (int64_t)k}; fwrite(r_, 8, 3, ivf); } } nz[q] = z_; \
      if (live > bmax) bmax = live; if (live < bmin) bmin = live; } } while (0)
  for (u64 k = 0; k < nops; k++) {
    if (bucket && k % bucket == 0 && k) { fprintf(tl, "%llu %ld %ld %.4f %.4f\n", (unsigned long long)(k - bucket), bmax, bmin, btof / shots, bhmr / shots); bmax = bmin = live; btof = bhmr = 0; }
    while (sf && isn < nsn && snaps[isn] == (long)k) { fwrite(&k, 8, 1, sf); fwrite(Q, 8, (size_t)nq * W, sf); isn++; }
    uint8_t o = ops[k]; int a = (o >> 4) & 3;
    uint32_t q0 = 0, q1 = 0, q2 = 0, bb = 0, cb = 0;
    if (a == 3) { q0 = c2[i2]; q1 = c3[i2]; q2 = c4[i2]; i2++; }
    else if (a == 2) { q0 = c5[i5]; q1 = c6[i5]; i5++; }
    else if (a == 1) { q0 = c7[i7]; i7++; }
    if (o & 64) bb = c8[i8++];
    if (o & 128) { cb = c9[i9++]; for (int w = 0; w < W; w++) m[w] = cond[w] & BW(cb)[w]; }
    else for (int w = 0; w < W; w++) m[w] = cond[w];
    switch (o & 0x7f) {
      case 0: break;                                   // NEG
      case 1:                                          // PUSH_CONDITION (if b) / POP_CONDITION
        if (o & 128) { depth++; cond = stk + (size_t)depth * W; for (int w = 0; w < W; w++) cond[w] = m[w]; }
        else { depth--; cond = stk + (size_t)depth * W; }
        break;
      case 16: break;                                  // Z
      case 17: for (int w = 0; w < W; w++) QW(q0)[w] ^= m[w]; UPD(q0); break;
      case 18: for (int w = 0; w < W; w++) QW(q0)[w] &= ~m[w]; UPD(q0); break;
      case 32: break;                                  // CZ
      case 33: for (int w = 0; w < W; w++) QW(q1)[w] ^= QW(q0)[w] & m[w]; UPD(q1); break;
      case 34: for (int w = 0; w < W; w++) { u64 d = (QW(q0)[w] ^ QW(q1)[w]) & m[w]; QW(q0)[w] ^= d; QW(q1)[w] ^= d; } UPD(q0); UPD(q1); break;
      case 48: { double c = 0; for (int w = 0; w < W; w++) c += __builtin_popcountll(m[w]); btof += c; ttof += c; } break;
      case 49: if (ff) { uint8_t z = 1; for (int w = 0; w < W; w++) if (QW(q2)[w]) { z = 0; break; } fwrite(&z, 1, 1, ff); } { double c = 0; for (int w = 0; w < W; w++) { QW(q2)[w] ^= QW(q0)[w] & QW(q1)[w] & m[w]; c += __builtin_popcountll(m[w]); } btof += c; ttof += c; UPD(q2); } break;
      case 50: { double c = 0; for (int w = 0; w < W; w++) { u64 d = (QW(q1)[w] ^ QW(q2)[w]) & m[w] & QW(q0)[w]; QW(q1)[w] ^= d; QW(q2)[w] ^= d; c += __builtin_popcountll(m[w]); } btof += c; ttof += c; UPD(q1); UPD(q2); } break;
      case 64: for (int w = 0; w < W; w++) BW(bb)[w] &= ~m[w]; break;
      case 65: for (int w = 0; w < W; w++) BW(bb)[w] |= m[w]; break;
      case 66: for (int w = 0; w < W; w++) BW(bb)[w] ^= m[w]; break;
      case 80: { double c = 0; for (int w = 0; w < W; w++) { QW(q0)[w] &= ~m[w]; BW(bb)[w] = (BW(bb)[w] & ~m[w]) | (rnd() & m[w]); c += __builtin_popcountll(m[w]); } bhmr += c; UPD(q0); } break;
      default: fprintf(stderr, "unknown op %d at %llu\n", o, (unsigned long long)k); return 1;
    }
    hist[live]++;
    if (wf) { if (live > L) { if (wstart < 0) { wstart = k; wpeak = live; wtof = 0; } if (live > wpeak) wpeak = live; if ((o & 0x7f) >= 48 && (o & 0x7f) <= 50) { double c = 0; for (int w = 0; w < W; w++) c += __builtin_popcountll(m[w]); wtof += c / shots; } }
              else if (wstart >= 0) { fprintf(wf, "%ld %llu %ld %.3f\n", wstart, (unsigned long long)k, wpeak, wtof); wstart = -1; } }
  }
  fprintf(tl, "%llu %ld %ld %.4f %.4f\n", (unsigned long long)(nops - nops % (bucket ? bucket : 1)), bmax, bmin, btof / shots, bhmr / shots); fclose(tl);
  if (ff) fclose(ff); if (ivf) fclose(ivf);
  snprintf(fn, sizeof fn, "%s.hist", argv[6]); FILE *hf = fopen(fn, "w"); for (int i = 0; i < 1024; i++) if (hist[i]) fprintf(hf, "%d %ld\n", i, hist[i]); fclose(hf); if (wf) fclose(wf);
  long dirty = 0; for (uint32_t q = 840; q < nq; q++) if (nz[q]) dirty++;
  u64 *Q0 = calloc((size_t)nq * W, 8); f = fopen(argv[2], "rb"); fread(Q0, 8, (size_t)nq * W, f); fclose(f);
  long bad = 0; for (size_t i = 0; i < (size_t)840 * W; i++) if (Q[i] != Q0[i]) bad++;
  snprintf(fn, sizeof fn, "%s.qlife", argv[6]); FILE *ql = fopen(fn, "w");
  for (uint32_t q = 0; q < nq; q++) { if (nz[q]) tot[q] += nops - since[q]; fprintf(ql, "%u %ld %ld\n", q, nint[q], tot[q]); } fclose(ql);
  printf("ops %llu nq %u toffolis/shot %.4f  dirty ancillas %ld  syndrome words changed %ld  depth %d\n", (unsigned long long)nops, nq, ttof / shots, dirty, bad, depth);
  return 0;
}
