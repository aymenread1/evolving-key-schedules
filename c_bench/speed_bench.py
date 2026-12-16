"""speed_bench.py -- end-to-end speed: key set-up plus encryption of n blocks under one key, for GIFT-64 and
PRESENT-80 with their original and GAKS key schedules. The encryption code is identical for both schedules of a
cipher (table-based SubCells/sBoxLayer and bit permutation), so differences come from the key schedule only.
Generates speed_bench.c from the Python parameters, checks the published test vectors and the round keys against
Python, and times n = 1, 8, 64, 512, 4096 blocks per key (interleaved, minimum of 15 repetitions, median over 5 runs).
Writes speed.json."""
import json, os, re, subprocess, sys, statistics as st
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT); os.chdir(ROOT)
from gift_core import *
from gaks_core import ks_present, ks_gaks_present, GAKSPresentParams

ev = json.load(open("results/gift/eval.json")); g = json.load(open("results/gift/ga_gift_nb2_s7.json"))
P = GAKSGiftParams.from_bits(g["chromosome"], g["nblocks"]); P.w = ev["final_w"]
nibH = [j for j in range(16) if (P.smask >> (16 + j)) & 1]; nibL = [j for j in range(16) if (P.smask >> j) & 1]
bench = open("c_bench/bench.c").read()
present_ks = bench[bench.index("#define M40"):bench.index("static double now")]
src = f"""#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <x86intrin.h>
#include "params.h"
/* ---------------- GIFT-64: key schedules (as gift_bench.c) ---------------- */
static const uint8_t GSB[16] = {{{', '.join(str(int(x)) for x in GS)}}};
static const uint8_t GP64[64] = {{{', '.join(map(str, P64))}}};
static const uint8_t GRC[28] = {{{', '.join(map(str, RCON))}}};
static const uint64_t GMASK[2] = {{0x{P.masks[0]:016x}ull, 0x{P.masks[1]:016x}ull}};
static const int GAL[2] = {{{P.alpha[0]}, {P.alpha[1]}}}, GBE[2] = {{{P.beta[0]}, {P.beta[1]}}};
static const int NIBH[{len(nibH)}] = {{{', '.join(map(str, nibH))}}}, NIBL[{len(nibL)}] = {{{', '.join(map(str, nibL))}}};
#define GW {P.w}
static inline uint16_t r16(uint16_t x, int s) {{ return (uint16_t)((x >> s) | (x << (16 - s))); }}
static inline uint64_t rl64(uint64_t x, int s) {{ return (x << s) | (x >> (64 - s)); }}
static inline void gupd(uint64_t *H, uint64_t *L) {{
  uint16_t k0 = (uint16_t)(*L), k1 = (uint16_t)(*L >> 16);
  uint64_t nL = (*L >> 32) | (*H << 32);
  uint64_t nH = (*H >> 32) | ((uint64_t)r16(k0, 12) << 32) | ((uint64_t)r16(k1, 2) << 48);
  *H = nH; *L = nL;
}}
static void ks_gift(uint64_t H, uint64_t L, uint32_t rk[28]) {{ for (int r = 0; r < 28; r++) {{ rk[r] = (uint32_t)L; gupd(&H, &L); }} }}
static inline uint64_t gsbl(uint64_t x, const int *nib, int n) {{
  for (int i = 0; i < n; i++) {{ int s = 4 * nib[i]; x = (x & ~(0xFull << s)) | ((uint64_t)GSB[(x >> s) & 15] << s); }} return x; }}
static void ks_gaks_gift(uint64_t H, uint64_t L, uint32_t rk[28]) {{
  int k = 0, t = 0;
  while (k < 28) {{
    gupd(&H, &L); int g = t & 1;
    uint64_t d = (H ^ L) & GMASK[g]; H ^= d; L ^= d;
    L ^= rl64(H, GAL[g]); H ^= rl64(L, GBE[g]);
    H = gsbl(H, NIBH, {len(nibH)}); L = gsbl(L, NIBL, {len(nibL)});
    H ^= (uint64_t)(t + 1); L ^= (uint64_t)(t + 1); t++;
    if (t >= GW) rk[k++] = (uint32_t)L;
  }}
}}
/* ---------------- GIFT-64 encryption (tables shared by both schedules) ---------------- */
static uint8_t SB8[256]; static uint64_t GPT[8][256], SPU[2][256], SPV[2][256], GCONST[28];
static void gift_init(void) {{
  for (int x = 0; x < 256; x++) SB8[x] = (uint8_t)(GSB[x & 15] | (GSB[x >> 4] << 4));
  for (int b = 0; b < 8; b++) for (int x = 0; x < 256; x++) {{ uint64_t o = 0;
    for (int i = 0; i < 8; i++) if ((x >> i) & 1) o |= 1ull << GP64[8 * b + i]; GPT[b][x] = o; }}
  for (int b = 0; b < 2; b++) for (int x = 0; x < 256; x++) {{ uint64_t u = 0, v = 0;
    for (int i = 0; i < 8; i++) if ((x >> i) & 1) {{ u |= 1ull << (4 * (8 * b + i) + 1); v |= 1ull << (4 * (8 * b + i)); }} SPU[b][x] = u; SPV[b][x] = v; }}
  const int pos[6] = {{3, 7, 11, 15, 19, 23}};
  for (int r = 0; r < 28; r++) {{ uint64_t c = 1ull << 63; for (int b = 0; b < 6; b++) if ((GRC[r] >> b) & 1) c ^= 1ull << pos[b]; GCONST[r] = c; }}
}}
static inline uint64_t gift_enc(uint64_t s, const uint32_t rk[28]) {{
  for (int r = 0; r < 28; r++) {{
    uint64_t t = 0;
    for (int b = 0; b < 8; b++) t |= GPT[b][SB8[(s >> (8 * b)) & 255]];
    uint32_t u = rk[r] >> 16, v = rk[r] & 0xFFFF;
    s = t ^ SPU[0][u & 255] ^ SPU[1][u >> 8] ^ SPV[0][v & 255] ^ SPV[1][v >> 8] ^ GCONST[r];
  }}
  return s;
}}
/* ---------------- PRESENT-80: key schedules (from bench.c) and encryption ---------------- */
{present_ks}
static uint8_t PSB8[256]; static uint64_t PPT[8][256];
static void present_init(void) {{
  for (int x = 0; x < 256; x++) PSB8[x] = (uint8_t)(PSBOX[x & 15] | (PSBOX[x >> 4] << 4));
  for (int b = 0; b < 8; b++) for (int x = 0; x < 256; x++) {{ uint64_t o = 0;
    for (int i = 0; i < 8; i++) if ((x >> i) & 1) {{ int j = 8 * b + i; int p = (j == 63) ? 63 : (16 * j) % 63; o |= 1ull << p; }} PPT[b][x] = o; }}
}}
static inline uint64_t present_enc(uint64_t s, const uint64_t rk[32]) {{
  for (int r = 0; r < 31; r++) {{
    s ^= rk[r]; uint64_t t = 0;
    for (int b = 0; b < 8; b++) t |= PPT[b][PSB8[(s >> (8 * b)) & 255]];
    s = t;
  }}
  return s ^ rk[31];
}}
static double now(void) {{ struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }}
int main(int argc, char **argv) {{
  gift_init(); present_init();
  uint32_t rk[28]; uint64_t prk[32];
  if (argc > 1 && !strcmp(argv[1], "check")) {{
    ks_gift(0, 0, rk); printf("%016llx\\n", (unsigned long long)gift_enc(0, rk));
    ks_gift(0xfedcba9876543210ull, 0xfedcba9876543210ull, rk); printf("%016llx\\n", (unsigned long long)gift_enc(0xfedcba9876543210ull, rk));
    ks_present(0, 0, prk); printf("%016llx\\n", (unsigned long long)present_enc(0, prk));
    ks_present(0xFFFFFFFFFFull, 0xFFFFFFFFFFull, prk); printf("%016llx\\n", (unsigned long long)present_enc(0xFFFFFFFFFFFFFFFFull, prk));
    ks_gaks_gift(0x0123456789abcdefull, 0x0f1e2d3c4b5a6978ull, rk); printf("%08x %08x\\n", rk[0], rk[27]);
    ks_gpresent(0x0123456789ull, 0xabcdef0123ull, prk); printf("%016llx %016llx\\n", (unsigned long long)prk[0], (unsigned long long)prk[31]);
    return 0;
  }}
  const int NS[5] = {{1, 8, 64, 512, 4096}}; const long TOTAL = 1L << 19;  /* blocks per measurement */
  const char *nm[4] = {{"GIFT-64", "GAKS-GIFT", "PRESENT-80", "GAKS-PRESENT"}};
  double best[4][5]; for (int a = 0; a < 4; a++) for (int q = 0; q < 5; q++) best[a][q] = 1e30;
  uint64_t acc = 0;
  /* original and GAKS schedule of the same cipher are measured alternately, with alternating order, and the
     minimum over 15 repetitions is kept, so slow drifts of the virtual machine affect both equally */
  for (int rep = 0; rep < 15; rep++) for (int q = 0; q < 5; q++) for (int pr = 0; pr < 2; pr++) for (int o = 0; o < 2; o++) {{
    int a = 2 * pr + ((o + rep) & 1); int n = NS[q]; long keys = TOTAL / n;
    uint64_t x = 0x9E3779B97F4A7C15ull; uint64_t c0 = __rdtsc();
    for (long k = 0; k < keys; k++) {{
      x = x * 6364136223846793005ull + 1442695040888963407ull;
      if (a == 0) ks_gift(x, ~x, rk); else if (a == 1) ks_gaks_gift(x, ~x, rk);
      else if (a == 2) ks_present(x & 0xFFFFFFFFFFull, (~x) & 0xFFFFFFFFFFull, prk); else ks_gpresent(x & 0xFFFFFFFFFFull, (~x) & 0xFFFFFFFFFFull, prk);
      uint64_t s = x;
      for (int i = 0; i < n; i++) s = (a < 2) ? gift_enc(s ^ (uint64_t)i, rk) : present_enc(s ^ (uint64_t)i, prk);
      acc ^= s;
    }}
    double cyc = (double)(__rdtsc() - c0) / (keys * (double)n * 8.0);   /* cycles per byte */
    if (cyc < best[a][q]) best[a][q] = cyc;
  }}
  printf("{{");
  for (int a = 0; a < 4; a++) {{ printf("%s\\"%s\\":{{", a ? "," : "", nm[a]);
    for (int q = 0; q < 5; q++) printf("%s\\"%d\\":%.2f", q ? "," : "", NS[q], best[a][q]); printf("}}"); }}
  printf(",\\"acc\\":%llu}}\\n", (unsigned long long)acc);
  return 0;
}}
"""
open("c_bench/speed_bench.c", "w").write(src)
subprocess.run(["gcc", "-O2", "-w", "-I", "c_bench", "-o", "/tmp/speed_bench", "c_bench/speed_bench.c"], check=True)
out = subprocess.run(["/tmp/speed_bench", "check"], capture_output=True, text=True).stdout.split("\n")
grk = ks_gaks_gift(as_u64(0x0123456789abcdef), as_u64(0x0f1e2d3c4b5a6978), P)[0]
G = json.load(open("results/ga_present.json")); PP = GAKSPresentParams.from_bits(G["chromosome"])
prk = ks_gaks_present(np.array([0x0123456789], dtype=np.uint64), np.array([0xabcdef0123], dtype=np.uint64), PP)[0]
checks = {"gift_tv1": out[0] == "f62bc3ef34f775ac", "gift_tv2": out[1] == "c1b71f66160ff587",
          "present_tv1": out[2] == "5579c1387b228445", "present_tv4": out[3] == "3333dcd3213210d2",
          "gaks_gift_rk": out[4] == f"{int(grk[0]):08x} {int(grk[27]):08x}",
          "gaks_present_rk": out[5] == f"{int(prk[0]):016x} {int(prk[31]):016x}"}
print(checks)
assert all(checks.values()), out
runs = [json.loads(subprocess.run(["/tmp/speed_bench"], capture_output=True, text=True).stdout) for _ in range(5)]
res = {"unit": "TSC reference cycles per byte (key set-up + n blocks under one key)", "checks": checks}
for nm_ in ("GIFT-64", "GAKS-GIFT", "PRESENT-80", "GAKS-PRESENT"):
    res[nm_] = {n: st.median(r[nm_][n] for r in runs) for n in ("1", "8", "64", "512", "4096")}
for o, gk in (("GIFT-64", "GAKS-GIFT"), ("PRESENT-80", "GAKS-PRESENT")):
    res[f"overhead_{gk}"] = {n: round(100 * (res[gk][n] / res[o][n] - 1), 1) for n in res[o]}
json.dump(res, open("c_bench/speed.json", "w"), indent=1); print(json.dumps(res, indent=1))
