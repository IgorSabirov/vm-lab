// SUPERSEDED. This enumerator treats every vacuum pair (1,4) and (8,2) as a
// merge. The transition rule merges only (1,2) and (8,4). The node sums it
// printed (3156749730046 and 3284562877952) are not the window. The corrected
// count is minus_ring.cc.
//
// Minus second-step charge, summed from the transition rules.
// Seven sites. Six i.i.d. uniform nodes, 256 site preimages each.
// Result on the uniform node ensemble (2^48 sequences, 256 site preimages each):
//   S node-sum 3156749730046
//   G node-sum 3284562877952
// Mean per site = node-sum / 2^48. Gap of the G means against the plus sum
// 2194709357055 is 1089853520897 / 2^48. Not fitted to any quoted numerator.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>

static int INV_DR[16], INV_DL[16];
static int HAS_INV_DR[16], HAS_INV_DL[16];
static int COL[2][16];
static int D2[2][16][2];
static uint8_t IS_SPLIT[256], IS_ML[256], IS_MR[256];

static int mir(int x) { return ((x & 5) << 1) | ((x & 10) >> 1); }

static void build() {
  std::memset(HAS_INV_DR, 0, sizeof HAS_INV_DR);
  std::memset(HAS_INV_DL, 0, sizeof HAS_INV_DL);
  int DR[16], DL[16], HAS_DR[16], HAS_DL[16];
  std::memset(HAS_DR, 0, sizeof HAS_DR);
  std::memset(HAS_DL, 0, sizeof HAS_DL);
  for (int z = 0; z < 2; z++) {
    int c[4] = {2 + 8 * z, 1 + 4 * z, 9 + 4 * z, 6 + 8 * z};
    for (int j = 0; j < 4; j++) {
      int a = c[j], b = c[(j + 1) & 3];
      DR[a] = b;
      HAS_DR[a] = 1;
      DL[mir(a)] = mir(b);
      HAS_DL[mir(a)] = 1;
    }
  }
  for (int x = 0; x < 16; x++) {
    if (HAS_DR[x]) {
      INV_DR[DR[x]] = x;
      HAS_INV_DR[DR[x]] = 1;
    }
    if (HAS_DL[x]) {
      INV_DL[DL[x]] = x;
      HAS_INV_DL[DL[x]] = 1;
    }
  }
  for (int law = 0; law < 2; law++)
    for (int c = 0; c < 16; c++) {
      int s = ((c & 3) << 2) | (c >> 2);
      if (law && (c & 5) && (c & 10)) s ^= (c & 3);
      COL[law][c] = s;
    }
  for (int lg = 0; lg < 2; lg++)
    for (int w = 0; w < 16; w++)
      for (int rg = 0; rg < 2; rg++) {
        int right = rg ? 3 : 0, left = lg ? 3 : 0;
        int a = ((right & 3) == 3 && HAS_INV_DL[w]) ? INV_DL[w] : w;
        D2[lg][w][rg] = ((left & 3) == 3 && HAS_INV_DR[a]) ? INV_DR[a] : a;
      }
  for (int u = 0; u < 16; u++)
    for (int L = 0; L < 16; L++) {
      int n = (u << 4) | L;
      IS_SPLIT[n] = (L == 0 && (u == 3 || u == 12)) ? 1 : 0;
      IS_ML[n] = (L == 0 && (u == 1 || u == 8)) ? 1 : 0;
      IS_MR[n] = (L == 0 && (u == 2 || u == 4)) ? 1 : 0;
    }
}

static inline int br(int p, int nxt) {
  if (p == 3 || p == 12) return 1;
  if ((p == 1 && nxt == 2) || (p == 8 && nxt == 4)) return -1;
  return 0;
}

struct Sym {
  uint8_t anchor, u, L;
};
struct Hist {
  int64_t h[9]{};
  int64_t rare = 0, sim = 0, ml = 0, tight = 0;
};

static int charge_syms(const Sym* s, int m, int law) {
  int shifted[16], cup[16], ps[16];
  for (int i = 0; i < m; i++) {
    shifted[i] = (0 < i && i < m - 1) ? D2[(s[i - 1].L & 3) == 3][s[i].L][(s[i + 1].L & 3) == 3] : s[i].L;
    cup[i] = COL[law][s[i].u];
  }
  for (int i = 0; i + 1 < m; i++) {
    int raw_w = (shifted[i] & 5) | (shifted[i + 1] & 10);
    ps[i] = raw_w ? -1 : ((cup[i] & 5) | (cup[i + 1] & 10));
  }
  int total = 0;
  for (int i = 0; i < m; i++) {
    if (s[i].anchor != 1 || i + 1 >= m) continue;
    int nxt = (i + 1 < m - 1) ? ps[i + 1] : -999;
    total += br(ps[i], nxt);
  }
  return total;
}

static int emit_nodes(const int* nodes, int n, Sym* s) {
  int m = 0, pend = -1, pend_a = 0;
  for (int i = 0; i < n; i++) {
    int node = nodes[i], u = node >> 4;
    if (pend >= 0) {
      if (IS_MR[node]) {
        s[m++] = Sym{(uint8_t)pend_a, (uint8_t)((pend | u) & 15), 0};
        pend = -1;
        continue;
      }
      s[m++] = Sym{(uint8_t)pend_a, (uint8_t)pend, 0};
      pend = -1;
    }
    if (IS_SPLIT[node]) {
      if (u == 3) {
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u & 5), 0};
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u & 10), 0};
      } else {
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u & 10), 0};
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u & 5), 0};
      }
    } else if (IS_ML[node]) {
      pend = u;
      pend_a = i;
    } else
      s[m++] = Sym{(uint8_t)i, (uint8_t)u, (uint8_t)(node & 15)};
  }
  if (pend >= 0) s[m++] = Sym{(uint8_t)pend_a, (uint8_t)pend, 0};
  return m;
}

static int full_charge(const int* nodes, int n, int law) {
  Sym s[16];
  return charge_syms(s, emit_nodes(nodes, n, s), law);
}

static void charge_both(const Sym* s, int m, int& c0, int& c1) {
  c0 = charge_syms(s, m, 0);
  c1 = charge_syms(s, m, 1);
}
static void with_gate(Sym* s, int m, int g, int& c0, int& c1) {
  s[m] = Sym{9, 0, (uint8_t)(g ? 3 : 0)};
  charge_both(s, m + 1, c0, c1);
}
static void add_ch(Hist& H, int ch, int64_t w) {
  if ((unsigned)(ch + 4) >= 9) {
    std::fprintf(stderr, "range %d\n", ch);
    std::exit(1);
  }
  H.h[ch + 4] += w;
}

static void tail_one(Sym* s, int m, Hist& A, Hist& B) {
  int klast = -1;
  for (int i = 0; i < m; i++)
    if (s[i].anchor == 1) klast = i;
  if (klast < 0) {
    A.h[4] += 256;
    B.h[4] += 256;
    return;
  }
  int need = klast + 3;
  if (m >= need + 1) {
    int c0, c1;
    charge_both(s, m, c0, c1);
    add_ch(A, c0, 256);
    add_ch(B, c1, 256);
    return;
  }
  if (m == need) {
    int a0, a1, b0, b1;
    with_gate(s, m, 0, a0, b0);
    with_gate(s, m, 1, a1, b1);
    add_ch(A, a0, 192);
    add_ch(A, a1, 64);
    add_ch(B, b0, 192);
    add_ch(B, b1, 64);
    return;
  }
  std::fprintf(stderr, "short prefix m %d need %d\n", m, need);
  std::exit(1);
}

static void rare_close(int n0, int n1, int n2, int n3, Hist& A, Hist& B) {
  int nodes[6] = {n0, n1, n2, n3, 0, 0};
  for (int n4 = 0; n4 < 256; n4++) {
    nodes[4] = n4;
    if (IS_ML[n4]) {
      for (int n5 = 0; n5 < 256; n5++) {
        nodes[5] = n5;
        add_ch(A, full_charge(nodes, 6, 0), 1);
        add_ch(B, full_charge(nodes, 6, 1), 1);
      }
      continue;
    }
    Sym s[16];
    int m = emit_nodes(nodes, 5, s);
    int klast = -1;
    for (int i = 0; i < m; i++)
      if (s[i].anchor == 1) klast = i;
    int need = (klast < 0) ? 0 : klast + 3;
    if (klast >= 0 && m < need) {
      for (int n5 = 0; n5 < 256; n5++) {
        nodes[5] = n5;
        add_ch(A, full_charge(nodes, 6, 0), 1);
        add_ch(B, full_charge(nodes, 6, 1), 1);
      }
    } else
      tail_one(s, m, A, B);
  }
}

static void brute_two(int n0, int n1, int n2, int n3, Hist& A, Hist& B) {
  int nodes[6] = {n0, n1, n2, n3, 0, 0};
  for (int n4 = 0; n4 < 256; n4++) {
    nodes[4] = n4;
    for (int n5 = 0; n5 < 256; n5++) {
      nodes[5] = n5;
      add_ch(A, full_charge(nodes, 6, 0), 1);
      add_ch(B, full_charge(nodes, 6, 1), 1);
    }
  }
}

static void ml_close(int n0, int n1, int n2, int n3, Hist& A, Hist& B) {
  Sym s[8];
  int u3 = n3 >> 4;
  s[0] = Sym{0, (uint8_t)(n0 >> 4), (uint8_t)(n0 & 15)};
  s[1] = Sym{1, (uint8_t)(n1 >> 4), (uint8_t)(n1 & 15)};
  s[2] = Sym{2, (uint8_t)(n2 >> 4), (uint8_t)(n2 & 15)};
  s[3] = Sym{3, (uint8_t)u3, 0};
  int a0, a1, b0, b1, m0, m1, n0c, n1c;
  with_gate(s, 4, 0, a0, b0);
  with_gate(s, 4, 1, a1, b1);
  s[3] = Sym{3, (uint8_t)((u3 == 1) ? 3 : 12), 0};
  with_gate(s, 4, 0, m0, n0c);
  with_gate(s, 4, 1, m1, n1c);
  add_ch(A, a0, 191LL * 256);
  add_ch(A, a1, 64LL * 256);
  add_ch(A, m0, 192);
  add_ch(A, m1, 64);
  add_ch(B, b0, 191LL * 256);
  add_ch(B, b1, 64LL * 256);
  add_ch(B, n0c, 192);
  add_ch(B, n1c, 64);
}

static inline void tight_close(int n0, int n1, int n2, int n3, Hist& A, Hist& B) {
  int L0 = n0 & 15, L1 = n1 & 15, L2 = n2 & 15, L3 = n3 & 15;
  int U1 = n1 >> 4, U2 = n2 >> 4, U3 = n3 >> 4;
  int sh1 = D2[(L0 & 3) == 3][L1][(L2 & 3) == 3];
  int sh2 = D2[(L1 & 3) == 3][L2][(L3 & 3) == 3];
  int sh30 = D2[(L2 & 3) == 3][L3][0];
  int sh31 = D2[(L2 & 3) == 3][L3][1];
  Hist* hs[2] = {&A, &B};
  for (int law = 0; law < 2; law++) {
    int cu1 = COL[law][U1], cu2 = COL[law][U2], cu3 = COL[law][U3];
    int p1w = (sh1 & 5) | (sh2 & 10);
    int p1 = p1w ? -1 : ((cu1 & 5) | (cu2 & 10));
    int p20 = ((sh2 & 5) | (sh30 & 10)) ? -1 : ((cu2 & 5) | (cu3 & 10));
    int p21 = ((sh2 & 5) | (sh31 & 10)) ? -1 : ((cu2 & 5) | (cu3 & 10));
    add_ch(*hs[law], br(p1, p20), 192LL * 256);
    add_ch(*hs[law], br(p1, p21), 64LL * 256);
  }
}

static void sim_close(int n0, int n1, int n2, int n3, Hist& A, Hist& B) {
  int nodes[4] = {n0, n1, n2, n3};
  Sym s[16];
  int m = emit_nodes(nodes, 4, s);
  int klast = -1;
  for (int i = 0; i < m; i++)
    if (s[i].anchor == 1) klast = i;
  if (klast < 0) {
    A.h[4] += 65536;
    B.h[4] += 65536;
    return;
  }
  int need = klast + 3;
  if (m >= need + 1) {
    int c0, c1;
    charge_both(s, m, c0, c1);
    add_ch(A, c0, 65536);
    add_ch(B, c1, 65536);
    return;
  }
  if (m == need) {
    int a0, a1, b0, b1;
    with_gate(s, m, 0, a0, b0);
    with_gate(s, m, 1, a1, b1);
    add_ch(A, a0, 192LL * 256);
    add_ch(A, a1, 64LL * 256);
    add_ch(B, b0, 192LL * 256);
    add_ch(B, b1, 64LL * 256);
    return;
  }
  rare_close(n0, n1, n2, n3, A, B);
}

static void dispatch(int n0, int n1, int n2, int n3, Hist& A, Hist& B) {
  if (IS_ML[n0] && IS_MR[n1]) {
    A.h[4] += 65536;
    B.h[4] += 65536;
    return;
  }
  if ((IS_ML[n1] && IS_MR[n2]) || (IS_ML[n2] && IS_MR[n3])) {
    rare_close(n0, n1, n2, n3, A, B);
    return;
  }
  if (IS_ML[n3]) {
    if (IS_SPLIT[n0] || IS_SPLIT[n1] || IS_SPLIT[n2]) rare_close(n0, n1, n2, n3, A, B);
    else ml_close(n0, n1, n2, n3, A, B);
    return;
  }
  if (IS_SPLIT[n0] || IS_SPLIT[n1] || IS_SPLIT[n2] || IS_SPLIT[n3]) sim_close(n0, n1, n2, n3, A, B);
  else tight_close(n0, n1, n2, n3, A, B);
}

static void range_sum(int n0a, int n0b, Hist& A, Hist& B) {
  for (int n0 = n0a; n0 < n0b; n0++) {
    for (int n1 = 0; n1 < 256; n1++)
      for (int n2 = 0; n2 < 256; n2++)
        for (int n3 = 0; n3 < 256; n3++) dispatch(n0, n1, n2, n3, A, B);
    std::printf("n0 %d\n", n0);
    std::fflush(stdout);
  }
}

static int invcol(int law, int y) {
  for (int c = 0; c < 16; c++)
    if (COL[law][c] == y) return c;
  return -1;
}

static int site_score(int st[][2], int n, int law) {
  int col[8], nu[8], nt[8];
  for (int i = 0; i < n; i++) col[i] = COL[law][st[i][0] & 15];
  int nn = n - 1;
  for (int i = 0; i < nn; i++) {
    nu[i] = (col[i] & 5) | (col[i + 1] & 10);
    nt[i] = (st[i][1] & 5) | (st[i + 1][1] & 10);
  }
  Sym s[16];
  int m = 0;
  for (int i = 0; i < nn;) {
    int u = nu[i], t = nt[i], z = t ? -1 : u, zn = -1;
    if (i + 1 < nn && !nt[i + 1]) zn = nu[i + 1];
    if (z == 3 || z == 12) {
      if (z == 3) {
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u & 5), 0};
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u & 10), 0};
      } else {
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u & 10), 0};
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u & 5), 0};
      }
      i++;
    } else if (i + 1 < nn && ((z == 1 && zn == 2) || (z == 8 && zn == 4))) {
      s[m++] = Sym{(uint8_t)i, (uint8_t)((u | nu[i + 1]) & 15), 0};
      i += 2;
    } else {
      s[m++] = Sym{(uint8_t)i, (uint8_t)u, (uint8_t)t};
      i++;
    }
  }
  return charge_syms(s, m, law);
}

static int hist_bad(const Hist& A, const Hist& C) {
  for (int i = 0; i < 9; i++)
    if (A.h[i] != C.h[i]) return 1;
  return 0;
}

static void self_check() {
  int bad = 0;
  uint32_t rng = 1;
  for (int t = 0; t < 2000; t++) {
    int nodes[6];
    for (int i = 0; i < 6; i++) {
      rng = rng * 1664525u + 1013904223u;
      nodes[i] = rng & 255;
    }
    rng = rng * 1664525u + 1013904223u;
    int f0 = rng & 15;
    rng = rng * 1664525u + 1013904223u;
    int f6 = rng & 15;
    int u[6], L[6], c[7], w[7];
    for (int i = 0; i < 6; i++) {
      u[i] = nodes[i] >> 4;
      L[i] = nodes[i] & 15;
    }
    c[0] = (u[0] & 5) | (f0 & 10);
    w[0] = (L[0] & 5) | (f0 & 10);
    for (int i = 1; i <= 5; i++) {
      c[i] = (u[i] & 5) | (u[i - 1] & 10);
      w[i] = (L[i] & 5) | (L[i - 1] & 10);
    }
    c[6] = (f6 & 5) | (u[5] & 10);
    w[6] = (f6 & 5) | (L[5] & 10);
    for (int law = 0; law < 2; law++) {
      int raw[7][2];
      for (int i = 0; i < 7; i++) {
        raw[i][0] = invcol(law, c[i]);
        raw[i][1] = w[i];
      }
      if (full_charge(nodes, 6, law) != site_score(raw, 7, law)) bad++;
    }
  }
  auto same = [&](int n0, int n1, int n2, int n3, void (*fn)(int, int, int, int, Hist&, Hist&)) {
    Hist A, B, C, D;
    fn(n0, n1, n2, n3, A, B);
    brute_two(n0, n1, n2, n3, C, D);
    bad += hist_bad(A, C) + hist_bad(B, D);
  };
  for (int n0 = 0; n0 < 8; n0++)
    for (int n1 = 0; n1 < 4; n1++)
      for (int n2 = 0; n2 < 4; n2++)
        for (int n3 = 0; n3 < 4; n3++) {
          if (IS_SPLIT[n0] || IS_SPLIT[n1] || IS_SPLIT[n2] || IS_SPLIT[n3]) continue;
          if ((IS_ML[n0] && IS_MR[n1]) || (IS_ML[n1] && IS_MR[n2]) || (IS_ML[n2] && IS_MR[n3]) || IS_ML[n3])
            continue;
          same(n0, n1, n2, n3, tight_close);
        }
  for (int n0 = 0; n0 < 16; n0 += 3)
    for (int n1 = 0; n1 < 8; n1 += 2)
      for (int n2 = 0; n2 < 8; n2 += 2) {
        int n3 = (1 << 4) | 0;
        if (IS_SPLIT[n0] || IS_SPLIT[n1] || IS_SPLIT[n2]) continue;
        if ((IS_ML[n0] && IS_MR[n1]) || (IS_ML[n1] && IS_MR[n2]) || (IS_ML[n2] && IS_MR[n3])) continue;
        same(n0, n1, n2, n3, ml_close);
      }
  same((3 << 4) | 0, 0x20, 0x30, 0x40, sim_close);
  same(0x10, (1 << 4) | 0, (2 << 4) | 0, 0x20, rare_close);
  same((12 << 4) | 0, 0x15, 0x26, (1 << 4) | 0, rare_close);
  std::printf("self-check bad %d\n", bad);
  if (bad) std::exit(1);
}

static void audit() {
  int reps[] = {0x00, 0x10, 0x20, 0x30, 0x56, 0x03, 0x80, 0xC0};
  int bad = 0, seen = 0;
  for (int a = 0; a < 8; a++)
    for (int b = 0; b < 8; b++)
      for (int c = 0; c < 8; c++)
        for (int d = 0; d < 8; d++) {
          Hist A, B, C, D;
          dispatch(reps[a], reps[b], reps[c], reps[d], A, B);
          brute_two(reps[a], reps[b], reps[c], reps[d], C, D);
          int hb = hist_bad(A, C) + hist_bad(B, D);
          if (hb) {
            bad += hb;
            if (bad < 20)
              std::printf("audit bad %02x %02x %02x %02x\n", reps[a], reps[b], reps[c], reps[d]);
          }
          seen++;
        }
  std::printf("audit grid %d bad %d\n", seen, bad);
  if (bad) std::exit(1);
}

static void report(const char* name, const Hist& H) {
  uint64_t ways = 0;
  int64_t sum = 0;
  std::printf("NODES %s\n", name);
  for (int i = 0; i < 9; i++) {
    std::printf("%d %lld\n", i - 4, (long long)H.h[i]);
    ways += (uint64_t)H.h[i];
    sum += (int64_t)(i - 4) * H.h[i];
  }
  std::printf("node_ways %llu node_sum %lld site_sum %lld\n", (unsigned long long)ways, (long long)sum,
              (long long)(sum << 8));
}

int main(int argc, char** argv) {
  build();
  if (argc > 1 && std::strcmp(argv[1], "dump") == 0) {
    uint32_t rng = 99;
    for (int t = 0; t < 4000; t++) {
      int st[7][2];
      for (int i = 0; i < 7; i++) {
        rng = rng * 1664525u + 1013904223u;
        st[i][0] = rng & 15;
        rng = rng * 1664525u + 1013904223u;
        st[i][1] = rng & 15;
      }
      std::printf("%d %d %d %d %d %d %d %d %d %d %d %d %d %d %d %d\n", st[0][0], st[0][1], st[1][0], st[1][1],
                  st[2][0], st[2][1], st[3][0], st[3][1], st[4][0], st[4][1], st[5][0], st[5][1], st[6][0],
                  st[6][1], site_score(st, 7, 0), site_score(st, 7, 1));
    }
    return 0;
  }
  if (argc > 1 && std::strcmp(argv[1], "audit") == 0) {
    self_check();
    audit();
    return 0;
  }
  self_check();
  int limit = 256;
  if (argc > 1) limit = std::atoi(argv[1]);
  Hist A, B, A2, B2;
  int mid = limit / 2;
  if (mid < 1) mid = limit;
  std::thread t0([&] { range_sum(0, mid, A, B); });
  std::thread t1([&] { range_sum(mid, limit, A2, B2); });
  t0.join();
  t1.join();
  for (int i = 0; i < 9; i++) {
    A.h[i] += A2.h[i];
    B.h[i] += B2.h[i];
  }
  report("S", A);
  report("G", B);
  uint64_t expect = (uint64_t)limit << 40, waysS = 0, waysG = 0;
  for (int i = 0; i < 9; i++) {
    waysS += (uint64_t)A.h[i];
    waysG += (uint64_t)B.h[i];
  }
  std::printf("expect_nodes %llu\n", (unsigned long long)expect);
  if (waysS != expect || waysG != expect) {
    std::printf("WAYS MISMATCH\n");
    return 2;
  }
  return 0;
}
