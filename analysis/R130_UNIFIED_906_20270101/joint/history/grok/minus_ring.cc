// Minus origin charge on the rings n=5 and n=6, and the corrected 6-node window.
//
// Merge is only (1,2) and (8,4). A left vacuum 1 or 8 followed by the other
// right vacuum is not a merge. The previous window enumerator treated every
// such pair as a merge; this file does not.
//
// On a ring the node tuple is uniform. For n=6 the circular origin charge
// equals the linear charge of those six nodes, except possibly where two or
// more disjoint merge-edges fire. For n=5 it equals the linear charge of
// (N0,N1,N2,N3,N4,N0). Both exceptional sets are enumerated, and the signed
// defect is added to the linear sum. Configurations with fewer than two
// merges stay off the seam: every anchor-1 symbol has three symbols after it
// inside the dependency cone, checked on every emit shape.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>

static int INV_DR[16], INV_DL[16];
static int HAS_INV_DR[16], HAS_INV_DL[16];
static int COL[2][16];
static int D2[2][16][2];
static uint8_t IS_SPLIT[256], IS_ML[256];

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
        int a = (rg && HAS_INV_DL[w]) ? INV_DL[w] : w;
        D2[lg][w][rg] = (lg && HAS_INV_DR[a]) ? INV_DR[a] : a;
      }
  for (int u = 0; u < 16; u++)
    for (int L = 0; L < 16; L++) {
      int n = (u << 4) | L;
      IS_SPLIT[n] = (L == 0 && (u == 3 || u == 12)) ? 1 : 0;
      IS_ML[n] = (L == 0 && (u == 1 || u == 8)) ? 1 : 0;
    }
}

static inline int br(int p, int nxt) {
  if (p == 3 || p == 12) return 1;
  if ((p == 1 && nxt == 2) || (p == 8 && nxt == 4)) return -1;
  return 0;
}

static inline bool merge_ab(int a, int b) {
  if ((a & 15) || (b & 15)) return false;
  int ua = a >> 4, ub = b >> 4;
  return (ua == 1 && ub == 2) || (ua == 8 && ub == 4);
}

struct Sym {
  uint8_t anchor, u, L;
};

static int emit_nodes(const int* nodes, int n, Sym* s) {
  int m = 0, pend = -1, pend_a = 0;
  for (int i = 0; i < n; i++) {
    int node = nodes[i], u = node >> 4;
    if (pend >= 0) {
      if ((node & 15) == 0 && ((pend == 1 && u == 2) || (pend == 8 && u == 4))) {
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

static int emit_circ(const int* nodes, int n, Sym* s) {
  int p[8], u[8], L[8];
  for (int i = 0; i < n; i++) {
    u[i] = nodes[i] >> 4;
    L[i] = nodes[i] & 15;
    p[i] = L[i] ? -1 : u[i];
  }
  int m = 0;
  for (int i = 0; i < n; i++) {
    int z = p[i];
    int zn = p[(i + 1) % n];
    int zp = p[(i + n - 1) % n];
    if (z == 3 || z == 12) {
      if (z == 3) {
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u[i] & 5), 0};
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u[i] & 10), 0};
      } else {
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u[i] & 10), 0};
        s[m++] = Sym{(uint8_t)i, (uint8_t)(u[i] & 5), 0};
      }
    } else if ((z == 1 && zn == 2) || (z == 8 && zn == 4)) {
      s[m++] = Sym{(uint8_t)i, (uint8_t)((u[i] | u[(i + 1) % n]) & 15), 0};
    } else if (!((zp == 1 && z == 2) || (zp == 8 && z == 4))) {
      s[m++] = Sym{(uint8_t)i, (uint8_t)u[i], (uint8_t)L[i]};
    }
  }
  return m;
}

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

static int full_charge(const int* nodes, int n, int law) {
  Sym s[16];
  return charge_syms(s, emit_nodes(nodes, n, s), law);
}

static int ring_charge(const int* nodes, int n, int law) {
  Sym s[16];
  int m = emit_circ(nodes, n, s);
  if (m <= 0) return 0;
  int shifted[16], cup[16], ps[16];
  for (int i = 0; i < m; i++) {
    int left = s[(i + m - 1) % m].L;
    int right = s[(i + 1) % m].L;
    shifted[i] = D2[(left & 3) == 3][s[i].L][(right & 3) == 3];
    cup[i] = COL[law][s[i].u];
  }
  for (int i = 0; i < m; i++) {
    int j = (i + 1) % m;
    int raw_w = (shifted[i] & 5) | (shifted[j] & 10);
    ps[i] = raw_w ? -1 : ((cup[i] & 5) | (cup[j] & 10));
  }
  int total = 0;
  for (int i = 0; i < m; i++)
    if (s[i].anchor == 1) total += br(ps[i], ps[(i + 1) % m]);
  return total;
}

static void charge_both(const Sym* s, int m, int& c0, int& c1) {
  c0 = charge_syms(s, m, 0);
  c1 = charge_syms(s, m, 1);
}
static void with_gate(Sym* s, int m, int g, int& c0, int& c1) {
  s[m] = Sym{9, 0, (uint8_t)(g ? 3 : 0)};
  charge_both(s, m + 1, c0, c1);
}

struct Hist {
  int64_t h[9]{};
};
struct Bundle {
  Hist wS, wG, tS, tG;
  void add(const Bundle& o) {
    for (int i = 0; i < 9; i++) {
      wS.h[i] += o.wS.h[i];
      wG.h[i] += o.wG.h[i];
      tS.h[i] += o.tS.h[i];
      tG.h[i] += o.tG.h[i];
    }
  }
};

static void add_ch(Hist& H, int ch, int64_t w) {
  if ((unsigned)(ch + 4) >= 9) {
    std::fprintf(stderr, "range %d\n", ch);
    std::exit(1);
  }
  H.h[ch + 4] += w;
}

static int merge_mask(const int* nd, int n) {
  int mask = 0;
  for (int e = 0; e < n; e++)
    if (merge_ab(nd[e], nd[(e + 1) % n])) mask |= 1 << e;
  return mask;
}

static bool margin_ok(const Sym* s, int m, int min_after) {
  for (int k = 0; k < m; k++)
    if (s[k].anchor == 1 && (k < 1 || m - 1 - k < min_after)) return false;
  return true;
}

// n=6: three symbols after every origin symbol. The seam symbol is then
// outside the cone (its shifted lower is unread). A single wrap still has
// raw lower 0 on both the linear prefix and the circular merge, so the left
// gate of the origin matches.
// n=5 non-wrap: the duplicated node is a copy of the prefix, so two symbols
// after the origin already keep the cone off the unshifted extra symbol.
// n=5 wrap: the end symbol is the merge on both lists, but only the circular
// one is shifted, so three symbols of margin are required.
static bool index_safe6(const int* nd) {
  Sym s[16];
  return margin_ok(s, emit_nodes(nd, 6, s), 3);
}

static bool index_safe5(const int* nd) {
  if (merge_ab(nd[4], nd[0])) {
    int lin[6] = {nd[0], nd[1], nd[2], nd[3], nd[4], nd[0]};
    Sym s[16];
    return margin_ok(s, emit_nodes(lin, 6, s), 3);
  }
  Sym s[16];
  return margin_ok(s, emit_circ(nd, 5, s), 2);
}

static int lin_of(const int* nd, int n, int law) {
  if (n == 6) return full_charge(nd, 6, law);
  int lin[6] = {nd[0], nd[1], nd[2], nd[3], nd[4], nd[0]};
  return full_charge(lin, 6, law);
}

static const int VEC_N = 41;
static const int VEC[][12] = {
    {5, 104, 48, 154, 13, 52, -1, 1, 1, 1, 1},     {5, 1, 48, 86, 230, 77, -1, 1, 1, 1, 1},
    {5, 49, 48, 232, 10, 156, -1, 1, 1, 1, 1},     {5, 151, 48, 86, 207, 45, -1, 1, 1, 1, 1},
    {5, 251, 48, 2, 242, 154, -1, 1, 1, 1, 1},     {5, 181, 48, 45, 196, 238, -1, 1, 1, 1, 1},
    {5, 105, 48, 246, 211, 12, -1, 1, 1, 1, 1},    {5, 1, 48, 112, 154, 183, -1, 1, 1, 1, 1},
    {5, 103, 48, 16, 136, 208, -1, 1, 1, 1, 1},   {5, 180, 48, 93, 179, 234, -1, 1, 1, 1, 1},
    {5, 158, 48, 36, 60, 227, -1, 1, 1, 1, 1},    {5, 254, 48, 51, 173, 208, -1, 1, 1, 1, 1},
    {6, 157, 48, 146, 115, 231, 193, 1, 1, 1, 1}, {6, 116, 192, 209, 168, 242, 92, 1, 1, 1, 1},
    {6, 42, 48, 166, 86, 20, 150, 1, 1, 1, 1},    {6, 237, 48, 237, 237, 199, 193, 1, 1, 1, 1},
    {6, 239, 16, 241, 36, 181, 58, 0, 1, 0, 1},    {6, 185, 48, 66, 141, 189, 142, 1, 1, 1, 1},
    {6, 73, 48, 241, 194, 74, 6, 1, 1, 1, 1},     {6, 152, 48, 176, 88, 153, 132, 1, 1, 1, 1},
    {6, 82, 48, 38, 199, 219, 167, 1, 1, 1, 1},   {6, 97, 48, 39, 230, 29, 75, 1, 1, 1, 1},
    {6, 44, 48, 122, 108, 146, 240, 1, 1, 1, 1}, {6, 96, 48, 223, 46, 5, 160, 1, 1, 1, 1},
    {5, 16, 32, 138, 91, 77, -1, 0, 0, 0, 0},       {5, 128, 64, 138, 91, 77, -1, 0, 0, 0, 0},
    {5, 16, 64, 138, 91, 77, -1, 1, 1, 1, 1},      {5, 128, 32, 138, 91, 77, -1, 0, 0, 0, 0},
    {5, 48, 3, 192, 91, 77, -1, 0, 0, 0, 0},        {5, 32, 191, 138, 91, 16, -1, 0, 0, 0, 0},
    {5, 64, 191, 16, 32, 128, -1, 0, 0, 0, 0},      {6, 16, 32, 247, 94, 149, 167, 0, 0, 0, 0},
    {6, 128, 64, 247, 94, 149, 167, 0, 0, 0, 0},    {6, 16, 64, 247, 94, 149, 167, 0, 0, 0, 0},
    {6, 128, 32, 247, 94, 149, 167, 0, 0, 0, 0},    {6, 48, 3, 192, 94, 149, 167, 0, 0, 0, 0},
    {6, 32, 138, 247, 94, 149, 16, 0, 0, 0, 0},     {6, 64, 138, 16, 32, 149, 128, 0, 0, 0, 0},
    {6, 16, 32, 128, 64, 49, 146, 0, 0, 0, 0},      {6, 48, 0, 0, 0, 16, 32, 0, 0, 0, 0},
    {5, 3, 192, 128, 64, 32, -1, 1, 1, 1, 1},
};

static void check_vectors() {
  int bad = 0;
  for (int t = 0; t < VEC_N; t++) {
    int n = VEC[t][0];
    int nd[6];
    for (int i = 0; i < n; i++) nd[i] = VEC[t][1 + i];
    for (int law = 0; law < 2; law++) {
      int r = ring_charge(nd, n, law);
      int L = lin_of(nd, n, law);
      if (r != VEC[t][7 + law] || L != VEC[t][9 + law]) {
        bad++;
        if (bad < 8)
          std::printf("vec bad t %d law %d ring %d/%d lin %d/%d\n", t, law, r, VEC[t][7 + law], L,
                      VEC[t][9 + law]);
      }
    }
  }
  std::printf("vectors %d bad %d\n", VEC_N, bad);
  if (bad) std::exit(1);
}

static const int TNODE[7] = {0x00, 0x30, 0xC0, 0x10, 0x80, 0x20, 0x40};
static const int FILL[3] = {0x00, 0x03, 0x5A};

static void audit_shapes(int n, int& bad_index, int& bad_eq) {
  int types[6] = {};
  bad_index = 0;
  bad_eq = 0;
  while (true) {
    int nd[6];
    for (int i = 0; i < n; i++) nd[i] = TNODE[types[i]];
    int mc = 0;
    for (int e = 0; e < n; e++)
      if (merge_ab(nd[e], nd[(e + 1) % n])) mc++;
    bool safe = (n == 6) ? index_safe6(nd) : index_safe5(nd);
    if (mc <= 1) {
      if (!safe && bad_index < 3) {
        std::printf("index-unsafe n %d mc %d", n, mc);
        for (int i = 0; i < n; i++) std::printf(" %02x", nd[i]);
        std::printf("\n");
      }
      if (!safe) bad_index++;
      for (int f = 0; f < 3; f++) {
        int a[6];
        for (int i = 0; i < n; i++) a[i] = (types[i] == 0) ? FILL[f] : nd[i];
        if (merge_mask(a, n) != merge_mask(nd, n)) continue;
        for (int law = 0; law < 2; law++) {
          if (ring_charge(a, n, law) != lin_of(a, n, law)) {
            if (bad_eq < 5) {
              std::printf("shape-eq n %d fill %02x", n, FILL[f]);
              for (int i = 0; i < n; i++) std::printf(" %02x", a[i]);
              std::printf(" law %d ring %d lin %d\n", law, ring_charge(a, n, law), lin_of(a, n, law));
            }
            bad_eq++;
          }
        }
      }
    }
    int p = 0;
    while (p < n) {
      if (++types[p] < 7) break;
      types[p] = 0;
      p++;
    }
    if (p == n) break;
  }
}

static int64_t DEF5S = 0, DEF5G = 0, DEF6S = 0, DEF6G = 0;

static void accum_def(const int* nd, int n, int64_t& dS, int64_t& dG, uint64_t& nz) {
  int r0 = ring_charge(nd, n, 0), l0 = lin_of(nd, n, 0);
  int r1 = ring_charge(nd, n, 1), l1 = lin_of(nd, n, 1);
  dS += (int64_t)r0 - l0;
  dG += (int64_t)r1 - l1;
  if (r0 != l0 || r1 != l1) {
    if (nz < 5) {
      std::printf("seam");
      for (int i = 0; i < n; i++) std::printf(" %02x", nd[i]);
      std::printf(" S %d/%d G %d/%d\n", r0, l0, r1, l1);
    }
    nz++;
  }
}

static bool adj_edge(int i, int j, int n) {
  int d = i > j ? i - j : j - i;
  return d == 1 || d == n - 1;
}

static void enum_defect(int n, int64_t& dS, int64_t& dG, uint64_t& cnt, uint64_t& nz) {
  int E[6][2];
  for (int e = 0; e < n; e++) {
    E[e][0] = e;
    E[e][1] = (e + 1) % n;
  }
  int nd[6];
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++) {
      if (adj_edge(i, j, n)) continue;
      for (int t1 = 0; t1 < 2; t1++)
        for (int t2 = 0; t2 < 2; t2++) {
          bool used[6] = {};
          nd[E[i][0]] = t1 ? 0x80 : 0x10;
          nd[E[i][1]] = t1 ? 0x40 : 0x20;
          nd[E[j][0]] = t2 ? 0x80 : 0x10;
          nd[E[j][1]] = t2 ? 0x40 : 0x20;
          used[E[i][0]] = used[E[i][1]] = used[E[j][0]] = used[E[j][1]] = true;
          int fp[6], nfp = 0;
          for (int k = 0; k < n; k++)
            if (!used[k]) fp[nfp++] = k;
          int limit = 1;
          for (int k = 0; k < nfp; k++) limit *= 256;
          for (int code = 0; code < limit; code++) {
            int c = code;
            for (int k = 0; k < nfp; k++) {
              nd[fp[k]] = c & 255;
              c >>= 8;
            }
            int want = (1 << i) | (1 << j);
            if (merge_mask(nd, n) != want) continue;
            cnt++;
            accum_def(nd, n, dS, dG, nz);
          }
        }
    }
  if (n == 6) {
    int triples[2][3] = {{0, 2, 4}, {1, 3, 5}};
    for (int t = 0; t < 2; t++)
      for (int bits = 0; bits < 8; bits++) {
        for (int k = 0; k < 3; k++) {
          int e = triples[t][k];
          int alt = (bits >> k) & 1;
          nd[E[e][0]] = alt ? 0x80 : 0x10;
          nd[E[e][1]] = alt ? 0x40 : 0x20;
        }
        int want = (1 << triples[t][0]) | (1 << triples[t][1]) | (1 << triples[t][2]);
        if (merge_mask(nd, n) != want) continue;
        cnt++;
        accum_def(nd, n, dS, dG, nz);
      }
  }
}

static void prove() {
  check_vectors();
  int b6i, b6e, b5i, b5e;
  audit_shapes(6, b6i, b6e);
  audit_shapes(5, b5i, b5e);
  std::printf("shapes n6 index %d eq %d | n5 index %d eq %d\n", b6i, b6e, b5i, b5e);
  if (b6i || b6e || b5i || b5e) std::exit(1);
  uint64_t c6 = 0, z6 = 0, c5 = 0, z5 = 0;
  enum_defect(6, DEF6S, DEF6G, c6, z6);
  enum_defect(5, DEF5S, DEF5G, c5, z5);
  std::printf("defect6 configs %llu nz %llu dS %lld dG %lld\n", (unsigned long long)c6,
              (unsigned long long)z6, (long long)DEF6S, (long long)DEF6G);
  std::printf("defect5 configs %llu nz %llu dS %lld dG %lld\n", (unsigned long long)c5,
              (unsigned long long)z5, (long long)DEF5S, (long long)DEF5G);
}

static void tail_both(Sym* s, int m, int n0, Bundle& B) {
  int klast = -1;
  for (int i = 0; i < m; i++)
    if (s[i].anchor == 1) klast = i;
  if (klast < 0) {
    B.wS.h[4] += 256;
    B.wG.h[4] += 256;
    B.tS.h[4] += 1;
    B.tG.h[4] += 1;
    return;
  }
  int need = klast + 3;
  if (m >= need + 1) {
    int c0, c1;
    charge_both(s, m, c0, c1);
    add_ch(B.wS, c0, 256);
    add_ch(B.wG, c1, 256);
    add_ch(B.tS, c0, 1);
    add_ch(B.tG, c1, 1);
    return;
  }
  if (m == need) {
    int a0, a1, b0, b1;
    with_gate(s, m, 0, a0, b0);
    with_gate(s, m, 1, a1, b1);
    add_ch(B.wS, a0, 192);
    add_ch(B.wS, a1, 64);
    add_ch(B.wG, b0, 192);
    add_ch(B.wG, b1, 64);
    int g = ((n0 & 3) == 3);
    add_ch(B.tS, g ? a1 : a0, 1);
    add_ch(B.tG, g ? b1 : b0, 1);
    return;
  }
  std::fprintf(stderr, "short prefix m %d need %d\n", m, need);
  std::exit(1);
}

static void rare_close(int n0, int n1, int n2, int n3, Bundle& B) {
  int nodes[6] = {n0, n1, n2, n3, 0, 0};
  for (int n4 = 0; n4 < 256; n4++) {
    nodes[4] = n4;
    bool all = IS_ML[n4] != 0;
    if (!all) {
      Sym s[16];
      int m = emit_nodes(nodes, 5, s);
      int klast = -1;
      for (int i = 0; i < m; i++)
        if (s[i].anchor == 1) klast = i;
      int need = (klast < 0) ? 0 : klast + 3;
      if (!(klast >= 0 && m < need)) {
        tail_both(s, m, n0, B);
        continue;
      }
    }
    for (int n5 = 0; n5 < 256; n5++) {
      nodes[5] = n5;
      int c0 = full_charge(nodes, 6, 0);
      int c1 = full_charge(nodes, 6, 1);
      add_ch(B.wS, c0, 1);
      add_ch(B.wG, c1, 1);
      if (n5 == n0) {
        add_ch(B.tS, c0, 1);
        add_ch(B.tG, c1, 1);
      }
    }
  }
}

static void ml_close(int n0, int n1, int n2, int n3, Bundle& B) {
  Sym s[8];
  int u3 = n3 >> 4;
  s[0] = Sym{0, (uint8_t)(n0 >> 4), (uint8_t)(n0 & 15)};
  s[1] = Sym{1, (uint8_t)(n1 >> 4), (uint8_t)(n1 & 15)};
  s[2] = Sym{2, (uint8_t)(n2 >> 4), (uint8_t)(n2 & 15)};
  s[3] = Sym{3, (uint8_t)u3, 0};
  int a0, a1, b0, b1, m0, m1, g0, g1;
  with_gate(s, 4, 0, a0, b0);
  with_gate(s, 4, 1, a1, b1);
  s[3] = Sym{3, (uint8_t)((u3 == 1) ? 3 : 12), 0};
  with_gate(s, 4, 0, m0, g0);
  with_gate(s, 4, 1, m1, g1);
  add_ch(B.wS, a0, 191LL * 256);
  add_ch(B.wS, a1, 64LL * 256);
  add_ch(B.wS, m0, 192);
  add_ch(B.wS, m1, 64);
  add_ch(B.wG, b0, 191LL * 256);
  add_ch(B.wG, b1, 64LL * 256);
  add_ch(B.wG, g0, 192);
  add_ch(B.wG, g1, 64);
  add_ch(B.tS, a0, 191);
  add_ch(B.tS, a1, 64);
  add_ch(B.tG, b0, 191);
  add_ch(B.tG, b1, 64);
  int gate = ((n0 & 3) == 3);
  add_ch(B.tS, gate ? m1 : m0, 1);
  add_ch(B.tG, gate ? g1 : g0, 1);
}

static void tight_close(int n0, int n1, int n2, int n3, Bundle& B) {
  int L0 = n0 & 15, L1 = n1 & 15, L2 = n2 & 15, L3 = n3 & 15;
  int U1 = n1 >> 4, U2 = n2 >> 4, U3 = n3 >> 4;
  int sh1 = D2[(L0 & 3) == 3][L1][(L2 & 3) == 3];
  int sh2 = D2[(L1 & 3) == 3][L2][(L3 & 3) == 3];
  int sh30 = D2[(L2 & 3) == 3][L3][0];
  int sh31 = D2[(L2 & 3) == 3][L3][1];
  for (int law = 0; law < 2; law++) {
    int cu1 = COL[law][U1], cu2 = COL[law][U2], cu3 = COL[law][U3];
    int p1w = (sh1 & 5) | (sh2 & 10);
    int p1 = p1w ? -1 : ((cu1 & 5) | (cu2 & 10));
    int p20 = ((sh2 & 5) | (sh30 & 10)) ? -1 : ((cu2 & 5) | (cu3 & 10));
    int p21 = ((sh2 & 5) | (sh31 & 10)) ? -1 : ((cu2 & 5) | (cu3 & 10));
    Hist* w = law ? &B.wG : &B.wS;
    Hist* t = law ? &B.tG : &B.tS;
    add_ch(*w, br(p1, p20), 192LL * 256);
    add_ch(*w, br(p1, p21), 64LL * 256);
    add_ch(*t, br(p1, p20), 192);
    add_ch(*t, br(p1, p21), 64);
  }
}

static void sim_close(int n0, int n1, int n2, int n3, Bundle& B) {
  int nodes[4] = {n0, n1, n2, n3};
  Sym s[16];
  int m = emit_nodes(nodes, 4, s);
  int klast = -1;
  for (int i = 0; i < m; i++)
    if (s[i].anchor == 1) klast = i;
  if (klast < 0) {
    B.wS.h[4] += 65536;
    B.wG.h[4] += 65536;
    B.tS.h[4] += 256;
    B.tG.h[4] += 256;
    return;
  }
  int need = klast + 3;
  if (m >= need + 1) {
    int c0, c1;
    charge_both(s, m, c0, c1);
    add_ch(B.wS, c0, 65536);
    add_ch(B.wG, c1, 65536);
    add_ch(B.tS, c0, 256);
    add_ch(B.tG, c1, 256);
    return;
  }
  if (m == need) {
    int a0, a1, b0, b1;
    with_gate(s, m, 0, a0, b0);
    with_gate(s, m, 1, a1, b1);
    add_ch(B.wS, a0, 192LL * 256);
    add_ch(B.wS, a1, 64LL * 256);
    add_ch(B.wG, b0, 192LL * 256);
    add_ch(B.wG, b1, 64LL * 256);
    add_ch(B.tS, a0, 192);
    add_ch(B.tS, a1, 64);
    add_ch(B.tG, b0, 192);
    add_ch(B.tG, b1, 64);
    return;
  }
  rare_close(n0, n1, n2, n3, B);
}

static void dispatch(int n0, int n1, int n2, int n3, Bundle& B) {
  if (merge_ab(n0, n1)) {
    B.wS.h[4] += 65536;
    B.wG.h[4] += 65536;
    B.tS.h[4] += 256;
    B.tG.h[4] += 256;
    return;
  }
  if (merge_ab(n1, n2) || merge_ab(n2, n3)) {
    rare_close(n0, n1, n2, n3, B);
    return;
  }
  if (IS_ML[n3]) {
    if (IS_SPLIT[n0] || IS_SPLIT[n1] || IS_SPLIT[n2]) rare_close(n0, n1, n2, n3, B);
    else ml_close(n0, n1, n2, n3, B);
    return;
  }
  if (IS_SPLIT[n0] || IS_SPLIT[n1] || IS_SPLIT[n2] || IS_SPLIT[n3]) sim_close(n0, n1, n2, n3, B);
  else tight_close(n0, n1, n2, n3, B);
}

static int hist_bad(const Hist& A, const Hist& C) {
  for (int i = 0; i < 9; i++)
    if (A.h[i] != C.h[i]) return 1;
  return 0;
}

static void brute_pair(int n0, int n1, int n2, int n3, Bundle& B) {
  int nodes[6] = {n0, n1, n2, n3, 0, 0};
  for (int n4 = 0; n4 < 256; n4++) {
    nodes[4] = n4;
    for (int n5 = 0; n5 < 256; n5++) {
      nodes[5] = n5;
      int c0 = full_charge(nodes, 6, 0);
      int c1 = full_charge(nodes, 6, 1);
      add_ch(B.wS, c0, 1);
      add_ch(B.wG, c1, 1);
      if (n5 == n0) {
        add_ch(B.tS, c0, 1);
        add_ch(B.tG, c1, 1);
      }
    }
  }
}

static void self_check() {
  int prefs[][4] = {
      {0x00, 0x11, 0x22, 0x33}, {0x5A, 0x01, 0x02, 0x03}, {0x10, 0x20, 0x00, 0x00},
      {0x80, 0x40, 0x12, 0x13}, {0x10, 0x40, 0x22, 0x33}, {0x80, 0x20, 0x22, 0x33},
      {0x01, 0x02, 0x03, 0x10}, {0x30, 0x00, 0x00, 0x00}, {0x00, 0xC0, 0x10, 0x00},
      {0x00, 0x10, 0x20, 0x00}, {0x00, 0x00, 0x80, 0x40}, {0x30, 0x10, 0x00, 0xC0},
      {0xFF, 0x0F, 0x3C, 0x10}, {0x00, 0x00, 0x00, 0x80}, {0x13, 0x10, 0x40, 0x30},
  };
  int bad = 0, seen = 0;
  int np = (int)(sizeof prefs / sizeof prefs[0]);
  for (int i = 0; i < np; i++) {
    Bundle A, C;
    dispatch(prefs[i][0], prefs[i][1], prefs[i][2], prefs[i][3], A);
    brute_pair(prefs[i][0], prefs[i][1], prefs[i][2], prefs[i][3], C);
    int hb = hist_bad(A.wS, C.wS) + hist_bad(A.wG, C.wG) + hist_bad(A.tS, C.tS) + hist_bad(A.tG, C.tG);
    if (hb) {
      bad += hb;
      std::printf("dispatch bad %02x %02x %02x %02x\n", prefs[i][0], prefs[i][1], prefs[i][2], prefs[i][3]);
    }
    seen++;
  }
  std::printf("self-check prefixes %d bad %d\n", seen, bad);
  if (bad) std::exit(1);
}

static void range_sum(int n0a, int n0b, Bundle& B) {
  for (int n0 = n0a; n0 < n0b; n0++) {
    for (int n1 = 0; n1 < 256; n1++)
      for (int n2 = 0; n2 < 256; n2++)
        for (int n3 = 0; n3 < 256; n3++) dispatch(n0, n1, n2, n3, B);
    std::printf("n0 %d\n", n0);
    std::fflush(stdout);
  }
}

static void report(const char* name, const Hist& H, int shift) {
  uint64_t ways = 0;
  int64_t sum = 0;
  std::printf("%s\n", name);
  for (int i = 0; i < 9; i++) {
    if (!H.h[i]) continue;
    std::printf("  %d %lld\n", i - 4, (long long)H.h[i]);
    ways += (uint64_t)H.h[i];
    sum += (int64_t)(i - 4) * H.h[i];
  }
  std::printf("  ways %llu sum %lld\n", (unsigned long long)ways, (long long)sum);
  (void)shift;
}

int main(int argc, char** argv) {
  build();
  self_check();
  prove();
  if (argc > 1 && std::strcmp(argv[1], "prove") == 0) return 0;
  int limit = 256;
  if (argc > 1) limit = std::atoi(argv[1]);
  Bundle A, B;
  int mid = limit / 2;
  if (mid < 1) mid = limit;
  std::thread t0([&] { range_sum(0, mid, A); });
  std::thread t1([&] { range_sum(mid, limit, B); });
  t0.join();
  t1.join();
  A.add(B);
  report("window S", A.wS, 48);
  report("window G", A.wG, 48);
  report("tie5 S", A.tS, 40);
  report("tie5 G", A.tG, 40);
  int64_t wS = 0, wG = 0, tS = 0, tG = 0;
  uint64_t wayW = 0, wayG = 0, wayT = 0, wayTG = 0;
  for (int i = 0; i < 9; i++) {
    int k = i - 4;
    wS += k * A.wS.h[i];
    wG += k * A.wG.h[i];
    tS += k * A.tS.h[i];
    tG += k * A.tG.h[i];
    wayW += (uint64_t)A.wS.h[i];
    wayG += (uint64_t)A.wG.h[i];
    wayT += (uint64_t)A.tS.h[i];
    wayTG += (uint64_t)A.tG.h[i];
  }
  uint64_t expectW = (uint64_t)limit << 40, expectT = (uint64_t)limit << 32;
  std::printf("ways window %llu expect %llu tie %llu expect %llu\n", (unsigned long long)wayW,
              (unsigned long long)expectW, (unsigned long long)wayT, (unsigned long long)expectT);
  if (wayW != expectW || wayG != expectW || wayT != expectT || wayTG != expectT) {
    std::printf("WAYS MISMATCH\n");
    return 2;
  }
  if (limit == 256) {
    std::printf("ring6 S %lld G %lld\n", (long long)(wS + DEF6S), (long long)(wG + DEF6G));
    std::printf("ring5 S %lld G %lld\n", (long long)(tS + DEF5S), (long long)(tG + DEF5G));
  }
  std::printf("old-window S 3156749730046 G 3284562877952\n");
  return 0;
}
