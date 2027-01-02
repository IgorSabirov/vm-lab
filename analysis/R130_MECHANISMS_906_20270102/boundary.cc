// Exact plus means of the second-step charge on the linear six-cell window
// and on the rings n=5 and n=6. The window sums
//   S 3157285413375 / 2^48    G 2194709357055 / 2^48
// are the checksum. Every configuration is counted once, by the rewrite
// skeleton. Nothing is fitted.
//
// Vacuum after D is a zero lower: 0 is outside DR and DL, and neither image
// contains 0. Split is (w==0 and u in {3,12}). Merge is both lowers zero and
// (u,u') in {(1,2),(8,4)}. Split is tested first. The origin is cell 1.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>

static int DR[16], DL[16], HAS_DR[16], HAS_DL[16];
static int N0[16][16][2];
static int N4[16][16][2];
static int N5g[2];  // cell-5 counts by gate, no merge condition

static void build() {
  std::memset(HAS_DR, 0, sizeof HAS_DR);
  std::memset(HAS_DL, 0, sizeof HAS_DL);
  std::memset(N0, 0, sizeof N0);
  std::memset(N4, 0, sizeof N4);
  auto mir = [](int x) { return ((x & 5) << 1) | ((x & 10) >> 1); };
  for (int z = 0; z < 2; z++) {
    int c[4] = {2 + 8 * z, 1 + 4 * z, 9 + 4 * z, 6 + 8 * z};
    for (int j = 0; j < 4; j++) {
      int a = c[j], b = c[(j + 1) & 3];
      DR[a] = b; HAS_DR[a] = 1;
      DL[mir(a)] = mir(b); HAS_DL[mir(a)] = 1;
    }
  }
  for (int x = 0; x < 16; x++) {
    if ((HAS_DR[x] && DR[x] == 0) || (HAS_DL[x] && DL[x] == 0) || HAS_DR[0] || HAS_DL[0]) {
      std::fprintf(stderr, "vacuum lemma failed\n");
      std::exit(1);
    }
  }
  for (int u1 = 0; u1 < 16; u1++)
    for (int w1 = 0; w1 < 16; w1++)
      for (int u0 = 0; u0 < 16; u0++)
        for (int w0 = 0; w0 < 16; w0++) {
          bool kill = w0 == 0 && w1 == 0 && ((u0 == 1 && u1 == 2) || (u0 == 8 && u1 == 4));
          if (kill) continue;
          N0[w1][u1][(w0 & 3) == 3]++;
        }
  for (int u3 = 0; u3 < 16; u3++)
    for (int w3 = 0; w3 < 16; w3++)
      for (int u4 = 0; u4 < 16; u4++)
        for (int w4 = 0; w4 < 16; w4++) {
          bool merge = w3 == 0 && w4 == 0 && ((u3 == 1 && u4 == 2) || (u3 == 8 && u4 == 4));
          if (merge) continue;
          N4[u3][w3][(w4 & 3) == 3]++;
        }
  N5g[0] = N5g[1] = 0;
  for (int w = 0; w < 16; w++) N5g[(w & 3) == 3] += 16;
  if (N5g[0] != 192 || N5g[1] != 64) {
    std::fprintf(stderr, "gate weight\n");
    std::exit(1);
  }
}

static inline int colour_of(int c, int law) {
  c &= 15;
  int s = ((c & 3) << 2) | (c >> 2);
  if (!law || !((c & 5) && (c & 10))) return s;
  return s ^ (c & 12);
}
static inline int branch_of(int p, int nxt) {
  if (p == 3 || p == 12) return 1;
  if ((p == 1 && nxt == 2) || (p == 8 && nxt == 4)) return -1;
  return 0;
}
static inline int d_plus(int lg, int w, int rg) {
  int a = (lg && HAS_DR[w]) ? DR[w] : w;
  return (rg && HAS_DL[a]) ? DL[a] : a;
}
static inline int p_plus(int law, int u, int L, int ur, int Lr) {
  if (((L & 10) | (Lr & 5)) != 0) return -1;
  return colour_of((u & 10) | (ur & 5), law);
}
static inline int br3(int law, int u, int L, int ur, int Lr, int u2, int L2) {
  return branch_of(p_plus(law, u, L, ur, Lr), p_plus(law, ur, Lr, u2, L2));
}
static inline bool is_split(int u, int w) { return w == 0 && (u == 3 || u == 12); }
static inline bool is_merge(int u, int v) { return (u == 1 && v == 2) || (u == 8 && v == 4); }
static inline int gbit(int w) { return (w & 3) == 3; }
static void children(int u, int& a, int& b) {
  if (u == 3) { a = 1; b = 2; }
  else { a = 8; b = 4; }
}

static int batch_plus(const int s[][2], int law) {
  struct Node { int anchor, u, L; };
  Node nodes[16];
  int m = 0, has = 0, ob = 0, ow = 0, og = 0, oi = -1;
  auto emit = [&](int anchor, int u, int L) { nodes[m++] = Node{anchor, u & 15, L & 15}; };
  auto take = [&](int b, int w, int idx) {
    b &= 15; w &= 15;
    if (!has) { has = 1; ob = b; ow = w; og = 0; oi = idx; return; }
    if (ow == 0 && (ob == 3 || ob == 12)) {
      if (ob == 3) { emit(oi, 1, 0); emit(oi, 2, 0); }
      else { emit(oi, 8, 0); emit(oi, 4, 0); }
    } else if (ow == 0 && w == 0 && is_merge(ob, b)) {
      emit(oi, ob | b, 0);
      has = 0;
      return;
    } else emit(oi, ob, d_plus(og, ow, gbit(w)));
    has = 1; og = gbit(ow); ob = b; ow = w; oi = idx;
  };
  for (int i = 0; i < 6; i++) take(s[i][0], s[i][1], i == 1 ? 1 : 0);
  if (has) {
    if (ow == 0 && (ob == 3 || ob == 12)) {
      if (ob == 3) { emit(oi, 1, 0); emit(oi, 2, 0); }
      else { emit(oi, 8, 0); emit(oi, 4, 0); }
    } else emit(oi, ob, d_plus(og, ow, 0));
  }
  int total = 0;
  for (int i = 0; i + 2 < m; i++) {
    if (nodes[i].anchor != 1) continue;
    total += br3(law, nodes[i].u, nodes[i].L, nodes[i + 1].u, nodes[i + 1].L,
                 nodes[i + 2].u, nodes[i + 2].L);
  }
  return total;
}

// Circular rewrite, circular transport, charge anchored at cell 1.
static int ring_plus(const int* b, const int* w, int n, int law) {
  int anchor[32], su[32], sl[32], m = 0;
  for (int i = 0; i < n; i++) {
    int ip = (i + n - 1) % n, j = (i + 1) % n;
    int z = w[i] ? -1 : (b[i] & 15);
    int zn = w[j] ? -1 : (b[j] & 15);
    int zp = w[ip] ? -1 : (b[ip] & 15);
    bool merge_now = (z == 1 && zn == 2) || (z == 8 && zn == 4);
    bool merge_prev = (zp == 1 && z == 2) || (zp == 8 && z == 4);
    if (z == 3 || z == 12) {
      if (z == 3) { su[m] = b[i] & 5; sl[m] = 0; anchor[m++] = i; su[m] = b[i] & 10; sl[m] = 0; anchor[m++] = i; }
      else { su[m] = b[i] & 10; sl[m] = 0; anchor[m++] = i; su[m] = b[i] & 5; sl[m] = 0; anchor[m++] = i; }
    } else if (merge_now) {
      su[m] = (b[i] | b[j]) & 15; sl[m] = 0; anchor[m++] = i;
    } else if (!merge_prev) {
      su[m] = b[i] & 15;
      sl[m] = d_plus(gbit(w[ip]), w[i], gbit(w[j]));
      anchor[m++] = i;
    }
  }
  if (m == 0) return 0;
  int seen[32];
  for (int i = 0; i < m; i++) {
    int k = (i + 1) % m;
    int raw = (sl[i] & 10) | (sl[k] & 5);
    seen[i] = raw ? -1 : colour_of((su[i] & 10) | (su[k] & 5), law);
  }
  int total = 0;
  for (int i = 0; i < m; i++) {
    if (anchor[i] != 1) continue;
    total += branch_of(seen[i], seen[(i + 1) % m]);
  }
  return total;
}

int64_t excessS = 0, excessG = 0;
int excess_printed = 0;
static void note_excess(int64_t rS, int64_t wS, int64_t rG, int64_t wG, const char* tag,
                        int u0, int w0, int u1, int w1, int u2, int w2, int u3, int w3, int u4, int w4) {
  // r is a ring-5 sum, w is the matching window sum. Compare r*256 with w.
  int64_t eS = rS * 256 - wS, eG = rG * 256 - wG;
  if (!eS && !eG) return;
  excessS += eS; excessG += eG;
  if (excess_printed < 16) {
    std::printf("excess %s S %lld G %lld  %X/%X %X/%X %X/%X %X/%X %X/%X\n", tag,
                (long long)eS, (long long)eG, u0, w0, u1, w1, u2, w2, u3, w3, u4, w4);
    excess_printed++;
  }
}

struct Sum {
  int64_t s[3]{}, g[3]{};
  uint64_t ways[3]{};
};

static void add_win(Sum& A, int cs, int cg, uint64_t w) {
  A.s[0] += (int64_t)cs * (int64_t)w;
  A.g[0] += (int64_t)cg * (int64_t)w;
  A.ways[0] += w;
  A.s[1] += (int64_t)cs * (int64_t)w;
  A.g[1] += (int64_t)cg * (int64_t)w;
  A.ways[1] += w;
}
static void add_r5(Sum& A, int cs, int cg, uint64_t w) {
  A.s[2] += (int64_t)cs * (int64_t)w;
  A.g[2] += (int64_t)cg * (int64_t)w;
  A.ways[2] += w;
}

static void pass3(int g0, int u1, int w1, int u2, int w2, int u3, int w3, int g4, int& cs, int& cg) {
  int L1 = d_plus(g0, w1, gbit(w2));
  int L2 = d_plus(gbit(w1), w2, gbit(w3));
  int L3 = d_plus(gbit(w2), w3, g4);
  cs = br3(0, u1, L1, u2, L2, u3, L3);
  cg = br3(1, u1, L1, u2, L2, u3, L3);
}
static void score_two(int law, int oa, int ob, int u2, int L2, int u3, int L3, int& t) {
  t = br3(law, oa, 0, ob, 0, u2, L2) + br3(law, ob, 0, u2, L2, u3, L3);
}

static void range_sum(int u1a, int u1b, Sum& A) {
  for (int u1 = u1a; u1 < u1b; u1++) {
    int64_t s0 = A.s[0], g0s = A.g[0], s2 = A.s[2], g2s = A.g[2];
    for (int w1 = 0; w1 < 16; w1++)
      for (int u2 = 0; u2 < 16; u2++)
        for (int w2 = 0; w2 < 16; w2++)
          for (int u3 = 0; u3 < 16; u3++)
            for (int w3 = 0; w3 < 16; w3++) {
              bool sp1 = is_split(u1, w1);
              bool sp2 = is_split(u2, w2);
              bool sp3 = is_split(u3, w3);
              bool m12 = !sp1 && w1 == 0 && w2 == 0 && is_merge(u1, u2);
              bool m23 = !sp2 && w2 == 0 && w3 == 0 && is_merge(u2, u3);
              int n0_0 = N0[w1][u1][0], n0_1 = N0[w1][u1][1];
              int kills = 256 - n0_0 - n0_1;
              // Killed origin: charge 0. Cell 4 and cell 5 stay free.
              // Ring 5 has no cell 5, so only cell 4 is free. Arms that walk
              // every cell 0 for ring 5 skip these kills themselves.
              if (kills) {
                A.ways[0] += (uint64_t)kills << 16;
                A.ways[1] += (uint64_t)kills << 16;
                if (!(m12 || m23 || (sp1 && m23))) A.ways[2] += (uint64_t)kills << 8;
              }
              if (!sp1 && !m12 && !sp2 && !m23 && !sp3) {
                for (int g0 = 0; g0 < 2; g0++) {
                  int n0 = g0 ? n0_1 : n0_0;
                  if (!n0) continue;
                  for (int g4 = 0; g4 < 2; g4++) {
                    int n4 = N4[u3][w3][g4];
                    if (!n4) continue;
                    int cs, cg;
                    pass3(g0, u1, w1, u2, w2, u3, w3, g4, cs, cg);
                    add_win(A, cs, cg, (uint64_t)n0 * (uint64_t)n4 * 256ull);
                    add_r5(A, cs, cg, (uint64_t)n0 * (uint64_t)n4);
                  }
                }
                if (w3 == 0 && (u3 == 1 || u3 == 8)) {
                  int um = u3 | ((u3 == 1) ? 2 : 4);
                  for (int g0 = 0; g0 < 2; g0++) {
                    int n0 = g0 ? n0_1 : n0_0;
                    if (!n0) continue;
                    int L1 = d_plus(g0, w1, gbit(w2));
                    int L2 = d_plus(gbit(w1), w2, 0);
                    int cs = br3(0, u1, L1, u2, L2, um, 0);
                    int cg = br3(1, u1, L1, u2, L2, um, 0);
                    add_win(A, cs, cg, (uint64_t)n0 * 256ull);
                    add_r5(A, cs, cg, (uint64_t)n0);
                  }
                }
                continue;
              }
              if (sp1 && sp2) {
                int oa, ob, ca, cb;
                children(u1, oa, ob); children(u2, ca, cb);
                int cs = br3(0, oa, 0, ob, 0, ca, 0) + br3(0, ob, 0, ca, 0, cb, 0);
                int cg = br3(1, oa, 0, ob, 0, ca, 0) + br3(1, ob, 0, ca, 0, cb, 0);
                // c3 is this iteration; c0, c4, c5 free.
                add_win(A, cs, cg, 256ull * 256ull * 256ull);
                add_r5(A, cs, cg, 256ull * 256ull);
                continue;
              }
              if (!sp1 && !m12 && sp2) {
                int ca, cb; children(u2, ca, cb);
                for (int g0 = 0; g0 < 2; g0++) {
                  int n0 = g0 ? n0_1 : n0_0;
                  if (!n0) continue;
                  int L1 = d_plus(g0, w1, 0);
                  int cs = br3(0, u1, L1, ca, 0, cb, 0);
                  int cg = br3(1, u1, L1, ca, 0, cb, 0);
                  add_win(A, cs, cg, (uint64_t)n0 * 256ull * 256ull);
                  add_r5(A, cs, cg, (uint64_t)n0 * 256ull);
                }
                continue;
              }
              if (sp1 && !sp2 && !m23 && sp3) {
                int oa, ob, ca, cb;
                children(u1, oa, ob); children(u3, ca, cb); (void)cb;
                int L2 = d_plus(0, w2, 0);
                int cs, cg;
                score_two(0, oa, ob, u2, L2, ca, 0, cs);
                score_two(1, oa, ob, u2, L2, ca, 0, cg);
                add_win(A, cs, cg, 256ull * 256ull * 256ull);
                add_r5(A, cs, cg, 256ull * 256ull);
                continue;
              }
              if (sp1 && !sp2 && !m23 && !sp3) {
                int oa, ob; children(u1, oa, ob);
                int L2 = d_plus(0, w2, gbit(w3));
                for (int g4 = 0; g4 < 2; g4++) {
                  int n4 = N4[u3][w3][g4];
                  if (!n4) continue;
                  int L3 = d_plus(gbit(w2), w3, g4);
                  int cs, cg;
                  score_two(0, oa, ob, u2, L2, u3, L3, cs);
                  score_two(1, oa, ob, u2, L2, u3, L3, cg);
                  add_win(A, cs, cg, 256ull * (uint64_t)n4 * 256ull);
                  add_r5(A, cs, cg, 256ull * (uint64_t)n4);
                }
                if (w3 == 0 && (u3 == 1 || u3 == 8)) {
                  int um = u3 | ((u3 == 1) ? 2 : 4);
                  int cs, cg;
                  score_two(0, oa, ob, u2, L2, um, 0, cs);
                  score_two(1, oa, ob, u2, L2, um, 0, cg);
                  add_win(A, cs, cg, 256ull * 256ull);
                  add_r5(A, cs, cg, 256ull);
                }
                continue;
              }
              if (!sp1 && !m12 && !sp2 && !m23 && sp3) {
                int ca, cb; children(u3, ca, cb); (void)cb;
                int L2 = d_plus(gbit(w1), w2, 0);
                for (int g0 = 0; g0 < 2; g0++) {
                  int n0 = g0 ? n0_1 : n0_0;
                  if (!n0) continue;
                  int L1 = d_plus(g0, w1, gbit(w2));
                  int cs = br3(0, u1, L1, u2, L2, ca, 0);
                  int cg = br3(1, u1, L1, u2, L2, ca, 0);
                  add_win(A, cs, cg, (uint64_t)n0 * 256ull * 256ull);
                  add_r5(A, cs, cg, (uint64_t)n0 * 256ull);
                }
                continue;
              }
              if (m12) {
                if (n0_0 + n0_1 != 256) { std::fprintf(stderr, "m12 weight\n"); std::exit(1); }
                int um = (u1 | u2) & 15;
                if (sp3) {
                  int ca, cb; children(u3, ca, cb);
                  int cs = br3(0, um, 0, ca, 0, cb, 0);
                  int cg = br3(1, um, 0, ca, 0, cb, 0);
                  add_win(A, cs, cg, 256ull * 256ull * 256ull);
                  add_r5(A, cs, cg, 256ull * 256ull);
                  continue;
                }
                for (int u4 = 0; u4 < 16; u4++)
                  for (int w4 = 0; w4 < 16; w4++) {
                    bool m34 = w3 == 0 && w4 == 0 && is_merge(u3, u4);
                    if (m34) {
                      for (int u0 = 0; u0 < 16; u0++)
                        for (int w0 = 0; w0 < 16; w0++)
                          for (int u5 = 0; u5 < 16; u5++)
                            for (int w5 = 0; w5 < 16; w5++) {
                              int lin[6][2] = {{u0, w0}, {u1, w1}, {u2, w2}, {u3, w3}, {u4, w4}, {u5, w5}};
                              A.s[0] += batch_plus(lin, 0); A.g[0] += batch_plus(lin, 1); A.ways[0]++;
                              int b6[6] = {u0, u1, u2, u3, u4, u5};
                              int ww[6] = {w0, w1, w2, w3, w4, w5};
                              A.s[1] += ring_plus(b6, ww, 6, 0);
                              A.g[1] += ring_plus(b6, ww, 6, 1);
                              A.ways[1]++;
                            }
                      for (int u0 = 0; u0 < 16; u0++)
                        for (int w0 = 0; w0 < 16; w0++) {
                          int b5[5] = {u0, u1, u2, u3, u4};
                          int ww[5] = {w0, w1, w2, w3, w4};
                          A.s[2] += ring_plus(b5, ww, 5, 0);
                          A.g[2] += ring_plus(b5, ww, 5, 1);
                          A.ways[2]++;
                        }
                      continue;
                    }
                    for (int u5 = 0; u5 < 16; u5++)
                      for (int w5 = 0; w5 < 16; w5++) {
                        int lin[6][2] = {{0, 1}, {u1, w1}, {u2, w2}, {u3, w3}, {u4, w4}, {u5, w5}};
                        int cs = batch_plus(lin, 0), cg = batch_plus(lin, 1);
                        add_win(A, cs, cg, 256ull);
                      }
                    for (int u0 = 0; u0 < 16; u0++)
                      for (int w0 = 0; w0 < 16; w0++) {
                        int b5[5] = {u0, u1, u2, u3, u4};
                        int ww[5] = {w0, w1, w2, w3, w4};
                        A.s[2] += ring_plus(b5, ww, 5, 0);
                        A.g[2] += ring_plus(b5, ww, 5, 1);
                        A.ways[2]++;
                      }
                  }
                continue;
              }
              if (m23 && !sp1) {
                int um = (u2 | u3) & 15;
                for (int g0 = 0; g0 < 2; g0++) {
                  int n0 = g0 ? n0_1 : n0_0;
                  if (!n0) continue;
                  int L1 = d_plus(g0, w1, 0);
                  for (int u4 = 0; u4 < 16; u4++)
                    for (int w4 = 0; w4 < 16; w4++) {
                      if (is_split(u4, w4)) {
                        int ca, cb; children(u4, ca, cb);
                        int cs = br3(0, u1, L1, um, 0, ca, 0);
                        int cg = br3(1, u1, L1, um, 0, ca, 0);
                        add_win(A, cs, cg, (uint64_t)n0 * 256ull);
                        continue;
                      }
                      int merged = (w4 == 0 && (u4 == 1 || u4 == 8)) ? 1 : 0;
                      for (int g5 = 0; g5 < 2; g5++) {
                        int n5 = N5g[g5] - ((g5 == 0) ? merged : 0);
                        if (!n5) continue;
                        int L4 = d_plus(gbit(w3), w4, g5);
                        int cs = br3(0, u1, L1, um, 0, u4, L4);
                        int cg = br3(1, u1, L1, um, 0, u4, L4);
                        add_win(A, cs, cg, (uint64_t)n0 * (uint64_t)n5);
                      }
                      if (merged) {
                        int u5 = (u4 == 1) ? 2 : 4;
                        int cs = br3(0, u1, L1, um, 0, (u4 | u5) & 15, 0);
                        int cg = br3(1, u1, L1, um, 0, (u4 | u5) & 15, 0);
                        add_win(A, cs, cg, (uint64_t)n0);
                      }
                    }
                }
                for (int u0 = 0; u0 < 16; u0++)
                  for (int w0 = 0; w0 < 16; w0++) {
                    if (w0 == 0 && w1 == 0 && is_merge(u0, u1)) { A.ways[2] += 256; continue; }
                    for (int u4 = 0; u4 < 16; u4++)
                      for (int w4 = 0; w4 < 16; w4++) {
                        int b5[5] = {u0, u1, u2, u3, u4};
                        int ww[5] = {w0, w1, w2, w3, w4};
                        A.s[2] += ring_plus(b5, ww, 5, 0);
                        A.g[2] += ring_plus(b5, ww, 5, 1);
                        A.ways[2]++;
                      }
                  }
                continue;
              }
              if (sp1 && m23) {
                for (int u0 = 0; u0 < 16; u0++)
                  for (int w0 = 0; w0 < 16; w0++)
                    for (int u4 = 0; u4 < 16; u4++)
                      for (int w4 = 0; w4 < 16; w4++)
                        for (int u5 = 0; u5 < 16; u5++)
                          for (int w5 = 0; w5 < 16; w5++) {
                            int lin[6][2] = {{u0, w0}, {u1, w1}, {u2, w2}, {u3, w3}, {u4, w4}, {u5, w5}};
                            A.s[0] += batch_plus(lin, 0); A.g[0] += batch_plus(lin, 1); A.ways[0]++;
                            int b6[6] = {u0, u1, u2, u3, u4, u5};
                            int ww[6] = {w0, w1, w2, w3, w4, w5};
                            A.s[1] += ring_plus(b6, ww, 6, 0);
                            A.g[1] += ring_plus(b6, ww, 6, 1);
                            A.ways[1]++;
                          }
                for (int u0 = 0; u0 < 16; u0++)
                  for (int w0 = 0; w0 < 16; w0++)
                    for (int u4 = 0; u4 < 16; u4++)
                      for (int w4 = 0; w4 < 16; w4++) {
                        int b5[5] = {u0, u1, u2, u3, u4};
                        int ww[5] = {w0, w1, w2, w3, w4};
                        A.s[2] += ring_plus(b5, ww, 5, 0);
                        A.g[2] += ring_plus(b5, ww, 5, 1);
                        A.ways[2]++;
                      }
                continue;
              }
              std::fprintf(stderr, "unclassified %d %d %d %d %d %d\n", u1, w1, u2, w2, u3, w3);
              std::exit(1);
            }
    std::printf("u1 %d excessS %lld excessG %lld\n", u1,
                (long long)((A.s[2] - s2) * 256 - (A.s[0] - s0)),
                (long long)((A.g[2] - g2s) * 256 - (A.g[0] - g0s)));
    std::fflush(stdout);
  }
}

// Classified charge of one linear window. Merge arms delegate to batch_plus.
static int formula(const int s[][2], int law) {
  int u0 = s[0][0], w0 = s[0][1], u1 = s[1][0], w1 = s[1][1];
  int u2 = s[2][0], w2 = s[2][1], u3 = s[3][0], w3 = s[3][1];
  int u4 = s[4][0], w4 = s[4][1];
  bool sp1 = is_split(u1, w1), sp2 = is_split(u2, w2), sp3 = is_split(u3, w3);
  bool m01 = w0 == 0 && w1 == 0 && is_merge(u0, u1);
  bool m12 = !sp1 && w1 == 0 && w2 == 0 && is_merge(u1, u2);
  bool m23 = !sp2 && w2 == 0 && w3 == 0 && is_merge(u2, u3);
  bool m34 = !sp3 && w3 == 0 && w4 == 0 && is_merge(u3, u4);
  if (m01) return 0;
  if (m12 || m23) return batch_plus(s, law);
  if (!sp1 && !sp2 && !sp3 && !m34) {
    int cs, cg; pass3(gbit(w0), u1, w1, u2, w2, u3, w3, gbit(w4), cs, cg);
    return law ? cg : cs;
  }
  if (!sp1 && !sp2 && !sp3 && m34) {
    int L1 = d_plus(gbit(w0), w1, gbit(w2));
    int L2 = d_plus(gbit(w1), w2, 0);
    return br3(law, u1, L1, u2, L2, (u3 | u4) & 15, 0);
  }
  if (sp1 && sp2) {
    int oa, ob, ca, cb; children(u1, oa, ob); children(u2, ca, cb);
    return br3(law, oa, 0, ob, 0, ca, 0) + br3(law, ob, 0, ca, 0, cb, 0);
  }
  if (!sp1 && sp2) {
    int ca, cb; children(u2, ca, cb);
    return br3(law, u1, d_plus(gbit(w0), w1, 0), ca, 0, cb, 0);
  }
  if (sp1 && sp3) {
    int oa, ob, ca, cb; children(u1, oa, ob); children(u3, ca, cb); (void)cb;
    int t; score_two(law, oa, ob, u2, d_plus(0, w2, 0), ca, 0, t); return t;
  }
  if (sp1 && !m34) {
    int oa, ob; children(u1, oa, ob);
    int t; score_two(law, oa, ob, u2, d_plus(0, w2, gbit(w3)), u3, d_plus(gbit(w2), w3, gbit(w4)), t);
    return t;
  }
  if (sp1 && m34) {
    int oa, ob; children(u1, oa, ob);
    int t; score_two(law, oa, ob, u2, d_plus(0, w2, gbit(w3)), (u3 | u4) & 15, 0, t);
    return t;
  }
  if (sp3) {
    int ca, cb; children(u3, ca, cb); (void)cb;
    return br3(law, u1, d_plus(gbit(w0), w1, gbit(w2)), u2, d_plus(gbit(w1), w2, 0), ca, 0);
  }
  return batch_plus(s, law);
}

static void self_check() {
  uint32_t rng = 7;
  auto nxt = [&]() { rng = rng * 1664525u + 1013904223u; return (int)((rng >> 16) & 15); };
  long bad = 0;
  for (int t = 0; t < 100000; t++) {
    int s[6][2];
    for (int i = 0; i < 6; i++) { s[i][0] = nxt(); s[i][1] = nxt(); }
    for (int law = 0; law < 2; law++)
      if (formula(s, law) != batch_plus(s, law)) bad++;
    int b[6], w[6];
    for (int i = 0; i < 6; i++) { b[i] = s[i][0]; w[i] = s[i][1]; }
    bool sp1 = is_split(s[1][0], s[1][1]), sp2 = is_split(s[2][0], s[2][1]);
    bool m12 = !sp1 && s[1][1] == 0 && s[2][1] == 0 && is_merge(s[1][0], s[2][0]);
    bool m23 = !sp2 && s[2][1] == 0 && s[3][1] == 0 && is_merge(s[2][0], s[3][0]);
    bool sp1m = sp1 && m23;
    bool m34 = s[3][1] == 0 && s[4][1] == 0 && is_merge(s[3][0], s[4][0]);
    for (int law = 0; law < 2; law++) {
      int lin = batch_plus(s, law);
      int r6 = ring_plus(b, w, 6, law);
      if (!(m12 && m34) && !sp1m && lin != r6) bad++;
      if (!m12 && !m23) {
        int r5 = ring_plus(b, w, 5, law);
        if (r5 != lin) bad++;
      }
    }
  }
  // Forced merge-12, cell 0 must not move the linear charge unless cell 5 is scored.
  for (int t = 0; t < 20000; t++) {
    int s[6][2] = {{nxt(), nxt()}, {1, 0}, {2, 0}, {nxt(), nxt()}, {nxt(), nxt()}, {nxt(), nxt()}};
    if (is_split(s[3][0], s[3][1])) continue;
    bool m34 = s[3][1] == 0 && s[4][1] == 0 && is_merge(s[3][0], s[4][0]);
    int a[6][2];
    std::memcpy(a, s, sizeof a);
    a[0][0] = 7; a[0][1] = 1;
    for (int law = 0; law < 2; law++) {
      if (!m34 && batch_plus(s, law) != batch_plus(a, law)) bad++;
      int b[6], w[6];
      for (int i = 0; i < 6; i++) { b[i] = s[i][0]; w[i] = s[i][1]; }
      if (!m34 && ring_plus(b, w, 6, law) != batch_plus(s, law)) bad++;
    }
  }
  std::printf("self-check bad %ld\n", bad);
  if (bad) std::exit(1);
}

int main(int argc, char** argv) {
  build();
  self_check();
  if (argc > 1 && std::strcmp(argv[1], "check") == 0) return 0;
  Sum A, B;
  std::thread t0([&] { range_sum(0, 8, A); });
  std::thread t1([&] { range_sum(8, 16, B); });
  t0.join();
  t1.join();
  const char* name[3] = {"window", "ring6", "ring5"};
  uint64_t expect[3] = {1ull << 48, 1ull << 48, 1ull << 40};
  for (int k = 0; k < 3; k++) {
    int64_t s = A.s[k] + B.s[k];
    int64_t g = A.g[k] + B.g[k];
    uint64_t w = A.ways[k] + B.ways[k];
    std::printf("%s ways %llu sumS %lld sumG %lld\n", name[k], (unsigned long long)w, (long long)s, (long long)g);
    if (w != expect[k]) { std::printf("WAYS MISMATCH\n"); return 2; }
  }
  int64_t ws = A.s[0] + B.s[0], wg = A.g[0] + B.g[0];
  if (ws != 3157285413375LL || wg != 2194709357055LL) {
    std::printf("WINDOW CHECKSUM FAILED\n");
    return 3;
  }
  std::printf("window checksum ok\n");
  return 0;
}
