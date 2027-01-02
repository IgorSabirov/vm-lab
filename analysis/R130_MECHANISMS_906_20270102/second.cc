// Exact two-step length tally on the uniform nibble ensemble.
// Same law on both rays: S and G, both signs. No tags, no probe.
// The control that was missing is plus_G. Comparing minus_G with plus_S
// mixes two laws and hides where the same-law gap sits.
#include <cstdint>
#include <cstdio>
#include <cstdlib>

static int mir(int x) { return ((x & 5) << 1) | ((x & 10) >> 1); }

static int dr[16], dl[16], irdl[16], irdr[16];
static int has_dr[16], has_dl[16], has_irdl[16], has_irdr[16];

static void build() {
  int cyc[2][4];
  for (int z = 0; z < 2; z++) {
    cyc[z][0] = 2 + 8 * z;
    cyc[z][1] = 1 + 4 * z;
    cyc[z][2] = 9 + 4 * z;
    cyc[z][3] = 6 + 8 * z;
    for (int j = 0; j < 4; j++) {
      int a = cyc[z][j], b = cyc[z][(j + 1) % 4];
      dr[a] = b; has_dr[a] = 1;
      dl[mir(a)] = mir(b); has_dl[mir(a)] = 1;
    }
  }
  for (int x = 0; x < 16; x++) if (has_dl[x]) { irdl[dl[x]] = x; has_irdl[dl[x]] = 1; }
  for (int x = 0; x < 16; x++) if (has_dr[x]) { irdr[dr[x]] = x; has_irdr[dr[x]] = 1; }
}

static void applyD(int* w, int n, int sign) {
  int tmp[32];
  auto pass = [&](const int* table, const int* has, int offset) {
    for (int i = 0; i < n; i++) {
      int gate = w[(i + offset + n) % n] & 3;
      tmp[i] = (gate == 3 && has[w[i]]) ? table[w[i]] : w[i];
    }
    for (int i = 0; i < n; i++) w[i] = tmp[i];
  };
  if (sign > 0) { pass(dr, has_dr, -1); pass(dl, has_dl, +1); }
  else { pass(irdl, has_irdl, +1); pass(irdr, has_irdr, -1); }
}

static int Sbit(int m) { return ((m & 3) << 2) | ((m & 15) >> 2); }
static int colour(int m, int law, int sign) {
  int c = m & 15;
  int nibble = (law == 0 || !((c & 5) && (c & 10))) ? Sbit(c)
               : Sbit(c) ^ (sign > 0 ? (c & 12) : (c & 3));
  return (m & 112) | nibble;
}

static int rewrite(const int* b, const int* w, int n, int sign, int* nb, int* nw) {
  int p[32];
  for (int i = 0; i < n; i++) p[i] = w[i] ? -1 : (b[i] & 15);
  int m = 0;
  for (int i = 0; i < n; i++) {
    int z = p[i];
    int j = (i + 1) % n;
    int pair0 = z, pair1 = p[j];
    int prev0 = p[(i + n - 1) % n], prev1 = z;
    bool merge_now = (pair0 == 1 && pair1 == 2) || (pair0 == 8 && pair1 == 4);
    bool merge_prev = (prev0 == 1 && prev1 == 2) || (prev0 == 8 && prev1 == 4);
    if (z == 3 || z == 12) {
      if (z == 3) { nb[m] = b[i] & (5 | 16 | 64); nb[m + 1] = b[i] & (10 | 32); }
      else { nb[m] = b[i] & (10 | 32); nb[m + 1] = b[i] & (5 | 16 | 64); }
      nw[m] = nw[m + 1] = 0;
      m += 2;
    } else if (merge_now) {
      nb[m] = b[i] | b[j];
      nw[m] = 0;
      m += 1;
    } else if (!merge_prev) {
      nb[m] = b[i];
      nw[m] = w[i];
      m += 1;
    }
  }
  return m;
}

static int transport(const int* b, const int* w, int n, int sign, int* nb, int* nw) {
  int a = sign > 0 ? (10 | 32) : (5 | 16 | 64);
  int c = sign > 0 ? (5 | 16 | 64) : (10 | 32);
  for (int i = 0; i < n; i++) {
    int j = (i + 1) % n;
    nb[i] = (b[i] & a) | (b[j] & c);
    nw[i] = (w[i] & a) | (w[j] & c);
  }
  return n;
}

static int step(const int* b, const int* w, int n, int sign, int law, int* ob, int* ow) {
  int t1[32], t2[32], u1[32], u2[32];
  if (sign > 0) {
    for (int i = 0; i < n; i++) t2[i] = w[i];
    applyD(t2, n, 1);
    int m = rewrite(b, t2, n, 1, t1, u1);
    m = transport(t1, u1, m, 1, t2, u2);
    for (int i = 0; i < m; i++) { ob[i] = colour(t2[i], law, 1); ow[i] = u2[i]; }
    return m;
  }
  for (int i = 0; i < n; i++) t1[i] = colour(b[i], law, -1);
  int m = transport(t1, w, n, -1, t2, u2);
  m = rewrite(t2, u2, m, -1, t1, u1);
  applyD(u1, m, -1);
  for (int i = 0; i < m; i++) { ob[i] = t1[i]; ow[i] = u1[i]; }
  return m;
}

struct Acc {
  int64_t s1 = 0, s2 = 0, cross = 0, npos = 0, nneg = 0, nzero = 0;
  int64_t pos = 0, neg = 0, zero = 0, both = 0, total = 0;
};

static Acc tally(int n, int sign, int law) {
  Acc a;
  int u[8], w[8], b1[32], w1[32], b2[32], w2[32];
  // 16^{2n} = 2^{8n}. n=4 is 2^32, so the counter is 64-bit. n>4 is not this loop.
  uint64_t codes = 1ull << (8 * n);
  for (uint64_t code = 0; code < codes; code++) {
    uint64_t x = code;
    for (int i = 0; i < n; i++) { u[i] = int(x & 15); x >>= 4; }
    for (int i = 0; i < n; i++) { w[i] = int(x & 15); x >>= 4; }
    int m1 = step(u, w, n, sign, law, b1, w1);
    int d1 = m1 - n;
    int m2 = step(b1, w1, m1, sign, law, b2, w2);
    int d2 = m2 - m1;
    a.total++;
    a.s1 += d1;
    a.s2 += d2;
    a.cross += int64_t(d1) * d2;
    if (d1 > 0) { a.pos += d2; a.npos++; if (d2 > 0) a.both++; }
    else if (d1 < 0) { a.neg += d2; a.nneg++; }
    else { a.zero += d2; a.nzero++; }
  }
  return a;
}

static void show(const char* name, Acc a, int n) {
  // mean1 * 32768 must equal n * 255
  bool mu = a.s1 * 32768 == a.total * int64_t(n) * 255;
  std::printf("%s total %lld s1 %lld s2 %lld cross %lld mu_ok %d\n",
              name, (long long)a.total, (long long)a.s1, (long long)a.s2, (long long)a.cross, mu);
  std::printf("  mean2_after_growth %lld/%lld shrink %lld/%lld still %lld/%lld both %lld\n",
              (long long)a.pos, (long long)a.npos, (long long)a.neg, (long long)a.nneg,
              (long long)a.zero, (long long)a.nzero, (long long)a.both);
}

int main(int argc, char** argv) {
  build();
  int n = argc > 1 ? std::atoi(argv[1]) : 3;
  if (argc > 2 && argv[2][0] == 'p') {
    // one state, for the python cross-check: code sign law
    uint32_t code = std::strtoul(argv[3], nullptr, 10);
    int sign = std::atoi(argv[4]);
    int law = std::atoi(argv[5]);
    int u[8], w[8], b1[32], w1[32];
    uint32_t x = code;
    for (int i = 0; i < n; i++) { u[i] = x & 15; x >>= 4; }
    for (int i = 0; i < n; i++) { w[i] = x & 15; x >>= 4; }
    int m = step(u, w, n, sign, law, b1, w1);
    std::printf("%d", m);
    for (int i = 0; i < m; i++) std::printf(" %d", b1[i]);
    for (int i = 0; i < m; i++) std::printf(" %d", w1[i]);
    std::printf("\n");
    return 0;
  }
  show("plus_S", tally(n, +1, 0), n);
  show("minus_S", tally(n, -1, 0), n);
  show("plus_G", tally(n, +1, 1), n);
  show("minus_G", tally(n, -1, 1), n);
}
