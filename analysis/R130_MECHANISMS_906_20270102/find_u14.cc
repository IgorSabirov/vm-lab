// The n=5 plus excess over the window sits entirely at origin upper 4.
// Search the merge-23 skeleton and print every 5-tuple that contributes.
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <cstdlib>

static int DR[16], DL[16], HAS_DR[16], HAS_DL[16];
static void build() {
  auto mir = [](int x) { return ((x & 5) << 1) | ((x & 10) >> 1); };
  for (int z = 0; z < 2; z++) {
    int c[4] = {2 + 8 * z, 1 + 4 * z, 9 + 4 * z, 6 + 8 * z};
    for (int j = 0; j < 4; j++) {
      DR[c[j]] = c[(j + 1) & 3]; HAS_DR[c[j]] = 1;
      DL[mir(c[j])] = mir(c[(j + 1) & 3]); HAS_DL[mir(c[j])] = 1;
    }
  }
}
static int colour_of(int c, int law) {
  c &= 15; int s = ((c & 3) << 2) | (c >> 2);
  if (!law || !((c & 5) && (c & 10))) return s; return s ^ (c & 12);
}
static int branch_of(int p, int nxt) {
  if (p == 3 || p == 12) return 1;
  if ((p == 1 && nxt == 2) || (p == 8 && nxt == 4)) return -1; return 0;
}
static int d_plus(int lg, int w, int rg) {
  int a = (lg && HAS_DR[w]) ? DR[w] : w; return (rg && HAS_DL[a]) ? DL[a] : a;
}
static int gbit(int w) { return (w & 3) == 3; }
static bool is_merge(int u, int v) { return (u == 1 && v == 2) || (u == 8 && v == 4); }

static int batch_plus(const int s[][2], int law) {
  struct Node { int anchor, u, L; } nodes[16];
  int m = 0, has = 0, ob = 0, ow = 0, og = 0, oi = -1;
  auto emit = [&](int a, int u, int L) { nodes[m++] = Node{a, u & 15, L & 15}; };
  auto take = [&](int b, int w, int idx) {
    b &= 15; w &= 15;
    if (!has) { has = 1; ob = b; ow = w; og = 0; oi = idx; return; }
    if (ow == 0 && (ob == 3 || ob == 12)) {
      if (ob == 3) { emit(oi, 1, 0); emit(oi, 2, 0); } else { emit(oi, 8, 0); emit(oi, 4, 0); }
    } else if (ow == 0 && w == 0 && is_merge(ob, b)) { emit(oi, ob | b, 0); has = 0; return; }
    else emit(oi, ob, d_plus(og, ow, gbit(w)));
    has = 1; og = gbit(ow); ob = b; ow = w; oi = idx;
  };
  for (int i = 0; i < 6; i++) take(s[i][0], s[i][1], i == 1 ? 1 : 0);
  if (has) {
    if (ow == 0 && (ob == 3 || ob == 12)) {
      if (ob == 3) { emit(oi, 1, 0); emit(oi, 2, 0); } else { emit(oi, 8, 0); emit(oi, 4, 0); }
    } else emit(oi, ob, d_plus(og, ow, 0));
  }
  int total = 0;
  for (int i = 0; i + 2 < m; i++) if (nodes[i].anchor == 1) {
    int p = ((nodes[i].L & 10) | (nodes[i + 1].L & 5)) ? -1
        : colour_of((nodes[i].u & 10) | (nodes[i + 1].u & 5), law);
    int nxt = ((nodes[i + 1].L & 10) | (nodes[i + 2].L & 5)) ? -1
        : colour_of((nodes[i + 1].u & 10) | (nodes[i + 2].u & 5), law);
    total += branch_of(p, nxt);
  }
  return total;
}
static int ring_plus(const int* b, const int* w, int n, int law) {
  int anchor[32], su[32], sl[32], m = 0;
  for (int i = 0; i < n; i++) {
    int ip = (i + n - 1) % n, j = (i + 1) % n;
    int z = w[i] ? -1 : (b[i] & 15);
    int zn = w[j] ? -1 : (b[j] & 15);
    int zp = w[ip] ? -1 : (b[ip] & 15);
    bool now = (z == 1 && zn == 2) || (z == 8 && zn == 4);
    bool prev = (zp == 1 && z == 2) || (zp == 8 && z == 4);
    if (z == 3 || z == 12) {
      if (z == 3) { su[m] = b[i] & 5; sl[m] = 0; anchor[m++] = i; su[m] = b[i] & 10; sl[m] = 0; anchor[m++] = i; }
      else { su[m] = b[i] & 10; sl[m] = 0; anchor[m++] = i; su[m] = b[i] & 5; sl[m] = 0; anchor[m++] = i; }
    } else if (now) { su[m] = (b[i] | b[j]) & 15; sl[m] = 0; anchor[m++] = i; }
    else if (!prev) { su[m] = b[i] & 15; sl[m] = d_plus(gbit(w[ip]), w[i], gbit(w[j])); anchor[m++] = i; }
  }
  if (!m) return 0;
  int seen[32];
  for (int i = 0; i < m; i++) {
    int k = (i + 1) % m; int raw = (sl[i] & 10) | (sl[k] & 5);
    seen[i] = raw ? -1 : colour_of((su[i] & 10) | (su[k] & 5), law);
  }
  int t = 0; for (int i = 0; i < m; i++) if (anchor[i] == 1) t += branch_of(seen[i], seen[(i + 1) % m]);
  return t;
}

int main() {
  build();
  int64_t dS = 0, dG = 0; int printed = 0; long nz = 0;
  for (int pair = 0; pair < 2; pair++) {
    int u2 = pair ? 8 : 1, u3 = pair ? 4 : 2;
    for (int w1 = 0; w1 < 16; w1++)
      for (int u0 = 0; u0 < 16; u0++)
        for (int w0 = 0; w0 < 16; w0++) {
          if (w0 == 0 && w1 == 0 && is_merge(u0, 4)) continue;
          for (int u4 = 0; u4 < 16; u4++)
            for (int w4 = 0; w4 < 16; w4++) {
              int b[5] = {u0, 4, u2, u3, u4}, w[5] = {w0, w1, 0, 0, w4};
              int rS = ring_plus(b, w, 5, 0), rG = ring_plus(b, w, 5, 1);
              int sumS = 0, sumG = 0;
              bool merged = w4 == 0 && (u4 == 1 || u4 == 8);
              for (int gate = 0; gate < 2; gate++) {
                int w5 = gate ? 3 : 1; // 1: gate 0, not a merge lower (merge needs 0)
                int weight = gate ? 64 : (192 - (merged ? 1 : 0));
                int s[6][2] = {{u0, w0}, {4, w1}, {u2, 0}, {u3, 0}, {u4, w4}, {0, w5}};
                sumS += weight * batch_plus(s, 0);
                sumG += weight * batch_plus(s, 1);
              }
              if (merged) {
                int u5 = (u4 == 1) ? 2 : 4;
                int s[6][2] = {{u0, w0}, {4, w1}, {u2, 0}, {u3, 0}, {u4, w4}, {u5, 0}};
                sumS += batch_plus(s, 0); sumG += batch_plus(s, 1);
              }
              int eS = rS * 256 - sumS, eG = rG * 256 - sumG;
              if (!eS && !eG) continue;
              dS += eS; dG += eG; nz++;
              if (printed < 20) {
                std::printf("S %d G %d ring %d %d  %X/%X 4/%X %X/0 %X/0 %X/%X\n",
                            eS, eG, rS, rG, u0, w0, w1, u2, u3, u4, w4);
                printed++;
              }
            }
        }
  }
  std::printf("nonzero %ld excess S %lld G %lld\n", nz, (long long)dS, (long long)dG);
  return 0;
}
