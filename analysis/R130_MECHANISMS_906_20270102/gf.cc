// Exact generating function of the second-step charge.
//
// The charge at one input site is defined from the transition rules:
// plus is D, rewrite, transport, colour; minus is colour, transport,
// rewrite, D, then the same three again. A branch is +1 on a visible
// split (3 or 12) and -1 on a visible merge ((1,2) or (8,4)).
// The charge is the sum of branches whose left parent is the origin.
//
// The six-site stream is used for the positive ray only. The negative
// stream in this historical file truncates a boundary dependence. The
// active negative-ray calculation is minus_ring.cc, with all four rays
// checked independently by second/transfer906.py.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unordered_map>
#include <vector>

static int DR[16], DL[16], INV_DR[16], INV_DL[16];
static int HAS_DR[16], HAS_DL[16], HAS_INV_DR[16], HAS_INV_DL[16];

static int mir(int x) { return ((x & 5) << 1) | ((x & 10) >> 1); }

static void build_tables() {
  std::memset(HAS_DR, 0, sizeof HAS_DR);
  std::memset(HAS_DL, 0, sizeof HAS_DL);
  std::memset(HAS_INV_DR, 0, sizeof HAS_INV_DR);
  std::memset(HAS_INV_DL, 0, sizeof HAS_INV_DL);
  for (int z = 0; z < 2; z++) {
    int c[4] = {2 + 8 * z, 1 + 4 * z, 9 + 4 * z, 6 + 8 * z};
    for (int j = 0; j < 4; j++) {
      int a = c[j], b = c[(j + 1) & 3];
      DR[a] = b;
      HAS_DR[a] = 1;
      int ma = mir(a), mb = mir(b);
      DL[ma] = mb;
      HAS_DL[ma] = 1;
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
}

static int colour_of(int c, int sign, int law_g) {
  c &= 15;
  int s = ((c & 3) << 2) | (c >> 2);
  if (!law_g || !((c & 5) && (c & 10))) return s;
  return s ^ (sign > 0 ? (c & 12) : (c & 3));
}

static int branch_of(int p, int nxt) {
  if (p == 3 || p == 12) return 1;
  if ((p == 1 && nxt == 2) || (p == 8 && nxt == 4)) return -1;
  return 0;
}

static int d_plus(int left_gate, int w, int right_gate) {
  int a = (left_gate && HAS_DR[w]) ? DR[w] : w;
  return (right_gate && HAS_DL[a]) ? DL[a] : a;
}

static int d_minus_at(int left_raw, int w, int right_raw) {
  int rg = (right_raw & 3) == 3;
  int lg = (left_raw & 3) == 3;
  int a = (rg && HAS_INV_DL[w]) ? INV_DL[w] : w;
  return (lg && HAS_INV_DR[a]) ? INV_DR[a] : a;
}

static int p_plus(int law_g, int u, int L, int ur, int Lr) {
  int raw_w = (L & 10) | (Lr & 5);
  if (raw_w) return -1;
  return colour_of((u & 10) | (ur & 5), +1, law_g);
}

static int p_minus_pair(int u, int L, int ur, int Lr) {
  int raw_w = (L & 5) | (Lr & 10);
  if (raw_w) return -1;
  return ((u & 5) | (ur & 10)) & 15;
}

// ---------------------------------------------------------------------------
// Plus stream. Colour is applied only at the score, so S and G share a state.
// ---------------------------------------------------------------------------

static constexpr int OFF = 2;
static constexpr int BINS = 5;

struct Acc {
  uint64_t s[BINS]{};
  uint64_t g[BINS]{};
};

static void add_shift(uint64_t* dst, uint64_t const* src, int delta) {
  for (int i = 0; i < BINS; i++) {
    if (!src[i]) continue;
    int j = i + delta;
    if ((unsigned)j >= BINS) {
      std::fprintf(stderr, "charge out of range %d\n", j - OFF);
      std::exit(1);
    }
    dst[j] += src[i];
  }
}

struct PSt {
  // phase: 0 start, 1 pre (open is the left neighbour), 2 hold (open is the
  // origin, not yet rewritten), 3 post (origin symbols may be pending), 4 done.
  uint8_t phase = 0;
  uint8_t has = 0, b = 0, w = 0, gate = 0;
  uint8_t n = 0;
  uint8_t o[2]{}, u[2]{}, L[2]{};
};

static uint64_t pack_p(PSt const& s) {
  if (s.phase == 4) return 1;
  if (s.phase == 0) return 2;
  uint64_t k = (uint64_t)s.phase << 56;
  k |= (uint64_t)s.has << 52;
  k |= (uint64_t)s.b << 48;
  k |= (uint64_t)s.w << 44;
  k |= (uint64_t)s.gate << 43;
  k |= (uint64_t)s.n << 40;
  for (int i = 0; i < s.n; i++) {
    k |= (uint64_t)s.o[i] << (20 * i);
    k |= (uint64_t)s.u[i] << (4 + 20 * i);
    k |= (uint64_t)s.L[i] << (8 + 20 * i);
  }
  return k;
}

struct Sym {
  uint8_t o, u, L;
};

static void score_push(Sym* sym, int& n, int o, int u, int L, int& dS, int& dG) {
  sym[n++] = Sym{(uint8_t)o, (uint8_t)(u & 15), (uint8_t)(L & 15)};
  while (n >= 3) {
    int pS = p_plus(0, sym[0].u, sym[0].L, sym[1].u, sym[1].L);
    int nS = p_plus(0, sym[1].u, sym[1].L, sym[2].u, sym[2].L);
    int pG = p_plus(1, sym[0].u, sym[0].L, sym[1].u, sym[1].L);
    int nG = p_plus(1, sym[1].u, sym[1].L, sym[2].u, sym[2].L);
    if (sym[0].o) {
      dS += branch_of(pS, nS);
      dG += branch_of(pG, nG);
    }
    for (int i = 1; i < n; i++) sym[i - 1] = sym[i];
    n--;
  }
  int w = 0;
  for (int i = 0; i < n; i++)
    if (sym[i].o || w) sym[w++] = sym[i];
  n = w;
}

static void store_syms(PSt& s, Sym const* sym, int n) {
  if (!s.has && n == 0 && s.phase == 3) {
    s.phase = 4;
    s.n = 0;
    return;
  }
  // No origin symbol left, and the origin has already been rewritten.
  bool any = false;
  for (int i = 0; i < n; i++)
    if (sym[i].o) any = true;
  if (s.phase == 3 && !any) {
    s.phase = 4;
    s.has = 0;
    s.n = 0;
    return;
  }
  if (!s.has) {
    s.b = 0;
    s.w = 0;
    s.gate = 0;
  }
  if (n > 2) {
    std::fprintf(stderr, "plus buffer %d\n", n);
    std::exit(1);
  }
  s.n = (uint8_t)n;
  for (int i = 0; i < n; i++) {
    s.o[i] = sym[i].o;
    s.u[i] = sym[i].u;
    s.L[i] = sym[i].L;
  }
}

static void load_syms(PSt const& s, Sym* sym, int& n) {
  n = s.n;
  for (int i = 0; i < n; i++) sym[i] = Sym{s.o[i], s.u[i], s.L[i]};
}

static PSt feed_plus(PSt s, int b, int w, int is_origin, int& dS, int& dG) {
  dS = dG = 0;
  b &= 15;
  w &= 15;
  if (s.phase == 4) return s;
  Sym sym[8];
  int n = 0;
  load_syms(s, sym, n);
  if (!s.has) {
    s.has = 1;
    s.b = (uint8_t)b;
    s.w = (uint8_t)w;
    s.gate = 0;
    if (s.phase == 0) s.phase = is_origin ? 2 : 1;
    store_syms(s, sym, n);
    return s;
  }
  int ob = s.b, ow = s.w, og = s.gate, oo = (s.phase == 2);
  auto open_next = [&](int phase_if_hold) {
    s.has = 1;
    s.b = (uint8_t)b;
    s.w = (uint8_t)w;
    s.gate = (uint8_t)((ow & 3) == 3);
    s.phase = (uint8_t)(oo ? 3 : (is_origin ? 2 : phase_if_hold));
  };
  if (ow == 0 && (ob == 3 || ob == 12)) {
    if (ob == 3) {
      score_push(sym, n, oo, ob & 5, 0, dS, dG);
      score_push(sym, n, oo, ob & 10, 0, dS, dG);
    } else {
      score_push(sym, n, oo, ob & 10, 0, dS, dG);
      score_push(sym, n, oo, ob & 5, 0, dS, dG);
    }
    open_next(s.phase == 0 ? 1 : s.phase);
  } else if (ow == 0 && w == 0 && ((ob == 1 && b == 2) || (ob == 8 && b == 4))) {
    score_push(sym, n, oo, ob | b, 0, dS, dG);
    s.has = 0;
    // Merge consumes the incoming site. Origin was the open site or the
    // incoming right parent. Either way it does not stay open.
    if (oo || is_origin) s.phase = 3;
    else if (s.phase == 0) s.phase = 1;
  } else {
    int L = d_plus(og, ow, (w & 3) == 3);
    score_push(sym, n, oo, ob, L, dS, dG);
    open_next(s.phase == 1 || s.phase == 0 ? (is_origin ? 2 : 1) : s.phase);
  }
  if (s.phase == 2 && !oo) {
    // still holding the origin: buffer must stay empty of non-origin junk
  }
  // Enter post once the origin has been rewritten (it was the open site).
  if (oo) s.phase = s.phase == 4 ? 4 : 3;
  store_syms(s, sym, n);
  return s;
}

static PSt close_plus(PSt s, int& dS, int& dG) {
  dS = dG = 0;
  if (s.phase == 4 || !s.has) {
    if (s.phase == 3) s.phase = 4;
    return s;
  }
  Sym sym[8];
  int n = 0;
  load_syms(s, sym, n);
  int oo = (s.phase == 2);
  int ob = s.b, ow = s.w, og = s.gate;
  if (ow == 0 && (ob == 3 || ob == 12)) {
    if (ob == 3) {
      score_push(sym, n, oo, ob & 5, 0, dS, dG);
      score_push(sym, n, oo, ob & 10, 0, dS, dG);
    } else {
      score_push(sym, n, oo, ob & 10, 0, dS, dG);
      score_push(sym, n, oo, ob & 5, 0, dS, dG);
    }
  } else {
    score_push(sym, n, oo, ob, d_plus(og, ow, 0), dS, dG);
  }
  s.has = 0;
  if (oo || s.phase == 3 || s.phase == 2) s.phase = 3;
  store_syms(s, sym, n);
  if (s.phase == 3) {
    s.phase = 4;
    s.n = 0;
    s.has = 0;
  }
  return s;
}

static int eval_plus(int sites[6][2], int law_g) {
  PSt s;
  int dS = 0, dG = 0, a, c;
  for (int i = 0; i < 6; i++) {
    s = feed_plus(s, sites[i][0], sites[i][1], i == 1, a, c);
    dS += a;
    dG += c;
  }
  s = close_plus(s, a, c);
  dS += a;
  dG += c;
  return law_g ? dG : dS;
}

// Batch plus, the same rules written as one pass over the six sites.
// Used only as an independent check of the stream.
static int batch_plus(int sites[6][2], int law_g) {
  struct Node {
    int anchor, u, L;
  };
  Node nodes[16];
  int m = 0;
  int has = 0, ob = 0, ow = 0, og = 0, oi = -1;
  auto emit = [&](int anchor, int u, int L) {
    nodes[m++] = Node{anchor, u & 15, L & 15};
  };
  auto take = [&](int b, int w, int idx, int final_right) {
    b &= 15;
    w &= 15;
    if (!has) {
      has = 1;
      ob = b;
      ow = w;
      og = 0;
      oi = idx;
      return;
    }
    if (ow == 0 && (ob == 3 || ob == 12)) {
      if (ob == 3) {
        emit(oi, ob & 5, 0);
        emit(oi, ob & 10, 0);
      } else {
        emit(oi, ob & 10, 0);
        emit(oi, ob & 5, 0);
      }
    } else if (!final_right && ow == 0 && w == 0 && ((ob == 1 && b == 2) || (ob == 8 && b == 4))) {
      emit(oi, ob | b, 0);
      has = 0;
      return;
    } else {
      int rg = final_right ? 0 : ((w & 3) == 3);
      emit(oi, ob, d_plus(og, ow, rg));
    }
    has = 1;
    og = (ow & 3) == 3;
    ob = b;
    ow = w;
    oi = idx;
  };
  for (int i = 0; i < 6; i++) take(sites[i][0], sites[i][1], i == 1 ? 0 : (i == 0 ? -1 : i), 0);
  if (has) {
    // close: no partner, so no merge
    if (ow == 0 && (ob == 3 || ob == 12)) {
      if (ob == 3) {
        emit(oi, ob & 5, 0);
        emit(oi, ob & 10, 0);
      } else {
        emit(oi, ob & 10, 0);
        emit(oi, ob & 5, 0);
      }
    } else {
      emit(oi, ob, d_plus(og, ow, 0));
    }
  }
  int total = 0;
  for (int i = 0; i + 2 < m; i++) {
    if (nodes[i].anchor != 0) continue;
    int p = p_plus(law_g, nodes[i].u, nodes[i].L, nodes[i + 1].u, nodes[i + 1].L);
    int nxt = p_plus(law_g, nodes[i + 1].u, nodes[i + 1].L, nodes[i + 2].u, nodes[i + 2].L);
    total += branch_of(p, nxt);
  }
  return total;
}

// ---------------------------------------------------------------------------
// Minus stream. Colour runs before the first transport, so the law is part
// of the state. One law per pass.
// ---------------------------------------------------------------------------

struct MSt {
  uint8_t phase = 0;  // 0 running, 1 done
  uint8_t has_prev = 0, pb = 0, pw = 0, pidx = 0;
  uint8_t pend = 0, pend_orig = 0;
  uint8_t origin_passed = 0;
  uint8_t n = 0;
  uint8_t o[8]{}, u[8]{}, L[8]{};
  int law_g = 0;
};

static int mkey_ok = 1;

struct MK {
  uint64_t a = 0, b = 0;
  bool operator==(MK const& o) const { return a == o.a && b == o.b; }
};

struct MKHash {
  size_t operator()(MK const& k) const {
    uint64_t x = k.a ^ (k.b * 0x9E3779B97F4A7C15ull);
    x ^= x >> 30;
    x *= 0xBF58476D1CE4E5B9ull;
    return (size_t)x;
  }
};

static MK pack_m(MSt const& s) {
  MK k;
  if (s.phase == 1) {
    k.a = 1;
    return k;
  }
  uint64_t a = 2;
  a |= (uint64_t)s.has_prev << 4;
  a |= (uint64_t)s.pb << 8;
  a |= (uint64_t)s.pw << 12;
  a |= (uint64_t)s.pidx << 16;
  a |= (uint64_t)s.pend << 20;
  a |= (uint64_t)s.pend_orig << 24;
  a |= (uint64_t)s.origin_passed << 25;
  a |= (uint64_t)s.n << 26;
  for (int i = 0; i < s.n && i < 4; i++) {
    uint64_t piece = (uint64_t)s.o[i] | ((uint64_t)s.u[i] << 1) | ((uint64_t)s.L[i] << 5);
    a |= piece << (32 + 9 * (i % 3));
  }
  // bits: 32+27 = 59, so symbols 0..2 fit in a, symbol 3 overflows.
  // Repack cleanly into a and b.
  a = 2;
  a |= (uint64_t)s.has_prev << 3;
  a |= (uint64_t)s.pb << 4;
  a |= (uint64_t)s.pw << 8;
  a |= (uint64_t)s.pidx << 12;
  a |= (uint64_t)s.pend << 16;
  a |= (uint64_t)s.pend_orig << 20;
  a |= (uint64_t)s.origin_passed << 21;
  a |= (uint64_t)s.n << 22;
  uint64_t b = 0;
  for (int i = 0; i < s.n; i++) {
    uint64_t piece = (uint64_t)s.o[i] | ((uint64_t)s.u[i] << 1) | ((uint64_t)s.L[i] << 5);
    int shift = 9 * i;
    if (shift < 40) a |= piece << (28 + (shift < 36 ? shift : 0));
  }
  // The loop above is wrong for i>0 overlapping. Do it explicitly.
  a &= (1ull << 28) - 1;
  a |= (uint64_t)(s.n ? (s.o[0] | (s.u[0] << 1) | (s.L[0] << 5)) : 0) << 28;
  a |= (uint64_t)(s.n > 1 ? (s.o[1] | (s.u[1] << 1) | (s.L[1] << 5)) : 0) << 37;
  a |= (uint64_t)(s.n > 2 ? (s.o[2] | (s.u[2] << 1) | (s.L[2] << 5)) : 0) << 46;
  a |= (uint64_t)(s.n > 3 ? (s.o[3] & 1) : 0) << 55;
  b |= (uint64_t)(s.n > 3 ? ((s.u[3]) | (s.L[3] << 4)) : 0);
  for (int i = 4; i < s.n; i++) {
    uint64_t piece = (uint64_t)s.o[i] | ((uint64_t)s.u[i] << 1) | ((uint64_t)s.L[i] << 5);
    b |= piece << (8 + 9 * (i - 4));
  }
  k.a = a;
  k.b = b;
  return k;
}

static void m_finish_if_done(MSt& s) {
  if (s.phase == 1) return;
  if (!s.origin_passed) return;
  for (int i = 0; i < s.n; i++)
    if (s.o[i]) return;
  s.phase = 1;
  s.n = 0;
  s.has_prev = 0;
  s.pend = 0;
}

// Score origin symbols that already have three symbols after them.
// Returns the charge delta. Those symbols stay in the buffer until every
// origin symbol is scored, because the next one still needs their raw lower.
static int m_score_ready(MSt& s) {
  if (s.n < 1) return 0;
  int first = -1, last = -1;
  for (int i = 0; i < s.n; i++)
    if (s.o[i]) {
      if (first < 0) first = i;
      last = i;
    }
  if (first < 0) return 0;
  // The branch of the last origin symbol reads two visible nibbles, and the
  // second of those reads a raw lower one step further. That lower is a
  // neighbour, so it must already be in the buffer (index last+3).
  if (last + 3 >= s.n) return 0;
  int lows[8], shifted[8], col[8], ps[8];
  for (int i = 0; i < s.n; i++) lows[i] = s.L[i];
  for (int i = 0; i <= last + 2; i++) {
    if (i == 0) shifted[i] = lows[i];
    else shifted[i] = d_minus_at(lows[i - 1], lows[i], lows[i + 1]);
    col[i] = colour_of(s.u[i], -1, s.law_g);
  }
  for (int i = 0; i <= last + 1; i++)
    ps[i] = p_minus_pair(col[i], shifted[i], col[i + 1], shifted[i + 1]);
  int delta = 0;
  for (int i = first; i <= last; i++) {
    delta += branch_of(ps[i], ps[i + 1]);
    s.o[i] = 0;
  }
  m_finish_if_done(s);
  if (s.phase == 1) return delta;
  int keep = 0;
  while (keep < s.n && !s.o[keep]) keep++;
  int start = keep == 0 ? 0 : keep - 1;
  if (keep == s.n) start = s.n;
  if (start > 0) {
    int w = 0;
    for (int i = start; i < s.n; i++) {
      s.o[w] = s.o[i];
      s.u[w] = s.u[i];
      s.L[w] = s.L[i];
      w++;
    }
    s.n = (uint8_t)w;
  }
  m_finish_if_done(s);
  return delta;
}

static void m_emit(MSt& s, int orig, int u, int L) {
  if (s.n >= 8) {
    std::fprintf(stderr, "minus buffer overflow\n");
    std::exit(1);
  }
  s.o[s.n] = (uint8_t)(orig ? 1 : 0);
  s.u[s.n] = (uint8_t)(u & 15);
  s.L[s.n] = (uint8_t)(L & 15);
  s.n++;
}

static void m_process_node(MSt& s, int orig, int u, int L) {
  u &= 15;
  L &= 15;
  int z = L ? -1 : u;
  if (s.pend) {
    int zn = L ? -1 : u;
    int pz = s.pend;
    if ((pz == 1 && zn == 2) || (pz == 8 && zn == 4)) {
      m_emit(s, s.pend_orig, pz | zn, 0);
      s.pend = 0;
      if (s.pend_orig || orig) s.origin_passed = 1;
      // The incoming node is consumed.
      if (orig) s.origin_passed = 1;
      return;
    }
    m_emit(s, s.pend_orig, pz, 0);
    if (s.pend_orig) s.origin_passed = 1;
    s.pend = 0;
  }
  if (z == 3 || z == 12) {
    if (z == 3) {
      m_emit(s, orig, u & 5, 0);
      m_emit(s, orig, u & 10, 0);
    } else {
      m_emit(s, orig, u & 10, 0);
      m_emit(s, orig, u & 5, 0);
    }
    if (orig) s.origin_passed = 1;
  } else if (z == 1 || z == 8) {
    s.pend = (uint8_t)z;
    s.pend_orig = (uint8_t)(orig ? 1 : 0);
  } else {
    m_emit(s, orig, u, L);
    if (orig) s.origin_passed = 1;
  }
}

static MSt feed_minus(MSt s, int b, int w, int idx, int& delta) {
  delta = 0;
  if (s.phase == 1) return s;
  b &= 15;
  w &= 15;
  if (!s.has_prev) {
    s.has_prev = 1;
    s.pb = (uint8_t)b;
    s.pw = (uint8_t)w;
    s.pidx = (uint8_t)idx;
    return s;
  }
  int cb = colour_of(s.pb, -1, s.law_g);
  int cn = colour_of(b, -1, s.law_g);
  int u = (cb & 5) | (cn & 10);
  int L = (s.pw & 5) | (w & 10);
  int orig = (s.pidx == 1);
  m_process_node(s, orig, u, L);
  s.pb = (uint8_t)b;
  s.pw = (uint8_t)w;
  s.pidx = (uint8_t)idx;
  delta = m_score_ready(s);
  m_finish_if_done(s);
  // Before the origin is passed, only the last symbol can become a gate.
  if (!s.origin_passed && s.n > 1) {
    s.o[0] = s.o[s.n - 1];
    s.u[0] = s.u[s.n - 1];
    s.L[0] = s.L[s.n - 1];
    s.n = 1;
  }
  return s;
}

static int m_close_score(MSt& s) {
  // Flush a pending node: no partner, so it is a pass.
  if (s.pend) {
    m_emit(s, s.pend_orig, s.pend, 0);
    if (s.pend_orig) s.origin_passed = 1;
    s.pend = 0;
  }
  if (!s.n) return 0;
  int lows[8];
  for (int i = 0; i < s.n; i++) lows[i] = s.L[i];
  int shifted[8], col[8], ps[8];
  int n = s.n;
  for (int i = 0; i < n; i++) {
    if (0 < i && i < n - 1) shifted[i] = d_minus_at(lows[i - 1], lows[i], lows[i + 1]);
    else shifted[i] = lows[i];
    col[i] = colour_of(s.u[i], -1, s.law_g);
  }
  for (int i = 0; i + 1 < n; i++) ps[i] = p_minus_pair(col[i], shifted[i], col[i + 1], shifted[i + 1]);
  int delta = 0;
  for (int i = 0; i < n; i++) {
    if (!s.o[i]) continue;
    int p = (i + 1 < n) ? ps[i] : -1;
    int nxt = (i + 2 < n) ? ps[i + 1] : -1;
    // Match the batch: a missing p is not a split. branch_of(-1, ...) is 0
    // only if we don't pass a real nibble. Use a sentinel outside {1,2,3,4,8,12}.
    if (i + 1 >= n) continue;
    int nxtv = (i + 1 < n - 1) ? ps[i + 1] : -999;
    delta += branch_of(p, nxtv);
  }
  s.phase = 1;
  s.n = 0;
  return delta;
}

static int eval_minus(int sites[6][2], int law_g) {
  MSt s;
  s.law_g = law_g;
  int total = 0, d = 0;
  for (int i = 0; i < 6; i++) {
    s = feed_minus(s, sites[i][0], sites[i][1], i, d);
    total += d;
  }
  if (s.phase != 1) total += m_close_score(s);
  return total;
}

static int batch_minus(int sites[6][2], int law_g) {
  int coloured[6];
  for (int i = 0; i < 6; i++) coloured[i] = colour_of(sites[i][0], -1, law_g);
  struct Node {
    int idx, u, t;
  };
  Node nodes[5];
  for (int i = 0; i < 5; i++) {
    nodes[i].idx = i;
    nodes[i].u = (coloured[i] & 5) | (coloured[i + 1] & 10);
    nodes[i].t = (sites[i][1] & 5) | (sites[i + 1][1] & 10);
  }
  struct SymB {
    int idx, u, L;
  };
  SymB sym[12];
  int m = 0;
  for (int i = 0; i < 5;) {
    int u = nodes[i].u, t = nodes[i].t;
    int z = t ? -1 : (u & 15);
    int zn = -1;
    if (i + 1 < 5 && !nodes[i + 1].t) zn = nodes[i + 1].u & 15;
    if (z == 3 || z == 12) {
      if (z == 3) {
        sym[m++] = {nodes[i].idx, u & 5, 0};
        sym[m++] = {nodes[i].idx, u & 10, 0};
      } else {
        sym[m++] = {nodes[i].idx, u & 10, 0};
        sym[m++] = {nodes[i].idx, u & 5, 0};
      }
      i++;
    } else if (i + 1 < 5 && ((z == 1 && zn == 2) || (z == 8 && zn == 4))) {
      sym[m++] = {nodes[i].idx, (u | nodes[i + 1].u) & 15, 0};
      i += 2;
    } else {
      sym[m++] = {nodes[i].idx, u & 15, t & 15};
      i++;
    }
  }
  int lows[12], shifted[12], col[12], ps[12];
  for (int i = 0; i < m; i++) lows[i] = sym[i].L;
  for (int i = 0; i < m; i++) {
    if (0 < i && i < m - 1) shifted[i] = d_minus_at(lows[i - 1], lows[i], lows[i + 1]);
    else shifted[i] = lows[i];
    col[i] = colour_of(sym[i].u, -1, law_g);
  }
  for (int i = 0; i + 1 < m; i++) ps[i] = p_minus_pair(col[i], shifted[i], col[i + 1], shifted[i + 1]);
  int total = 0;
  for (int i = 0; i < m; i++) {
    if (sym[i].idx != 1) continue;
    if (i + 1 >= m) continue;
    int nxt = (i + 1 < m - 1) ? ps[i + 1] : -999;
    total += branch_of(ps[i], nxt);
  }
  return total;
}

// ---------------------------------------------------------------------------
// Checks and the transfer.
// ---------------------------------------------------------------------------

static uint64_t rng_state = 0x123456789abcdefull;
static uint64_t rng() {
  rng_state = rng_state * 6364136223846793005ull + 1;
  return rng_state;
}

static int check_witness() {
  int wit[6][2] = {{0, 0}, {0, 0}, {8, 0}, {4, 0}, {8, 0}, {4, 0}};
  int bad = 0;
  if (eval_plus(wit, 1) != 0 || eval_plus(wit, 0) != 0) bad++;
  if (batch_plus(wit, 1) != 0 || batch_plus(wit, 0) != 0) bad++;
  wit[5][0] = 5;
  if (eval_plus(wit, 1) != -1 || eval_plus(wit, 0) != -1) bad++;
  if (batch_plus(wit, 1) != -1 || batch_plus(wit, 0) != -1) bad++;
  if (eval_minus(wit, 0) != 0 || eval_minus(wit, 1) != 0) bad++;
  // Windows whose charges were computed by the independent Python stream.
  struct Case {
    int s[6][2];
    int sp, gp, sm, gm;
  };
  Case cases[] = {
      {{{12, 0}, {4, 0}, {8, 0}, {8, 3}, {2, 0}, {0, 0}}, 0, 0, 1, 1},
      {{{12, 0}, {4, 10}, {3, 0}, {8, 0}, {3, 11}, {12, 15}}, 0, 0, 1, 0},
      {{{8, 0}, {4, 0}, {1, 0}, {8, 0}, {0, 0}, {4, 1}}, 0, 0, 1, 0},
      {{{0, 8}, {3, 0}, {2, 0}, {8, 0}, {1, 0}, {8, 0}}, 0, 0, 0, 1},
      {{{0, 0}, {3, 0}, {1, 0}, {2, 0}, {0, 0}, {0, 0}}, 1, 1, 0, 0},
  };
  for (auto const& c : cases) {
    int sites[6][2];
    for (int i = 0; i < 6; i++) {
      sites[i][0] = c.s[i][0];
      sites[i][1] = c.s[i][1];
    }
    if (eval_plus(sites, 0) != c.sp || batch_plus(sites, 0) != c.sp) bad++;
    if (eval_plus(sites, 1) != c.gp || batch_plus(sites, 1) != c.gp) bad++;
    if (eval_minus(sites, 0) != c.sm || batch_minus(sites, 0) != c.sm) bad++;
    if (eval_minus(sites, 1) != c.gm || batch_minus(sites, 1) != c.gm) bad++;
  }
  std::printf("witness mismatches %d\n", bad);
  return bad;
}

static int check_agree(int trials) {
  int bad = 0;
  int alphabet[] = {0, 1, 2, 3, 4, 8, 12};
  long seen = 0;
  for (int t = 0; t < trials; t++) {
    int sites[6][2];
    for (int i = 0; i < 6; i++) {
      if ((rng() & 3) == 0) {
        sites[i][0] = alphabet[rng() % 7];
        sites[i][1] = (rng() & 1) ? 3 : 0;
      } else {
        sites[i][0] = (int)(rng() & 15);
        sites[i][1] = (int)(rng() & 15);
      }
    }
    for (int law = 0; law < 2; law++) {
      int ep = eval_plus(sites, law), bp = batch_plus(sites, law);
      int em = eval_minus(sites, law), bm = batch_minus(sites, law);
      if (ep != bp || em != bm) {
        bad++;
        if (bad <= 3) {
          std::printf("disagree law %d plus %d/%d minus %d/%d\n", law, ep, bp, em, bm);
          for (int i = 0; i < 6; i++) std::printf("  %d %d\n", sites[i][0], sites[i][1]);
        }
      }
    }
  }
  // The 14^6 skeleton was compared once (7 529 536 windows, 0 disagreements).
  // Repeat it only when GF_SKELETON=1; the random sample stays on every run.
  if (std::getenv("GF_SKELETON")) {
  for (int a0 = 0; a0 < 14 && bad <= 20; a0++)
    for (int a1 = 0; a1 < 14; a1++)
      for (int a2 = 0; a2 < 14; a2++)
        for (int a3 = 0; a3 < 14; a3++)
          for (int a4 = 0; a4 < 14; a4++)
            for (int a5 = 0; a5 < 14; a5++) {
              int code[6] = {a0, a1, a2, a3, a4, a5};
              int sites[6][2];
              for (int i = 0; i < 6; i++) {
                sites[i][0] = alphabet[code[i] % 7];
                sites[i][1] = (code[i] / 7) ? 3 : 0;
              }
              for (int law = 0; law < 2; law++) {
                if (eval_plus(sites, law) != batch_plus(sites, law) ||
                    eval_minus(sites, law) != batch_minus(sites, law)) {
                  bad++;
                  if (bad <= 3) {
                    std::printf("skeleton disagree\n");
                    for (int i = 0; i < 6; i++) std::printf("  %d %d\n", sites[i][0], sites[i][1]);
                  }
                }
              }
              seen++;
              if (bad > 20) break;
            }
  }
  std::printf("agree checked %ld bad %d\n", seen + trials, bad);
  return bad;
}

using PMap = std::unordered_map<uint64_t, Acc>;

static void acc_add(Acc& dst, Acc const& src, int dS, int dG) {
  add_shift(dst.s, src.s, dS);
  add_shift(dst.g, src.g, dG);
}

static void run_plus() {
  PMap cur, nxt;
  {
    PSt s;
    Acc a;
    a.s[OFF] = 1;
    a.g[OFF] = 1;
    cur[pack_p(s)] = a;
  }
  for (int layer = 0; layer < 6; layer++) {
    nxt.clear();
    nxt.reserve(cur.size() * 2 + 8);
    int origin = layer == 1;
    for (auto const& kv : cur) {
      // Unpack by replaying is unnecessary: feed needs the struct.
      // Store struct fields in the key; unpack here.
      PSt base;
      uint64_t key = kv.first;
      if (key == 1) {
        base.phase = 4;
      } else if (key == 2) {
        base.phase = 0;
      } else {
        base.phase = (uint8_t)(key >> 56);
        base.has = (uint8_t)((key >> 52) & 1);
        base.b = (uint8_t)((key >> 48) & 15);
        base.w = (uint8_t)((key >> 44) & 15);
        base.gate = (uint8_t)((key >> 43) & 1);
        base.n = (uint8_t)((key >> 40) & 3);
        for (int i = 0; i < base.n; i++) {
          base.o[i] = (uint8_t)((key >> (20 * i)) & 1);
          base.u[i] = (uint8_t)((key >> (4 + 20 * i)) & 15);
          base.L[i] = (uint8_t)((key >> (8 + 20 * i)) & 15);
        }
      }
      for (int code = 0; code < 256; code++) {
        int dS, dG;
        PSt ns = feed_plus(base, code >> 4, code & 15, origin, dS, dG);
        Acc& dest = nxt[pack_p(ns)];
        acc_add(dest, kv.second, dS, dG);
      }
    }
    cur.swap(nxt);
    uint64_t ways = 0;
    for (auto const& kv : cur)
      for (int i = 0; i < BINS; i++) ways += kv.second.s[i];
    std::printf("plus layer %d states %zu ways %llu\n", layer, cur.size(),
                (unsigned long long)ways);
    std::fflush(stdout);
    if (ways != (1ull << (8 * (layer + 1)))) {
      std::fprintf(stderr, "plus ways mismatch\n");
      std::exit(1);
    }
  }
  // Seventh-site dependence of the closed charge, over every reached state.
  long diffs = 0;
  for (auto const& kv : cur) {
    PSt base;
    uint64_t key = kv.first;
    if (key == 1) continue;
    if (key == 2) base.phase = 0;
    else {
      base.phase = (uint8_t)(key >> 56);
      base.has = (uint8_t)((key >> 52) & 1);
      base.b = (uint8_t)((key >> 48) & 15);
      base.w = (uint8_t)((key >> 44) & 15);
      base.gate = (uint8_t)((key >> 43) & 1);
      base.n = (uint8_t)((key >> 40) & 3);
      for (int i = 0; i < base.n; i++) {
        base.o[i] = (uint8_t)((key >> (20 * i)) & 1);
        base.u[i] = (uint8_t)((key >> (4 + 20 * i)) & 15);
        base.L[i] = (uint8_t)((key >> (8 + 20 * i)) & 15);
      }
    }
    int cS, cG;
    close_plus(base, cS, cG);
    for (int code = 0; code < 256; code++) {
      int aS, aG, bS, bG;
      PSt ns = feed_plus(base, code >> 4, code & 15, 0, aS, aG);
      close_plus(ns, bS, bG);
      if (aS + bS != cS || aG + bG != cG) {
        diffs++;
        break;
      }
    }
  }
  std::printf("plus seventh-site diffs %ld\n", diffs);

  Acc total{};
  for (auto& kv : cur) {
    PSt base;
    uint64_t key = kv.first;
    if (key == 1) base.phase = 4;
    else if (key == 2) base.phase = 0;
    else {
      base.phase = (uint8_t)(key >> 56);
      base.has = (uint8_t)((key >> 52) & 1);
      base.b = (uint8_t)((key >> 48) & 15);
      base.w = (uint8_t)((key >> 44) & 15);
      base.gate = (uint8_t)((key >> 43) & 1);
      base.n = (uint8_t)((key >> 40) & 3);
      for (int i = 0; i < base.n; i++) {
        base.o[i] = (uint8_t)((key >> (20 * i)) & 1);
        base.u[i] = (uint8_t)((key >> (4 + 20 * i)) & 15);
        base.L[i] = (uint8_t)((key >> (8 + 20 * i)) & 15);
      }
    }
    int dS, dG;
    close_plus(base, dS, dG);
    acc_add(total, kv.second, dS, dG);
  }
  std::printf("PLUS hist charge countS countG\n");
  int64_t sumS = 0, sumG = 0;
  uint64_t ways = 0;
  for (int i = 0; i < BINS; i++) {
    int k = i - OFF;
    std::printf("%d %llu %llu\n", k, (unsigned long long)total.s[i], (unsigned long long)total.g[i]);
    sumS += (int64_t)k * (int64_t)total.s[i];
    sumG += (int64_t)k * (int64_t)total.g[i];
    ways += total.s[i];
  }
  std::printf("plus ways %llu\nsumS %lld\nsumG %lld\n", (unsigned long long)ways, (long long)sumS,
              (long long)sumG);
  std::fflush(stdout);
}

using MMap = std::unordered_map<MK, Acc, MKHash>;

static MSt unpack_m_from_fields(MSt const& s) { return s; }

// The minus transfer keeps the struct in parallel with the key by encoding
// every field. Unpacking has to invert pack_m. To avoid a fragile invert,
// the transfer stores the struct itself.
struct MAcc {
  MSt st;
  Acc acc;
};

static void run_minus(int law_g) {
  // One fixed left-hand site per shard. States that descend from different
  // left sites never meet, and a single shard stays inside memory.
  struct Slot {
    Acc acc;
    MSt st;
  };
  Acc grand{};
  long diffs = 0;
  size_t max_states = 0;
  for (int code0 = 0; code0 < 256; code0++) {
    std::unordered_map<MK, Slot, MKHash> cur, nxt;
    {
      MSt s;
      s.law_g = law_g;
      int d = 0;
      s = feed_minus(s, code0 >> 4, code0 & 15, 0, d);
      Slot sl;
      sl.st = s;
      sl.acc.s[OFF + d] = 1;
      cur[pack_m(s)] = sl;
    }
    for (int layer = 1; layer < 6; layer++) {
      nxt.clear();
      nxt.reserve(cur.size() * 2 + 8);
      for (auto const& kv : cur) {
        MSt base = kv.second.st;
        base.law_g = law_g;
        for (int code = 0; code < 256; code++) {
          int d = 0;
          MSt ns = feed_minus(base, code >> 4, code & 15, layer, d);
          ns.law_g = law_g;
          Slot& dest = nxt[pack_m(ns)];
          bool empty = true;
          for (int i = 0; i < BINS; i++)
            if (dest.acc.s[i]) empty = false;
          if (empty) dest.st = ns;
          add_shift(dest.acc.s, kv.second.acc.s, d);
        }
      }
      cur.swap(nxt);
      uint64_t ways = 0;
      for (auto const& kv : cur)
        for (int i = 0; i < BINS; i++) ways += kv.second.acc.s[i];
      if (ways != (1ull << (8 * layer))) {
        std::fprintf(stderr, "minus ways mismatch law %d shard %d layer %d ways %llu\n", law_g, code0,
                     layer, (unsigned long long)ways);
        std::exit(1);
      }
      if (cur.size() > max_states) max_states = cur.size();
      if (cur.size() > 4000000) {
        std::fprintf(stderr, "minus shard cap law %d shard %d layer %d states %zu\n", law_g, code0, layer,
                     cur.size());
        std::exit(2);
      }
    }
    for (auto const& kv : cur) {
      if (kv.second.st.phase == 1) continue;
      MSt base = kv.second.st;
      MSt closed = base;
      int c = m_close_score(closed);
      for (int code = 0; code < 256; code++) {
        int a = 0;
        MSt ns = feed_minus(base, code >> 4, code & 15, 6, a);
        int b = 0;
        if (ns.phase != 1) b = m_close_score(ns);
        if (a + b != c) {
          diffs++;
          break;
        }
      }
    }
    for (auto& kv : cur) {
      MSt base = kv.second.st;
      int d = 0;
      if (base.phase != 1) d = m_close_score(base);
      add_shift(grand.s, kv.second.acc.s, d);
    }
    if ((code0 & 15) == 15) {
      std::printf("minus law %d shard %d max_states %zu\n", law_g, code0, max_states);
      std::fflush(stdout);
    }
  }
  std::printf("minus law %d seventh-site diffs %ld\n", law_g, diffs);
  std::printf("MINUS law %d hist\n", law_g);
  int64_t sum = 0;
  uint64_t ways = 0;
  for (int i = 0; i < BINS; i++) {
    int k = i - OFF;
    std::printf("%d %llu\n", k, (unsigned long long)grand.s[i]);
    sum += (int64_t)k * (int64_t)grand.s[i];
    ways += grand.s[i];
  }
  std::printf("minus law %d ways %llu sum %lld\n", law_g, (unsigned long long)ways, (long long)sum);
  std::fflush(stdout);
}

int main(int argc, char** argv) {
  build_tables();
  for (int z = 0; z < 2; z++) {
    int c[4] = {2 + 8 * z, 1 + 4 * z, 9 + 4 * z, 6 + 8 * z};
    for (int j = 0; j < 4; j++) {
      if (!HAS_DR[c[j]] || DR[c[j]] != c[(j + 1) & 3]) {
        std::fprintf(stderr, "DR table\n");
        return 1;
      }
    }
  }
  if (check_witness()) return 1;
  if (check_agree(3000)) return 1;
  if (argc > 2 || (argc == 2 && std::strcmp(argv[1], "plus"))) {
    std::fprintf(stderr, "Only plus is supported. Use minus_ring.cc for the negative ray.\n");
    return 2;
  }
  run_plus();
  return 0;
}
