// Section 17. Read the basis and alternating form produced by rotation.py.
// For each block, orbit() extends the flag, evaluate() imposes the two marks,
// and Affine sums over commutator functionals. The fifth output is the residue.
#include <bits/stdc++.h>
using namespace std;
using B = unsigned char;
using Z = long long;
constexpr int D = 8, H = D * D, T = D * (D - 1) / 2 + 2;
int q, p, d, id, n;
B addt[9][9], mul[9][9], inv[9], negateF[9], phase[H][H];
int bitSign(int e) { return (e % 2) ? -1 : 1; }

// A field element a + b*x is stored as a + p*b. Use x^2+x+1 in
// characteristic two and x^2+1 in characteristic three.
void field() {
  assert(q == 4 || q == 9);
  p = q == 4 ? 2 : 3;
  for (int x = 0; x < q; x++)
    for (int y = 0; y < q; y++) {
      int a = x % p, b = x / p, c = y % p, e = y / p;
      int u = a * c - b * e, v = b * c + a * e - (q == 4 ? b * e : 0);
      addt[x][y] = (a + c) % p + ((b + e) % p) * p;
      mul[x][y] = (u + q) % p + ((v + q) % p) * p;
      if (!addt[x][y])
        negateF[x] = y;
      if (mul[x][y] == 1)
        inv[x] = y;
    }
  for (int i = 1; i < q; i++)
    assert(mul[i][inv[i]] == 1);
}
template <int N> struct Vec {
  B a[N];
  B &operator[](int i) {
    if (unsigned(i) >= N)
      abort();
    return a[i];
  }
  void ax(const Vec &v, B b, int k, int start = 0) {
    assert(0 <= start && start <= k && k <= N);
    if (b)
      for (int j = start; j < k; j++)
        a[j] = addt[a[j]][mul[b][v.a[j]]];
  }
  void scale(B b, int k) {
    assert(0 <= k && k <= N);
    for (int i = 0; i < k; i++)
      a[i] = mul[b][a[i]];
  }
};
struct M {
  B a[D][D];
  Vec<H> co;
  void ax(const M &v, B b) {
    if (b) {
      for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++)
          a[i][j] = addt[a[i][j]][mul[b][v.a[i][j]]];
      co.ax(v.co, b, n);
    }
  }
};
using Alg = vector<M>;

// Intersect A with the kernel of the (i,j) entry. Carry basis coordinates
// along with each matrix so that we can recover the original form.
void impose(Alg &A, int i, int j) {
  int k = 0;
  for (; k < int(A.size()) && !A[k].a[i][j]; k++)
    ;
  if (k == int(A.size()))
    return;
  swap(A[k], A.back());
  auto &b = A.back();
  for (int l = k; l + 1 < int(A.size()); ++l)
    if (A[l].a[i][j])
      A[l].ax(b, negateF[mul[A[l].a[i][j]][inv[b.a[i][j]]]]);
  A.pop_back();
}
struct Form {
  Vec<T> a[T];
};
Z nodes, limit = 50000000, orbits, flags, tests;
int maxR = 0;
// Integrate the commutator functional modulo the affine coadjoint action.
struct Affine {
  // Current flag has t strict basis elements. The first m span V intersect n^2.
  int t, m;
  Form f, b[T];
  Vec<T> r[T];
  struct Edge {
    B x, y, v;
  };
  int nb[T];
  Edge edges[T][T * T / 2];
  bool none(int j) {
    if (!nb[j])
      return true;
    int l = j + 1;
    Form g;
    for (int i = l; i < t; i++)
      g.a[i] = b[j].a[i];
    for (int i = l; i < t; i++)
      if (r[i][i]) {
        for (int k = l; k < t; k++)
          if (g.a[k][i])
            g.a[k].ax(r[i], negateF[g.a[k][i]], t, i);
      }
    for (int i = l; i < t; i++) {
      if (!r[i][i]) {
        for (int k = l; k < t; k++)
          if (g.a[i][k])
            return false;
      } else
        for (int k = i + 1; k < t; k++)
          if (r[i][k])
            g.a[k].ax(g.a[i], negateF[r[i][k]], t, l);
    }
    return true;
  }
  // The first w span the common kernel of the two marked functionals.
  int w;
  int descend(int j) {
    if (j == m && ++nodes > limit)
      throw 1;
    if (j == w) {
      if (w == t - 1 || r[w][w])
        return -2;
      auto v = f.a[w];
      for (int i = 0; i < t; i++)
        if (v[i]) {
          if (!r[i][i])
            return 2;
          v.ax(r[i], negateF[v[i]], t, i);
        }
      return 0;
    }
    auto v = f.a[j];
    for (int i = 0; i < t; i++)
      if (v[i]) {
        if (!r[i][i]) {
          if (i == t - 1 || (i == w && !v[t - 1]))
            return 0;
          if (v[i] != 1)
            v.scale(inv[v[i]], t);
          r[i] = v;
          int z = descend(j + 1);
          r[i][i] = 0;
          return z;
        }
        v.ax(r[i], negateF[v[i]], t, i);
      }
    if (j >= m || none(j))
      return descend(j + 1);
    int z = 0;
    for (int k = 0; k < q; k++) {
      z += descend(j + 1);
      const B delta = addt[negateF[k]][(k + 1) % q];
      for (int i = 0; i < nb[j]; i++) {
        auto h = edges[j][i];
        B a = addt[f.a[h.x][h.y]][mul[delta][h.v]];
        f.a[h.x][h.y] = a;
        f.a[h.y][h.x] = negateF[a];
      }
    }
    return -z % 5;
  }
  int run(Alg &a) {
    t = a.size();
    assert(t + 2 <= T);
    int ix[T], iy[T];
    int l = 0;
    m = 0;
    for (int h = 1; h < d; h++)
      for (int i = 0; i + h < d; i++) {
        int k = l;
        while (k < t && !a[k].a[i][i + h])
          ++k;
        if (k == t)
          continue;
        swap(a[k], a[l]);
        int iv = inv[a[l].a[i][i + h]];
        for (k = l + 1; k < t; k++) {
          int v = negateF[mul[iv][a[k].a[i][i + h]]];
          if (v)
            a[k].ax(a[l], v);
        }
        ix[t - l - 1] = i;
        iy[t - l - 1] = i + h;
        if (h >= 2)
          ++m;
        ++l;
      }
    assert(l == t);
    reverse(a.begin(), a.end());
    w = t;
    for (int i : {0, 2}) {
      int k = m;
      while (k < w && !a[k].a[i][i + 1])
        ++k;
      if (k == w)
        continue;
      swap(a[k], a[--w]);
      int iv = inv[a[w].a[i][i + 1]];
      for (int s = m; s < t; s++)
        if (s != w && a[s].a[i][i + 1])
          a[s].ax(a[w], negateF[mul[iv][a[s].a[i][i + 1]]]);
    }
    assert(t - w == 1 || t - w == 2);
    for (int i = 0; i < t; i++) {
      r[i][i] = 0;
      f.a[i][i] = 0;
    }
    for (int i = 0; i < m; i++)
      nb[i] = 0;

    for (int i = 0; i < t; i++) {
      Vec<H> v{};
      for (int j = 0; j < n; j++)
        if (a[i].co[j])
          for (int k = 0; k < n; k++)
            v[k] = addt[v[k]][mul[a[i].co[j]][phase[j][k]]];
      for (int j = i + 1; j < t; j++) {
        int w = 0;
        for (int k = 0; k < n; k++)
          w = addt[w][mul[v[k]][a[j].co[k]]];
        f.a[i][j] = w;
        f.a[j][i] = negateF[w];
        for (int k = min(m, i) - 1; k >= 0; k--) {
          int h = ix[k], u = iy[k], z = 0;
          for (int s = h + 1; s < u; s++) {
            z = addt[z][mul[a[i].a[h][s]][a[j].a[s][u]]];
            z = addt[z][negateF[mul[a[j].a[h][s]][a[i].a[s][u]]]];
          }
          for (int s = k + 1; s < min(m, i); s++)
            z = addt[z][negateF[mul[b[s].a[i][j]][a[s].a[h][u]]]];
          z = mul[z][inv[a[k].a[h][u]]];
          b[k].a[i][i] = b[k].a[j][j] = 0;
          if (z)
            edges[k][nb[k]++] = {B(i), B(j), B(z)};
          b[k].a[i][j] = z;
          b[k].a[j][i] = negateF[z];
        }
      }
    }
    maxR = max(maxR, m);
    return descend(0);
  }
};

int evaluate(Alg V) {
  ++flags;
  int e = V.size();
  for (int i = 0; i < d; i++)
    impose(V, i, i);
  e -= V.size();
  Alg I = V, J = V;
  impose(I, 0, 1);
  impose(J, 2, 3);
  if (I.size() == V.size() || J.size() == V.size())
    return 0;
  Alg W = I;
  impose(W, 2, 3);
  ++tests;
  int w = 2 * bitSign(V.size());
  for (int j = 0; j < (d - 2 - e + 4 * d) % 4; j++)
    w = w * 3 % 5;
  static Affine res;
  return res.run(V) * w % 5;
}
using L = Vec<D>;
// The reduced basis of the cyclic subspace A*u in the quotient
// identifies the orbit. A full quotient needs no stored basis.
string key(const Alg &A, int h, L u) {
  L r[D]{};
  int rank = 0;
  for (auto &M : A) {
    L v{};
    for (int i = h; i < d; i++)
      for (int j = h; j < d; j++)
        v[i] = addt[v[i]][mul[M.a[i][j]][u[j]]];
    for (int i = h; i < d; i++)
      if (v[i]) {
        if (!r[i][i]) {
          v.scale(inv[v[i]], d);
          r[i] = v;
          rank++;
          break;
        }
        v.ax(r[i], negateF[v[i]], d, i);
      }
    if (rank == d - h)
      return "all";
  }
  for (int j = d - 1; j >= h; j--)
    if (r[j][j])
      for (int i = h; i < j; i++)
        if (r[i][j])
          r[i].ax(r[j], negateF[r[i][j]], d, j);
  return string((char *)r, sizeof r);
}

// Choose one normalized vector per projective line and keep one line
// per orbit. Move it to position h before updating the stabilizer.
int orbit(const Alg &A, int h) {
  if (h >= d - 1)
    return evaluate(A);
  int sum = 0;
  unordered_set<string> seen;
  for (int j = d - 1, last = 1; j >= h; j--, last *= q) {
    for (int k = 0; k < last; k++) {
      if (++orbits > limit)
        throw 1;
      L z{};
      z[j] = 1;
      for (int r = j + 1, u = k; r < d; r++, u /= q)
        z[r] = u % q;
      if (!seen.insert(key(A, h, z)).second)
        continue;
      Alg a = A;
      for (auto &M : a) {
        for (int r = 0; r < d; r++)
          swap(M.a[r][j], M.a[r][h]);
        for (int r = 0; r < d; r++)
          swap(M.a[j][r], M.a[h][r]);
        for (int i = j + 1; i < d; i++)
          if (z[i]) {
            for (int r = 0; r < d; r++)
              M.a[r][h] = addt[M.a[r][h]][mul[z[i]][M.a[r][i]]];
            for (int r = 0; r < d; r++)
              M.a[i][r] = addt[M.a[i][r]][mul[negateF[z[i]]][M.a[h][r]]];
          }
      }
      for (int i = h + 1; i < d; i++)
        impose(a, i, h);
      if (h == 1 || h == 3) {
        Alg x = a;
        for (int i = 0; i <= h; i++)
          impose(x, i, i);
        if (none_of(x.begin(), x.end(), [&](auto &M) { return M.a[h - 1][h]; }))
          continue;
      }
      sum = (sum + orbit(a, h + 1)) % 5;
    }
  }
  return sum;
}
int read() {
  int x;
  cin >> x;
  assert(cin && x >= 0 && x < q);
  return x;
}
int main(int ac, char **av) {
  if (ac > 1)
    limit = stoll(av[1]);
  while (cin >> q >> d >> id >> n) {
    assert(d >= 4 && d <= D && n > 0 && n <= d * d);
    field();
    Alg A(n);
    for (int i = 0; i < n; i++) {
      auto &m = A[i];
      m.co[i] = 1;
      for (int j = 0; j < d; j++)
        for (int k = 0; k < d; k++)
          m.a[j][k] = read();
      for (int j = 0; j < n; j++)
        phase[i][j] = read();
    }
    for (int i = 0; i < n; i++)
      for (int j = 0; j <= i; j++) {
        assert(!addt[phase[i][j]][phase[j][i]]);
        if (i == j)
          assert(!phase[i][j]);
      }
    if (ac > 2 && id != atoi(av[2]))
      continue;
    nodes = orbits = flags = tests = maxR = 0;
    auto start = clock();
    int result = -1;
    try {
      result = (orbit(A, 0) % 5 + 5) % 5;
    } catch (int) {
    }
    cout << q << " " << d << " " << id << " " << n << " " << result << " " << orbits << " "
         << flags << " " << tests << " " << nodes << " " << maxR << " "
         << (clock() - start) / double(CLOCKS_PER_SEC) << endl;
  }
  assert(cin.eof());
}
