// Count or write out the spanning trees all of whose leaves are in P (the tips): the LR trees. Called from python/acute/lr_count.py.
// A vertex of negative curvature cannot be a leaf of the cut tree of an edge unfolding (as a leaf, the faces around it wrap by more than 360 degrees and overlap).
// So in a shape where every vertex other than the tips has negative curvature, the edge unfoldings without overlap are LR trees.
// Usage: lr_count         only the number
//        lr_count list    one tree per line (the n-1 input numbers of its edges, in increasing order)
//        lr_count bin     n-1 bytes per tree (the same numbers as list)
// Input (standard input): n ne / edges (u v) x ne / |P| and the vertices of P / the cap (it stops at that many trees)
#include <cstdio>
#include <cstring>
using namespace std;
int n, ne, eu[128], ev[128]; bool inP[64];
int st[128]; // 0 undecided 1 in 2 out
int degIn[64], degAv[64]; // in, in+undecided
long long cnt = 0, cap;
int uf[64];
int mode = 0; // 0 only the number, 1 list, 2 bin
int fnd(int x) { while (uf[x] != x) x = uf[x]; return x; }
bool connectedAvail() {
    int p[64]; for (int i = 0; i < n; i++) p[i] = i;
    auto f = [&](int x) { while (p[x] != x) x = p[x] = p[p[x]]; return x; };
    int comp = n;
    for (int e = 0; e < ne; e++) if (st[e] != 2) { int a = f(eu[e]), b = f(ev[e]); if (a != b) { p[a] = b; comp--; } }
    return comp == 1;
}
// Write out the current tree (the edges with st[e] == 1; edges not yet decided are not included)
void emit() {
    if (mode == 1) {
        bool first = true;
        for (int e = 0; e < ne; e++) if (st[e] == 1) { printf(first ? "%d" : " %d", e); first = false; }
        putchar('\n');
    } else if (mode == 2) {
        unsigned char buf[64]; int k = 0;
        for (int e = 0; e < ne; e++) if (st[e] == 1) buf[k++] = (unsigned char)e;
        fwrite(buf, 1, k, stdout);
    }
}
void rec(int e, int nin) {
    if (cnt >= cap) return;
    if (nin == n - 1) {
        for (int v = 0; v < n; v++) if (!inP[v] && degIn[v] < 2) return;
        cnt++; emit(); return;
    }
    if (e == ne) return;
    if (ne - e < n - 1 - nin) return;
    int a = eu[e], b = ev[e];
    // include
    int ra = fnd(a), rb = fnd(b);
    if (ra != rb) {
        st[e] = 1; degIn[a]++; degIn[b]++; uf[ra] = rb;
        rec(e + 1, nin + 1);
        uf[ra] = ra; degIn[a]--; degIn[b]--; st[e] = 0;
    }
    // exclude
    st[e] = 2; degAv[a]--; degAv[b]--;
    bool ok = degAv[a] >= (inP[a] ? 1 : 2) && degAv[b] >= (inP[b] ? 1 : 2);
    if (ok && (e % 4 == 0) ) ok = connectedAvail();
    if (ok) rec(e + 1, nin);
    degAv[a]++; degAv[b]++; st[e] = 0;
}
int main(int argc, char** argv) {
    if (argc > 1 && !strcmp(argv[1], "list")) mode = 1;
    else if (argc > 1 && !strcmp(argv[1], "bin")) mode = 2;
    else if (argc > 1) { fprintf(stderr, "usage: lr_count [list|bin]\n"); return 2; }
    if (scanf("%d %d", &n, &ne) != 2 || n > 64 || ne > 128) { fprintf(stderr, "bad input\n"); return 2; }
    for (int e = 0; e < ne; e++) if (scanf("%d %d", &eu[e], &ev[e]) != 2) return 2;
    int np; if (scanf("%d", &np) != 1) return 2;
    for (int i = 0; i < np; i++) { int v; if (scanf("%d", &v) != 1) return 2; inP[v] = true; }
    if (scanf("%lld", &cap) != 1) cap = 1LL << 62;
    static char obuf[1 << 20]; setvbuf(stdout, obuf, _IOFBF, sizeof obuf);
    for (int i = 0; i < n; i++) uf[i] = i;
    for (int e = 0; e < ne; e++) { degAv[eu[e]]++; degAv[ev[e]]++; }
    rec(0, 0);
    if (mode == 0) printf("%lld\n", cnt);
}
