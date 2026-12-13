// Independent minor evaluations over F_101. Called by verify_long_site_slice.py.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>

constexpr int p = 101;
using Row = std::vector<int32_t>;

int main() {
    int32_t header[3];
    if (!std::cin.read(reinterpret_cast<char *>(header), sizeof(header))) return 1;
    const auto [count, size, target] = header;
    if (count < 1 || count > 30000 || size < 1 || size > 16 ||
        target < 1 || target > count) return 1;
    std::vector<unsigned char> y(256 * count);
    if (!std::cin.read(reinterpret_cast<char *>(y.data()), y.size()) ||
        *std::max_element(y.begin(), y.end()) >= p) return 1;
    int inv[p] = {};
    for (int i = 1; i < p; ++i)
        for (int j = 1; j < p; ++j)
            if (i * j % p == 1) inv[i] = j;
    std::mt19937 gen(1337);
    std::vector<Row> basis(count);
    int rank = 0;
    for (int m = 0; m < target + 100 && rank < target; ++m) {
        int u[16], v[16];
        std::iota(u, u + 16, 0);
        std::iota(v, v + 16, 0);
        std::shuffle(u, u + 16, gen);
        std::shuffle(v, v + 16, gen);
        Row a(count);
        for (int r = 0; r < count; ++r) {
            int A[16][16] = {};
            for (int i = 0; i < size; ++i)
                for (int j = 0; j < size; ++j)
                    A[i][j] = y[256*r + 16*u[i] + v[j]];
            int d = 1;
            for (int i = 0; i < size; ++i) {
                int k = i;
                while (k < size && !A[k][i]) ++k;
                if (k == size) { d = 0; break; }
                if (k != i) { std::swap(A[k], A[i]); d = p - d; }
                d = d * A[i][i] % p;
                for (int j = i + 1; j < size; ++j) {
                    int c = p - A[j][i] * inv[A[i][i]] % p;
                    for (int z = i + 1; z < size; ++z)
                        A[j][z] = (A[j][z] + c * A[i][z]) % p;
                }
            }
            a[r] = d;
        }
        // Each entry stays below 101 + 30000 * 100^2, even before reduction.
        for (int i = 0; i < count; ++i) {
            int t = a[i] % p;
            if (!t) continue;
            if (basis[i].empty()) {
                for (int j = i; j < count; ++j) a[j] = (a[j] % p) * inv[t] % p;
                basis[i] = std::move(a);
                ++rank;
                break;
            }
            for (int j = i + 1; j < count; ++j)
                a[j] += (p - t) * basis[i][j];
        }
    }
    std::cout << rank << '\n';
}
