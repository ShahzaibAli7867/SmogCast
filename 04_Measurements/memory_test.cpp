// Measures how fast this computer can move data between memory and the CPU (like the STREAM triad).
// Build: g++ -O2 -fopenmp memory_test.cpp -o memory_test
#include <algorithm>
#include <cstdio>
#include <omp.h>
#include <vector>
using namespace std;

int main() {
    const long n = 20000000;                 // 160 MB per array, much larger than the 8 MB cache
    vector<double> a(n, 0.0), b(n, 1.0), c(n, 2.0);
    for (int threads : {1, 2, 4, 8}) {
        double best = 1e9;
        for (int run = 0; run < 10; run++) {
            double t = omp_get_wtime();
            #pragma omp parallel for num_threads(threads) schedule(static)
            for (long i = 0; i < n; i++) a[i] = b[i] + 3.0 * c[i];
            best = min(best, omp_get_wtime() - t);
        }
        // each element moves 32 bytes: read b, read c, load a into the cache, write a back
        printf("%d thread(s): %.1f GB/s\n", threads, 32.0 * n / best / 1e9);
    }
    return a[5] > 0 ? 0 : 1;
}
