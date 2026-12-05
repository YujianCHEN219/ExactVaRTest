#include <Rcpp.h>
#include <algorithm>
#include <climits>
#include <cstdint>

// Enumerate integer transition tables. No packed hash keys or probability pruning.
// Columns are n00, n01, n10, n11, total hits, one-runs, zero-runs.
// [[Rcpp::export]]
Rcpp::IntegerMatrix run_tables_cpp(int n, Rcpp::IntegerVector hits,
                                    Rcpp::IntegerVector starts) {
    if (n < 1 || n >= INT_MAX) Rcpp::stop("Invalid sample size.");
    for (int k : hits) if (k < 0 || k > n) Rcpp::stop("Invalid hit count.");
    for (int first : starts) if (first != 0 && first != 1) Rcpp::stop("Invalid first hit.");
    // Count before allocating. R matrix dimensions must fit in an integer.
    Rcpp::IntegerMatrix tables;
    for (int pass = 0; pass < 2; ++pass) {
        std::int64_t rows = 0;
        for (int k : hits) {
            Rcpp::checkUserInterrupt();
            for (int first : starts) for (int last = 0; last <= 1; ++last) {
                int shift = 1 - first - last;
                int low = std::max(int(k > 0), int(k < n) - shift);
                int high = std::min(k, n - k - shift);
                if (k == 0) high = std::min(high, 0);
                if (k == n) high = std::min(high, -shift);
                if (low > high) continue;
                if (pass == 0) {
                    rows += std::int64_t(high) - low + 1;
                    if (rows > INT_MAX) Rcpp::stop("Too many transition tables for an R matrix.");
                } else {
                    for (int r = low; r <= high; ++r, ++rows) {
                        int z = r + shift;
                        int i = static_cast<int>(rows);
                        tables(i, 0) = n - k - z;
                        tables(i, 1) = r - first;
                        tables(i, 2) = r - last;
                        tables(i, 3) = k - r;
                        tables(i, 4) = k;
                        tables(i, 5) = r;
                        tables(i, 6) = z;
                    }
                }
            }
        }
        if (pass == 0) tables = Rcpp::IntegerMatrix(static_cast<int>(rows), 7);
    }
    return tables;
}
