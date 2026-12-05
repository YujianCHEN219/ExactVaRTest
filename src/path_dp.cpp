#include <Rcpp.h>
#include <algorithm>
#include <cstdint>
#include <climits>
#include <cstdio>
#include <vector>

namespace {
// Digits in base 10^9. The sum of two digits plus carry fits in uint32_t.
using Count = std::vector<std::uint32_t>;

void add_counts(Count& result, const Count& left, const Count& right) {
    const std::size_t nl = left.size(), nr = right.size();
    const std::size_t length = std::max(nl, nr);
    result.resize(length);
    std::uint32_t carry = 0;
    for (std::size_t i = 0; i < length; ++i) {
        const std::uint32_t value = carry + (i < nl ? left[i] : 0)
                                          + (i < nr ? right[i] : 0);
        carry = value >= 1000000000U;
        result[i] = carry ? value - 1000000000U : value;
    }
    if (carry) result.push_back(carry);
}

std::string decimal(const Count& count) {
    if (count.empty()) Rcpp::stop("Requested an unreachable path count.");
    std::string result = std::to_string(count.back());
    char digit[10];
    for (std::size_t i = count.size() - 1; i > 0; --i) {
        std::snprintf(digit, sizeof(digit), "%09u", static_cast<unsigned>(count[i - 1]));
        result += digit;
    }
    return result;
}
} // namespace

// Counts for the requested terminal transition tables, with a fixed first bit.
// k and runs refer to ones after an optional 0/1 relabelling in the caller.
// [[Rcpp::export]]
Rcpp::CharacterVector prefix_counts_cpp(int n, int first, Rcpp::IntegerVector k,
                                       Rcpp::IntegerVector runs, Rcpp::IntegerVector last) {
    if (n < 1 || n >= INT_MAX || (first != 0 && first != 1) || !k.size() ||
        runs.size() != k.size() || last.size() != k.size()) Rcpp::stop("Invalid prefix request.");
    for (R_xlen_t i = 0; i < k.size(); ++i) {
        if (k[i] < first || k[i] > n - 1 + first || (last[i] != 0 && last[i] != 1) ||
            runs[i] < first || runs[i] < last[i] || runs[i] < (k[i] > 0) ||
            runs[i] > k[i] || runs[i] > n - k[i] + 1)
            Rcpp::stop("Invalid prefix state.");
    }
    const int low = Rcpp::min(k), high = Rcpp::max(k), max_runs = Rcpp::max(runs);
    const std::size_t width = static_cast<std::size_t>(max_runs) + 1;
    const std::size_t cells = (static_cast<std::size_t>(high) + 1) * width;
    std::vector<Count> zero(cells), one(cells);
    (first ? one : zero)[static_cast<std::size_t>(first) * width + first] = {1};
    for (int t = 2; t <= n; ++t) {
        if (t % 32 == 0) Rcpp::checkUserInterrupt();
        // Keep only prefix hit totals that can reach a requested final total.
        const int lo = std::max(first, low - (n - t));
        const int hi = std::min(high, t - 1 + first);
        for (int h = hi; h >= lo; --h) {
            const int rmax = std::min({max_runs, h, t - h + 1});
            const std::size_t row = static_cast<std::size_t>(h) * width;
            for (int r = h ? 1 : 0; r <= rmax; ++r) {
                const std::size_t j = row + r;
                add_counts(zero[j], zero[j], one[j]);
                if (h > first && r) {
                    add_counts(one[j], one[j-width], zero[j-width-1]);
                } else {
                    one[j].clear();
                }
            }
        }
    }
    Rcpp::CharacterVector result(k.size());
    for (R_xlen_t i = 0; i < k.size(); ++i) {
        const std::size_t cell = static_cast<std::size_t>(k[i]) * width + runs[i];
        result[i] = decimal((last[i] ? one : zero)[cell]);
    }
    return result;
}
