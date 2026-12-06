#include <Rcpp.h>
#include <algorithm>
#include <cinttypes>
#include <climits>
#include <cstdio>
#include <vector>

namespace {
using Word = std::uint64_t;
struct Row {
    int scores = 0;
    int words = 0;
    std::vector<Word> digits;
    const Word* cell(int history, int score) const {
        if (score < 0 || score >= scores) return nullptr;
        return digits.data() + (static_cast<std::size_t>(history)*scores + score)*words;
    }
    void reset(int histories, int columns, int limbs) {
        scores = columns;
        words = limbs;
        const std::size_t limit = digits.max_size();
        if (static_cast<std::size_t>(histories) > limit / columns / limbs)
            Rcpp::stop("Prefix state storage exceeds addressable memory.");
        digits.resize(static_cast<std::size_t>(histories)*columns*limbs);
    }
};

// The two inputs come from distinct previous-layer histories. The unsigned
// additions implement base 2^64 arithmetic, including carry across limbs.
void add(Word* dest, int width, const Word* a, const Word* b, int input_width) {
    if (!a || !b) {
        const Word* present = a ? a : b;
        const int copied = present ? input_width : 0;
        if (copied) std::copy_n(present, copied, dest);
        std::fill(dest + copied, dest + width, Word(0));
        return;
    }
    Word carry = 0;
    for (int j = 0; j < input_width; ++j) {
        const Word sum = a[j] + b[j];
        const Word value = sum + carry;
        carry = (sum < a[j]) || (value < sum);
        dest[j] = value;
    }
    if (input_width < width) {
        dest[input_width] = carry;
        std::fill(dest + input_width + 1, dest + width, Word(0));
    } else if (carry) Rcpp::stop("Internal error: prefix count overflow.");
}

std::string hexadecimal(const Word* value, int words) {
    while (words && !value[words-1]) --words;
    if (!words) return {};
    char buf[17];
    std::snprintf(buf, sizeof(buf), "%" PRIx64, value[--words]);
    std::string text = std::string("0x") + buf;
    while (words) {
        std::snprintf(buf, sizeof(buf), "%016" PRIx64, value[--words]);
        text += buf;
    }
    return text;
}
} // namespace

// Fixed seed history. On each new hit the tally increases by marked[history].
// Terminal states are emitted only when their propagated count is positive.
// [[Rcpp::export]]
Rcpp::List prefix_states_cpp(int n, int seed_length, int history, int seed_hits,
                             Rcpp::IntegerVector hits, Rcpp::IntegerVector marked) {
    const int histories = marked.size();
    if (n < 1 || n >= INT_MAX || seed_length < 1 || seed_length > n ||
        histories < 2 || (histories & (histories-1)) || history < 0 ||
        history >= histories || seed_hits < 0 || seed_hits > seed_length || !hits.size())
        Rcpp::stop("Invalid prefix request.");
    int depth = 0;
    for (int i = histories; i > 1; i >>= 1) ++depth;
    int history_hits = 0;
    for (int i = history; i; i >>= 1) history_hits += i & 1;
    if (seed_length < depth || seed_hits < history_hits ||
        seed_length - seed_hits < depth - history_hits)
        Rcpp::stop("Invalid seed history.");
    const int remaining = n - seed_length;
    for (int h : hits) if (h < seed_hits || h > seed_hits + remaining)
        Rcpp::stop("Invalid terminal hit count.");
    bool after_zero = true;
    for (int q = 0; q < histories; ++q) {
        if (marked[q] != 0 && marked[q] != 1) Rcpp::stop("Invalid transition mark.");
        if ((q & 1) && marked[q]) after_zero = false;
    }
    const int low = Rcpp::min(hits), high = Rcpp::max(hits);
    const int cap = after_zero ? std::min(high-seed_hits, n-low) : high-seed_hits;
    int log_bound = 0;
    for (int i = n; i; i >>= 1) ++log_bound;
    std::vector<Row> grid(static_cast<std::size_t>(high-seed_hits)+1);
    grid[0].reset(histories,1,1);
    grid[0].digits[history] = 1;
    Row next;
    int prev_lo = seed_hits, prev_hi = seed_hits;
    for (int t = seed_length+1; t <= n; ++t) {
        if (t % 16 == 0) Rcpp::checkUserInterrupt();
        const int steps = t - seed_length;
        const int lo = std::max(seed_hits, low - (n-t));
        const int hi = std::min(high, seed_hits + steps);
        for (int h = hi; h >= lo; --h) {
            const int ones = h-seed_hits;
            // Each path is specified by the positions of its rarer bits.
            // These bounds only size storage, never approximate a count.
            const auto bits = std::min<std::int64_t>(steps,
                static_cast<std::int64_t>(std::min(ones,steps-ones))*log_bound);
            int max_score = std::min(ones,cap);
            if (after_zero) max_score = std::min(max_score,t-h);
            next.reset(histories,max_score+1,static_cast<int>(bits/64+1));
            for (int q = 0; q < histories; ++q) {
                const int bit = q & 1, parent_hits = h-bit;
                Word* dest = next.digits.data() + static_cast<std::size_t>(q)*next.scores*next.words;
                if (parent_hits < prev_lo || parent_hits > prev_hi) {
                    std::fill_n(dest,static_cast<std::size_t>(next.scores)*next.words,Word(0));
                    continue;
                }
                const Row& prev = grid[parent_hits-seed_hits];
                const int left = q/2, right = left + histories/2;
                for (int s = 0; s < next.scores; ++s, dest += next.words) {
                    add(dest,next.words,prev.cell(left,s-bit*marked[left]),
                        prev.cell(right,s-bit*marked[right]),prev.words);
                }
            }
            std::swap(grid[ones],next);
        }
        prev_lo=lo;
        prev_hi=hi;
    }
    std::vector<int> totals, ends, scores;
    std::vector<std::string> counts;
    for (int h : hits) {
        const Row& row = grid[h-seed_hits];
        for (int q=0; q<histories; ++q) for (int s=0; s<row.scores; ++s) {
            auto value = hexadecimal(row.cell(q,s),row.words);
            if (value.empty()) continue;
            if (totals.size() == INT_MAX) Rcpp::stop("Too many terminal states for an R matrix.");
            totals.push_back(h); ends.push_back(q); scores.push_back(s); counts.push_back(std::move(value));
        }
    }
    return Rcpp::List::create(Rcpp::_["hits"]=totals,Rcpp::_["history"]=ends,
                              Rcpp::_["score"]=scores,Rcpp::_["count"]=counts);
}

// Ordinary one-dimensional prefix recursion when only the hit total matters.
// [[Rcpp::export]]
Rcpp::CharacterVector prefix_marginal_cpp(int m) {
    if (m < 0 || m >= INT_MAX) Rcpp::stop("Invalid suffix length.");
    const int stride = m/64+1;
    const std::size_t cols = static_cast<std::size_t>(m)+1;
    std::vector<Word> row;
    if (cols > row.max_size()/stride) Rcpp::stop("Marginal DP exceeds addressable memory.");
    row.resize(cols*stride);
    row[0] = 1;
    for (int t = 1; t <= m; ++t) {
        if (t % 32 == 0) Rcpp::checkUserInterrupt();
        const int old_width = (t-1)/64+1, width = t/64+1;
        for (int h = t; h > 0; --h) {
            Word* current = row.data()+static_cast<std::size_t>(h)*stride;
            add(current,width,current,current-stride,old_width);
        }
    }
    Rcpp::CharacterVector result(cols);
    for (std::size_t h = 0; h < cols; ++h) result[h] = hexadecimal(row.data()+h*stride,stride);
    return result;
}
