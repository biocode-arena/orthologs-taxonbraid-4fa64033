#include "common.hpp"

#include <unordered_map>

#if (defined(__SSSE3__) && defined(__SSE4_1__)) || defined(__BMI2__)
#include <immintrin.h>
#endif

namespace {
u32 scramble(u32 x) {
    x ^= x >> 16;
    x *= 0x7feb352dU;
    x ^= x >> 15;
    x *= 0x846ca68bU;
    return x ^ (x >> 16);
}

void encode_reduced(const std::string& seq, std::vector<uint8_t>& reduced) {
    static constexpr uint8_t groups[] = {
        0, 1, 2, 3, 4, 2, 3, 5, 6, 7, 7, 1, 7, 8, 9, 10, 10, 8, 8, 7, 15
    };
    reduced.resize(seq.size());
    for (size_t i = 0; i < seq.size(); ++i) reduced[i] = groups[static_cast<uint8_t>(seq[i])];
}

struct SeedScheme {
    unsigned long_rate, second_rate, third_rate, short_rate;
    bool dense;
};

template<unsigned... Offset>
u32 word_at(const uint8_t* s) {
    u32 code = 0;
    ((code = (code << 4) | s[Offset]), ...);
    return code;
}

#if defined(__BMI2__) && !defined(__znver1__) && !defined(__znver2__)
template<unsigned... Offset>
u32 packed_word(u64 window, const uint8_t*) {
    constexpr u64 mask = ((15ULL << ((9 - Offset) * 4)) | ...);
    return _pext_u64(window, mask);
}
#else
template<unsigned... Offset>
u32 packed_word(u64, const uint8_t* residues) {
    return word_at<Offset...>(residues);
}
#endif

template<class Emit>
void for_seeds(const std::string& seq, SeedScheme scheme, std::vector<uint8_t>& reduced, Emit emit) {
    if (seq.size() < 10) return;
    encode_reduced(seq, reduced);
    static constexpr auto alphabets = [] {
        std::array<uint16_t, 256> result{};
        for (u32 i = 0; i < result.size(); ++i) result[i] = (1U << (i >> 4)) | (1U << (i & 15U));
        return result;
    }();
    auto try_seed = [&](u32 code, u32 pos, u32 salt, unsigned sample, unsigned letters) {
        const u32 key = scramble(code ^ salt);
        if ((key & 255U) >= sample) return;
        unsigned present = alphabets[(code >> 8) & 255U] | alphabets[code & 255U];
        if (letters == 5) present |= 1U << (code >> 16);
        else present |= alphabets[(code >> 16) & 255U];
        if (letters == 7) present |= 1U << (code >> 24);
        if (letters == 8) present |= alphabets[code >> 24];
        if ((present & 32768U) || __builtin_popcount(present) < 3) return;
        emit(key, pos);
    };
    if (seq.size() > 8192) {
        const auto max_rate = std::max<size_t>(8, (4096 * 256) / seq.size());
        scheme.long_rate = std::min<size_t>(scheme.long_rate, max_rate);
        scheme.second_rate = std::min<size_t>(scheme.second_rate, max_rate);
        scheme.third_rate = std::min<size_t>(scheme.third_rate, max_rate);
        scheme.short_rate = std::min<size_t>(scheme.short_rate, max_rate);
    }
    const auto* s = reduced.data();
    u64 window = 0;
    for (int k = 0; k < 9; ++k) window = (window << 4) | s[k];
    for (u32 pos = 0; pos + 10 <= reduced.size(); ++pos) {
        window = (window << 4) | s[pos + 9];
        try_seed(packed_word<0,1,2,4,5,7,8,9>(window, s + pos), pos, 0U, scheme.long_rate, 8);
        if (scheme.dense) {
            try_seed(packed_word<0,2,3,5,6,8>(window, s + pos), pos, 0xe1824a67U, scheme.second_rate, 6);
        } else {
            try_seed(packed_word<0,1,3,4,6,7,9>(window, s + pos), pos, 0xc73837a1U, scheme.second_rate, 7);
        }
        if (scheme.third_rate)
            try_seed(packed_word<0,1,4,6,8,9>(window, s + pos), pos, 0xd1402a5aU, scheme.third_rate, 6);
        if (scheme.short_rate)
            try_seed(packed_word<0,2,5,7,9>(window, s + pos), pos, 0xba245da2U, scheme.short_rate, 5);
    }
}

struct Seed {
    u32 key, protein, pos;
};

void sort_bucket(std::vector<Seed>& bin, std::vector<Seed>& scratch) {
    if (bin.size() < 2048) {
        std::sort(bin.begin(), bin.end(), [](const Seed& a, const Seed& b) {
            return std::tie(a.key, a.protein, a.pos) < std::tie(b.key, b.protein, b.pos);
        });
        return;
    }
    scratch.resize(bin.size());
    auto* in = bin.data();
    auto* out = scratch.data();
    // The top byte already selects a bucket. The stable passes preserve protein order.
    for (int shift = 0; shift < 24; shift += 8) {
        std::array<size_t, 256> slots{};
        for (size_t i = 0; i < bin.size(); ++i) ++slots[(in[i].key >> shift) & 255U];
        size_t next = 0;
        for (auto& slot : slots) {
            const size_t count = slot;
            slot = next;
            next += count;
        }
        for (size_t i = 0; i < bin.size(); ++i) out[slots[(in[i].key >> shift) & 255U]++] = in[i];
        std::swap(in, out);
    }
    bin.swap(scratch);
}

size_t compact_bucket(std::vector<Seed>& bin, u32 max_occ, bool thin) {
    size_t write = 0;
    for (size_t i = 0; i < bin.size();) {
        size_t j = i + 1;
        while (j < bin.size() && bin[j].key == bin[i].key) ++j;
        const size_t frequency = j - i;
        if (frequency <= max_occ) {
            u32 previous = std::numeric_limits<u32>::max();
            unsigned copies = 0;
            for (; i < j; ++i) {
                const auto s = bin[i];
                if (s.protein != previous) {
                    previous = s.protein;
                    copies = 0;
                }
                if (++copies <= 3) bin[write++] = s;
            }
        } else if (thin && frequency <= 18 * max_occ) {
            // Keep a spread of proteins from informative but high-copy words.
            size_t unique = 0;
            for (size_t p = i; p < j; ++p)
                if (p == i || bin[p - 1].protein != bin[p].protein) ++unique;
            if (unique >= frequency / 6) {
                const size_t cap = std::min<size_t>(unique, max_occ);
                const u32 phase = scramble(bin[i].key ^ 0x6fd204d3U) & 1023U;
                size_t seen = 0, next = 0;
                for (size_t p = i; p < j && next < cap;) {
                    size_t q = p + 1;
                    while (q < j && bin[q].protein == bin[p].protein) ++q;
                    const size_t select = (next * unique + (phase * unique >> 10)) / cap;
                    if (seen == select) {
                        const size_t pos = p + ((q - p) * phase >> 10);
                        bin[write++] = bin[pos];
                        ++next;
                    }
                    ++seen;
                    p = q;
                }
            }
        }
        i = j;
    }
    return write;
}

struct SeedIndex {
    static constexpr size_t buckets = 256;
    std::array<std::vector<Seed>, buckets> seeds;
    std::array<std::vector<u32>, buckets> directory;

    SeedIndex(const std::vector<Protein>& proteins, const std::vector<u32>& active,
              SeedScheme scheme, unsigned threads, u32 max_occ, bool thin) {
        struct Scratch {
            std::vector<uint8_t> reduced;
            std::array<std::vector<Seed>, buckets> bins;
        };
        const size_t shards = std::min<size_t>(threads, (active.size() + 15) / 16);
        std::vector<Scratch> scratch(shards);
        parallel_for(shards, threads, 1, [&](unsigned, size_t shard) {
            auto& local = scratch[shard];
            const size_t start = active.size() * shard / shards;
            const size_t end = active.size() * (shard + 1) / shards;
            for (size_t p = start; p < end; ++p) {
                const u32 i = active[p];
                for_seeds(proteins[i].seq, scheme, local.reduced, [&](u32 key, u32 pos) {
                    local.bins[key >> 24].push_back({key, i, pos});
                });
            }
        });
        std::vector<std::vector<Seed>> temp(std::min<size_t>(threads, buckets));
        parallel_for(buckets, threads, 1, [&](unsigned worker, size_t b) {
            auto& bin = seeds[b];
            if (!scratch.empty()) bin.swap(scratch[0].bins[b]);
            size_t size = bin.size();
            for (size_t shard = 1; shard < shards; ++shard) size += scratch[shard].bins[b].size();
            bin.reserve(size);
            for (size_t shard = 1; shard < shards; ++shard) {
                auto& part = scratch[shard].bins[b];
                bin.insert(bin.end(), part.begin(), part.end());
                std::vector<Seed>().swap(part);
            }
            sort_bucket(bin, temp[worker]);
            const size_t remaining = compact_bucket(bin, max_occ, thin);
            bin.resize(remaining);
            if (bin.capacity() > 2 * bin.size()) bin.shrink_to_fit();
            auto& offsets = directory[b];
            offsets.resize(4097);
            size_t j = 0;
            for (u32 prefix = 0; prefix <= 4096; ++prefix) {
                while (j < bin.size() && ((bin[j].key >> 12) & 4095U) < prefix) ++j;
                offsets[prefix] = j;
            }
        });
    }

    template<class Hit>
    void lookup(u32 key, Hit visit) const {
        const u32 b = key >> 24, prefix = (key >> 12) & 4095U;
        const auto& bin = seeds[b];
        const auto& offsets = directory[b];
        const auto last = bin.begin() + offsets[prefix + 1];
        auto first = std::lower_bound(bin.begin() + offsets[prefix], last, key,
                                    [](const Seed& s, u32 k) { return s.key < k; });
        while (first != last && first->key == key) visit(*first++);
    }
};

struct Representatives {
    std::vector<u32> active;
    std::vector<Edge> exact;
    u64 residues = 0;

    explicit Representatives(const std::vector<Protein>& proteins) {
        active.reserve(proteins.size());
        std::unordered_map<std::string_view, u32> seen;
        seen.reserve(proteins.size());
        for (u32 i = 0; i < proteins.size(); ++i) {
            const auto& seq = proteins[i].seq;
            if (seq.size() >= 16) {
                const auto [found, inserted] = seen.emplace(seq, i);
                if (!inserted) {
                    u32 alphabet = 0;
                    size_t known = 0;
                    for (uint8_t aa : seq) {
                        alphabet |= 1U << aa;
                        known += aa < 20;
                    }
                    const auto distinct = __builtin_popcount(alphabet & 0xfffffU);
                    if (distinct >= (seq.size() < 29 ? 6 : 5) && known * 10 >= seq.size() * 9) {
                        exact.push_back({found->second, i, 1.0f});
                        continue;
                    }
                }
            }
            active.push_back(i);
            residues += seq.size();
        }
    }
};

SeedScheme choose_seeds(u64 residues) {
    if (residues <= 2000000) return {256, 256, 128, 128, true};
    if (residues <= 11000000) return {220, 192, 96, 24, true};
    const unsigned rate = std::clamp<u64>((68000000ULL * 256) / residues, 8, 190);
    return {rate, rate * 2 / 3, residues <= 55000000 ? rate / 5 : 0, 0, false};
}

struct Track {
    int diagonal = 0;
    u32 first = 0, last = 0;
    unsigned votes = 0;
    void add(u32 pos, int d) {
        if (!votes || pos > last + 1) {
            if (!votes) { first = pos; diagonal = d; }
            last = pos;
            ++votes;
        }
    }
    unsigned strength() const {
        return votes * 4 + std::min<unsigned>((last - first) / 12, votes * 3);
    }
};

// Two diagonal tracks keep evidence for a second conserved segment without storing raw hits.
struct Candidate {
    u32 target = 0;
    Track tracks[2];
    unsigned weak = 0;

    void add(u32 pos, int d) {
        for (auto& track : tracks) {
            if (!track.votes || std::abs(track.diagonal - d) <= 7) {
                track.add(pos, d);
                return;
            }
        }
        auto& weaker = tracks[tracks[0].votes > tracks[1].votes];
        if (++weak > weaker.votes * 3) {
            weaker = Track{};
            weaker.add(pos, d);
            weak = 0;
        }
    }
};

struct Proposal {
    u32 target;
    int diagonal;
    int16_t alternate;
    uint16_t support;
};

struct SearchScratch {
    std::vector<uint8_t> reduced;
    std::vector<Candidate> candidates;
    std::vector<int> table;
    std::vector<std::pair<unsigned, u32>> ranks;
    std::vector<unsigned> per_genome;

    void rebuild(size_t capacity) {
        table.assign(capacity, -1);
        for (u32 i = 0; i < candidates.size(); ++i) {
            size_t slot = scramble(candidates[i].target) & (capacity - 1);
            while (table[slot] >= 0) slot = (slot + 1) & (capacity - 1);
            table[slot] = i;
        }
    }

    void add(u32 target, u32 pos, int d) {
        if (candidates.size() * 2 >= table.size()) rebuild(std::max<size_t>(512, table.size() * 2));
        size_t slot = scramble(target) & (table.size() - 1);
        while (table[slot] >= 0 && candidates[table[slot]].target != target)
            slot = (slot + 1) & (table.size() - 1);
        if (table[slot] < 0) {
            if (candidates.size() >= 65536) return;
            table[slot] = candidates.size();
            candidates.push_back(Candidate{target, {}, 0});
        }
        candidates[table[slot]].add(pos, d);
    }
};

int ungapped(const std::string& a, const std::string& b, int diagonal);

struct PreviouslyAligned {
    std::vector<size_t> offsets;
    std::vector<u32> neighbors;

    PreviouslyAligned(size_t size, const std::vector<Edge>& edges, const std::vector<uint8_t>& indexed)
        : offsets(size + 1) {
        for (const auto& e : edges) {
            if (!indexed[e.a] || !indexed[e.b]) continue;
            ++offsets[e.a + 1];
            ++offsets[e.b + 1];
        }
        std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
        neighbors.resize(offsets.back());
        auto next = offsets;
        for (const auto& e : edges) {
            if (!indexed[e.a] || !indexed[e.b]) continue;
            neighbors[next[e.a]++] = e.b;
            neighbors[next[e.b]++] = e.a;
        }
        for (size_t i = 0; i < size; ++i)
            std::sort(neighbors.begin() + offsets[i], neighbors.begin() + offsets[i + 1]);
    }

    bool contains(u32 a, u32 b) const {
        return std::binary_search(neighbors.begin() + offsets[a], neighbors.begin() + offsets[a + 1], b);
    }
};

std::vector<Proposal> find_candidates(const std::vector<Protein>& proteins, u32 genome_count,
                                      const SeedIndex& index, SeedScheme scheme, u32 i,
                                      SearchScratch& scratch, bool small,
                                      const PreviouslyAligned* previous) {
    scratch.candidates.clear();
    scratch.ranks.clear();
    std::fill(scratch.table.begin(), scratch.table.end(), -1);
    for_seeds(proteins[i].seq, scheme, scratch.reduced, [&](u32 key, u32 pos) {
        index.lookup(key, [&](const Seed& hit) {
            if (hit.protein != i) scratch.add(hit.protein, pos, int(hit.pos) - int(pos));
        });
    });
    using Rank = std::pair<unsigned, u32>;
    constexpr size_t diversity_bins = 8;
    std::array<Rank, diversity_bins> diversified{};
    std::array<Rank, 3> internal{};
    const auto& query = proteins[i];
    auto compare = [&](Rank a, Rank b) {
        if (a.first != b.first) return a.first > b.first;
        return scratch.candidates[a.second].target < scratch.candidates[b.second].target;
    };
    for (u32 c = 0; c < scratch.candidates.size(); ++c) {
        const auto& candidate = scratch.candidates[c];
        const auto& a = candidate.tracks[0];
        const auto& b = candidate.tracks[1];
        unsigned strength = std::max(a.strength(), b.strength()) + std::min(a.votes, b.votes);
        const auto& target = proteins[candidate.target];
        if (strength < (small ? 7U : 8U)) continue;
        if (previous && previous->contains(i, candidate.target)) continue;
        if (!small && std::max(query.seq.size(), target.seq.size()) >
                      3 * std::min(query.seq.size(), target.seq.size())) {
            strength = strength * 4 / 5;
        }
        const Rank rank{strength, c};
        scratch.ranks.push_back(rank);
        if (small) continue;
        if (target.genome == query.genome) {
            Rank residual = rank;
            for (auto& slot : internal) {
                if (residual.first && compare(residual, slot)) std::swap(residual, slot);
            }
        } else {
            const auto bucket = genome_count <= diversity_bins ? target.genome :
                                scramble(target.genome ^ 0xa3fe823bU) % diversity_bins;
            auto& slot = diversified[bucket];
            if (compare(rank, slot)) slot = rank;
        }
    }
    if (scratch.ranks.empty()) return {};
    const size_t inspect = std::min(scratch.ranks.size(), small ? size_t(128) : size_t(44));
    std::partial_sort(scratch.ranks.begin(), scratch.ranks.begin() + inspect, scratch.ranks.end(), compare);
    scratch.per_genome.resize(genome_count);
    std::vector<Proposal> out;
    const unsigned per_genome_limit = small ? 8 : 4;
    const unsigned proposed_limit = small ? 40 : previous ? 12 : 17;

    auto consider = [&](Rank rank) {
        if (!rank.first || out.size() >= proposed_limit) return;
        const auto& candidate = scratch.candidates[rank.second];
        const auto& target = proteins[candidate.target];
        auto& count = scratch.per_genome[target.genome];
        if (count >= per_genome_limit || (target.genome == query.genome && count >= (small ? 6U : 3U)))
            return;
        if (!small && std::any_of(out.begin(), out.end(),
                                  [&](Proposal p) { return p.target == candidate.target; })) return;
        const auto& a = candidate.tracks[0];
        const auto& b = candidate.tracks[1];
        const Track* lead = &a;
        const Track* follow = &b;
        if (a.strength() < b.strength()) std::swap(lead, follow);
        if (lead->votes < 3) {
            const int score_a = ungapped(query.seq, target.seq, lead->diagonal);
            const int score_b = follow->votes ? ungapped(query.seq, target.seq, follow->diagonal) : 0;
            if (std::max(score_a, score_b) < (small ? 22 : 27)) return;
            if (score_b > score_a) std::swap(lead, follow);
        }
        ++count;
        const int delta = follow->votes ? follow->diagonal - lead->diagonal : 0;
        out.push_back({candidate.target, lead->diagonal,
                       static_cast<int16_t>(std::clamp(delta, -32767, 32767)),
                       static_cast<uint16_t>(std::min(65535U, rank.first))});
    };

    const auto top = scratch.ranks.front().first;
    size_t r = 0;
    for (; r < inspect && (small || out.size() < 7); ++r) consider(scratch.ranks[r]);
    if (!small) {
        for (const auto rank : internal) consider(rank);
        std::sort(diversified.begin(), diversified.end(), compare);
        for (const auto rank : diversified) consider(rank);
        for (; r < inspect && out.size() < proposed_limit; ++r) {
            const auto rank = scratch.ranks[r];
            if (rank.first * 30 < top) break;
            consider(rank);
        }
    }
    for (const auto proposal : out) scratch.per_genome[proteins[proposal.target].genome] = 0;
    std::sort(out.begin(), out.end(), [](auto a, auto b) { return a.target < b.target; });
    return out;
}

struct AlignmentScratch {
    std::vector<int> prev, curr, deletion;
    std::vector<int16_t> s_prev, s_curr, s_deletion;
};

int ungapped(const std::string& a, const std::string& b, int diagonal) {
    int ai = std::max(0, -diagonal);
    int bi = std::max(0, diagonal);
    const int len = std::min(int(a.size()) - ai, int(b.size()) - bi);
    int best = 0, current = 0;
    for (int k = 0; k < len; ++k) {
        current = std::max(0, current + blosum[uint8_t(a[ai + k])][uint8_t(b[bi + k])]);
        best = std::max(best, current);
    }
    return best;
}

int band_alignment(const std::string& a, const std::string& b, int diagonal, int width,
                   AlignmentScratch& scratch) {
    const int n = a.size(), m = b.size();
    auto& prev = scratch.prev;
    auto& curr = scratch.curr;
    auto& del = scratch.deletion;
    prev.assign(m + 2, 0);
    curr.resize(m + 2);
    del.assign(m + 2, -100);
    int best = 0, previous_right = m;
    for (int i = std::max(1, 1 - diagonal - width); i <= n; ++i) {
        const int left = std::max(1, i + diagonal - width);
        const int right = std::min(m, i + diagonal + width);
        if (left > right) break;
        if (right > previous_right) {
            prev[right] = 0;
            del[right] = -100;
        }
        int ins = -100;
        curr[left - 1] = 0;
        const auto* sub = blosum[uint8_t(a[i - 1])];
        for (int j = left; j <= right; ++j) {
            const int d = std::max(prev[j] - 11, del[j] - 1);
            ins = std::max(curr[j - 1] - 11, ins - 1);
            const int h = std::max({prev[j - 1] + sub[uint8_t(b[j - 1])], d, ins, 0});
            del[j] = d;
            curr[j] = h;
            best = std::max(best, h);
        }
        prev.swap(curr);
        previous_right = right;
    }
    return best;
}

#if defined(__SSSE3__) && defined(__SSE4_1__)
int vector_alignment(const std::string& a, const std::string& b, int diagonal, int width,
                     AlignmentScratch& scratch) {
    static const auto substitution = [] {
        std::array<std::array<int8_t, 32>, 21> table{};
        for (size_t i = 0; i < table.size(); ++i)
            std::copy_n(blosum[i], 21, table[i].begin());
        return table;
    }();
    const int n = a.size(), m = b.size();
    auto& prev = scratch.s_prev;
    auto& curr = scratch.s_curr;
    auto& del = scratch.s_deletion;
    prev.assign(m + 2, 0);
    curr.resize(m + 2);
    del.assign(m + 2, -100);
    const auto zero = _mm_setzero_si128();
    const auto one = _mm_set1_epi16(1);
    const auto two = _mm_set1_epi16(2);
    const auto four = _mm_set1_epi16(4);
    const auto eight = _mm_set1_epi16(8);
    const auto open = _mm_set1_epi16(11);
    const auto lane = _mm_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7);
    const auto low_nibble = _mm_set1_epi8(15);
    auto best_vector = zero;
#if defined(__AVX2__)
    const auto zero_wide = _mm256_setzero_si256();
    const auto one_wide = _mm256_set1_epi16(1);
    const auto two_wide = _mm256_set1_epi16(2);
    const auto four_wide = _mm256_set1_epi16(4);
    const auto eight_wide = _mm256_set1_epi16(8);
    const auto open_wide = _mm256_set1_epi16(11);
    const auto lane_wide = _mm256_broadcastsi128_si256(lane);
    auto best_wide = zero_wide;
#endif
    int best = 0, previous_right = m;
    for (int i = std::max(1, 1 - diagonal - width); i <= n; ++i) {
        const int left = std::max(1, i + diagonal - width);
        const int right = std::min(m, i + diagonal + width);
        if (left > right) break;
        if (right > previous_right) {
            prev[right] = 0;
            del[right] = -100;
        }
        curr[left - 1] = 0;
        const auto residue = uint8_t(a[i - 1]);
        const auto* sub = substitution[residue].data();
        const auto lo = _mm_loadu_si128(reinterpret_cast<const __m128i*>(sub));
        const auto hi = _mm_loadu_si128(reinterpret_cast<const __m128i*>(sub + 16));
        auto carry_vector = _mm_set1_epi16(-11);
        int j = left;
#if defined(__AVX2__)
        auto carry_wide = _mm256_set1_epi16(-11);
        for (; j + 15 <= right; j += 16) {
            const auto aa = _mm_loadu_si128(reinterpret_cast<const __m128i*>(b.data() + j - 1));
            const auto sub8 = _mm_blendv_epi8(_mm_shuffle_epi8(lo, aa), _mm_shuffle_epi8(hi, aa),
                                               _mm_cmpgt_epi8(aa, low_nibble));
            const auto h_up = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(prev.data() + j));
            const auto h_diag = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(prev.data() + j - 1));
            const auto d_old = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(del.data() + j));
            const auto d = _mm256_max_epi16(_mm256_sub_epi16(h_up, open_wide),
                                            _mm256_sub_epi16(d_old, one_wide));
            const auto bases = _mm256_max_epi16(zero_wide,
                _mm256_max_epi16(d, _mm256_add_epi16(h_diag, _mm256_cvtepi8_epi16(sub8))));
            // The row gap score is a decaying prefix maximum over scores before opening a gap.
            auto prefix = _mm256_max_epi16(bases, _mm256_sub_epi16(_mm256_slli_si256(bases, 2), one_wide));
            prefix = _mm256_max_epi16(prefix, _mm256_sub_epi16(_mm256_slli_si256(prefix, 4), two_wide));
            prefix = _mm256_max_epi16(prefix, _mm256_sub_epi16(_mm256_slli_si256(prefix, 8), four_wide));
            const auto terminal = _mm256_shuffle_epi32(_mm256_shufflehi_epi16(prefix, 255), 255);
            const auto first_ends = _mm256_permute2x128_si256(terminal, terminal, 0x00);
            const auto second_ends = _mm256_permute2x128_si256(terminal, terminal, 0x11);
            const auto high_carry = _mm256_max_epi16(_mm256_sub_epi16(carry_wide, eight_wide),
                                                    _mm256_sub_epi16(first_ends, open_wide));
            const auto starts = _mm256_blend_epi32(carry_wide, high_carry, 0xf0);
            const auto ins = _mm256_max_epi16(_mm256_sub_epi16(starts, lane_wide),
                _mm256_sub_epi16(_mm256_slli_si256(prefix, 2), open_wide));
            const auto h = _mm256_max_epi16(bases, ins);
            carry_wide = _mm256_max_epi16(_mm256_sub_epi16(high_carry, eight_wide),
                                         _mm256_sub_epi16(second_ends, open_wide));
            best_wide = _mm256_max_epi16(best_wide, h);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(curr.data() + j), h);
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(del.data() + j), d);
        }
        carry_vector = _mm256_castsi256_si128(carry_wide);
#endif
        for (; j + 7 <= right; j += 8) {
            const auto aa = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(b.data() + j - 1));
            const auto sub8 = _mm_blendv_epi8(_mm_shuffle_epi8(lo, aa), _mm_shuffle_epi8(hi, aa),
                                               _mm_cmpgt_epi8(aa, low_nibble));
            const auto h_up = _mm_loadu_si128(reinterpret_cast<const __m128i*>(prev.data() + j));
            const auto h_diag = _mm_loadu_si128(reinterpret_cast<const __m128i*>(prev.data() + j - 1));
            const auto d_old = _mm_loadu_si128(reinterpret_cast<const __m128i*>(del.data() + j));
            const auto d = _mm_max_epi16(_mm_sub_epi16(h_up, open), _mm_sub_epi16(d_old, one));
            const auto bases = _mm_max_epi16(zero, _mm_max_epi16(d, _mm_add_epi16(h_diag,
                                                                                  _mm_cvtepi8_epi16(sub8))));
            auto prefix = _mm_max_epi16(bases, _mm_sub_epi16(_mm_slli_si128(bases, 2), one));
            prefix = _mm_max_epi16(prefix, _mm_sub_epi16(_mm_slli_si128(prefix, 4), two));
            prefix = _mm_max_epi16(prefix, _mm_sub_epi16(_mm_slli_si128(prefix, 8), four));
            const auto ins = _mm_max_epi16(_mm_sub_epi16(carry_vector, lane),
                                           _mm_sub_epi16(_mm_slli_si128(prefix, 2), open));
            const auto h = _mm_max_epi16(bases, ins);
            const auto terminal = _mm_shuffle_epi32(_mm_shufflehi_epi16(prefix, 255), 255);
            carry_vector = _mm_max_epi16(_mm_sub_epi16(carry_vector, eight), _mm_sub_epi16(terminal, open));
            best_vector = _mm_max_epi16(best_vector, h);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(curr.data() + j), h);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(del.data() + j), d);
        }
        int carry = static_cast<int16_t>(_mm_extract_epi16(carry_vector, 0));
        for (; j <= right; ++j) {
            const int d = std::max(prev[j] - 11, del[j] - 1);
            const int h = std::max({prev[j - 1] + blosum[residue][uint8_t(b[j - 1])], d, carry, 0});
            del[j] = d;
            curr[j] = h;
            carry = std::max(h - 11, carry - 1);
            best = std::max(best, h);
        }
        prev.swap(curr);
        previous_right = right;
    }
#if defined(__AVX2__)
    best_vector = _mm_max_epi16(best_vector, _mm_max_epi16(_mm256_castsi256_si128(best_wide),
                                                         _mm256_extracti128_si256(best_wide, 1)));
#endif
    best_vector = _mm_max_epi16(best_vector, _mm_srli_si128(best_vector, 8));
    best_vector = _mm_max_epi16(best_vector, _mm_srli_si128(best_vector, 4));
    best_vector = _mm_max_epi16(best_vector, _mm_srli_si128(best_vector, 2));
    return std::max(best, _mm_extract_epi16(best_vector, 0));
}
#endif

int local_alignment(const Protein& a, const Protein& b, int diagonal, int width,
                    AlignmentScratch& scratch) {
#if defined(__SSSE3__) && defined(__SSE4_1__)
    if (std::min(a.self, b.self) < 32500)
        return vector_alignment(a.seq, b.seq, diagonal, width, scratch);
#endif
    return band_alignment(a.seq, b.seq, diagonal, width, scratch);
}

float align(const Protein& a, const Protein& b, Proposal proposal, AlignmentScratch& scratch,
            bool small) {
    if (!a.self || !b.self) return 0.0f;
    const float norm = alignment_scale(a.self, b.self);
    const int d = proposal.diagonal, second = d + proposal.alternate;
    const int fast = ungapped(a.seq, b.seq, d);
    if (fast >= 0.83f * norm) return fast / norm;
    const int shorter = std::min(a.seq.size(), b.seq.size());
    const int width = std::min(small ? 112 : 58, (small ? 20 : 16) + shorter / 27);
    const int separation = std::abs(d - second);
    int score = local_alignment(a, b, d, width, scratch);
    if (separation > width / 2 && (small || score < 0.25f * norm) &&
        ungapped(a.seq, b.seq, second) >= (small ? 22 : 25)) {
        score = std::max(score, local_alignment(a, b, second, width, scratch));
    }
    if (small && score < 0.18f * norm && std::max(a.seq.size(), b.seq.size()) <= 2800 &&
        (score >= std::max(72.0f, 0.086f * norm) || fast >= 50)) {
        score = local_alignment(a, b, 0, std::max(a.seq.size(), b.seq.size()), scratch);
    }
    const float minimum = std::max(36.0f, 18.0f + 2.0f * std::log2(float(a.seq.size()) * b.seq.size()));
    return score >= minimum ? score / norm : 0.0f;
}

// These groups choose search representatives. Partitioning still uses the protein-level edges.
struct BridgePanel {
    std::vector<u32> indexed, queried;
    std::vector<uint8_t> included;
    u64 residues = 0;

    BridgePanel(const Proteomes& data, const std::vector<u32>& active, const std::vector<Edge>& edges)
        : included(data.proteins.size()) {
        const auto& proteins = data.proteins;
        std::vector<u32> parents(proteins.size()), sizes(proteins.size(), 1);
        std::vector<u32> degree(proteins.size()), leader(proteins.size(), std::numeric_limits<u32>::max());
        std::iota(parents.begin(), parents.end(), 0);
        auto root = [&](u32 i) {
            while (parents[i] != i) {
                parents[i] = parents[parents[i]];
                i = parents[i];
            }
            return i;
        };
        for (const auto& e : edges) {
            if (e.score < 0.86f || e.score == 1.0f) continue;
            const auto as = proteins[e.a].self, bs = proteins[e.b].self;
            if (std::min(as, bs) < 0.78f * std::max(as, bs)) continue;
            ++degree[e.a];
            ++degree[e.b];
            u32 a = root(e.a), b = root(e.b);
            if (a == b) continue;
            if (sizes[a] < sizes[b]) std::swap(a, b);
            parents[b] = a;
            sizes[a] += sizes[b];
        }
        for (const u32 i : active) {
            auto& lead = leader[root(i)];
            if (lead == std::numeric_limits<u32>::max() || degree[i] > degree[lead] ||
                (degree[i] == degree[lead] && proteins[i].self > proteins[lead].self)) {
                lead = i;
            }
        }
        std::vector<uint64_t> other_genomes(proteins.size());
        for (const auto& e : edges) {
            if (e.score < 0.29f || e.score == 1.0f) continue;
            const u32 a = root(e.a), b = root(e.b);
            const u32 x = proteins[e.a].genome, y = proteins[e.b].genome;
            if (a == b || x == y) continue;
            other_genomes[a] |= 1ULL << (y % 64);
            other_genomes[b] |= 1ULL << (x % 64);
        }
        for (const u32 i : active) {
            const auto group = root(i);
            if (leader[group] != i) continue;
            const unsigned coverage = __builtin_popcountll(other_genomes[group]);
            indexed.push_back(i);
            residues += proteins[i].seq.size();
            included[i] = 1;
            if (coverage < 4 || (scramble(i) & 3U) == 0) queried.push_back(i);
        }
    }
};

SeedScheme bridge_seeds(u64 residues) {
    const unsigned rate = std::clamp<u64>((26000000ULL * 256) / std::max<u64>(1, residues), 12, 200);
    if (residues <= 25000000) return {rate / 4, rate, rate / 2, rate / 8, true};
    return {rate / 3, rate, rate / 5, 0, false};
}

void discover_edges(const Proteomes& data, const std::vector<u32>& indexed, const std::vector<u32>& queried,
                    SeedScheme scheme, unsigned threads, std::vector<Edge>& merged,
                    const PreviouslyAligned* previous = nullptr) {
    const auto& proteins = data.proteins;
    const bool small = !previous && scheme.dense;
    auto stage = Clock::now();
    std::vector<std::vector<Proposal>> proposals(proteins.size());
    {
        const auto occurrence = previous ? std::clamp<u32>(data.genomes, 40, 120) :
                                std::clamp<u32>(data.genomes * 3, 48, 192);
        const SeedIndex index(proteins, indexed, scheme, threads, occurrence, !small);
        log_stage(previous ? "bridge index" : "index", stage);
        std::vector<SearchScratch> scratch(threads);
        parallel_for(queried.size(), threads, 12, [&](unsigned t, size_t pos) {
            const u32 i = queried[pos];
            proposals[i] = find_candidates(proteins, data.genomes, index, scheme, i, scratch[t],
                                           small, previous);
        });
        log_stage(previous ? "bridge candidates" : "candidates", stage);
    }
    std::vector<AlignmentScratch> alignment_scratch(threads);
    std::vector<std::vector<Edge>> edges(threads);
    parallel_for(queried.size(), threads, 8, [&](unsigned t, size_t pos) {
        const auto i = queried[pos];
        for (auto proposal : proposals[i]) {
            const auto j = proposal.target;
            const auto& other = proposals[j];
            const auto found = std::lower_bound(other.begin(), other.end(), i,
                                                [](auto p, u32 id) { return p.target < id; });
            if (found != other.end() && found->target == i) {
                if (proposal.support < found->support || (proposal.support == found->support && j < i))
                    continue;
            }
            const Protein* a = &proteins[i];
            const Protein* b = &proteins[j];
            if (a->seq.size() < b->seq.size()) {
                std::swap(a, b);
                proposal.diagonal = -proposal.diagonal;
                proposal.alternate = -proposal.alternate;
            }
            const float score = align(*a, *b, proposal, alignment_scratch[t], small);
            if (score >= 0.07f)
                edges[t].push_back({std::min(i, j), std::max(i, j), score});
        }
    });
    std::vector<std::vector<Proposal>>().swap(proposals);
    log_stage(previous ? "bridge alignment" : "alignment", stage);
    size_t total = merged.size();
    for (const auto& vector : edges) total += vector.size();
    merged.reserve(total);
    for (auto& vector : edges) {
        merged.insert(merged.end(), vector.begin(), vector.end());
        std::vector<Edge>().swap(vector);
    }
}

}  // namespace

std::vector<Edge> homology(const Proteomes& data, unsigned threads) {
    auto representatives = Representatives(data.proteins);
    auto edges = std::move(representatives.exact);
    const auto& active = representatives.active;
    discover_edges(data, active, active, choose_seeds(representatives.residues), threads, edges);
    if (representatives.residues >= 6000000 && active.size() >= 8000) {
        const BridgePanel panel(data, active, edges);
        if (!panel.queried.empty() &&
            (panel.residues < 36000000 || panel.residues * 3 < representatives.residues * 2)) {
            const PreviouslyAligned previous(data.proteins.size(), edges, panel.included);
            discover_edges(data, panel.indexed, panel.queried, bridge_seeds(panel.residues),
                           threads, edges, &previous);
        }
    }
    return edges;
}
