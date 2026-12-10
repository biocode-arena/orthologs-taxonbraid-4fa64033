#include "common.hpp"

#include <unordered_map>

namespace {

constexpr u32 unknown = std::numeric_limits<u32>::max();

u64 unordered_pair(u32 a, u32 b) {
    return (u64(std::min(a, b)) << 32) | std::max(a, b);
}

struct EdgeGraph {
    std::vector<size_t> offset;
    std::vector<u32> adjacency;

    EdgeGraph(size_t size, const std::vector<Edge>& edges) : offset(size + 1) {
        for (const auto& e : edges) {
            ++offset[e.a + 1];
            ++offset[e.b + 1];
        }
        std::partial_sum(offset.begin(), offset.end(), offset.begin());
        adjacency.resize(offset.back());
        auto next = offset;
        if (edges.size() >= unknown) throw std::runtime_error("Too many homology edges");
        for (u32 i = 0; i < edges.size(); ++i) {
            const auto& e = edges[i];
            adjacency[next[e.a]++] = i;
            adjacency[next[e.b]++] = i;
        }
    }
};

std::vector<float> rank_hits(const Proteomes& data, std::vector<Edge>& edges, unsigned threads) {
    const auto& proteins = data.proteins;
    EdgeGraph graph(proteins.size(), edges);
    std::vector<float> strongest(proteins.size());
    std::vector<std::vector<float>> maxima(threads, std::vector<float>(data.genomes));
    parallel_for(proteins.size(), threads, 64, [&](unsigned t, size_t i) {
        auto& best = maxima[t];
        const auto genome = proteins[i].genome;
        for (size_t pos = graph.offset[i]; pos < graph.offset[i + 1]; ++pos) {
            const auto& e = edges[graph.adjacency[pos]];
            const auto other = proteins[e.a ^ e.b ^ i].genome;
            best[other] = std::max(best[other], e.score);
            if (other != genome) strongest[i] = std::max(strongest[i], e.score);
        }
        for (size_t pos = graph.offset[i]; pos < graph.offset[i + 1]; ++pos) {
            auto& e = edges[graph.adjacency[pos]];
            const auto other = proteins[e.a ^ e.b ^ i].genome;
            auto& relative = e.a == i ? e.relative_a : e.relative_b;
            relative = quantize_ratio(e.score / best[other]);
        }
        for (size_t pos = graph.offset[i]; pos < graph.offset[i + 1]; ++pos) {
            const auto& e = edges[graph.adjacency[pos]];
            best[proteins[e.a ^ e.b ^ i].genome] = 0;
        }
    });
    return strongest;
}

struct GenomeRelations {
    std::unordered_map<u64, float> observed;
    std::vector<u32> close_clade;
    std::vector<u32> root_side;
    float typical = 0.5f;
    float close_cutoff = 0.7f;

    GenomeRelations(const Proteomes& data, const std::vector<Edge>& edges) : close_clade(data.genomes) {
        struct Histogram {
            static constexpr size_t bins() { return 40; }
            std::array<u32, 40> counts{};
            u32 total = 0;
        };
        std::unordered_map<u64, Histogram> summaries;
        for (const auto& e : edges) {
            if (e.score < 0.17f || e.reciprocal() < 0.974f) continue;
            const u32 a = data.proteins[e.a].genome, b = data.proteins[e.b].genome;
            if (a == b) continue;
            auto& h = summaries[unordered_pair(a, b)];
            ++h.counts[std::min<size_t>(Histogram::bins() - 1, e.score * Histogram::bins())];
            ++h.total;
        }
        std::vector<float> sample;
        for (const auto& [pair, h] : summaries) {
            if (h.total < 8 || (h.total < 26 && h.counts.back() * 2 > h.total)) continue;
            u32 below = 0;
            for (size_t b = 0; b < Histogram::bins(); ++b) {
                below += h.counts[b];
                if (below * 2 >= h.total) {
                    const float median = (b + 0.5f) / Histogram::bins();
                    observed.emplace(pair, median);
                    sample.push_back(median);
                    break;
                }
            }
        }
        if (!sample.empty()) {
            std::sort(sample.begin(), sample.end());
            typical = sample[sample.size() / 2];
            close_cutoff = std::pow(sample[sample.size() / 5], 0.55f);
        }
        std::iota(close_clade.begin(), close_clade.end(), 0);
        auto root = [&](u32 i) {
            while (close_clade[i] != i) i = close_clade[i];
            return i;
        };
        for (const auto& [pair, identity] : observed) {
            if (identity < close_cutoff) continue;
            const u32 a = root(pair >> 32), b = root(static_cast<u32>(pair));
            if (a != b) close_clade[std::max(a, b)] = std::min(a, b);
        }
        for (u32 i = 0; i < close_clade.size(); ++i) close_clade[i] = root(i);
        infer_root(data.genomes);
    }

    void infer_root(u32 count) {
        if (count < 3 || observed.size() < count - 1) return;
        std::vector<std::pair<float, u64>> links;
        links.reserve(observed.size());
        for (const auto& [pair, affinity] : observed) links.emplace_back(affinity, pair);
        std::sort(links.begin(), links.end(), std::greater<>());
        std::vector<u32> parent(count), size(count, 1);
        std::iota(parent.begin(), parent.end(), 0);
        auto root = [&](u32 i) {
            while (parent[i] != i) {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            return i;
        };
        u32 remaining = count;
        for (const auto& [affinity, pair] : links) {
            u32 a = root(pair >> 32), b = root(static_cast<u32>(pair));
            if (a == b) continue;
            if (remaining == 2) {
                // A root cut is used only when the best cross-cut anchor is clearly weaker.
                if (affinity <= 0.80f * typical && typical - affinity >= 0.095f) {
                    root_side.resize(count);
                    for (u32 i = 0; i < count; ++i) root_side[i] = root(i) == a ? 0 : 1;
                }
                break;
            }
            if (size[a] < size[b]) std::swap(a, b);
            parent[b] = a;
            size[a] += size[b];
            --remaining;
        }
    }

    float affinity(u32 a, u32 b) const {
        if (a == b) return 1;
        const auto it = observed.find(unordered_pair(a, b));
        return it == observed.end() ? typical : it->second;
    }
};

// The slope relates log alignment decay within a group to decay in the genome anchors.
struct Rate {
    float sequence = 0, genome = 0;
    float estimate() const { return sequence / genome; }

    static Rate from_hit(const Edge& e, float affinity) {
        if (affinity > 0.93f || e.score < 0.18f || e.reciprocal() < 0.88f) return {};
        return {-std::log(std::min(1.0f, e.score)), -std::log(affinity)};
    }

    void add(Rate other) {
        sequence += other.sequence;
        genome += other.genome;
    }
};

class Partition {
    struct Group {
        u32 parent, size = 1;
        u32 genome, clade, side;
        u64 mask;
        Rate rate;
    };
    std::vector<Group> groups;
    std::vector<std::vector<u32>> taxa;
    const GenomeRelations& genomes;

    bool contains_genome(u32 group, u32 genome) const {
        const auto& list = taxa[group];
        if (list.empty()) return groups[group].genome == genome;
        return std::binary_search(list.begin(), list.end(), genome);
    }

public:
    enum class Overlap { none, local, widespread };

    Partition(const Proteomes& data, const GenomeRelations& relationships) : genomes(relationships) {
        groups.reserve(data.proteins.size());
        if (data.genomes > 64) taxa.resize(data.proteins.size());
        for (u32 i = 0; i < data.proteins.size(); ++i) {
            const u32 genome = data.proteins[i].genome;
            const u32 side = genomes.root_side.empty() ? unknown : genomes.root_side[genome];
            groups.push_back({i, 1, genome, genomes.close_clade[genome], side, 1ULL << (genome % 64), {}});
        }
    }

    u32 root(u32 i) {
        while (groups[i].parent != i) {
            groups[i].parent = groups[groups[i].parent].parent;
            i = groups[i].parent;
        }
        return i;
    }

    u32 size(u32 root) const { return groups[root].size; }
    u32 clade(u32 root) const { return groups[root].clade; }
    u32 root_side(u32 root) const { return groups[root].side; }

    bool consistent(u32 a, u32 b, float score, float affinity) const {
        const auto x = groups[a].rate, y = groups[b].rate;
        const bool broad_a = groups[a].clade == unknown && x.genome >= 0.40f;
        const bool broad_b = groups[b].clade == unknown && y.genome >= 0.40f;
        if (!broad_a && !broad_b) return true;
        if (x.genome >= 0.095f && y.genome >= 0.095f) {
            const float lower = std::pow(affinity, std::max(x.estimate(), y.estimate()));
            if (lower >= 0.66f) {
                const float upper = std::pow(affinity, std::min(x.estimate(), y.estimate()));
                return score >= 0.38f * (lower + upper);
            }
            if (broad_a && broad_b) return score >= 0.70f * lower;
        }
        if ((x.genome < 0.095f && broad_b) || (y.genome < 0.095f && broad_a)) {
            const auto anchored = broad_a ? x : y;
            const float expected = std::pow(affinity, anchored.estimate());
            if (expected >= 0.73f && score < 0.38f * expected) return false;
        }
        return true;
    }

    Overlap overlap(u32 a, u32 b) const {
        u64 common = groups[a].mask & groups[b].mask;
        if (!common) return Overlap::none;
        u32 shared_clade = unknown;
        const auto& regions = genomes.root_side.empty() ? genomes.close_clade : genomes.root_side;
        auto check = [&](u32 genome) {
            if (shared_clade == unknown) shared_clade = regions[genome];
            return shared_clade == regions[genome];
        };
        if (taxa.empty()) {
            while (common) {
                if (!check(__builtin_ctzll(common))) return Overlap::widespread;
                common &= common - 1;
            }
        } else {
            if (taxa[a].size() > taxa[b].size()) std::swap(a, b);
            if (taxa[a].empty()) {
                const u32 genome = groups[a].genome;
                if (contains_genome(b, genome)) return Overlap::local;
            } else {
                for (u32 genome : taxa[a]) {
                    if (contains_genome(b, genome) && !check(genome)) return Overlap::widespread;
                }
            }
        }
        return shared_clade == unknown ? Overlap::none : Overlap::local;
    }

    void join(u32 a, u32 b, Rate join_rate = {}) {
        if (a == b) return;
        if (groups[a].size < groups[b].size || (groups[a].size == groups[b].size && a > b))
            std::swap(a, b);
        auto& first = groups[a];
        auto& second = groups[b];
        second.parent = a;
        first.size += second.size;
        if (first.clade != second.clade) first.clade = unknown;
        if (first.side != second.side) first.side = unknown;
        first.mask |= second.mask;
        first.rate.add(second.rate);
        first.rate.add(join_rate);
        if (!taxa.empty()) {
            auto& into = taxa[a];
            auto& from = taxa[b];
            if (from.empty()) {
                if (into.empty() && first.genome != second.genome) into.push_back(first.genome);
                if (!into.empty()) {
                    const auto pos = std::lower_bound(into.begin(), into.end(), second.genome);
                    if (pos == into.end() || *pos != second.genome) into.insert(pos, second.genome);
                }
            } else {
                if (into.empty()) into.push_back(first.genome);
                if (into.size() < from.size()) into.swap(from);
                std::vector<u32> combined;
                combined.reserve(into.size() + from.size());
                std::set_union(into.begin(), into.end(), from.begin(), from.end(),
                               std::back_inserter(combined));
                into.swap(combined);
                std::vector<u32>().swap(from);
            }
        }
    }
};

struct Link {
    u64 groups;
    u32 edge;
    bool swapped;
};

struct OutsideSupport {
    u64 genomes = 0;
    unsigned links = 0;
    float strongest = 0, preference = 0;

    void add(u32 genome, float score, float relative, float rival) {
        if (relative < 0.91f || rival < 0.34f || score < 0.083f) return;
        genomes |= 1ULL << (genome % 64);
        ++links;
        strongest = std::max(strongest, score);
        preference = std::max(preference, rival);
    }

    float strength(float within, bool broad = false) const {
        if (broad) {
            const bool corroborated = (genomes & (genomes - 1)) || links >= 3;
            return corroborated && preference >= 0.49f && within >= 0.69f * strongest ?
                   strongest * (0.52f + 0.25f * preference) : 0;
        }
        const bool multiple = (genomes & (genomes - 1)) || (links >= 3 && preference >= 0.55f);
        if (multiple && (within >= 0.56f * strongest || preference >= 0.57f))
            return strongest * (0.74f + 0.22f * preference);
        if (strongest >= 0.14f && within >= 0.75f * strongest && preference >= 0.56f)
            return strongest * 0.66f;
        return 0;
    }
};

float link_strength(const Proteomes& data, const std::vector<Edge>& edges,
                    const std::vector<float>& cross_best, const GenomeRelations& genomes,
                    const Partition& groups, const Link* start, const Link* end) {
    const u32 a = start->groups >> 32;
    const u32 b = static_cast<u32>(start->groups);
    const u32 clade_a = groups.clade(a), clade_b = groups.clade(b);
    const auto overlap = groups.overlap(a, b);
    const auto& proteins = data.proteins;
    const u32 side_a = groups.root_side(a), side_b = groups.root_side(b);
    OutsideSupport outside_a, outside_b, root_a, root_b;
    float within = 0, within_side = 0;
    float best_reciprocal = 0, weak_reciprocal = 0, recent = 0, fragment = 0;
    unsigned weak_count = 0, fragment_count = 0;
    u32 first_a = unknown, first_b = unknown;
    bool alternate_a = false, alternate_b = false;
    for (auto it = start; it != end; ++it) {
        const auto& e = edges[it->edge];
        const auto& p = proteins[e.a];
        const auto& q = proteins[e.b];
        const u32 x = p.genome, y = q.genome;
        const float reciprocal = e.reciprocal();
        if (genomes.close_clade[x] == genomes.close_clade[y] && reciprocal >= 0.50f)
            within = std::max(within, e.score);
        const float short_self = std::max(1, std::min(p.self, q.self));
        const float long_self = std::max(p.self, q.self);
        const float length_ratio = long_self / short_self;
        if (length_ratio >= 2.8f) {
            const u32 short_group = ((p.self < q.self) != it->swapped) ? a : b;
            const float short_score = e.score * alignment_scale(p.self, q.self) / short_self;
            if (groups.size(short_group) == 1 && short_score >= 0.37f && e.one_way() >= 0.90f) {
                fragment = std::max(fragment, short_score);
                ++fragment_count;
            }
            continue;
        }
        if (x == y) {
            if (e.score >= 0.29f && reciprocal >= 0.63f &&
                e.score >= 0.86f * std::max(cross_best[e.a], cross_best[e.b]))
                recent = std::max(recent, e.score);
            continue;
        }
        if (!groups.consistent(a, b, e.score, genomes.affinity(x, y))) continue;
        if (reciprocal >= 0.80f && e.score >= 0.094f) {
            const u32 pa = it->swapped ? e.b : e.a;
            const u32 pb = it->swapped ? e.a : e.b;
            if (first_a == unknown) {
                first_a = pa;
                first_b = pb;
            }
            alternate_a |= pa != first_a;
            alternate_b |= pb != first_b;
        }
        if (reciprocal >= 0.94f && e.score >= 0.078f) {
            weak_reciprocal = std::max(weak_reciprocal, e.score);
            ++weak_count;
        }
        if (reciprocal >= 0.82f && e.score >= 0.112f) {
            best_reciprocal = std::max(best_reciprocal, e.score * (0.5f + 0.5f * reciprocal));
        }
        const auto cx = genomes.close_clade[x], cy = genomes.close_clade[y];
        if (cx != cy) {
            if (cx == clade_a) outside_a.add(y, e.score, e.preference_a(), e.preference_b());
            if (cy == clade_a) outside_a.add(x, e.score, e.preference_b(), e.preference_a());
            if (cx == clade_b) outside_b.add(y, e.score, e.preference_a(), e.preference_b());
            if (cy == clade_b) outside_b.add(x, e.score, e.preference_b(), e.preference_a());
        }
        if (!genomes.root_side.empty()) {
            const u32 sx = genomes.root_side[x], sy = genomes.root_side[y];
            if (sx == sy) {
                if (reciprocal >= 0.50f) within_side = std::max(within_side, e.score);
            } else {
                if (sx == side_a) root_a.add(y, e.score, e.preference_a(), e.preference_b());
                if (sy == side_a) root_a.add(x, e.score, e.preference_b(), e.preference_a());
                if (sx == side_b) root_b.add(y, e.score, e.preference_a(), e.preference_b());
                if (sy == side_b) root_b.add(x, e.score, e.preference_b(), e.preference_a());
            }
        }
    }
    if (overlap == Partition::Overlap::widespread)
        return best_reciprocal >= 0.92f && weak_count >= 3 ? best_reciprocal : 0;
    const u32 smaller = std::min(groups.size(a), groups.size(b));
    if (overlap == Partition::Overlap::none) {
        if (smaller >= 4 && best_reciprocal < 0.33f && (!alternate_a || !alternate_b)) return 0;
        if (best_reciprocal) return best_reciprocal;
        if (weak_count >= 2 || (weak_count && smaller == 1)) return weak_reciprocal * 0.82f;
    } else {
        if (recent) return recent;
        if (clade_a != clade_b) {
            if (clade_a != unknown && clade_b == unknown) recent = outside_a.strength(within);
            if (clade_b != unknown && clade_a == unknown) recent = outside_b.strength(within);
            if (recent) return recent;
        }
        if (side_a != side_b) {
            if (side_a != unknown && side_b == unknown) recent = root_a.strength(within_side, true);
            if (side_b != unknown && side_a == unknown) recent = root_b.strength(within_side, true);
            if (recent) return recent;
        }
        if (best_reciprocal >= 0.46f && weak_count >= 2) return best_reciprocal * 0.78f;
    }
    if (smaller == 1 && (fragment_count >= 2 || fragment >= 0.74f))
        return fragment * 0.24f;
    return 0;
}

void attach_supported(const Proteomes& data, const std::vector<Edge>& edges,
                      const std::vector<float>& cross_best, const GenomeRelations& genomes,
                      Partition& groups) {
    struct Attachment {
        u32 a, b;
        float strength;
    };
    struct BestLink {
        u32 index = unknown;
        float best = 0, next = 0;
        void visit(u32 i, float s) {
            if (s > best) {
                next = best;
                best = s;
                index = i;
            } else {
                next = std::max(next, s);
            }
        }
    };
    std::vector<BestLink> best(data.proteins.size());
    std::vector<Link> links;
    std::vector<Attachment> attachments;
    std::vector<u32> ordered;
    for (int pass = 0; pass < 4; ++pass) {
        links.clear();
        attachments.clear();
        ordered.clear();
        std::fill(best.begin(), best.end(), BestLink{});
        for (u32 i = 0; i < edges.size(); ++i) {
            const auto& e = edges[i];
            if (e.score < 0.071f || e.one_way() < 0.68f) continue;
            const u32 a = groups.root(e.a), b = groups.root(e.b);
            if (a != b) links.push_back({unordered_pair(a, b), i, a > b});
        }
        if (links.empty()) break;
        std::sort(links.begin(), links.end(), [](const Link& a, const Link& b) {
            return a.groups < b.groups;
        });
        for (size_t i = 0; i < links.size();) {
            size_t j = i + 1;
            while (j < links.size() && links[i].groups == links[j].groups) ++j;
            const float strength = link_strength(data, edges, cross_best, genomes, groups,
                                                 links.data() + i, links.data() + j);
            if (strength > 0) {
                const u32 a = links[i].groups >> 32, b = static_cast<u32>(links[i].groups);
                best[a].visit(attachments.size(), strength);
                best[b].visit(attachments.size(), strength);
                attachments.push_back({a, b, strength});
            }
            i = j;
        }
        for (u32 i = 0; i < attachments.size(); ++i) {
            const auto& att = attachments[i];
            const auto pa = best[att.a], pb = best[att.b];
            const auto clear = [&](BestLink candidate) {
                return candidate.index == i && candidate.best >= 1.12f * candidate.next;
            };
            if ((pa.index == i && pb.index == i && (clear(pa) || clear(pb))) ||
                (groups.size(att.a) == 1 && clear(pa)) ||
                (groups.size(att.b) == 1 && clear(pb))) {
                ordered.push_back(i);
            }
        }
        std::sort(ordered.begin(), ordered.end(), [&](u32 i, u32 j) {
            const auto& a = attachments[i];
            const auto& b = attachments[j];
            if (a.strength != b.strength) return a.strength > b.strength;
            return std::tie(a.a, a.b) < std::tie(b.a, b.b);
        });
        unsigned merged = 0;
        for (const u32 i : ordered) {
            const auto att = attachments[i];
            if (groups.root(att.a) != att.a || groups.root(att.b) != att.b ||
                best[att.a].index == unknown || best[att.b].index == unknown) continue;
            groups.join(att.a, att.b);
            best[att.a].index = best[att.b].index = unknown;
            ++merged;
        }
        if (!merged) break;
    }
}

}  // namespace

std::vector<u32> infer_groups(const Proteomes& data, std::vector<Edge>& edges, unsigned threads) {
    const auto& proteins = data.proteins;
    if (edges.empty()) {
        std::vector<u32> singletons(proteins.size());
        std::iota(singletons.begin(), singletons.end(), 0);
        return singletons;
    }
    const auto cross = rank_hits(data, edges, threads);
    GenomeRelations genomes(data, edges);
    Partition groups(data, genomes);
    struct RankedEdge {
        u32 index;
        float priority;
    };
    std::vector<RankedEdge> candidates;
    candidates.reserve(edges.size() / 3);
    std::vector<float> best_scaled(proteins.size());
    auto edge_genomes = [&](const Edge& e) {
        return std::pair{proteins[e.a].genome, proteins[e.b].genome};
    };
    for (const auto& e : edges) {
        const auto [a, b] = edge_genomes(e);
        if (a == b) continue;
        const float scaled = e.score / genomes.affinity(a, b);
        best_scaled[e.a] = std::max(best_scaled[e.a], scaled);
        best_scaled[e.b] = std::max(best_scaled[e.b], scaled);
    }
    for (u32 i = 0; i < edges.size(); ++i) {
        const auto& e = edges[i];
        const auto [a, b] = edge_genomes(e);
        if (a == b) {
            const float cross_evidence = std::max(cross[e.a], cross[e.b]);
            if (e.score >= (cross_evidence ? 0.28f : 0.51f) && e.reciprocal() >= 0.74f &&
                e.score >= 0.95f * cross_evidence) {
                candidates.push_back({i, e.score});
            }
            continue;
        }
        if (e.score < 0.095f || e.reciprocal() < (e.score < 0.16f ? 0.89f : 0.79f)) continue;
        const float affinity = genomes.affinity(a, b);
        const float normalized = e.score / affinity;
        const float overall = std::max(best_scaled[e.a], best_scaled[e.b]);
        if (normalized < 0.22f * overall) continue;
        if (std::max(proteins[e.a].self, proteins[e.b].self) >=
            2.8f * std::min(proteins[e.a].self, proteins[e.b].self) && e.score < 0.36f) continue;
        candidates.push_back({i, e.score * (0.5f + 0.5f * e.reciprocal()) / std::sqrt(affinity)});
    }
    std::sort(candidates.begin(), candidates.end(), [&](RankedEdge a, RankedEdge b) {
        if (a.priority != b.priority) return a.priority > b.priority;
        const auto& x = edges[a.index];
        const auto& y = edges[b.index];
        return std::tie(x.a, x.b) < std::tie(y.a, y.b);
    });
    for (const auto rank : candidates) {
        const auto& e = edges[rank.index];
        const auto [x, y] = edge_genomes(e);
        const u32 a = groups.root(e.a), b = groups.root(e.b);
        if (a == b) continue;
        const auto overlap = groups.overlap(a, b);
        if (overlap == Partition::Overlap::widespread && e.score < 0.965f) continue;
        if (overlap != Partition::Overlap::none && x != y) {
            if (e.score < 0.83f) continue;
            if (std::min(groups.size(a), groups.size(b)) > 1 && e.reciprocal() < 0.97f) continue;
        }
        if (x == y && std::min(groups.size(a), groups.size(b)) > 1 &&
            e.score < std::min(cross[e.a], cross[e.b])) continue;
        const u32 smaller = std::min(groups.size(a), groups.size(b));
        if (x != y && ((smaller > 1 && e.score < 0.18f) ||
                       (smaller >= 4 && e.score < 0.33f))) continue;
        const float affinity = genomes.affinity(x, y);
        if (x != y && !groups.consistent(a, b, e.score, affinity)) continue;
        groups.join(a, b, Rate::from_hit(e, affinity));
    }
    std::vector<RankedEdge>().swap(candidates);
    attach_supported(data, edges, cross, genomes, groups);
    std::vector<u32> roots(proteins.size());
    for (u32 i = 0; i < proteins.size(); ++i) roots[i] = groups.root(i);
    return roots;
}
