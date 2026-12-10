#include "common.hpp"

namespace {
bool space(unsigned char c) {
    return c == ' ' || (c >= '\t' && c <= '\r');
}

size_t header_separator(std::string_view line, size_t i) {
    const auto c = static_cast<unsigned char>(line[i]);
    if (space(c) || (c >= 0x1c && c <= 0x1f)) return 1;
    const auto tail = line.substr(i);
    if (tail.size() >= 2 && c == 0xc2) {
        const auto b = static_cast<unsigned char>(tail[1]);
        if (b == 0x85 || b == 0xa0) return 2;
    }
    if (tail.size() >= 3 && c >= 0xe1 && c <= 0xe3) {
        const unsigned b = static_cast<unsigned char>(tail[1]);
        const unsigned d = static_cast<unsigned char>(tail[2]);
        const unsigned cp = ((c & 15U) << 12) | ((b & 63U) << 6) | (d & 63U);
        if (cp == 0x1680 || (cp >= 0x2000 && cp <= 0x200a) || cp == 0x2028 || cp == 0x2029 ||
            cp == 0x202f || cp == 0x205f || cp == 0x3000) return 3;
    }
    return 0;
}

void add_fasta(std::string_view data, Proteomes& out) {
    static const auto encoding = [] {
        std::array<uint8_t, 256> enc;
        enc.fill(20);
        for (uint8_t i = 0; i < 20; ++i) {
            enc[amino_acids[i]] = i;
            enc[amino_acids[i] - 'A' + 'a'] = i;
        }
        return enc;
    }();
    Protein protein{{}, {}, out.genomes};
    auto commit = [&] {
        if (protein.id.empty()) return;
        out.proteins.push_back(std::move(protein));
        protein = Protein{{}, {}, out.genomes};
    };
    while (!data.empty()) {
        const auto line_end = data.find('\n');
        const auto line = data.substr(0, line_end);
        if (!line.empty() && line.front() == '>') {
            commit();
            size_t start = 1;
            while (start < line.size()) {
                const size_t length = header_separator(line, start);
                if (!length) break;
                start += length;
            }
            size_t end = start;
            while (end < line.size() && !header_separator(line, end)) ++end;
            if (start == end) throw std::runtime_error("Empty FASTA identifier");
            protein.id.assign(line.substr(start, end - start));
        } else if (!protein.id.empty()) {
            for (unsigned char c : line) {
                if (space(c) || c == '*') continue;
                const uint8_t aa = encoding[c];
                protein.seq.push_back(static_cast<char>(aa));
                protein.self += std::max(0, static_cast<int>(blosum[aa][aa]));
                if (protein.seq.size() > 100000000)
                    throw std::runtime_error("Protein too long for 32-bit alignment coordinates");
            }
        }
        if (line_end == std::string_view::npos) break;
        data.remove_prefix(line_end + 1);
    }
    commit();
    ++out.genomes;
}

u64 tar_size(const char* field) {
    if (static_cast<unsigned char>(field[0]) == 0x80) {
        if (field[1] || field[2] || field[3]) throw std::runtime_error("Tar member too large");
        u64 size = 0;
        for (int i = 4; i < 12; ++i) size = size * 256 + static_cast<unsigned char>(field[i]);
        return size;
    }
    u64 size = 0;
    for (int i = 0; i < 12 && field[i]; ++i) {
        if (field[i] == ' ') continue;
        if (field[i] < '0' || field[i] > '7') throw std::runtime_error("Invalid tar size");
        size = size * 8 + field[i] - '0';
    }
    return size;
}

Proteomes read_proteomes(const char* path) {
    std::ifstream stream(path, std::ios::binary);
    if (!stream) throw std::runtime_error("Could not open proteome archive");
    Proteomes out;
    std::array<char, 512> header;
    std::string fasta;
    while (stream.read(header.data(), header.size())) {
        if (std::all_of(header.begin(), header.end(), [](char c) { return c == 0; })) break;
        const u64 size = tar_size(header.data() + 124);
        const auto type = header[156];
        if (size > static_cast<u64>(std::numeric_limits<std::streamsize>::max()) - 512)
            throw std::runtime_error("Tar member too large");
        const auto padding = static_cast<std::streamoff>((512 - (size % 512)) % 512);
        if (!type || type == '0') {
            fasta.resize(size);
            if (!stream.read(fasta.data(), size)) throw std::runtime_error("Truncated tar member");
            add_fasta(fasta, out);
            stream.ignore(padding);
        } else if (type == 'x' || type == 'g' || type == 'L') {
            stream.ignore(size + padding);
        } else {
            throw std::runtime_error("Expected a flat tar of regular FASTA files");
        }
    }
    if (out.proteins.empty()) throw std::runtime_error("No FASTA proteins found");
    if (out.proteins.size() >= std::numeric_limits<u32>::max())
        throw std::runtime_error("Too many proteins for 32-bit sequence indices");
    return out;
}

void write_result(const char* path, const std::vector<Protein>& proteins, const std::vector<u32>& groups) {
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Could not open output TSV");
    std::vector<u32> labels(proteins.size(), 0);
    u32 next = 0;
    for (u32 i = 0; i < proteins.size(); ++i) {
        auto& label = labels[groups[i]];
        if (!label) label = ++next;
        out << "OG" << label << '\t' << proteins[i].id << '\n';
    }
    out.close();
    if (!out) throw std::runtime_error("Could not finish output TSV");
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 4) throw std::runtime_error("Expected archive path, output path and thread count");
        size_t parsed = 0;
        const auto supplied = std::stoul(argv[3], &parsed);
        if (parsed != std::strlen(argv[3]) || supplied == 0 || supplied > 65535)
            throw std::runtime_error("Invalid thread count");
        const unsigned available = std::thread::hardware_concurrency();
        const unsigned threads = available ? std::min<unsigned>(supplied, available) : supplied;
        auto stage = Clock::now();
        const auto data = read_proteomes(argv[1]);
        log_stage("input", stage);
        auto edges = data.genomes > 1 ? homology(data, threads) : std::vector<Edge>{};
        log_stage("homology", stage);
        const auto groups = infer_groups(data, edges, threads);
        log_stage("partition", stage);
        write_result(argv[2], data.proteins, groups);
        log_stage("output", stage);
    } catch (const std::exception& error) {
        std::cerr << "TaxonBraid: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
