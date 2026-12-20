// Scan both orientations of 30-mer probes against FASTA or four-line FASTQ on stdin.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

struct Target {
    size_t probe;
    int mismatches;
    char orientation;
};
struct Match {
    int mismatches = 2;
    size_t position = 0;
    char orientation = '.';
};
struct Probe {
    std::string id;
    uint64_t exact = 0;
    uint64_t near = 0;
};

constexpr uint64_t word_mask = (uint64_t{1} << 60) - 1;
constexpr uint64_t bucket_mask = (uint64_t{1} << 24) - 1;

int base(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

uint64_t encode(const std::string& sequence) {
    if (sequence.size() != 30) throw std::runtime_error("Expected a 30-mer");
    uint64_t value = 0;
    for (char c : sequence) {
        const int code = base(c);
        if (code < 0) throw std::runtime_error("Non-ACGT probe");
        value = (value << 2) | code;
    }
    return value;
}

int main(int argc, char** argv) try {
    if (argc != 5) throw std::runtime_error(
        "Usage: stage1b_scan probes.tsv fasta|fastq 0|1 output_prefix < uncompressed_input");
    const std::string mode = argv[2], tolerance = argv[3], prefix = argv[4];
    if ((mode != "fasta" && mode != "fastq") || (tolerance != "0" && tolerance != "1"))
        throw std::runtime_error("Unexpected input mode or tolerance");
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    std::ifstream input(argv[1]);
    if (!input) throw std::runtime_error("Cannot open probe table");
    std::vector<Probe> probes;
    std::unordered_map<uint64_t, std::vector<Target>> index;
    std::vector<bool> buckets(bucket_mask + 1);
    std::string line;
    std::getline(input, line);
    while (std::getline(input, line)) {
        std::array<std::string, 11> cells;
        std::istringstream row(line);
        for (auto& cell : cells)
            if (!std::getline(row, cell, '\t')) throw std::runtime_error("Invalid probe row");
        const size_t id = probes.size();
        probes.push_back({cells[0]});
        for (int j = 9; j <= 10; ++j) {
            const auto code = encode(cells[j]);
            const char orientation = j == 9 ? '+' : '-';
            index[code].push_back({id, 0, orientation});
            if (tolerance == "1")
                for (int offset = 0; offset < 60; offset += 2)
                    for (uint64_t delta = 1; delta <= 3; ++delta)
                        index[code ^ (delta << offset)].push_back({id, 1, orientation});
        }
    }
    if (probes.empty()) throw std::runtime_error("Empty probe table");
    for (const auto& entry : index) buckets[entry.first & bucket_mask] = true;

    std::ofstream hits(prefix + ".hits.tsv"), counts(prefix + ".counts.tsv");
    if (!hits || !counts) throw std::runtime_error("Cannot open output files");
    hits << "probe\tread_or_contig\tmismatches\toffset_0based\torientation\tsequence\tquality\n";
    std::vector<Match> matches(probes.size());
    std::vector<size_t> touched;
    uint64_t word = 0, entries = 0, bases = 0;
    size_t position = 0, valid = 0, longest = 0, shortest = SIZE_MAX;
    std::string name;
    auto scan = [&](const std::string& sequence) {
        for (const char c : sequence) {
            ++position;
            const int value = base(c);
            if (value < 0) {
                word = valid = 0;
                continue;
            }
            word = ((word << 2) | value) & word_mask;
            valid = std::min<size_t>(valid + 1, 30);
            if (valid < 30 || !buckets[word & bucket_mask]) continue;
            const auto found = index.find(word);
            if (found == index.end()) continue;
            for (const auto& target : found->second) {
                auto& probe = probes[target.probe];
                if (mode == "fasta") {
                    auto& count = target.mismatches ? probe.near : probe.exact;
                    if (++count <= 3)
                        hits << probe.id << '\t' << name << '\t' << target.mismatches << '\t'
                             << position - 30 << '\t' << target.orientation << "\t\t\n";
                } else {
                    auto& match = matches[target.probe];
                    if (match.mismatches == 2) touched.push_back(target.probe);
                    if (target.mismatches < match.mismatches)
                        match = {target.mismatches, position - 30, target.orientation};
                }
            }
        }
    };
    while (std::getline(std::cin, line)) {
        if (mode == "fastq") {
            std::string seq, separator, qual;
            if (line.empty() || line[0] != '@' || !std::getline(std::cin, seq)
                || !std::getline(std::cin, separator) || !std::getline(std::cin, qual)
                || separator.empty() || separator[0] != '+' || seq.size() != qual.size())
                throw std::runtime_error("Invalid or truncated FASTQ record");
            name = line.substr(1, line.find_first_of(" \t") - 1);
            word = position = valid = 0;
            ++entries;
            bases += seq.size();
            shortest = std::min(shortest, seq.size());
            longest = std::max(longest, seq.size());
            scan(seq);
            for (const size_t id : touched) {
                auto& probe = probes[id];
                const auto& match = matches[id];
                ++(match.mismatches ? probe.near : probe.exact);
                hits << probe.id << '\t' << name << '\t' << match.mismatches << '\t'
                     << match.position << '\t' << match.orientation << '\t' << seq << '\t' << qual << '\n';
                matches[id] = {};
            }
            touched.clear();
        } else if (!line.empty() && line[0] == '>') {
            name = line.substr(1, line.find_first_of(" \t") - 1);
            word = position = valid = 0;
            ++entries;
        } else {
            if (name.empty()) throw std::runtime_error("Missing FASTA header");
            bases += line.size();
            scan(line);
        }
    }
    if (!std::cin.eof() || entries == 0) throw std::runtime_error("Empty or unreadable sequence input");
    counts << "probe\texact\tone_mismatch\n";
    for (const auto& probe : probes)
        counts << probe.id << '\t' << probe.exact << '\t' << probe.near << '\n';
    hits.close();
    counts.close();
    if (!hits || !counts) throw std::runtime_error("Incomplete output");
    std::cerr << entries << " records, " << bases << " bases";
    if (mode == "fastq") std::cerr << ", read lengths " << shortest << '-' << longest;
    std::cerr << '\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
