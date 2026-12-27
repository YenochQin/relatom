// Offline ANG-CSFS position-window study. See evidence-0131-angular-windowed-csc.md.
// C++17, little-endian hosts. No solver, descriptor library or MPI dependency.
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>
#include <map>
#include <regex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fs = std::filesystem;
using u64 = std::uint64_t;
using u32 = std::uint32_t;
using std::string;
using std::to_string;
using std::vector;

static void require(bool ok, const string& message) {
    if (!ok) throw std::runtime_error(message);
}

static u64 number(const string& s) {
    u64 n{};
    auto r = std::from_chars(s.data(), s.data() + s.size(), n);
    require(r.ec == std::errc{} && r.ptr == s.data() + s.size(), "invalid integer " + s);
    return n;
}

static vector<unsigned> numbers(const string& s, unsigned low, unsigned high) {
    vector<unsigned> result;
    std::istringstream values(s);
    string field;
    while (std::getline(values, field, ',')) {
        u64 n = number(field);
        require(n >= low && n <= high, "out of range: " + field);
        result.push_back(static_cast<unsigned>(n));
    }
    require(!result.empty() && s.back() != ',', "expected comma-separated integers");
    std::sort(result.begin(), result.end());
    require(std::adjacent_find(result.begin(), result.end()) == result.end(), "duplicate number");
    return result;
}

struct Options {
    fs::path input, output, scan, scf;
    vector<unsigned> powers{16,17,18,19,20,21,22,23}, required;
    unsigned workers = 1, capacity = 0;
    bool singles = false;
};

static Options parse(int argc, char** argv) {
    const string usage =
        "usage: analyze_angular_windows INPUT NEW_OUTPUT (--required 1,2,... | --scf-stdout FILE) "
        "[--singles] [--powers 16,17,...,23] [--capacity 65536] [--workers 1] [--scan-csv FILE]";
    require(argc >= 5, usage);
    Options o;
    o.input = argv[1];
    o.output = argv[2];
    for (int i = 3; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--singles") { o.singles = true; continue; }
        require(++i < argc, usage);
        string value = argv[i];
        if (arg == "--required") o.required = numbers(value, 1, 65535);
        else if (arg == "--scf-stdout") o.scf = value;
        else if (arg == "--powers") o.powers = numbers(value, 1, 30);
        else if (arg == "--scan-csv") o.scan = value;
        else if (arg == "--workers" || arg == "--capacity") {
            u64 n = number(value);
            require(n && n <= 65536, "invalid " + arg);
            if (arg == "--workers") o.workers = static_cast<unsigned>(n);
            else o.capacity = static_cast<unsigned>(n);
        } else throw std::runtime_error(usage);
    }
    require(o.required.empty() != o.scf.empty(), usage);
    return o;
}

// Use the complete radial order, including fixed orbitals. The order in the
// "Varied orbitals" field is an update order, not the numbering in LAB.
static vector<unsigned> varied_orbitals(const fs::path& file, u64 count) {
    std::ifstream in(file);
    std::map<string,unsigned> ids;
    vector<unsigned> result;
    string line, word;
    bool radial = false, varied = false;
    while (std::getline(in,line)) {
        while (!line.empty() && (line.back() == '\r' || line.back() == ' ' || line.back() == '\t'))
            line.pop_back();
        const auto first = line.find_first_not_of(" \t");
        string text = first == string::npos ? "" : line.substr(first);
        if (text == "Radial functions") {
            require(!radial && ids.empty(), "multiple radial lists in SCF stdout");
            radial = true;
        } else if (radial && text.find("Enter orbitals to be varied") == 0) {
            radial = false;
            require(ids.size() == count, "radial list length disagrees with shard");
        } else if (radial) {
            std::istringstream words(text);
            while (words >> word) {
                const unsigned id = static_cast<unsigned>(ids.size()+1);
                require(ids.emplace(word,id).second, "duplicate radial label " + word);
            }
        } else {
            if (text.find("Varied orbitals ") == 0) {
                require(result.empty() && ids.size() == count, "ambiguous SCF stdout");
                text.erase(0,16);
                varied = true;
            } else if (first != 20) varied = false;
            if (!varied) continue;
            std::istringstream words(text);
            while (words >> word) {
                require(ids.count(word), "unknown varied orbital " + word);
                result.push_back(ids.at(word));
            }
        }
    }
    std::sort(result.begin(),result.end());
    require(in.eof() && !radial && !result.empty() &&
            std::adjacent_find(result.begin(),result.end()) == result.end(),
            "cannot resolve a unique varied set from SCF stdout, use --required");
    return result;
}

static u64 align8(u64 bytes) { return (bytes + 7) & ~u64(7); }
static u64 segment_bytes(u64 n, unsigned width) { return align8(width * n) + 8 * n; }

template<class T>
static void read_at(std::ifstream& in, u64 offset, T* data, u64 count) {
    in.seekg(static_cast<std::streamoff>(offset));
    if (count) in.read(reinterpret_cast<char*>(data), static_cast<std::streamsize>(count * sizeof(T)));
    if (!in) throw std::runtime_error("short read at byte " + to_string(offset));
}

template<class T, size_t N>
static T field(const std::array<char,N>& bytes, size_t offset) {
    T value;
    std::memcpy(&value, bytes.data() + offset, sizeof(value));
    return value;
}

struct Block {
    u64 columns, positions, groups, count, sparse, data, directory, end;
    std::array<char,24> symmetry;
};

struct Shard {
    fs::path path;
    std::array<char,184> header;
    u32 rank, ranks, radix, channels, capacity;
    u64 orbitals, generation, bytes;
    vector<Block> blocks;
};

static Shard inspect(const fs::path& path) {
    Shard s{};
    s.path = path;
    s.bytes = fs::file_size(path);
    std::ifstream in(path, std::ios::binary);
    auto& h = s.header;
    read_at(in, 0, h.data(), h.size());
    auto i = [&](size_t off) { return field<u32>(h, off); };
    auto q = [&](size_t off) { return field<u64>(h, off); };
    s.capacity = i(80);
    s.rank = i(88);
    s.ranks = i(92);
    s.radix = i(96);
    s.channels = i(100) + 2;
    s.generation = q(104);
    s.orbitals = q(128);
    const u64 blocks = q(112), footer = q(160);
    require(std::memcmp(h.data(), "ANG-CSFS", 8) == 0 && i(72) == 184 && i(76) == 88 &&
            i(84) == 1 && q(152) == 184 && i(176) <= 2 && i(180) == 1, "unsupported ANG-CSFS header");
    require(std::all_of(h.begin()+8, h.begin()+72, [](char c) {
        return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f');
    }), "invalid basis identifier");
    require(s.capacity && s.capacity <= 65536 && s.rank < s.ranks && s.ranks <= INT32_MAX &&
            s.orbitals && s.orbitals < s.radix && s.radix <= 65536 && i(100) <= 65535 &&
            s.generation <= INT64_MAX && q(120) && q(120) <= INT32_MAX &&
            std::isfinite(field<double>(h,168)) && field<double>(h,168) >= 0, "invalid metadata");
    require(s.bytes >= 296 && s.bytes <= INT64_MAX && footer == s.bytes - 24 &&
            blocks && blocks <= (footer - 184) / 88 && blocks <= q(120), "invalid file extent");
    std::array<char,24> tail;
    read_at(in, footer, tail.data(), tail.size());
    require(field<u64>(tail,0) == s.bytes && field<u64>(tail,8) == s.generation &&
            std::memcmp(tail.data()+16, "ANG-DONE", 8) == 0, "invalid footer");

    u64 next = 184 + blocks * 88, csf_total = 0;
    for (u64 j = 0; j < blocks; ++j) {
        std::array<char,88> entry;
        read_at(in, 184 + j * 88, entry.data(), entry.size());
        auto b = [&](size_t off) { return field<u64>(entry, off); };
        Block x{b(24), b(32), b(40), b(48), b(56), b(64), b(72), b(80), {}};
        std::copy_n(entry.begin(), 24, x.symmetry.begin());
        const u64 n = b(8), columns = x.columns;
        require(n && n <= q(120) && b(16) <= n && (i(176) || !b(16)) &&
                columns == (n <= s.rank ? 0 : 1 + (n - 1 - s.rank) / s.ranks), "invalid column partition");
        require(columns <= x.positions && x.positions < INT32_MAX && (columns || !x.positions) &&
                x.groups < INT32_MAX && x.groups <= x.count && bool(x.groups) == bool(x.count) &&
                (x.positions || !x.count) && x.count <= s.bytes / 12, "invalid block counts");
        const u64 payload = (x.count / s.capacity) * segment_bytes(s.capacity,4) +
                            segment_bytes(x.count % s.capacity,4);
        require(x.sparse == next && x.data == next + align8(4 * (columns + 1 + x.positions)) &&
                x.data <= x.directory && x.directory - x.data == payload &&
                x.directory <= x.end && x.end - x.directory == align8(8ULL * (s.channels+2) + 12*x.groups) &&
                x.end <= footer, "invalid block layout");
        next = x.end;
        csf_total += n;
        s.blocks.push_back(x);
    }
    require(next == footer && csf_total == q(120), "invalid block totals");
    return s;
}

static vector<Shard> discover(const Options& o) {
    const std::regex pattern(R"(mpi_([0-9]{3,})\.spin-angular)");
    vector<Shard> shards;
    auto add = [&](const fs::path& path) {
        try {
            auto s = inspect(path);
            std::smatch match;
            string name = path.filename().string();
            if (std::regex_match(name, match, pattern))
                require(number(match[1].str()) == s.rank, "filename rank mismatch");
            shards.push_back(std::move(s));
        } catch (const std::exception& e) { throw std::runtime_error(path.string() + ": " + e.what()); }
    };
    if (fs::is_directory(o.input)) {
        for (const auto& entry : fs::directory_iterator(o.input))
            if (entry.is_regular_file() && std::regex_match(entry.path().filename().string(), pattern))
                add(entry.path());
        std::sort(shards.begin(), shards.end(), [](const Shard& a, const Shard& b) { return a.rank < b.rank; });
        require(!shards.empty() && shards.size() == shards.front().ranks, "missing MPI shards");
        for (size_t r = 0; r < shards.size(); ++r) {
            const auto& a = shards.front();
            const auto& b = shards[r];
            require(b.rank == r, "duplicate or missing rank");
            auto header = b.header;
            for (size_t offset : {88,160})
                std::copy_n(a.header.begin()+offset, offset == 88 ? 4 : 8, header.begin()+offset);
            require(a.header == header, "mixed generations, basis or metadata");
            for (size_t j = 0; j < a.blocks.size(); ++j)
                require(a.blocks[j].symmetry == b.blocks[j].symmetry, "different symmetry blocks");
        }
    } else add(o.input); // Explicit file means a single-rank sample, even for MPI.
    return shards;
}

struct Traffic {
    u64 segments = 0, bytes = 0, packed = 0;
    void add(const Traffic& t) {
        segments += t.segments;
        bytes += t.bytes;
        packed += t.packed;
    }
};

// Small lengths dominate. Long lengths are stored sparsely, with no percentile binning.
struct Histogram {
    std::array<u64,256> small{};
    std::map<u64,u64> tail;
    void record(u64 n) {
        if (n < small.size()) ++small[n];
        else ++tail[n];
    }
    template<class F> void visit(F f) const {
        for (size_t i = 1; i < small.size(); ++i) if (small[i]) f(i,small[i]);
        for (auto [n,count] : tail) f(n,count);
    }
    void merge(const Histogram& h) {
        for (size_t i = 1; i < small.size(); ++i) small[i] += h.small[i];
        for (auto [n,count] : h.tail) tail[n] += count;
    }
};

struct Stats {
    u64 positions = 0, groups = 0, contributions = 0, windows = 0, runs = 0;
    u64 dictionary = 0, directory = 0, packed_directory = 0, structure = 0;
    u64 physical_structure = 0, wide_windows = 0;
    u64 peak_count = 0, peak_groups = 0;
    Histogram hist;
    Traffic all;
    vector<Traffic> hit;
    void merge(const Stats& b) {
        positions += b.positions;
        groups += b.groups;
        contributions += b.contributions;
        windows += b.windows;
        runs += b.runs;
        dictionary += b.dictionary;
        directory += b.directory;
        packed_directory += b.packed_directory;
        structure += b.structure;
        physical_structure += b.physical_structure;
        wide_windows += b.wide_windows;
        peak_count = std::max(peak_count,b.peak_count);
        peak_groups = std::max(peak_groups,b.peak_groups);
        hist.merge(b.hist);
        all.add(b.all);
        hit.resize(b.hit.size());
        for (size_t k = 0; k < hit.size(); ++k) hit[k].add(b.hit[k]);
    }
};

struct Window {
    u64 count = 0, groups = 0, mask = 0, extended = 0, introduced = 0;
    unsigned used = 0;
    bool wide(u64 discovered) const { return groups && discovered >= (1u << 21); }
    u64 directory_bytes(u64 discovered) const {
        return wide(discovered) ? 8*groups : align8(4*(groups+extended));
    }
};

// Each tile has just one unfinished physical segment. A bit denotes one selection.
// Charge each touched segment once even across groups and channel boundaries.
struct Layout {
    unsigned power, capacity, packed_width;
    vector<Window> tiles;
    Stats stats;
    u64 start = 0;
    Layout(unsigned p, unsigned cap, const Shard& s, const Block& b, size_t masks)
        : power(p), capacity(cap), packed_width(p && p <= 24 ? 3 : 4) {
        u64 size = p ? u64(1) << p : u64(1) << 31;
        const u64 k = (b.positions + size - 1) / size;
        require(k <= 1000000, "too many windows per rank/block, increase --powers");
        tiles.resize(k);
        stats.hit.resize(masks);
        stats.positions = b.positions;
        stats.groups = b.groups;
        stats.windows = k;
        stats.structure = b.data - b.sparse;
        // All full row lists are even. Only the column table and last window
        // can need padding, independently of each other.
        stats.physical_structure = p ? align8(4*(b.columns+1)) + align8(4*b.positions) + 16*k : stats.structure;
        if (p) stats.dictionary = 8 * (b.groups + s.channels + 1);
        else stats.directory = stats.packed_directory = b.end - b.directory;
    }

    void flush(Window& w) {
        const Traffic t{1,segment_bytes(w.used,4),segment_bytes(w.used,packed_width)};
        stats.all.add(t);
        for (u64 bits = w.mask; bits; bits &= bits - 1)
            stats.hit[__builtin_ctzll(bits)].add(t);
        w.used = 0;
        w.mask = 0;
    }

    void append(size_t index, u64 n, u64 mask, bool first) {
        auto& w = tiles[index];
        ++w.groups;
        w.introduced += first;
        w.count += n;
        w.extended += n > 2047;
        stats.hist.record(n);
        while (n) {
            unsigned take = static_cast<unsigned>(std::min<u64>(capacity - w.used, n));
            w.mask |= mask;
            w.used += take;
            n -= take;
            if (w.used == capacity) flush(w);
        }
    }

    void finish(const Block& b) {
        u64 discovered = 0;
        for (auto& w : tiles) {
            if (w.used) flush(w);
            discovered += w.introduced;
            stats.contributions += w.count;
            stats.runs += w.groups;
            stats.peak_count = std::max(stats.peak_count,w.count);
            stats.peak_groups = std::max(stats.peak_groups,w.groups);
            if (!power) continue;
            require(w.count < INT32_MAX && 2*w.groups <= INT32_MAX, "window too large, reduce --powers");
            stats.directory += 8*w.groups;
            // Already emitted windows retain their compact directories.
            stats.packed_directory += w.directory_bytes(discovered);
            stats.wide_windows += w.wide(discovered);
        }
        require(discovered == b.groups, "lost dictionary keys");
        require(stats.contributions == b.count, "lost contributions");
        if (!power) require(stats.runs == b.groups && stats.all.bytes == b.directory-b.data,
                            "source payload accounting mismatch");
    }
};

static u64 selection(u32 label, unsigned channel, const Shard& s, const vector<u64>& request) {
    const u64 radix = s.radix;
    const u64 first = label / (radix * radix), second = label % (radix * radix);
    const u64 a = first/radix, c = first%radix, b = second/radix, d = second%radix;
    if (!label || label > INT32_MAX || !b || b > d || d > s.orbitals ||
        (channel == 0 ? (first || b == d) :
         (!a || a > c || c > s.orbitals || first > second || (channel == 1 && a == c && b == d))))
        throw std::runtime_error("invalid integral label " + to_string(label));
    return request[a] | request[b] | request[c] | request[d];
}

// The source groups are ordered by (channel, LAB), then nondecreasing p.
// Filtering each group by window gives exactly the target run lengths, in file
// order for each window. Preserve open runs across source segment boundaries.
static vector<Layout> analyze(const Shard& s, const Block& b, const Options& o) {
    std::ifstream in(s.path, std::ios::binary);
    vector<u64> channels(s.channels+1), offsets(b.groups+1), request(s.orbitals+1);
    vector<u32> labels(b.groups), pos(s.capacity);
    read_at(in,b.directory,channels.data(),channels.size());
    const u64 group_start = b.directory + 8*channels.size();
    read_at(in,group_start,offsets.data(),offsets.size());
    read_at(in,group_start + 8*offsets.size(),labels.data(),labels.size());
    require(channels.front() == 0 && channels.back() == b.groups && std::is_sorted(channels.begin(),channels.end()) &&
            offsets.front() == 0 && offsets.back() == b.count, "invalid group directory");
    for (size_t k = 0; k < o.required.size(); ++k)
        request[o.required[k]] = 1 | (o.singles ? u64(1) << (k+1) : 0);
    const size_t masks = 1 + (o.singles ? o.required.size() : 0);
    vector<Layout> layouts;
    layouts.reserve(o.powers.size()+1);
    for (unsigned power : o.powers)
        layouts.emplace_back(power,o.capacity ? o.capacity : s.capacity,s,b,masks);
    layouts.emplace_back(0,s.capacity,s,b,masks); // exact current file baseline
    const auto last = layouts.size()-1;
    u64 next = b.data, segment_end = 0, segment_start = 0;
    unsigned channel = 0;
    for (u64 g = 0; g < b.groups; ++g) {
        while (channels[channel+1] <= g) ++channel;
        const u64 begin = offsets[g], end = offsets[g+1];
        if (begin >= end || end > b.count || (channels[channel] != g && labels[g-1] >= labels[g]))
            throw std::runtime_error("invalid offsets or key order in group " + to_string(g+1));
        const u64 mask = selection(labels[g],channel,s,request);
        layouts.back().append(0,end-begin,mask,true);
        u32 previous = 0;
        for (size_t l = 0; l < last; ++l) layouts[l].start = begin;
        for (u64 j = begin; j < end;) {
            if (j == segment_end) {
                const u64 n = std::min<u64>(s.capacity,b.count-j);
                read_at(in,next,pos.data(),n);
                next += segment_bytes(n,4); // skip alignment and all binary64 values
                segment_start = j;
                segment_end = j+n;
            }
            const u64 stop = std::min(end,segment_end);
            for (; j < stop; ++j) {
                const u32 p = pos[j-segment_start]-1; // zero-based, including at window boundaries
                if (p >= b.positions || p < previous)
                    throw std::runtime_error("out-of-range or decreasing position at record " + to_string(j+1));
                const u32 changed = previous ^ p;
                if (j != begin && (changed >> o.powers.front())) {
                    for (size_t l = 0; l < last && (changed >> layouts[l].power); ++l) {
                        auto& a = layouts[l];
                        a.append(previous >> a.power,j-a.start,mask,a.start == begin);
                        a.start = j;
                    }
                }
                previous = p;
            }
        }
        for (size_t l = 0; l < last; ++l) {
            auto& a = layouts[l];
            a.append(previous >> a.power,end-a.start,mask,a.start == begin);
        }
    }
    require(next == b.directory, "source segment offset mismatch");
    for (auto& a : layouts) a.finish(b);
    return layouts;
}

static string fraction(u64 a, u64 b) {
    if (!b) return "";
    std::ostringstream out;
    out << std::setprecision(12) << static_cast<double>(a)/b;
    return out.str();
}

static std::ofstream output(const fs::path& path) {
    std::ofstream file;
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file.open(path);
    return file;
}

struct Report {
    std::ofstream summary, reads, lengths, windows;
    const Options& o;
    explicit Report(const Options& options)
        : summary(output(options.output/"summary.csv")), reads(output(options.output/"reads.csv")),
          lengths(output(options.output/"lengths.csv")), windows(output(options.output/"windows.csv")), o(options) {
        summary << "rank,block,window_positions,positions,contributions,global_groups,windows,local_groups,"
                   "mean_length,p50,p90,p99,max_length,singleton_fraction,groups_per_key,"
                   "max_window_contributions,max_window_groups,structure_B,dictionary_B,directory_B,"
                   "packed_directory_B,payload_B,packed_payload_B,body_B,packed_body_B,"
                   "wide_windows,physical_structure_B,physical_body_B\n";
        reads << "rank,block,window_positions,request,segments,hit_segments,segment_fraction,"
                 "payload_B,hit_B,byte_fraction,packed_payload_B,packed_hit_B,packed_byte_fraction\n";
        lengths << "block,window_positions,length,groups,contributions\n";
        windows << "rank,block,window_positions,window,positions,contributions,groups,mean_length,over_2047,"
                   "new_keys,keys_so_far,wide,packed_directory_B\n";
    }
    void detail(u32 rank, size_t block, const Layout& a) {
        if (!a.power) return;
        const u64 width = u64(1) << a.power;
        u64 discovered = 0;
        for (size_t i = 0; i < a.tiles.size(); ++i) {
            const Window& w = a.tiles[i];
            discovered += w.introduced;
            windows << rank << ',' << block << ',' << width << ',' << i+1 << ','
                    << std::min(width,a.stats.positions-i*width) << ',' << w.count << ',' << w.groups
                    << ',' << fraction(w.count,w.groups) << ',' << w.extended << ',' << w.introduced
                    << ',' << discovered << ',' << w.wide(discovered) << ',' << w.directory_bytes(discovered) << '\n';
        }
    }
    void row(const string& rank, const string& block, u64 width, const Stats& a) {
        const string key = rank + "," + block + "," + to_string(width) + ",";
        u64 cumulative = 0, total = 0, p50 = 0, p90 = 0, p99 = 0, maximum = 0;
        a.hist.visit([&](u64 length, u64 count) {
            cumulative += count;
            total += length*count;
            maximum = length;
            if (!p50 && cumulative*100 >= a.runs*50) p50 = length;
            if (!p90 && cumulative*100 >= a.runs*90) p90 = length;
            if (!p99 && cumulative*100 >= a.runs*99) p99 = length;
            if (rank == "all")
                lengths << block << ',' << width << ',' << length << ',' << count << ',' << length*count << '\n';
        });
        require(cumulative == a.runs && total == a.contributions, "histogram mismatch");
        summary << key << a.positions << ',' << a.contributions << ',' << a.groups << ',' << a.windows << ','
                << a.runs << ',' << fraction(a.contributions,a.runs) << ',' << p50 << ',' << p90 << ','
                << p99 << ',' << maximum << ',' << fraction(a.hist.small[1],a.runs) << ','
                << fraction(a.runs,a.groups) << ',' << a.peak_count << ',' << a.peak_groups << ','
                << a.structure << ',' << a.dictionary << ',' << a.directory << ',' << a.packed_directory << ','
                << a.all.bytes << ',' << a.all.packed << ','
                << a.structure+a.dictionary+a.directory+a.all.bytes << ','
                << a.structure+a.dictionary+a.packed_directory+a.all.packed << ',' << a.wide_windows << ',';
        if (width <= (1u << 23))
            summary << a.physical_structure << ',' << a.physical_structure+a.dictionary+a.packed_directory+a.all.packed;
        else
            summary << ','; // Exploratory powers outside the production writer's range.
        summary << '\n';
        for (size_t k = 0; k < a.hit.size(); ++k) {
            const auto& t = a.hit[k];
            reads << key << (k ? to_string(o.required[k-1]) : "required") << ','
                  << a.all.segments << ',' << t.segments << ',' << fraction(t.segments,a.all.segments)
                  << ',' << a.all.bytes << ',' << t.bytes << ',' << fraction(t.bytes,a.all.bytes)
                  << ',' << a.all.packed << ',' << t.packed << ',' << fraction(t.packed,a.all.packed) << '\n';
        }
    }
    void close() {
        summary.close();
        reads.close();
        lengths.close();
        windows.close();
    }
};

// Numeric cache_scan exports use one line per event. Do not silently aggregate
// repeated builds, different coverage generations, or incomplete rank sets.
static vector<string> csv_fields(const string& line) {
    vector<string> fields(1);
    bool quoted = false;
    for (size_t j = 0; j < line.size(); ++j) {
        char c = line[j];
        if (c == '"') {
            if (quoted && j+1 < line.size() && line[j+1] == '"') { ++j; fields.back() += c; }
            else quoted = !quoted;
        } else if (c == ',' && !quoted) fields.emplace_back();
        else if (c != '\r') fields.back() += c;
    }
    require(!quoted, "multiline or malformed cache_scan CSV");
    return fields;
}

struct Build {
    u32 rank;
    u64 epoch, generation, reads, actual, formal;
};

static vector<Build> read_builds(const Options& o, const vector<Shard>& shards) {
    if (o.scan.empty()) return {};
    std::ifstream in(o.scan);
    string line;
    require(bool(std::getline(in,line)), "cannot read cache_scan CSV");
    const auto header = csv_fields(line);
    auto index = [&](const string& name) {
        auto it = std::find(header.begin(),header.end(),name);
        require(it != header.end(), "missing cache_scan column " + name);
        return static_cast<size_t>(it-header.begin());
    };
    const auto rank = index("rank"), epoch = index("epoch"), gen = index("generation");
    const auto op = index("operation"), bytes = index("payload_B"), reads = index("reads");
    vector<Build> events;
    while (std::getline(in,line)) {
        if (line.empty()) continue;
        auto row = csv_fields(line);
        require(row.size() == header.size(), "malformed cache_scan row");
        if (row[op] != "build") continue;
        const u64 r = number(row[rank]);
        require(r < shards.front().ranks, "unknown cache_scan rank");
        if (shards.size() == 1 && r != shards.front().rank) continue;
        const auto& s = shards.size() == 1 ? shards.front() : shards[r];
        u64 formal = 0;
        for (const auto& b : s.blocks) formal += b.directory-b.data;
        events.push_back({static_cast<u32>(r),number(row[epoch]),number(row[gen]),
                          number(row[reads]),number(row[bytes]),formal});
    }
    require(in.eof() && !events.empty(), "cache_scan read error or no matching build events");
    return events;
}

static void observed(const Options& o, const vector<Build>& builds, const std::map<u32,Traffic>& baseline) {
    auto out = output(o.output/"observed.csv");
    out << "rank,epoch,generation,reads,payload_B,formal_payload_B,byte_fraction,modeled_required_B\n";
    for (const auto& b : builds) {
        out << b.rank << ',' << b.epoch << ',' << b.generation << ',' << b.reads << ',' << b.actual
            << ',' << b.formal << ',' << fraction(b.actual,b.formal) << ',' << baseline.at(b.rank).bytes << '\n';
    }
    out.close();
}

static int run(Options o) {
    const u32 endian = 1;
    require(*reinterpret_cast<const unsigned char*>(&endian) == 1 && sizeof(double) == 8,
            "requires little-endian host and 8-byte double");
    const auto shards = discover(o);
    const auto& first = shards.front();
    const auto builds = read_builds(o,shards);
    if (!o.scf.empty()) o.required = varied_orbitals(o.scf,first.orbitals);
    require(o.required.back() <= first.orbitals, "requested orbital outside basis");
    require(!o.singles || o.required.size() <= 63, "--singles supports up to 63 requested orbitals");
    std::cerr << "required orbital indices:";
    for (unsigned id : o.required) std::cerr << ' ' << id;
    std::cerr << '\n';
    require(fs::create_directory(o.output), "output must be a new directory");
    auto manifest = output(o.output/"input.txt");
    manifest << "basis_sha256=" << string(first.header.data()+8,64) << "\ngeneration=" << first.generation
             << "\nranks=" << first.ranks << "\nanalyzed=" << shards.size() << "\norbital_count=" << first.orbitals
             << "\nsource_capacity=" << first.capacity << "\ncandidate_capacity=" << (o.capacity ? o.capacity : first.capacity)
             << "\nworkers=" << o.workers << "\nsingles=" << o.singles << "\nrequired=";
    for (unsigned id : o.required) manifest << ' ' << id;
    manifest << "\npowers=";
    for (unsigned p : o.powers) manifest << ' ' << p;
    manifest << "\nscf_stdout=" << o.scf << "\nscan_csv=" << o.scan << '\n';
    for (const auto& s : shards) manifest << "rank=" << s.rank << " bytes=" << s.bytes << " path=" << s.path << '\n';
    manifest.close();
    Report report(o);
    std::map<u32,Traffic> baseline;
    std::map<std::pair<size_t,u64>,Stats> totals;
    // Bound open files and outstanding results. Emit in deterministic rank/block order.
    const size_t blocks = first.blocks.size(), tasks = shards.size()*blocks;
    const size_t workers = std::min<size_t>(tasks,o.workers);
    vector<std::future<vector<Layout>>> pending(workers);
    for (size_t i = 0; i < tasks+workers; ++i) {
        auto& slot = pending[i%workers];
        if (i >= workers) {
            const size_t job = i-workers, block = job%blocks+1;
            const auto& s = shards[job/blocks];
            try {
                for (const auto& a : slot.get()) {
                    const u64 width = a.power ? u64(1) << a.power : 0;
                    report.detail(s.rank,block,a);
                    report.row(to_string(s.rank),to_string(block),width,a.stats);
                    totals[{block,width}].merge(a.stats);
                    if (!width) baseline[s.rank].add(a.stats.hit[0]);
                }
            } catch (const std::exception& e) {
                throw std::runtime_error(s.path.string() + " block " + to_string(block) + ": " + e.what());
            }
            std::cerr << job+1 << '/' << tasks << " rank " << s.rank << " block " << block << " done\n";
        }
        if (i < tasks) slot = std::async(std::launch::async,[&,i]() {
            const auto& s = shards[i/blocks];
            return analyze(s,s.blocks[i%blocks],o);
        });
    }
    std::map<u64,Stats> combined;
    for (const auto& [key,stats] : totals) {
        report.row("all",to_string(key.first),key.second,stats);
        combined[key.second].merge(stats);
    }
    for (const auto& [width,stats] : combined) report.row("all","all",width,stats);
    report.close();
    if (!builds.empty()) observed(o,builds,baseline);
    auto done = output(o.output/"COMPLETE");
    done << "analyzed " << shards.size() << " of " << first.ranks << " ranks\n";
    done.close();
    return 0;
}

int main(int argc, char** argv) {
    try {
        return run(parse(argc,argv));
    } catch (const std::exception& e) {
        std::cerr << "analyze_angular_windows: " << e.what() << '\n';
        return 1;
    }
}
