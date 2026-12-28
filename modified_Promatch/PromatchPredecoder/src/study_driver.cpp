/*
 *  csci5263: per-syndrome decoder study driver (new file, not part of upstream Promatch).
 *
 *  Reads a syndrome file in Promatch's format (one syndrome per line: flipped
 *  detector indices, plus index n_detectors if the logical observable flipped),
 *  runs MWPM, Promatch (with an exact main decoder for the HW <= 10 hand-off,
 *  as in the repo's experiments) and Astrea-G on each, and writes one CSV row
 *  per syndrome.
 *
 *  Usage:
 *    study_driver -d DIST -i SYNDROMES.txt -o RESULTS.csv
 *                 [-p 1e-4] [-m MEAS_ER] [--start N] [--count N]
 *                 [--safety-cap CYCLES] [--progress N]
 *
 *  --start/--count select lines [start, start+count) for sharding; the id
 *  column is always the 0-based line number in the input file.
 */

#include "predecoder.h"
#include "syndrome_surgery.h"
#include "astrea.h"
#include "mwpm_decoder.h"
#include "benchmark.h"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

namespace {

// Promatch latency model (paper Section 6.4 and the constants in predecoder.h).
// Latency = predecoding cycles + the Astrea main decoder, which takes 8 / 20 / 114
// cycles for a remaining HW of <= 6 / 8 / 10 (114 cycles = 456 ns, Astrea's
// published latency; the paper's Table 5 = Table 4 + 456 ns). The budget is
// 960 ns = 240 cycles at 250 MHz: 1 us minus 10 cycles for the final comparison
// with Astrea-G in Promatch || AG, which is not counted in the latency itself.
// Two predecoding counters are reported:
//   serial   = total_cycles: one edge of the flipped-bit subgraph per cycle, as
//              described in the paper (Section 6.4);
//   parallel = total_cycles_parallel_updating: four edges per cycle, the
//              "multiple pipelines in parallel" variant the paper mentions.
constexpr int64_t BUDGET_CYCLES = 240;

int64_t astrea_main_cycles(uint post_hw) {
    if (post_hw <= MAX_BF6_HW) return 8;
    if (post_hw <= MAX_BF8_HW) return 20;
    if (post_hw <= MAX_BF10_HW) return 114;
    return -1;  // Promatch failed to bring HW down to 10
}

int highest_stage(const std::array<bool, 6>& reached) {
    for (int s = 5; s >= 0; s--) {
        if (reached[s]) return s;
    }
    return -1;  // HW <= 10: no predecoding
}

double elapsed_us(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double, std::micro>(
        std::chrono::steady_clock::now() - t0).count();
}

void usage() {
    std::cerr << "usage: study_driver -d DIST -i SYNDROMES.txt -o RESULTS.csv "
                 "[-p 1e-4] [-m MEAS_ER] [--start N] [--count N] "
                 "[--safety-cap CYCLES] [--progress N]\n";
}

}  // namespace

int main(int argc, char** argv) {
    uint distance = 0;
    fp_t p = 1e-4;
    fp_t meas_er = -1;
    std::string in_path, out_path;
    uint64_t start = 0;
    uint64_t count = std::numeric_limits<uint64_t>::max();
    uint64_t safety_cap = 50'000'000;
    uint64_t progress = 100;

    for (int i = 1; i < argc; i++) {
        std::string a = argv[i];
        auto next = [&]() -> std::string {
            if (i + 1 >= argc) { usage(); std::exit(2); }
            return argv[++i];
        };
        if (a == "-d") distance = std::stoi(next());
        else if (a == "-p") p = std::stod(next());
        else if (a == "-m") meas_er = std::stod(next());
        else if (a == "-i") in_path = next();
        else if (a == "-o") out_path = next();
        else if (a == "--start") start = std::stoull(next());
        else if (a == "--count") count = std::stoull(next());
        else if (a == "--safety-cap") safety_cap = std::stoull(next());
        else if (a == "--progress") progress = std::stoull(next());
        else { usage(); return 2; }
    }
    if (distance == 0 || in_path.empty() || out_path.empty()) { usage(); return 2; }
    if (meas_er < 0) meas_er = p;

    // Same build_circuit call as the repo's experiments (e.g. bb_ler_calc_promatch).
    const stim::Circuit circ = qrc::build_circuit(
        distance, 0, 0, true, true, false, 0, distance,
        p, 0, 0, 0, -1, -1, -1, meas_er);
    const uint n_det = circ.count_detectors();
    const uint n_obs = circ.count_observables();
    if (n_det != (distance + 1) * (distance * distance - 1) / 2 || n_obs != 1) {
        std::cerr << "unexpected circuit: " << n_det << " detectors, " << n_obs << " observables\n";
        return 1;
    }

    auto syndromes = qpd::read_vector_of_vectors(in_path);
    if (syndromes.empty()) { std::cerr << "no syndromes read from " << in_path << "\n"; return 1; }
    const uint64_t end = std::min<uint64_t>(syndromes.size(), start > syndromes.size() ? start : start + std::min<uint64_t>(count, syndromes.size()));

    auto t_setup = std::chrono::steady_clock::now();
    // MWPM reference. Also used as Promatch's main decoder: Astrea is exact MWPM
    // for HW <= 10, and the repo's Promatch experiments use MWPMDecoder for this
    // hand-off, modelling Astrea's latency separately (see astrea_main_cycles).
    qrc::MWPMDecoder mwpm(circ);

    qpd::Predecoder promatch(circ, false);
    promatch.set_decoder(&mwpm);

    // Astrea-G with the parameters used in the repo's experiments.
    qrc::AstreaParams ap = {};
    ap.bfu_fetch_width = 2;
    ap.bfu_priority_queue_size = 8;
    ap.main_clock_frequency = 250e6;
    ap.bfu_compute_stages = 2;
    ap.n_registers = 2000;
    ap.use_mld = false;
    const uint n_det_per_round = (distance * distance - 1) / 2;
    const uint32_t weight_filter_cutoff = -MWPM_INTEGER_SCALE *
        log10(0.01 * 0.03 * pow(p / 0.0054, (distance + 1) / 2));
    qrc::Astrea astreag(circ, n_det_per_round, weight_filter_cutoff, ap);
    astreag.run_past_deadline = true;
    astreag.safety_cap_cycles = safety_cap;
    std::cerr << "setup " << std::fixed << std::setprecision(1) << elapsed_us(t_setup) / 1e6
              << " s; decoding lines " << start << ".." << end << " of " << syndromes.size() << "\n";

    std::ofstream out(out_path);
    if (!out) { std::cerr << "cannot write " << out_path << "\n"; return 1; }
    out << std::setprecision(10);
    out << "id,hw,obs_flip,"
           "mwpm_fail,mwpm_weight,mwpm_us,"
           "promatch_fail,promatch_weight,promatch_predecode_cycles,promatch_predecode_cycles_serial,"
           "promatch_post_hw,promatch_main_cycles,promatch_total_cycles,promatch_total_cycles_serial,"
           "promatch_deadline_miss,promatch_deadline_miss_serial,"
           "promatch_max_stage,promatch_rounds,promatch_us,"
           "astreag_fail,astreag_weight,astreag_final_round_cycles,astreag_total_cycles,"
           "astreag_bfu_cycles,astreag_prefetch_cycles,astreag_cycles_to_converge,"
           "astreag_hit_limit,astreag_reached_final_round,astreag_hit_safety_cap,"
           "astreag_cutoff_fail,astreag_cutoff_weight,astreag_us,"
           "pag_fail,pag_weight,pag_choice\n";

    auto t_all = std::chrono::steady_clock::now();
    for (uint64_t id = start; id < end; id++) {
        const auto& compressed = syndromes[id];
        for (auto idx : compressed) {
            if (idx > n_det) {
                std::cerr << "line " << id << ": detector index " << idx << " out of range\n";
                return 1;
            }
        }
        std::vector<uint8_t> syndrome = qpd::syndrome_decompressed(compressed, distance);
        const uint hw = std::accumulate(syndrome.begin(), syndrome.begin() + n_det, 0u);
        const int obs_flip = syndrome[n_det];

        auto t0 = std::chrono::steady_clock::now();
        auto r_mwpm = mwpm.decode_error(syndrome);
        const double mwpm_us = elapsed_us(t0);
        const fp_t w_mwpm = promatch.calc_matching_weight(r_mwpm.matching);

        t0 = std::chrono::steady_clock::now();
        auto r_pm = promatch.adaptively_decode_error(syndrome);
        const double pm_us = elapsed_us(t0);
        const fp_t w_pm = promatch.calc_matching_weight(r_pm.matching);
        const uint post_hw = promatch.last_post_predecode_hw;
        const int64_t main_cycles = astrea_main_cycles(post_hw);
        const int64_t pre_cycles = promatch.total_cycles_parallel_updating;
        const int64_t pre_cycles_serial = promatch.total_cycles;
        const int64_t pm_total = main_cycles < 0 ? -1 : pre_cycles + main_cycles;
        const int64_t pm_total_serial = main_cycles < 0 ? -1 : pre_cycles_serial + main_cycles;
        const int pm_miss = (pm_total < 0 || pm_total > BUDGET_CYCLES) ? 1 : 0;
        const int pm_miss_serial = (pm_total_serial < 0 || pm_total_serial > BUDGET_CYCLES) ? 1 : 0;

        t0 = std::chrono::steady_clock::now();
        auto r_ag = astreag.decode_error(syndrome);
        const double ag_us = elapsed_us(t0);
        const fp_t w_ag = promatch.calc_matching_weight(r_ag.matching);
        const fp_t w_ag_cut = promatch.calc_matching_weight(astreag.last_cutoff_matching);

        // Promatch || Astrea-G: keep the lower-weight result (ties go to Promatch).
        const bool pick_ag = w_ag < w_pm;
        const int pag_fail = pick_ag ? r_ag.is_logical_error : r_pm.is_logical_error;
        const fp_t pag_w = pick_ag ? w_ag : w_pm;

        out << id << ',' << hw << ',' << obs_flip << ','
            << r_mwpm.is_logical_error << ',' << w_mwpm << ',' << mwpm_us << ','
            << r_pm.is_logical_error << ',' << w_pm << ',' << pre_cycles << ',' << pre_cycles_serial << ','
            << post_hw << ',' << main_cycles << ',' << pm_total << ',' << pm_total_serial << ','
            << pm_miss << ',' << pm_miss_serial << ','
            << highest_stage(promatch.reached_stage) << ',' << promatch.number_of_rounds << ',' << pm_us << ','
            << r_ag.is_logical_error << ',' << w_ag << ',' << astreag.last_final_round_cycles << ','
            << astreag.last_total_cycles << ',' << astreag.last_bfu_cycles << ','
            << astreag.last_prefetch_cycles << ',' << astreag.last_cycles_to_converge << ','
            << astreag.last_hit_limit << ',' << astreag.last_reached_final_round << ','
            << astreag.last_hit_safety_cap << ','
            << astreag.last_cutoff_is_error << ',' << w_ag_cut << ',' << ag_us << ','
            << pag_fail << ',' << pag_w << ',' << (pick_ag ? "astreag" : "promatch") << '\n';

        const uint64_t done = id - start + 1;
        if (progress && done % progress == 0) {
            const double s = elapsed_us(t_all) / 1e6;
            std::cerr << done << "/" << (end - start) << " done, " << std::setprecision(2)
                      << s / done * 1e3 << " ms/syndrome\n";
        }
    }
    std::cerr << "wrote " << (end - start) << " rows to " << out_path << " in "
              << std::setprecision(1) << elapsed_us(t_all) / 1e6 << " s\n";
    return 0;
}
