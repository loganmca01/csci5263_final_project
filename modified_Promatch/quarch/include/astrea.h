/*
 *  author: Suhas Vittal
 *  date:   22 August 2022
 * */

#ifndef ASTREA_h
#define ASTREA_h

#include "astrea/mld_decoder.h"
#include "benchmark.h"
#include "astrea/simulator.h"

#include <algorithm>
#include <array>
#include <deque>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stack>
#include <string>
#include <tuple>
#include <vector>

#include <math.h>

namespace qrc {

struct AstreaParams {
    // Fetch width for brute force unit
    uint bfu_fetch_width;             
    uint bfu_compute_stages;
    uint bfu_priority_queue_size;
    // Memory Parameters
    uint n_registers;

    bool use_mld;
    
    fp_t main_clock_frequency;   // in Hz
};

class Astrea : public astrea::MLDDecoder {
public:
    Astrea(const stim::Circuit, 
            uint n_detectors_per_round, 
            uint32_t weight_filter_cutoff,
            const AstreaParams&,
            fp_t time_limit=1000);
    ~Astrea();

    DecoderShotResult decode_error(const std::vector<uint8_t>&) override;
    std::string name(void) override;
    bool is_software(void) override;

    uint64_t sram_cost(void) override;

    // Statistics
    uint64_t n_nonzero_syndromes;
    uint64_t n_hhw_syndromes;
    uint64_t total_bfu_cycles;
    uint64_t total_prefetch_cycles;
    uint64_t total_cycles_to_converge;
    fp_t total_logfilter_savings;
    uint64_t max_bfu_cycles;
    uint64_t max_prefetch_cycles;
    uint64_t max_cycles_to_converge;
    fp_t min_filter_savings;
    uint64_t max_hamming_weight;
    // More statistics are in the simulator.
    astrea::AstreaSimulator * simulator;

    // csci5263: run past the real-time deadline instead of stopping there.
    // Upstream behaviour (false): in the final round, stop at time_limit and
    // return the best matching found so far. When true, the matching at the
    // deadline is recorded, then the search runs to completion (or until
    // safety_cap_cycles), so deadline failures can be told apart from
    // algorithmic ones.
    bool run_past_deadline = false;
    uint64_t safety_cap_cycles = 50'000'000;
    // csci5263: per-call statistics for the most recent decode_error (HW > 10 path).
    bool last_hit_limit = false;           // final-round window reached time_limit
    bool last_hit_safety_cap = false;      // gave up at safety_cap_cycles
    bool last_reached_final_round = false; // all rounds had arrived when it finished
    uint64_t last_final_round_cycles = 0;  // cycles spent after the last round arrived
    uint64_t last_total_cycles = 0;        // cycles across all rounds
    uint64_t last_cycles_to_converge = 0;  // BFU cycles until the best matching was found
    uint64_t last_bfu_cycles = 0;
    uint64_t last_prefetch_cycles = 0;
    std::map<uint, uint> last_cutoff_matching; // best matching at the deadline
    bool last_cutoff_is_error = false;
private:
    uint n_rounds;
    fp_t main_clock_frequency;
    fp_t time_limit;
    bool use_mld;
    
    MWPMDecoder baseline;
};

}  // qrc

#endif
