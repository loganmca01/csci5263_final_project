# Modified copy of Promatch

This directory is a modified copy of Promatch by Narges Alavisamani et al.:
https://github.com/nargesalavi/Promatch at commit
`78929be805c602c1ee74fcff9c334fc959afbbb8`, licensed under the Apache License 2.0
(see `LICENSE`).

Paper: N. Alavisamani et al., "Promatch: Extending the Reach of Real-Time Quantum
Error Correction with Adaptive Predecoding", ASPLOS 2024 (arXiv:2404.03136).

Bundled third-party code keeps its own license: Stim (`quarch/stim`, Apache 2.0),
DRAMSim2/3 (`quarch/dramsim2`, `quarch/dramsim3`, BSD-style), and Blossom V
(`quarch/blossom5`).

**Blossom V is not included in this repository.** Its license allows
non-commercial research use but prohibits public redistribution of the code or
its derivatives. Copy it in before building, from a clone of upstream Promatch
at the commit above:

    git clone https://github.com/nargesalavi/Promatch /tmp/Promatch-upstream
    cp -R /tmp/Promatch-upstream/quarch/blossom5 quarch/blossom5

or download it from https://pub.ist.ac.at/~vnk/software.html.

## Building

Needs CMake and OpenMPI (on macOS: `brew install cmake open-mpi`). After
copying Blossom V in:

    mkdir -p Release && cd Release
    cmake .. -DCMAKE_BUILD_TYPE=Release
    make -j10 study_driver      # or `make promatch` for the original experiments

## Changes from upstream

Each change is marked in the source with a `csci5263:` comment.

1. **`CMakeLists.txt`: build on macOS.** Adds `-Wno-c++11-narrowing` for Clang.
   Apple clang treats narrowing in brace initializers as an error, and several
   upstream files have it. Behaviour is unchanged.

2. **`CMakeLists.txt`: new `study_driver` target.** Built from the same sources
   as `promatch`, minus `main.cpp`, plus `study_driver.cpp`.

3. **`PromatchPredecoder/src/study_driver.cpp` (new file).** Reads a syndrome
   file in Promatch's format and runs MWPM, Promatch and Astrea-G on each
   syndrome. Writes one CSV row per syndrome: failures, matching weights
   (all computed with `Predecoder::calc_matching_weight`, so on one scale),
   modelled cycle counts, and Promatch || Astrea-G as the lower-weight result.
   The circuit and decoder parameters match the repo's experiments:
   - `build_circuit(d, 0, 0, true, true, false, 0, d, p, 0, 0, 0, -1, -1, -1, meas_er)`;
   - Astrea-G with fetch width 2, queue size 8, 250 MHz, 2 compute stages and
     2000 registers, using the repo's `weight_filter_cutoff` formula;
   - Promatch using `MWPMDecoder` for the HW <= 10 hand-off, as the repo's
     Promatch experiments do. Astrea is exact MWPM at that size, so only its
     result is taken from MWPM; its latency is modelled separately. Total =
     predecoding cycles + {8, 20, 114} cycles of Astrea for a remaining
     HW <= {6, 8, 10}. 114 cycles = 456 ns, Astrea's published latency, and
     the paper's Table 5 equals Table 4 + 456 ns. The budget is 240 cycles
     (960 ns): 1 us minus 10 cycles for the Promatch || AG comparison.
   - Both predecoding counters are reported. `_serial` is `total_cycles`,
     one subgraph edge per cycle, as described in the paper (Section 6.4).
     The unsuffixed columns are `total_cycles_parallel_updating`, four edges
     per cycle.

4. **`quarch/include/astrea.h`, `quarch/src/astrea.cpp`: Astrea-G past the deadline.**
   Adds `run_past_deadline` (default `false`, which is upstream behaviour).
   When it is true, the final-round time limit records the best matching at
   the deadline (`last_cutoff_matching`, `last_cutoff_is_error`), then the
   search continues until it finishes or reaches `safety_cap_cycles`. Earlier
   syndrome rounds still arrive every `time_limit`. Also adds per-call
   statistics (`last_*` members): cycles after the last round, total cycles,
   BFU and prefetch cycles, cycles to converge, whether the limit was hit, and
   whether the cap was hit.

5. **`quarch/src/astrea/simulator.cpp`: fix for the simulator never going idle.**
   Upstream marked the BFU busy whenever a compute-stage latch was valid. The
   last compute stage's latch is never invalidated once its proposed matches
   run out, so the simulator never went idle. Every high-HW decode therefore
   ran until the time limit, and the reported latency was always the full
   window. Now a latch with no proposed matches left does not count as busy.
   Such a latch does no work, so decoding results are unchanged: matchings,
   weights and failures were identical before and after the fix on 50 d = 13
   syndromes. Only the reported completion time changes. This also affects
   the original `promatch` experiments: Astrea-G's reported `execution_time`
   can now be shorter than the deadline.

6. **`PromatchPredecoder/include/predecoder.h`, `src/predecoder.cpp`: record the hand-off HW.**
   Adds `last_post_predecode_hw`, the Hamming weight passed to the main decoder
   by the most recent `adaptively_decode_error` call. Behaviour is unchanged.
