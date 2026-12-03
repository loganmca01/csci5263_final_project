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
its derivatives. Copy it in before building:

    cp -R ../Promatch/quarch/blossom5 quarch/blossom5

or download it from https://pub.ist.ac.at/~vnk/software.html.

## Changes from upstream

Each modified source file also carries a short comment at the change saying
it was modified for this project.

- (none yet)
