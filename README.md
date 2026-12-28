

# Characterizing QEC Error Syndromes For Better Analysis of Decoder Performance

This began as a final project for my Quantum Computer Architecture course at CU Boulder. I've since expanded the scope and have plans for further study, detailed below.


### Core Idea

Features of QEC error syndromes can heavily impact how different decoders perform. This work aims to quantify these features and analyze their impact on a number of different decoders. Decoders can be run in parallel, so understanding how syndrome features impact them can allow for an optimal set of parallel decoders to be chosen to have the most coverage.


### Initial Trials

I began by focusing specifically on two decoders, [Promatch](https://dl.acm.org/doi/10.1145/3620666.3651339) and [Astrea-G](https://dl.acm.org/doi/10.1145/3579371.3589037). These were chosen because the Promatch codebase already provides a simulator that can run both, and they did their own performance comparison between the two. The paper also mentioned some traits of syndromes that they expected to cause the decoders to perform differently, which inspired this work.

I ran trials on the two decoders on a set of generated error syndromes with code distances 9, 11, and 13. The results can be found in ./figures, with the meaningful results summarized in [the project report](./initial_report.pdf).

The most meaningful result came from the suboptimality trials on the number of components, shown below. In the HW 26+ bin, Promatch's performance improves with more components, while Astrea-G's performance declines. This matches an expectation from the Promatch paper.

![Suboptimal matching rate vs. number of components](figures/suboptimality_vs_n_components.png)


### Future Plans

For a full description of the future plans I have for this project, see the "Future Work" section of the [project report](./initial_report.pdf). Generally, I plan to expand the study to many more decoders and add more syndrome features. 

One other major area of work going forward will be isolating the impact of specific features from others. I found that Hamming Weight directly correlated with some of the other features, and Hamming Weight was by far the largest factor influencing performance. This led to an issue where the impact of Hamming Weight vastly overshadowed the impact of other feature values, complicating the analysis of my initial data.


### How to Run
1. Build the modified Promatch simulator. See [modified_Promatch/MODIFICATIONS.md](modified_Promatch/MODIFICATIONS.md) for build steps, including copying in Blossom V, which can't be redistributed here.
2. Run the setup.ipynb file. Syndromes are generated with generate_syndrome.py

The exact syndromes, features, and results behind the figures are in ./data/, so the analysis can be rerun without building anything.