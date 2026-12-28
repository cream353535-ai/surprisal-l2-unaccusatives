# Predicting L2 English Sentence Processing in Korean Learners with Language-Model Surprisal: The Roles of Animacy and Unaccusative Verb Alternation

Data, stimuli, and analysis code for:

> *Predicting L2 English Sentence Processing in Korean Learners with Language-Model Surprisal: The Roles of Animacy and Unaccusative Verb Alternation.* (manuscript under review)

The study compares word-by-word self-paced reading times from 71 Korean learners of English with
word-level surprisal and contextual entropy from six language models (GPT-2 Small/Medium/Large,
SmolLM2 135M/360M/1.7B) on 32 English garden-path sentences crossing **subject animacy**
(animate / inanimate) and **unaccusative verb alternation** (alternating / non-alternating), e.g.

> *As the thief broke the sculpture was being painted in the strange arena.*

## Repository layout

```
data/
  stimuli.csv                   32 target sentences with condition coding (from Nelson, 2021, Exp. 1)
  human_rt_trials_pos4-8.csv    trial-level reading times at word positions 4-8 (Verb, Det, NP2, was, being)
  surprisal_long.csv            word-level surprisal and entropy for all six models (output of compute_surprisal.py)
scripts/
  compute_surprisal.py          computes word-level surprisal and contextual entropy from the Hugging Face checkpoints
  analyze_surprisal.R           all statistical analyses reported in the paper (lme4)
  make_figures.py               Figure 1(a), 1(b) and Appendix Figure A1
  make_paper_figures.py         Figure 1, Figure 2 and Figure A1 as they appear in the manuscript
results/                        CSV tables written by analyze_surprisal.R
figures/                        PDF/PNG figures written by make_figures.py
```

Column definitions are given in `data/README.md`.

## Reproducing the analyses

```bash
# 1. Python environment (Python >= 3.9)
pip install -r requirements.txt

# 2. Language-model measures (downloads ~4 GB of checkpoints on first run; CPU is fine, GPU is faster)
python scripts/compute_surprisal.py            # -> data/surprisal_long.csv
#   python scripts/compute_surprisal.py --models gpt2-small smollm2-135m   # quick test

# 3. Statistics (R >= 4.1 with dplyr, tidyr, lme4, lmerTest)
Rscript scripts/analyze_surprisal.R            # -> results/*.csv
Rscript scripts/revision_analyses.R            > results/revision_analyses.txt
Rscript scripts/revision_surprisal_analyses.R  > results/revision_surprisal_analyses.txt
Rscript scripts/revision_sensitivity_analyses.R > results/revision_sensitivity_analyses.txt

# 4. Figures
python scripts/make_figures.py                 # -> figures/*.pdf, *.png
python scripts/make_paper_figures.py           # -> figures/Fig_human_vs_surprisal.png, Fig_coefficients_was_being.png
```

`data/surprisal_long.csv` is included, so steps 3 and 4 can be run without step 2.

## Method summary

* **Surprisal.** Each sentence is fed verbatim (no instruction, no BOS token). Token surprisal is
  −log₂ P(tₖ | t₁…tₖ₋₁); a word's surprisal is the sum over its sub-word tokens.
* **Contextual entropy.** Shannon entropy (bits) of the next-token distribution over the full
  vocabulary immediately before the first token of each word.
* **Reading-time preprocessing.** Trials with RT < 100 ms or > 3000 ms are excluded; analyses use
  natural-log RT at five positions (Verb, Det, NP2, *was*, *being*).
* **Statistics.** Mixed-effects models (lme4, ML, random intercepts for participants and the 16
  sentence pairs) with likelihood-ratio tests; by-participant and item-level *t* tests by position;
  Pearson correlations between sentence–position means and surprisal; trial-level comparison of a
  baseline model against models adding standardized surprisal and/or entropy; separate *was* / *being*
  models including the surprisal of the current and the preceding word.

Which result table corresponds to which table/figure in the paper:

| Paper | File |
|---|---|
| Table 2 (RT means) | `results/02_rt_means_by_condition_position.csv` |
| Section 4.1 omnibus tests | `results/03_omnibus_lmm_lrt.csv` |
| Table 3 (position effects) | `results/04a_…`, `04b_…`, `04c_…`; random-slope rows: `results/revision_analyses.txt`, block B |
| Table 4 (exclusion rates) | `results/01_exclusion_rates.csv` |
| Tables 5, 6 (mean surprisal / entropy) | `results/05c_lm_measure_means_6model_average.csv` |
| Table 7 (correlations) | `results/06_correlations_rt_vs_lm_measures.csv` |
| Table 8 (baseline vs. augmented) | `results/07_trial_level_baseline_vs_augmented.csv` |
| Table 9 (observed vs. predicted effects) | `results/revision_surprisal_analyses.txt`, block 5; predicted AN − IN: `results/revision_sensitivity_analyses.txt`; observed AN − IN (101 ms): printed after the condition means in `results/revision_surprisal_analyses.txt` |
| Table A3 (coefficients by model) | `results/05a_surprisal_cue_effects_by_model.csv` |
| Section 4.1.1 (robustness analyses) | `results/revision_analyses.txt`, `results/revision_sensitivity_analyses.txt` |
| Section 4.4 (raw RT, controls, filler-based estimate) | `results/revision_surprisal_analyses.txt` |
| Figure 2 (*was* / *being* coefficients) | `results/08_was_being_current_plus_preceding_surprisal.csv` |
| Figures 1, 2, A1 as in the manuscript | `figures/` (`make_paper_figures.py`; Figure A1 is written as `FigA1_surprisal_by_model_paper.png`) |

The R scripts work from the CSV files in `data/`. `compute_surprisal.py` recomputes the measures for the 32 target
sentences from the model checkpoints; the measures for the filler sentences (`data/surprisal_fillers.csv`) and the
combined word-level file with word frequency (`data/lm_words_all.csv`) are provided as computed (see `data/README_revision.md`).

## Stimuli

The target and filler sentences are taken verbatim from Appendix A (Experiment 1) of
Nelson, P. (2021). Animacy and intransitivity in sentence processing [Doctoral dissertation, University of South Carolina]. The 32 target sentences and the 32 filler sentences used in the experiment are redistributed here
(`data/stimuli.csv`, `data/stimuli_all.csv`); see the paper for the full citation.

## Citation

If you use these data or scripts, please cite the paper (citation to be added on publication).
A `CITATION.cff` file is provided for GitHub's citation widget.

## License

Code: MIT (see `LICENSE`). Data (`data/*.csv`): CC BY 4.0.
