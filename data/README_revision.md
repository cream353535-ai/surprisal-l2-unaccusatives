# Files added in the revision

## human_rt_all_trials.csv
One row per participant x sentence x word, for all 64 sentences (32 targets, 32 fillers). Raw, untrimmed reading times.
| column | description |
|---|---|
| subject | anonymous participant id (1-71) |
| trial | presentation order of the sentence within the session (1-64) |
| item | sentence number (1-32 targets; 33-48 ungrammatical fillers; 49-64 grammatical fillers) |
| type | target / filler_ungram / filler_gram |
| pair, condition, animacy, alternation, verb | as in stimuli.csv (targets only) |
| presentation | 1 = first of the two versions of the sentence pair that the participant read, 2 = second (targets only) |
| wpos | word position in the sentence (1 = first word) |
| position | Verb, Det, NP2, was, being for wpos 4-8 of target sentences |
| word | word as presented |
| rt | reading time in ms (one value is missing: subject 18, item 12, wpos 8) |
| judgment_key | Z = judged acceptable, M = judged unacceptable |
| accepted | 1 if judged acceptable |
| judgment_rt | response time of the judgment in ms |
| toeic | self-reported TOEIC score of the participant |

## stimuli_all.csv
All 64 sentences in the format of stimuli.csv, for computing surprisal on targets and fillers:
`python scripts/compute_surprisal.py --stimuli data/stimuli_all.csv --out data/surprisal_long_all.csv`

## surprisal_long.csv, surprisal_fillers.csv, lm_words_all.csv
Word-level surprisal and entropy (bits) from the six language models for the 32 target sentences (surprisal_long.csv) and the 32 filler sentences (surprisal_fillers.csv). lm_words_all.csv combines the two and adds word length, Zipf frequency (wordfreq) and the corresponding values of the preceding word; it is the input to scripts/revision_surprisal_analyses.R.


## Scripts added in the revision
- `scripts/revision_analyses.R`: exclusion rates, random slopes, simple effects, trimming criteria, first presentations, judgments, TOEIC, verbs flagged by Nelson (2021), raw reading times, omnibus tests.
- `scripts/revision_surprisal_analyses.R`: Table A3 models, per-model contrasts, raw-RT surprisal models, spillover and frequency controls, filler-based estimate of the surprisal-RT relation.
- `scripts/revision_sensitivity_analyses.R`: filler-accuracy subsets, robustness of the AN vs. IN contrast with Wald confidence intervals, BIC values for the Bayes factor, predicted simple contrasts.

## Source of the reading-time files
Both reading-time files are built from the participants' experiment logs.
`human_rt_trials_pos4-8.csv` is the subset of `human_rt_all_trials.csv` with the 32 target sentences and word positions 4-8, so the two files contain the same values.
One reading time is missing in the logs (participant 18, item 12, *being*); that row is omitted from `human_rt_trials_pos4-8.csv`, which therefore has 11,359 rows.
An earlier version of the positions 4-8 file differed from the logs in seven cells (participant 1, item 6, positions 4-8; participant 18, item 12, position 8; participant 21, item 2, position 8). All analyses in the revised paper were rerun on the files given here.
