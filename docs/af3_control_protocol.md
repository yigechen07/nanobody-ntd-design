# Adding a positive control to the Phase-2 confidence axis

Goal: put a known-real binder, and a known non-binder, on the same ipTM / interface-PAE
axes as the 24 designs, so that "median ipTM 0.235" becomes interpretable.

## 1. What to submit

Two jobs, in the identical format used for the 24 designs — AlphaFold Server, one job per
row, two protein entries per job, one copy each, all other settings left at defaults:

| job name | entry 1 (target) | entry 2 (binder) | length |
|---|---|---|---|
| `ctrl_pos_7R98_B6` | target_sequence.txt (128 aa) | nanobody B6 from PDB 7R98, VHH domain | 127 |
| `ctrl_neg_1MEL_VHH` | target_sequence.txt (128 aa) | anti-lysozyme VHH from PDB 1MEL | 133 |

Files, in the same column layout as `af3_submission_sequences.csv`:
[af3_control_submission.csv]({{artifact:a61ea213-ed6a-4a04-ac84-e01576f43f8e}}) and [target_sequence.txt]({{artifact:a6429f56-8af1-47d2-9e8d-cac7f6054a14}}).

The positive control is the nanobody whose complex with this target was solved (7R98) —
the same molecule already used as the Phase-3 developability anchor, trimmed to the VHH
domain (127 aa, matching the AbNatiV input length). The His-tag and the `MA` leader in the
PDB entity were removed so the entry is comparable to the designs.

The negative control is a VHH of the same fold raised against an unrelated antigen
(hen lysozyme). It should not find this epitope. Without it the positive control alone
only establishes a ceiling; with it you have the two populations Bennett et al. plot.

## 2. How to run it

Follow `AF3_AGENT_PROMPT.md` exactly as for the 24 designs — same site, same defaults,
same "no extra spaces, no headers" rule, job named after the row's design_id. Confirm the
site reports 128 for the target entry and the length in the table for the binder entry.
Download the full result bundle for each job into `results/13_af3_results/`, named by job id.

Two jobs is well inside the 30-job daily limit.

## 3. How to score it

Run the two bundles through the same scorer that produced `af3_per_model_scores.csv`, with
the same 4.5 Å heavy-atom contact cutoff and the same hotspot list (W9, I31, T33, N34, I114,
Q117 in project numbering). Nothing about the scorer needs to change — it already passes a
self-test on the crystal complex (6/6 hotspots, decoy contact fraction 0.000).

Then the Phase-2 panel gains two reference rows and the sentence that currently reads
"median ipTM 0.235" can say what that is relative to.

## 4. The caveat to record with the result

AF3 ran with templates on for the 24 designs, and 7R98 is in the PDB. The positive control
will therefore have its own answer available as a template, which the designs did not. Treat
its ipTM as an optimistic ceiling, not a like-for-like peer, and say so in the caption. If
you want a template-free comparison, the same two jobs can be run with an open-weights
AF3-class model that exposes a template switch (OpenFold3, Boltz-2 or Chai-1); that needs a
GPU, which this session does not have.

## 5. What this will and will not settle

- If the positive control lands near the designs (ipTM ~0.2-0.3), the honest conclusion is
  that this metric cannot resolve interfaces on this target, and the Phase-2 ipTM gate was
  never informative.
- If it lands high (ipTM > 0.7) while the designs sit at 0.2, the conclusion is that the
  designs genuinely fail to form a confident interface.
- Either way the negative control bounds the bottom of the scale.
