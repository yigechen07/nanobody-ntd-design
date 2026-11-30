# Phase 2 - COMPLETE. Status at handoff

Written 2026-11-17 19:13 UTC. Phase 3 to be run in a new session.

## One-paragraph summary

24 nanobodies were designed against the cluster-1 (VHH/sdAb) epitope of the SARS-CoV-2 N
protein NTD, using the 7R98 nanobody B6 framework, and scored against criteria committed
before any design existed. Three structure predictors were run on all 24. **They agree at
chance level** (hit-count correlations -0.13, +0.07, -0.01). Only **e_0** passes all three.
AlphaFold 3's interface confidence averages **ipTM 0.23** against a pre-registered gate of
0.50, so by the committed secondary criterion essentially no design has a confidently
predicted interface. The defensible Phase 2 result is NOT a pass rate: it is that
computational scoring cannot rank these designs, and that e_0 is the single candidate
surviving three independent models.

## Numbers (n=24, all three models complete)

| Model | Passes both primary criteria | Mean ipTM | Notes |
|---|---|---|---|
| RF2_ab | 8/24 | n/a | NOT independent - ships with RFdiffusion_Ab. Reports pLDDT only (0.886-0.897), no ipTM/PAE: RoseTTAFold2 has no PAE head. pLDDT cannot see interface placement. |
| Boltz-2 | 3/24 | 0.48 (max 0.84) | independent |
| AlphaFold 3 | 10/24 | 0.23 (max 0.69) | independent, via AF3 web server, model_0 of 5 |

Pairwise hit-count correlation: RF2-Boltz2 **-0.13**, RF2-AF3 **+0.07**, Boltz2-AF3 **-0.01**.

- **3/3 pass:** ['e_0']
- **2/3 pass:** ['d_9', 'e_10', 'e_2', 'e_4', 'e_6', 'e_9']
- **0/3 pass:** 11 designs

Per-hotspot difficulty was consistent throughout: **W9 is the systematic miss** (least
solvent-exposed, 0.50 nm2); T33/N34 (most exposed, 1.33/1.40 nm2) are hit most often.

## Key methodological findings (these matter more than the pass rate)

1. **Backbone-only scoring is badly pessimistic.** The same 10 designs scored 1.2/6 hits as
   bare backbones and 3.0/6 after ProteinMPNN+RF2 added side chains. Control: the REAL B6
   nanobody scores 6/6 full-atom but only **4/6 backbone-only**, so 4/6 - not 6/6 - is the
   fair benchmark for backbone-stage structures.
2. **Every tool renumbers the target differently.** RFdiffusion numbers HLT output
   sequentially across chains, so the target offset varies PER DESIGN (observed -112 to -119);
   Boltz-2 and AF3 both use +3. A fixed-offset scorer silently reports ~0 recovery for good
   designs. The scorer infers the offset per file from hotspot residue IDENTITY.
3. **Two defects were found in our own committed files** (both fixed, both documented):
   `pass_min: 0.667` is a rounding of 2/3, so a design hitting exactly 4/6 (=0.6667) FAILED a
   float comparison, contradicting the file's own rationale "at least 4 of 6". Scorer now
   compares counts. The threshold value itself was NOT changed.
4. **RF2 cannot be the verdict and also cannot supply interface confidence** - two independent
   reasons not to lean on its more favourable 8/24.

## What Phase 3 needs (not started)

Per the project plan, Phase 3 = developability, Sormanni methods. **This is the half of the
stated aim that is completely untouched.**

- CamSol (webserver), AbNatiV (`pip install abnativ`; ANARCI is NOT a pip dep but IS already
  installed in the `struct` conda env), NanoMelt (Sormanni GitLab CLI or webserver).
- Amina's `aminosol` / `hydrophobicity` / `surface-charge` as independent corroboration.
- **Run the full panel on 7R98 FIRST** so thresholds anchor to a real anti-NTD nanobody.
- Select on the **Pareto front** across (epitope recovery, AbNatiV, CamSol, NanoMelt), NOT a
  weighted sum.
- Input: the 24 binder sequences in [af3_submission_sequences.csv]({{artifact:d89ca367-404e-4129-8c51-94f778b4a988}}).
- Access note: AbNatiV should run locally; CamSol and NanoMelt are webservers, so expect the
  same manual route used for AF3, or a domain approval.

## Deferred by the user, to do AFTER Phase 3

**Positive-control run:** fold the real 7R98 complex with all three predictors. Any model that
cannot recover the true B6 interface has disqualified itself, which would give a principled
basis for weighting the three disagreeing models. One job each.

## Still open from Phase 0 (computed, never written up)

- **Boltz-2 reconciliation.** The stored JSON has **ipTM 0.729** and NO pDockQ field; the
  roadmap claims 0.37 / pDockQ 0.211. Recomputed pDockQ = **0.742**. The roadmap's "pLDDT
  chain B 84.5" is actually whole-complex pLDDT; chain B alone is 83.2. Critically, round-1
  design 6 contacts **none** of its own intended hotspots and neither Phase-1 cluster, yet
  ipTM 0.729 would have PASSED the stated >0.6 gate. This is the strongest argument for
  epitope recovery over ipTM as the primary endpoint.
- **Round-1 developability**, 10 designs profiled vs 7R98: design_7 net charge **+16.6** vs
  the real nanobody's -0.2; design_8 is 57% charged residues.

## Caveats to carry into any writeup

- **Leakage:** 7R98 (public since 2021) predates every model's training cutoff. This is a
  RETROSPECTIVE benchmark, not blind. 7R98 may also sit in NanoMelt's training set.
- **n=24 gives wide intervals.** Do not quote a pass rate without its CI.
- One ProteinMPNN sequence of 4 per backbone was folded; 72 sequences remain unfolded.
- AF3: model_0 of 5 used per design; the other 4 are on disk.

## Where everything is

Artifacts: [three_model_concordance.csv]({{artifact:c0d3481c-ccca-44ba-a323-a5553db5bcf7}}) (the master table),
[af3_scores.csv]({{artifact:86475252-b830-4561-b05d-6ee487e6f2bf}}), [boltz2_scores.csv]({{artifact:f4ff6a58-c719-4656-bf6f-27308304e610}}), [all24_scores.csv]({{artifact:9d8ed962-3f70-443d-957e-d973dd4719bf}}),
[backbone_vs_fullatom.csv]({{artifact:17fa1b4c-8a9d-4f4c-9d3a-5cf88b226fd1}}), [phase2_thresholds.json]({{artifact:543cd7a2-5348-4a04-aaef-6e2425323ed5}}),
[score_epitope_recovery.py]({{artifact:0a1b032d-6a77-4939-babe-4b4afe977f08}}) (v3), [phase2_framework_7R98_VHH.pdb]({{artifact:64dc1dff-e103-4d39-a8fe-38eee0865509}}),
[phase2_target_NTD.pdb]({{artifact:35582e89-b540-4b34-ad3e-d65f530c0194}}), [phase2_inputs_figure.png]({{artifact:9bf819a1-4f82-43d8-999e-d84fa6551783}}),
[phase2_hotspot_check.csv]({{artifact:0810a70f-16bb-449b-8087-253ee7a96c88}}), [phase2_cdr_definitions.csv]({{artifact:59fdbcb8-654d-4d2e-a732-5ec93c1934e1}}),
[hlt_spec_notes.md]({{artifact:f0ddb1aa-968d-44fc-bbf1-4dcc495c0cb4}}), [project_plan.md]({{artifact:9ed32780-5ee9-428b-8cfb-6f160ec33464}}).

On the Mac: `results/12_phase2_inputs/`, `results/13_af3_submission/` (incl. AF3 raw outputs in
`folds_2026_11_17_12_07/`).

On the GPU box `ssh:linuxpc` (~/RFantibody/phase2/): `designs_run1/` + `designs_run2/` (24
backbones), `mpnn_run1/` + `mpnn_run2/` (96 sequences), `rf2_run1/` + `rf2_run2/` (24 complexes).
Env details and gotchas are in `compute_details('ssh:linuxpc')` - including that DGL was
installed from the dglteam conda channel because data.dgl.ai's TLS endpoint is broken, and that
`bzip2` is absent on that host.
