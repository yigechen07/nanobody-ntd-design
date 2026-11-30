# Phase 3 - developability, anchored on the real nanobody

Written 2026-11-18, CamSol added 2026-11-18 (all four axes now complete). Input: the 24 Phase-2 binder sequences
(`13_af3_submission/af3_submission_sequences.csv`) plus **7R98 nanobody B6**, the real
anti-N-NTD VHH that donated the framework. The anchor was scored first on every tool and
its value is the gate; none of these predictors has a meaningful absolute threshold.

![AbNatiV nativeness]({{artifact:89da8ce0-90fa-4b74-b959-5601a3ce33be}})
![Three-axis Pareto]({{artifact:8f495b49-2785-452b-8da4-1a0fa6c3ec2d}})

## What ran, and what it said

| Axis | Tool | Anchor (7R98 B6) | 24 designs | Discriminating? |
|---|---|---|---|---|
| Nativeness | AbNatiV 2.0.9, VHH model, local | 0.812 | 0.739-0.800, **0 above anchor** | yes |
| Thermostability | NanoMelt 1.5.0, local | 62.94 C | 60.52-66.30 C, **20 above anchor** | weakly |
| Solubility (E. coli) | AminoSol (Amina), ESM-2 classifier | Soluble, p=0.999991 | all 24 Soluble, p=0.999991-0.999995 | **no - saturated** |
| Solubility (intrinsic) | CamSol intrinsic, webserver | 0.450 | 0.315-0.837, **21 above anchor** | yes |

**Nativeness.** Every design sits below the real nanobody, but the gap is small and comes
entirely from the CDRs: framework scores 0.885-0.905 (anchor 0.927) because the framework was
copied. CDR1 and CDR2 are uniformly worse than the anchor (design medians 0.502 / 0.418 vs
0.803 / 0.703). CDR3 is the exception - the anchor's own 17-residue CDR3 scores only 0.319, and
**9 of 24 designs beat it**, best `e_7` at 0.580.

**Thermostability.** NanoMelt puts 20 of 24 designs above the real nanobody, spread over
5.8 C total (60.52-66.30). That spread is narrow enough that the ranking inside it should not
be read as a reliable ordering without NanoMelt's own cross-validation error; the defensible
statement is that **no design is predicted less stable than the real nanobody by any margin**,
not that `e_4` (66.30 C) is better than `e_7` (63.44 C).

**Solubility.** AminoSol returns "Soluble" at p>0.99999 for all 25 sequences including the
anchor. This is a screen everything passes, not a ranking signal, so it is **excluded from the
Pareto axes** - including a saturated axis would make every design non-dominated. The useful
content is negative: nothing in the set is flagged as an expression risk.

**Intrinsic solubility (CamSol).** Run on the webserver by the user; all 25 sequences returned,
profile lengths matching the full-length inputs (anchor 127 aa). The real nanobody scores
**0.450**; designs span **0.315-0.837**, and **21 of 24 sit above the anchor**. This is the one
axis besides nativeness that genuinely discriminates, and it disagrees with nativeness: `e_9`,
second-best on AbNatiV (0.795), is second-worst on CamSol (0.355).

## Adding the fourth axis costs the front its discriminating power

Re-running the Pareto calculation over all four axes (epitope reproducibility, AbNatiV,
NanoMelt Tm, CamSol) on the same 10 Phase-2-eligible designs puts **8 of 10 on the front** -
only `e_9` and `e_10` are dominated, both on low CamSol. This is a property of the method, not
of the designs: with four axes and ten candidates, almost everything is non-dominated somewhere.
The three-axis front (`e_7`, `e_4`, `d_2`) was a filter; the four-axis front is not. Any further
narrowing has to come from a stated preference between axes, not from the Pareto rule.

### The defensible single pick is still e_7

| Design | epitope (models of 5) | hotspots | AbNatiV | Tm (C) | CamSol | decoy frac |
|---|---|---|---|---|---|---|
| **e_7** | 4 | 5 | **0.800** | 63.4 | 0.592 | 0.095 |
| e_6 | 4 | 5 | 0.748 | 63.0 | 0.710 | 0.095 |
| e_0 | 3 | 4 | 0.778 | 62.5 | **0.739** | **0.000** |
| e_4 | 4 | 4 | 0.766 | **66.3** | 0.453 | 0.048 |
| d_2 | 1 | **6** | 0.790 | 63.7 | 0.612 | 0.048 |

`e_7` is the only design that is top-ranked on nativeness (highest of all 24), matches the best
epitope reproducibility (4 of 5 AF3 seeds, 5 of 6 hotspots), and sits above the anchor on both
solubility and stability. `e_6` matches its epitope performance with better solubility but the
weakest nativeness of the group; `e_0` is the choice if clean selectivity (0 decoy contacts) and
solubility matter more than epitope reproducibility. `e_9`, a Phase-2 favourite, is now off the
front entirely.

## Three-axis Pareto front (superseded, kept for the record)

Computed over (epitope reproducibility = AF3 models of 5 hitting >=4 hotspots, AbNatiV
nativeness, NanoMelt Tm), restricted to the **10 designs that passed Phase 2's pre-registered
primary + selectivity criteria**. Non-dominated set:

| Design | AF3 models passing (of 5) | hotspots (top model) | AbNatiV | Tm (C) | decoy frac | Why it is on the front |
|---|---|---|---|---|---|---|
| **e_7** | 4 | 5 | **0.800** | 63.44 | 0.095 | best nativeness of any design, 2nd-best epitope reproducibility |
| **e_4** | 4 | 4 | 0.766 | **66.30** | 0.048 | highest predicted Tm among eligible designs |
| **d_2** | 1 | **6** | 0.790 | 63.74 | 0.048 | only design hitting all six hotspots |

`e_9` and `e_0`, the Phase-2 favourites, are **dominated** - `e_9` by `e_7` on all three axes,
`e_0` by several. If one design has to be carried forward, it is **`e_7`**: it is the only
design that is simultaneously top-ranked on nativeness, matches the best epitope
reproducibility, and clears the selectivity gate.

On the unrestricted 24, `e_12` and `d_4` also appear non-dominated, but both fail Phase 2 -
`d_4` contacts 0 hotspots and 57% of the decoy site. They are listed in the CSV with
`pareto_3axis=True, phase2_ok=False` and should not be carried forward.

## Caveats

- **AHo trim.** AbNatiV and NanoMelt share the same alignment code, and both silently discard
  sequences needing a header insertion. 7R98 B6's FR1 (`SCVAVSG`) genuinely carries an
  insertion ANARCI numbers **H23A** - verified against the RCSB deposit, not a pipeline
  artifact - so 24 of 25 sequences were dropped on the first pass of each tool. One Val was
  removed from each affected sequence, identically for anchor and designs, outside every CDR
  (`phase3_aho_trim_log.csv`). `e_8` has no H23A insertion and was unmodified. **Any future
  tool using AHo alignment will hit this; check the row count before trusting its output.**
- **Leakage.** 7R98 is public since 2021 and may sit in NanoMelt's training set, so the anchor's
  Tm is plausibly the easiest prediction in the set.
- **n=24.** No interval is quoted on any count here; the same caution as Phase 2 applies.
- CamSol confirmed what AminoSol could not see: solubility does vary across these designs
  (0.315-0.837), and the variation does not track nativeness.

## Still to do

1. Positive-control fold of the real 7R98 complex with all three predictors (deferred from Phase 2).
2. Boltz-2 reconciliation from Phase 0.

## Environment notes

- AbNatiV and NanoMelt both live in the dedicated `abnativ` conda env (py3.10, ANARCI 1.3,
  HMMER, openmm/pdbfixer). Neither installs into `struct` or the project's `.venv`.
- AbNatiV's **CLI segfaults** on this Mac (duplicate libomp between conda and the torch wheel);
  call `abnativ.model.scoring_functions.abnativ_scoring` from Python instead. Its multiprocess
  alignment (`-ncpu > 1`) also fails in the sandbox - use `ncpu=1`.
- Weights: AbNatiV from Zenodo 17295347, NanoMelt's ESM-1b/ESM-2 from dl.fbaipublicfiles.com.
  Both domains needed allowlist approval.
- The Amina CLI reads `~/.amina/credentials.json`, which the sandbox masks; it was run by
  patching `amina_cli.auth.get_api_key` to the injected env var. `socksio` was added to the
  project venv so httpx can reach the API through the sandbox proxy.
