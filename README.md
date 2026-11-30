# Nanobody binders against the SARS-CoV-2 N-protein NTD

24 nanobodies were designed against the N-terminal domain (NTD) of the SARS-CoV-2
nucleocapsid protein with **RFantibody** (RFdiffusion_Ab backbones, ProteinMPNN sequences),
together with two reference molecules run through every step alongside them:

- **7R98 B6** — the real nanobody whose complex with this target was solved (positive control)
- **1MEL VHH** — an anti-lysozyme nanobody of the same fold (negative control)

Each design and control was then folded as a complex with the target in **AlphaFold 3** to
see where the binder is placed, and the designs that passed that check were assessed for
developability with **AbNatiV** (nativeness), **NanoMelt** (thermostability) and **CamSol**
(solubility).

**Phase 1.** Six surface residues of the NTD — W9, I31, T33, N34, I114, Q117 — were chosen
as the target epitope from published nanobody complexes.

**Phase 2.** Contacts were counted at a 4.5 Å minimum heavy-atom distance. A run is one
AlphaFold 3 job of 5 models, and passes if any model contacts ≥ 4 of the 6 epitope residues
while contacting ≤ 10% of an off-target patch on the opposite face of the NTD.

**Phase 3.** The 10 designs passing the criterion on their top-ranked model were scored on
the three developability axes.

## Phase 2 — where the predicted poses sit

![Phase 2](figures/phase2_contacts.png)

**(a)** Fraction of AF3 models contacting each epitope residue. **(b)** Best model of each
run. 14 of 24 design runs pass; the positive control passes 1 of 3 runs and the negative
control 0 of 3. The successful control run contacts all six epitope residues with no
off-target contact, at ipTM 0.13 — lower than most designs, so confidence does not track
placement. Control ipTM spans 0.11–0.23 against 0.12–0.69 for the designs.

## Phase 3 — developability against both controls

![Phase 3](figures/phase3_developability.png)

| Axis | Tool | 7R98 B6 | 1MEL VHH | passers above positive | above negative |
|---|---|---|---|---|---|
| Nativeness | AbNatiV 2.0.9 | 0.812 | 0.787 | 0 of 10 | 3 of 10 |
| Thermostability | NanoMelt 1.5.0 | 62.94 °C | 64.88 °C | 8 of 10 | 3 of 10 |
| Solubility | CamSol intrinsic | 0.450 | 0.4226 | 8 of 10 | 8 of 10 |

Both local tools reproduce the recorded anchor values exactly. Solubility is the axis where
the designs are clearly ahead of both references. No design reaches the real nanobody's
nativeness, and the shortfall is in CDR1/CDR2 — the copied framework matches the controls
(panel d). The negative control is the more thermostable of the two references, so Tm does
not distinguish binders here.

## Selected design: e_7

![Structures](figures/structures.png)

| Design | epitope residues contacted | off-target fraction | AbNatiV | Tm (°C) | CamSol |
|---|---|---|---|---|---|
| 7R98 B6 (positive) | 6 | 0.000 | **0.812** | 62.94 | 0.450 |
| 1MEL VHH (negative) | 0 | 0.000 | 0.787 | **64.88** | 0.4226 |
| **e_7** | 5 | 0.000 | 0.800 | 63.4 | 0.592 |
| e_6 | 5 | 0.048 | 0.748 | 63.0 | 0.710 |
| e_0 | 4 | 0.000 | 0.778 | 62.5 | **0.739** |
| e_4 | 5 | 0.000 | 0.766 | **66.3** | 0.453 |
| d_2 | **6** | 0.048 | 0.790 | 63.7 | 0.612 |

Contacts are from the best model of each run, as in Phase 2. The positive control reaches
all six epitope residues in 1 of its 15 models and none in 11 of them; in the deposited
structure it contacts all six.

`e_7` (121 aa) is the closest design to the positive control on nativeness, one of three
above the negative control on that axis, and above both on solubility.

```
EVQLQASGGGLVQAGDSLRLSCVAVSGFSLKGYAMGWFRQAPGKEREFVATISADGTTARYADPVEGRFTISRDDAKNTVYLEMSSLKPGDSAVYYCASGTGGDASSYSTWGQGTQVTVSS
```

## Limitations

1. **AlphaFold 3 is unreliable on the CDR loops that make the interface.** In the positive
   control its CDR confidence averages pLDDT 55 against 87 for the framework (CDR3: 51), and
   it places the real nanobody on its own epitope in only 1 of 3 runs. Placement and
   confidence here should be read as weak evidence.
2. **This is not a blind test.** 7R98 was deposited in 2021, so it predates the training
   cutoffs of the models used, and its framework was reused for every design.
3. **Nothing was measured.** The developability axes are sequence-based predictions, and no
   binding, expression or stability experiment was performed.
4. **One design round of 24, scored on the target side only.** Nothing was redesigned
   after seeing the results, and the contact count records which NTD residues a binder
   touches, not which part of the binder touches them — so a pose can reach all six
   epitope residues in an orientation unlike the real nanobody's.

Tools: AbNatiV, NanoMelt and CamSol (Sormanni group); RFantibody (RFdiffusion_Ab,
ProteinMPNN); AlphaFold 3. Framework donor 7R98: Ye Q, Gupta M, et al. *Front Immunol*
2021;12:719037.
Data: [af3_control_scores_pooled.csv](data/af3_control_scores_pooled.csv),
[phase3_controls.csv](data/phase3_controls.csv),
[score_af3.py](scripts/score_af3.py).

## Repository contents

| Path | Contents |
|---|---|
| `figures/` | the three figures above, as published |
| `data/` | per-model and per-design scores for designs and controls; developability tables |
| `sequences/` | the 24 designed binder sequences, the two controls, the target |
| `inputs/` | pre-registered thresholds and the AlphaFold Server job files for the controls |
| `scripts/` | `score_af3.py` (contact/confidence scoring used here), `score_epitope_recovery.py` |
| `structures/` | AlphaFold 3 complexes for `e_7` and `e_3` |
| `docs/` | longer phase write-ups and the control-run protocol |

Scoring any AlphaFold 3 bundle:

```bash
python scripts/score_af3.py path/to/fold_dir=design_name
```

Contacts use a 4.5 Å minimum heavy-atom distance; the epitope and off-target residue sets are
defined in `inputs/phase2_thresholds.json`.

## Notice

Structure files in `structures/`, the AlphaFold 3 scores in `data/`, and the figures derived
from them are AlphaFold Server Output and are subject to the
[AlphaFold Server Output Terms of Use](https://alphafoldserver.com/output-terms) —
non-commercial use only. See [NOTICE_AlphaFold.md](NOTICE_AlphaFold.md).
