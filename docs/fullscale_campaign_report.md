# Full-scale multi-conformer campaign

This is the second, larger campaign against the NKG7 extracellular loops (ECL1, residues 30-60;
ECL2, residues 113-132). It followed the production campaign summarised in the README and used
what that campaign taught: loop conformers from MD instead of a single AlphaFold model, a cheap
screen followed by a five-sample re-fold, and independent Chai-1 and cross-species checks. All
results are computational. No design has been tested experimentally.

## Pipeline and counts

| Step | Setting | Count |
|---|---|---:|
| Target conformers | basin analysis of implicit MD, explicit MD and AlphaFlow ensembles (`results/loop_modeling/`, `targets/conformers/`) | 9 across 4 arms |
| RFdiffusion | ~10,000 backbones per conformer | ~90,000 |
| ProteinMPNN | 5 sequences per backbone | 447,242 designs |
| Boltz-2 screen (1 diffusion sample) | all designs | 447,242 |
| Boltz-2 re-fold (5 samples, mean) | top shortlist per arm | 12,102 |
| Chai-1 consensus | top 10% of each re-fold set | 1,212 |
| Cross-species fold | same 1,212 against the other species' NKG7 | 1,212 |

Arms: human_ecl1, human_ecl2, mouse_ecl1, mouse_ecl2 (conformers per arm: 2, 2, 3, 2).
Screened designs per arm: 99,446 / 97,796 / 150,000 / 100,000. Re-folded designs per arm:
3,363 / 3,399 / 2,153 / 3,187. A design counts as a consensus hit only if Boltz-2 and Chai-1
both give ipTM >= 0.6. Settings are in [`pipeline/fullscale_campaign.yaml`](../pipeline/fullscale_campaign.yaml)
and the rationale in [`DESIGN_DECISIONS.md`](DESIGN_DECISIONS.md).

## Results

**Consensus.** Per arm (Chai-1 ipTM, top-10% shortlist):

| Arm | Chai-scored | Median | Max | Chai ipTM >= 0.6 | Dual consensus (Boltz and Chai >= 0.6) |
|---|---:|---:|---:|---:|---:|
| mouse_ecl1 | 216 | 0.364 | 0.766 | 23 | 11 |
| mouse_ecl2 | 319 | 0.273 | 0.796 | 23 | 7 |
| human_ecl1 | 337 | 0.229 | 0.620 | 2 | 0 |
| human_ecl2 | 340 | 0.242 | 0.673 | 3 | 1 |

**On-target check.** ipTM says that a binder docks, not where. For each of the 19 dual-consensus
designs, the target residues within 5 A of the binder were classified by NKG7 topology, and a
design counts as on-target if at least 70% of its contacts are on the extracellular loops.
Eleven of 19 pass: 10 in mouse_ecl1 and 1 in mouse_ecl2. The other 8, including the only human
hit, mostly contact the transmembrane bundle.

**Sequence-complexity audit.** The production campaign found that confident designs were
dominated by alanine-rich low-complexity helices, so the same audit
([`pipeline/sequence_complexity.py`](../pipeline/sequence_complexity.py): alanine <= 30%,
entropy >= 3.2 bits, homopolymer run <= 5) was applied here.

- Across the re-folded sets, 89.5% (mouse_ecl1) to 99.8% (human_ecl2) of designs are low-complexity.
- Of the 19 dual-consensus designs, 2 pass, and both are on-target mouse_ecl1 designs.

| Design | Chai ipTM | Boltz ipTM | Complex pLDDT | Self-consistency RMSD (A) | Loop contacts | Alanine | Entropy (bits) |
|---|---:|---:|---:|---:|---:|---:|---:|
| mouse_ecl1_c0_6335_s0 | 0.72 | 0.81 | 0.687 | 0.90 | 97% | 14% | 3.51 |
| mouse_ecl1_c0_8479_s4 | 0.74 | 0.69 | 0.664 | 0.74 | 94% | 21% | 3.38 |

Both fall just short of the project's fold-confidence threshold (complex pLDDT >= 0.7), so
neither passes the full Boltz-2 filter set used in the production campaign. The dual-consensus
gate above uses ipTM only. Across all 12,102 re-folded designs, 203 reach pLDDT >= 0.7.

The highest-scoring design, mouse_ecl1_c0_8287_s0 (Chai 0.77, Boltz 0.79), has a 13-residue
alanine run and 49% alanine, and its backbone drifts 4.0 A on re-fold. It is the kind of
artefact the audit is meant to catch. The full table with sequences is
[`results/fullscale/final_shortlist_with_sequences.csv`](../results/fullscale/final_shortlist_with_sequences.csv).

**Cross-species reactivity.** No design is cross-reactive: none of the 19 dual-consensus
designs reaches ipTM 0.5 against the other species' loop (best on-target mouse binders:
0.13-0.39). ECL1 is only 61% and ECL2 70% identical between human and mouse, so separate human
and mouse reagents would be needed.

## Reading the result

- **Mouse ECL1 delivered two near-candidates.** Two designs combine two-model consensus,
  loop-focused contacts, a self-consistent backbone and a non-degenerate sequence, which no
  production-campaign design did. Their complex pLDDT (0.66-0.69) is just under the 0.7 threshold,
  so they are the best leads rather than designs that pass every filter. It is the only arm where
  this happened.
- **Mouse ECL2 is marginal** (one on-target dual hit, which fails the complexity audit), and
  **both human arms produced nothing usable**: the single human dual hit is 60% alanine with a
  23-residue alanine run and contacts the transmembrane bundle.
- **Limits.** Targets are AlphaFold models of flexible, disulfide-free loops. ipTM and pLDDT are
  confidence proxies, not binding energies. Both predictors see the binder without an MSA,
  which favours simple helical sequences. The on-target and complexity thresholds are heuristics.
  The next step would be experimental, not another round of in-silico filtering.

## Files

| Path | Contents |
|---|---|
| `targets/conformers/` | The 9 loop conformers used as design targets |
| `targets/ensembles/` | The 12-conformer MD loop ensembles per species (gzip) |
| `results/loop_modeling/` | Basin analysis: summaries, loop-RMSD matrices, basin representatives |
| `results/fullscale/` | Per-arm re-fold tables with binder sequences, Chai-1 scores, cross-species tables, final shortlist, structures of the 19 shortlisted designs |
| [`DATA.md`](../DATA.md) | What is not in git (full 447,242-design library, top-100 structures per arm) and where it lives |
