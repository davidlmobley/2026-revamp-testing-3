# S9 in-class exercise — docking DUD-E `ada` (adenosine deaminase)

Production run for the 25-minute Session 9 hands-on. **Neither CACHE Mac1 nor DUD-E CDK2
is touched anywhere in this directory.**

## Headline result

| Quantity | Value |
|---|---|
| Docking AUC (Vina, more negative = better) | **0.478** |
| Docking AUC (sign flipped, more positive = better) | 0.522 |
| ECFP4-vs-crystal-ligand AUC | **0.888** |
| Heavy-atom null AUC | **0.556** |
| Hanley–McNeil SE on the docking AUC | 0.034 |
| EF 10% — docking | 1.18 (11/40) |
| EF 10% — ECFP4 | 4.30 (40/40, the maximum attainable) |
| EF 10% — heavy-atom null | 1.61 (15/40) |
| Wall clock, 400 ligands, 4 cores | 6955 s = 1 h 56 min |
| CPU per ligand | 49.6 CPU-s |

**Docking did not beat the null. It did not beat random either.** The fingerprint search
beat everything by a wide margin. See "Reading the result" below before writing the debrief:
the fingerprint number is partly an artefact of how DUD-E builds decoys.

## Sign convention (demonstrated, not assumed)

Ranking by **more negative Vina score = better** gives AUC 0.478. Ranking the other way
gives 0.522. The two necessarily sum to 1. The correct convention is **more negative is
better**: Vina reports a predicted binding free energy in kcal/mol, and the independent
control confirms it — the native crystal ligand redocks at −9.39, better than 92% of the
400-compound library, which only makes sense if more negative means better binding.

This is a good exercise item precisely because the "correct" convention is the one that
scores *below* random here. A student who checks only "which way round gives the bigger
AUC" will pick the wrong answer and report 0.522.

## Reading the result

- Docking is at 0.478 ± 0.034. That is one standard error below 0.5 and about two below the
  heavy-atom null at 0.556. The honest reading is "indistinguishable from random, possibly
  slightly worse".
- The setup is not broken. Controls: all 400 ligands scored, scores span −4.28 to −10.33
  with no failures; the box is centred on the crystal ligand and the contact residues are
  the canonical ADA catalytic site (His17, His214, Asp295 and the zinc, 3.7 Å from the
  ligand); the native ligand redocks to a good score.
- But Vina does **not** reproduce the native pose: the best-scoring redocked pose is
  6.22 Å RMSD from the crystallographic pose, and no pose among the nine is closer than
  4.14 Å. Good score, wrong place.
- Plausible cause, stated as a hypothesis and not tested here: ADA actives are largely
  nucleoside and purine analogues that bind through the zinc-bound hydroxide, and Vina's
  treatment of metal coordination is crude. Do not assert this in class as established.
- Vina score correlates with heavy-atom count at r = −0.805, so docking is largely
  re-measuring size; the actives here are only slightly larger than the decoys
  (23.7 vs 22.5 heavy atoms), which is what the null's 0.556 is detecting.

### The fingerprint number needs a caveat

ECFP4 reaches EF10% = 4.30, which is the **maximum attainable** value: all 40 compounds in
the top 10% are actives. That is suspiciously perfect, and it is partly by construction.
DUD-E chooses decoys to be *property-matched but topologically dissimilar* to the actives.
A 2D fingerprint search with an active-like query is therefore close to being handed the
answer key. The result is still worth showing, but "fingerprints beat docking" is a
statement about DUD-E, not about drug discovery in general.

## What had to be done to the receptor

DUD-E's `ada` receptor has defects, and two of them stop meeko dead. Full account:

| # | Defect | Required? | Fix |
|---|---|---|---|
| 1 | No element, occupancy or B-factor columns — every `ATOM` line is 54 characters, stopping after the coordinates | **Yes, hard crash** | Element inferred from the atom-name field; occupancy 1.00 and B 0.00 padded in |
| 2 | Catalytic zinc written as `ATOM ... ZN   ZN5   522` | **Yes, hard crash** | Renamed `ZN5` → `ZN`, record changed to `HETATM` |
| 3 | Residues 15 and 17 named `HID` (AMBER δ-protonated histidine), not a PDB residue name | No — meeko 0.9.0 accepts `HID` | Renamed to `HIS` anyway, for standards compliance and robustness to other tools |

Verified by ablation, running the prep on each variant:

- elements only, keeping `HID` and `ZN5` → crash
- elements + `HID`→`HIS`, keeping `ZN5` → crash
- elements + `ZN5`→`ZN`, keeping `HID` → **succeeds**

So fix 3 is genuinely optional. It is also output-neutral: the prepared PDBQT from the
`HID` variant is byte-identical to the `HIS` variant apart from the residue name itself.

Meeko handles the histidine tautomer correctly either way — it keeps the explicit HND
hydrogen on ND1 (renaming it HD1) and types NE2 as `NA`, an acceptor. The δ-tautomer the
file encodes is preserved, not silently flipped.

The **zinc is retained** in the docking, typed `Zn` with charge +2.000. It sits 7.6 Å from
the box centre, well inside the 24 Å box. Dropping it would have changed the run.

## Warnings for the handout

These are the things that will actually cost a student their 25 minutes.

1. **`pip install vina` fails.** `apt-get install autodock-vina` works in seconds — but run
   `apt-get update` first, or you get the misleading `E: Unable to locate package`.
2. **`import meeko` fails until you also `pip install gemmi`.** The error does not mention gemmi.
3. **A PDB with no element column kills meeko with `RuntimeError: Post-condition Violation /
   Element '' not found`** and 45 lines of RDKit C++ stack trace. Nothing in that message says
   "your file is missing columns 77–78". Check line length before you check anything else:
   `awk '{print length}' receptor.pdb | sort -n | uniq -c`.
4. **A non-standard residue name produces `Failed building template from CCD for resname=...`
   followed by `AttributeError: 'NoneType' object has no attribute 'parent'`.** The
   AttributeError is noise; the line above it is the real message. Read the *first* error.
5. **Check column 17 for altlocs** on any extracted ligand PDB. RDKit's PDB parser silently
   returns zero atoms for an altloc-`B` ligand with no exception. (`ada` is clean here: no
   altlocs at all.)
6. **`/usr/bin/time -v` may not be installed** (`apt-get install time`). A missing binary
   inside a background `&` subshell fails silently and the run "finishes" in zero seconds
   with no output. Always check the output count, not just the exit status.
7. **Vina is stochastic.** Pass `--seed` or two students get different numbers from the same
   input and conclude something is broken.
8. **Split a batch into equal-sized chunks and it still finishes unevenly** — ours ranged
   from 57 min to 1 h 56 min for ~100 ligands each, because per-ligand cost scales with
   rotatable bonds. Budget on the slowest chunk.
9. **Check the sign convention with a control, not with the AUC.** Here the AUC test gives
   the wrong answer.

## Layout

```
data/     ada_receptor_original.pdb   as downloaded from DUD-E
          ada_receptor_fixed.pdb      after repair_receptor.py
          ada_receptor.pdbqt          meeko output, docked against
          ada_crystal_ligand.mol2     DUD-E crystal ligand (fingerprint query)
          ada_box.txt                 box definition
scripts/  repair_receptor.py  build_set.py  prep_ligands.py  run_dock.sh  analyse.py
results/  ada_docking_scores.csv  metrics.json
          roc_all.png  roc_docking.png  roc_ecfp4.png  roc_null.png  enrichment.png
PROVENANCE.txt
```

**The decoy SMILES are deliberately blank in `ada_docking_scores.csv`.** The 307 decoys come
from ZINC, whose terms forbid redistributing major portions, and this repo is public.
Decoy ids, scores and heavy-atom counts are our own measurements and are committed.
`scripts/build_set.py` plus the seed in `PROVENANCE.txt` regenerates the SMILES exactly.
