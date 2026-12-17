# VHH inverse-folding self-consistency benchmark

[한국어](README.md) | **English**

> This is a condensed summary. The Korean [`README.md`](README.md) is the
> source document and carries the full method, all eighteen limitations, and
> the reasoning behind each decision. Code, CSVs and figures are
> language-neutral and are shared by both.

Does a nanobody sequence redesigned by ProteinMPNN fold back to the backbone
it came from? That is the self-consistency question, and it is easy to answer
badly: a redesigned sequence will usually look plausible, and a structure
predictor will usually return something. The work here is mostly about the
controls that make the answer mean anything.

Target is PDB **8YVJ** — the H5.2 nanobody (VHH, 129 aa) bound to a
*C. difficile* toxin A CROPs fragment (118 aa), X-ray at 1.65 Å.

---

## Why a nanobody, and what a nanobody has to clear

A nanobody (VHH) is the single variable domain of a camelid heavy-chain
antibody, about 15 kDa. Small size buys tissue and tumour penetration, access
to cleft epitopes conventional antibodies cannot reach, and cheap microbial
expression. The immediate reason this repository uses one is that a single
domain is a clean input for inverse folding — but two conditions sit in front
of any design that is meant to become a drug.

**Size is pharmacokinetics.** The glomerular filtration threshold is around
50–60 kDa and a ~15 kDa VHH is below it, so the kidney clears it directly.
There is no Fc domain either, so it gets none of the FcRn recycling that
extends antibody half-life. This shows up as dosing frequency: caplacizumab,
the first approved nanobody, is given by daily subcutaneous injection.
Half-life can be extended with Fc fusion, an albumin-binding moiety, or
PEGylation — but each adds mass and **gives back the tissue penetration that
was the point of the format.** Which way that trade-off is resolved sets the
design goal.

**Immunogenicity is the second.** The sequence is camelid in origin, so
humanization is a precondition for human use; caplacizumab itself is two
humanized blocks joined together. And every biologic raises anti-drug
antibodies in somewhere between 1% and 90% of patients — a human-derived
sequence reduces this but does not remove it. Anti-drug antibodies accelerate
clearance and can neutralise activity.

**This repository measures neither.** What it measures is whether an
inverse-folded sequence returns to its original backbone through an
independent structure predictor, and that is not a proxy for expression,
binding or immunogenicity. Humanness and sequence-level chemical liabilities
were added post hoc (findings 4 and 5 below); aggregation propensity,
hydrophobic patches and expression-host constraints are still not measured.

One further use is worth naming because it is *not* measured here. If a
designed VHH binds an epitope that does not overlap an existing antibody's,
the pair can serve as capture and detection in a sandwich ELISA — a format
that requires two antibodies binding different sites, which makes epitope
non-overlap valuable in itself. This repository does not check that
non-overlap.

---

## What was built

ProteinMPNN designs **48** (2 modes × 3 temperatures × 8) plus **17** controls
(composition-preserving shuffle 8, random substitution 8, native 1), each run
back through ESMFold and ColabFold. Two design variables were crossed:
**which positions get redesigned** (mode) and **how boldly residues are
sampled** (temperature).

| mode | redesigned | held fixed | what it probes |
|---|---|---|---|
| **M1** | **all 129 positions** | none | the ceiling, with freedom maximised |
| **M2** | **34 positions** (within 4.5 Å of antigen ∪ CDR3) | the other 95 = framework | actual antibody-engineering practice — keep the scaffold, redesign the binding site |

M1 asks whether it works at all; M2 asks whether it is usable. **That M2
leaves the framework untouched is this repository's built-in control**: a
metric computed on the framework should not move under M2, and if it does not,
the metric is behaving. Finding 4 uses it exactly that way.

Temperature is ProteinMPNN's sampling temperature at 0.1 / 0.2 / 0.3. Higher
values admit lower-probability residues, increasing diversity and reducing
conservatism.

---

## Findings

### 1. What works — and the distributions do not overlap

| group | n | scRMSD (median, ESMFold) |
|---|---:|---:|
| **ProteinMPNN designs** | 48 | **1.03 Å** |
| composition-preserving shuffle | 8 | 2.93 Å |
| random substitution | 8 | 4.25 Å |

Design **maximum 2.11 Å** sits below shuffle **minimum 2.51 Å** and random
minimum 2.71 Å — the groups are cleanly separated, not merely different in
median. The shuffle control keeps amino acid composition and destroys only
order, so this separation means the 1.03 Å comes from choosing which residue
goes where, not from the sequence merely looking like a protein. The
disulfide in the redesign region (Cys110) is kept by 48/48 designs, 12.5% of
shuffles and 0% of random controls.

### 2. What does not work — and is reported as a measurement failure

The complex interface could not be evaluated. The positive control failed
first: native 8YVJ scored ipTM 0.12 against a pre-registered 0.5 threshold,
so AF2-multimer was not reproducing a complex known from a 1.65 Å crystal
structure. That axis is reported as a measurement failure, not as a result
about the designs.

### 3. What was done about it, and the one axis designs do not recover

A physics-based route (PyRosetta InterfaceAnalyzer) recovered part of the
interface axis. Its criteria were registered before it ran, and the commit
order shows it.

| metric | native | designs | shuffle | random | separates designs from controls? |
|---|---|---|---|---|---|
| `dG_separated` (REU) | −49.6 | −30.7 | +105.2 | +37.5 | yes, completely |
| interface hydrogen bonds | 13 | 8 | 5 | 6 | yes, monotonic |
| **buried unsatisfied polar atoms** | **5.0** | **12.5–14.5** | 13.0 | 15.5 | **no, overlapping** |

A polar atom buried at an interface has to find a hydrogen-bond partner on the
other side; when it cannot, it costs binding. ProteinMPNN recovers the shape
and the energy but not this.

### 4. The native sequence itself ranks 47th of 48 — and the reason is localised

Run the native sequence through the same pipeline and it returns **1.80 Å**,
worse than 46 of the 48 designs. This matters because it leaves the metric
unanchored at the top: if the ground-truth sequence scores 1.80 Å, it is not
obvious what "1.03 Å" is better *than*.

Three explanations were possible — (1) apo–holo difference, since the
reference backbone is antigen-bound while ESMFold predicts the free monomer;
(2) predictor affinity, if ProteinMPNN favours sequences ESMFold folds
confidently; (3) ESMFold's error floor on this target.

**Decomposing the per-residue deviation by IMGT region separates (1) from
(2), using only committed structures — no GPU, no network.** The logic: the
CDR loops move on binding, the framework β-sandwich barely does.

| group | n | all | framework (94) | CDR1 (8) | CDR2 (8) | CDR3 (19) |
|---|---:|---:|---:|---:|---:|---:|
| **native** | 1 | **1.80** | 1.06 | **3.75** | 1.31 | **3.15** |
| shuffle | 8 | 2.93 | 1.90 | 4.61 | 2.01 | 5.62 |
| random | 8 | 4.25 | 2.27 | 3.93 | 3.14 | 9.18 |
| design M1 | 24 | 1.03 | 0.73 | 2.15 | 0.49 | 0.96 |
| design M2 | 24 | 1.08 | 0.80 | 1.17 | 0.53 | 1.46 |

The `all` column reproducing the committed scRMSD values is the cross-check on
this calculation. **CDR1 and CDR3 are 20.9% of positions and carry 71.7% of
native's deviation** — exactly the loops that change conformation on binding.

A stricter test bounds (2). M2 redesigns 34 positions of which 29 fall inside
CDRs, so **at 89 of the 94 framework positions M2's sequence is identical to
native's, residue for residue.** Same residues, same reference backbone — any
remaining accuracy difference is the pure size of (2).

| group | n | RMSD at sequence-identical framework positions | positions |
|---|---:|---:|---:|
| native | 1 | 0.88 | 89 |
| **design M2** | 24 | **0.77** | **89** |

The gap is **0.11 Å** — effectively gone. Explanation (2) may exist, but it
cannot account for native's 1.80 Å. The reading that fits the data is that
most of it is the difference between a bound-state loop and a free-state
prediction, which makes the designs beating native a sign that inverse folding
did its job rather than an artefact.

What this cannot do: inside the loops, (1) and (2) remain confounded, because
CDR3 is both the binding-responsive region and the redesigned region. What is
established is that outside the loops the effect nearly vanishes. (3) still
needs a second predictor.

### 5. Humanness — the two modes diverge here, though structure cannot tell them apart

ANARCI needs an `hmmscan` binary that was not installable in this environment,
so IMGT position labels were transferred from the 241 IMGT-aligned human IGHV
germlines bundled with `abnumber` by direct alignment. The self-check is the
conserved cysteine at IMGT 23 and 104, present in every V domain: **65/65
passed.**

| group | framework germline identity | vs native |
|---|---:|---:|
| native | 71.2% | — |
| shuffle / random | 70.0% | −1.2 pt |
| **design M1** | **51.2%** | **−20.0 pt** |
| design M2 | 71.2% | ±0.0 pt |

Two further sequence-level signals point the same way. The **VHH hallmark
tetrad** (IMGT 42/49/50/52), which keeps a single domain soluble where a
conventional VH would pair with a VL, is the textbook camelid Y-E-R-G in
native and in all 24 M2 designs, but M1 replaced it with a third combination
that is neither camelid nor human (YARF / YPRG / YSRG). And the **FR4
W-G-x-G motif**, a β-strand conserved across essentially all antibody V
domains that closes the domain and seats CDR3, survives in 100% of native,
shuffle, random and M2 sequences — but only **8 of 24 M1 designs**.

Three independent sequence measures agree that full redesign degrades the
framework. **The structural metric (scRMSD 1.03 Å) cannot distinguish M1 from
M2 at all.** That is why the structural result is stated as "no difference
*in structure*" rather than "no difference".

### 6. Chemical liabilities — the designs are clean

| group | n | N-glyc sequon | deamidation NG | Asp isomerisation | acidic cleavage DP | Cys | charge pH 7.4 | pI |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| native | 1 | 0 | 0 | 3 | 0 | 4 | −0.45 | 6.99 |
| shuffle | 8 | 0.5 | 0 | 2 | 0 | 4 | −0.45 | 6.99 |
| random | 8 | 0 | 0 | 2 | 0 | 5.5 | +1.02 | 8.02 |
| design M1 | 24 | 0 | 0 | 1 | 0 | 4 | −0.84 | 6.21 |
| design M2 | 24 | 0 | 0 | 1 | 1 | 4 | +0.51 | 7.85 |

Medians. No N-glycosylation sequons and no high-risk NG deamidation sites in
any design; isomerisation sites drop from 3 in native to 1. Odd cysteine
counts appear only in two random controls. Unlike humanness, this axis does
not separate the designs from native.

> Charge and pI are delegated to Biopython's `ProteinAnalysis`. A
> hand-written Bjellqvist implementation was tried first and diverged by up to
> 1.29 pH units, so it was discarded rather than reported.

---

## Figures

![scRMSD by group and predictor](figures/fig1_scrmsd.png)

Designs against the two control groups, split by predictor. Each `.pml` and
plotting script is committed, so the selections behind every figure can be
read rather than trusted.

![Rosetta interface score](figures/fig6_rosetta_interface.png)

The Rosetta cross-check. Designs score 42/42 with `dG_separated` < 0;
shuffle scores 0/5. Native ranks first overall at −49.6 REU.

---

## Pre-registered criteria and what passed

| applied to | passed |
|---|---|
| S1, ESMFold (scRMSD + pLDDT) | 40 / 52 |
| S2, AF2-multimer (scRMSD + pLDDT) | 4 / 13 |
| S2 with ipTM included | 1 of 6 designs |
| S2 native, the positive control | **failed** (pLDDT 78.9, ipTM 0.12) |
| exploratory: designs better than shuffle | passed (−31.2 vs +116.3) |
| exploratory: native in the top half | passed (−49.6, ranked first) |

The positive control failing is the reason the ipTM column is reported as a
measurement failure. Had the criteria been written after seeing the numbers,
that row would be easy to drop.

> The S1 row counts 52 structures, not the full 65: 13 were moved to S2, and
> they were selected by top pLDDT in every group. The medians in finding 1 are
> therefore recomputed over the full set, which widens the design–control
> separation rather than narrowing it. Both figures are given in
> [`RESULTS_ANALYSIS.md`](RESULTS_ANALYSIS.md).

---

## Where the thresholds come from

| value | used for | basis |
|---|---|---|
| **4.5 Å** | defining the redesign region (positions contacting antigen) | covers heavy-atom vdW contact at 3.4 Å (C···C radii sum) and hydrogen bonding at 2.8–3.2 Å while absorbing coordinate error; midpoint of the 4–5 Å range conventional in interface analysis |
| **2.0 Å** | scRMSD success | the conventional boundary for "same fold" in structure comparison |
| **80** | pLDDT success | standard AlphaFold confidence banding (above 70 confident, above 90 very high) |
| **0.5** | ipTM success | the usual lower bound for trusting an AF2-multimer complex |

**All four are conventions, not derivations.** Pre-registration buys "the
value was not adjusted after seeing the results", not that the value is
correct. And this repository **swept none of them** — whether a different
threshold changes the conclusions is **unverified here.**

---

## Only instruments whose positive control passes

One axis was dropped entirely. Here is the basis for that.

### How ipTM 0.12 was read

**What ipTM measures.** AF2-multimer's own estimate of how accurately it has
placed the chains relative to one another (0–1). Below about 0.5 a complex
prediction is conventionally not trusted; below 0.2 it is effectively no
prediction. 0.12 is the model stating that it does not believe the complex it
just produced.

**Why this is not a problem with the designs.** The input was the native
sequence. And **8YVJ is a 1.65 Å crystal structure** — the complex's existence
is settled. Feeding the true sequence of a demonstrated complex returned 0.12.
So what failed is the **instrument**, not the design. A tool that does not work
on a known positive cannot adjudicate unknowns.

**Why this is not an excuse.** The positive control and the 0.5 threshold were
**both registered before execution** (§0.3). Written afterwards, discarding the
axis would be unfalsifiable. The only thing that distinguishes this from
dropping an inconvenient result is that **the condition for dropping it was
written first.**

**Cause — three candidates, none confirmed.**

| candidate | basis | how to test |
|---|---|---|
| reduced settings | run with 1 model, 3 recycles, 1 seed | re-measure with 5 models, more recycles, several seeds — cheapest and first |
| VHH–antigen complexes are hard | single-domain binders present small, shallow interfaces, a reported weak spot for AF2-multimer | benchmark ipTM over a panel of known VHH–antigen complexes |
| repetitive antigen | CROPs is a β-solenoid repeat, so near-degenerate placements exist along the repeat (register ambiguity) | same measurement on a non-repetitive antigen |

**What was done.** The axis is reported as a measurement failure and supports
no claim. The values themselves are reported rather than hidden, with that
label attached — hiding them would be worse when found later, and a label lets
a reader judge. Part of the interface question was then recovered through an
orthogonal physics route (PyRosetta InterfaceAnalyzer) whose criteria were also
registered before it ran.

**The point is that the positive control passes on that route.** Native scores
`dG_separated` −49.6 REU, first overall. What separated the two metrics was not
performance but whether the positive control cleared. The rule is not "AF2 is
wrong and Rosetta is right" — it is **only instruments whose positive control
passes are used.**

**What is not claimed.** The positive control is **n = 1**. Whether ipTM fails
across this class of complex or only on this one was not separated; doing that
properly needs a small panel of known VHH–antigen complexes, and it was not
done.

---

## Method

| stage | tool | note |
|---|---|---|
| target selection | RCSB Search API | the only one of three candidates whose antigen is not a peptide |
| preprocessing, region definition | PDBFixer, OpenMM, Biopython | 34 of 129 positions redesigned = interface (4.5 Å) ∪ CDR3 |
| sequence design | ProteinMPNN | 48 designs (2 modes × 3 temperatures × 8) plus 17 controls |
| monomer re-prediction | ESMFold | single-sequence, so no MSA is available to leak information |
| complex re-prediction | ColabFold, AF2-multimer v3 | reduced settings: 1 model, 3 recycles, 1 seed |
| interface cross-check | PyRosetta ref2015, InterfaceAnalyzer | exploratory, registered in advance |
| humanness, liabilities | abnumber germlines, Biopython | post hoc, 2026-12-16 |
| deviation decomposition | `sc_metrics.kabsch`, reused | post hoc; no GPU or network needed |
| figures | PyMOL, headless | `.pml` generated from data and committed |

ESMFold is used for the first pass for a methodological reason rather than a
cost one: designed sequences have no natural homologues, so an MSA-dependent
predictor has nothing to work with.

---

## What this work does not claim

1. **No experimental validation.** In silico self-consistency is not a proxy
   for expression or binding.
2. **The interface was not evaluated by prediction.** The positive control
   failed, so nothing is claimed on that axis.
3. **n is small.** 14 per condition for S1, 1–3 for S2. No statistical tests
   were run; group medians and ratios only.
4. **Reduced AF2 settings** understate prediction uncertainty.
5. **Selection bias in S2.** The 13 structures were chosen by top ESMFold
   pLDDT, so they are the better designs rather than a representative sample.
6. **One target.** No generalisation is claimed.
7. **The redesign region is not the textbook CDR definition.** ANARCI was not
   used; the region is interface ∪ CDR3 by coordinates. Partly resolved —
   canonical IMGT regions were recovered post hoc, and the difference is now
   quantified residue by residue, but the *designs* were still generated
   against the coordinate-based region.
8. **Higher pLDDT for designs than for native does not mean better.** pLDDT
   measures the predictor's confidence, and one random control scored 85.4
   while landing 5.50 Å away.
9. **The metric is unanchored at the top.** The ground-truth sequence scores
   1.80 Å (finding 4).
10. **Germline identity is a correlate of immunogenicity, not a measurement
    of it.** No T-cell epitope prediction was run; a real call needs
    dedicated tools such as BioPhi or Hu-mAb, and experiments.
11. **Liabilities are scored at the sequence-motif level.** A motif present is
    not a problem demonstrated — exposure and structural context decide.
    Aggregation propensity and expression yield were not predicted.
12. **The regional decomposition cannot separate apo–holo from predictor
    affinity inside the loops**, only outside them.
13. **FR4 motif loss and hallmark substitution are sequence observations.**
    Expression, solubility and aggregation were not measured, so M1 cannot be
    called unfoldable or aggregation-prone.

The Korean README lists all eighteen with the reasoning behind each.

---

## Reproducing

The notebook with outputs is committed as the primary record. The Rosetta,
figure and post-hoc stages run from the committed intermediates:

```bash
git clone https://github.com/OHfromH2O/vhh-mpnn-selfconsistency
cd vhh-mpnn-selfconsistency

python scripts/06_render.py              # figures, PyMOL
python scripts/sc_metrics.py --verify    # recompute table 1a from structures
python scripts/humanness.py              # germline identity, IMGT, hallmark, FR4
python scripts/developability.py         # liability motifs, charge, pI
python scripts/deviation_profile.py      # regional decomposition (finding 4)
```

The last three need no GPU and no network. PyRosetta and PyMOL do not run on
native Windows — use WSL2 or Linux. See the Korean README for the full
reproduction path and the version-pinned method table.

---

## Licence notice

ProteinMPNN is used under the MIT License (Copyright (c) 2022 Justas
Dauparas). Structure 8YVJ is from the RCSB PDB.

**PyRosetta needs its own licence.** It is free for academics but you have to
obtain it yourself; mine does not transfer to readers. The results of that
stage are committed as CSVs, so the numbers can be checked without it.
