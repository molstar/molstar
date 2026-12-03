# Bond orders: to do

What is missing, and what was considered and deferred; an entry leaves when it is done (its `_spec` section says so
then). The spec: [\_spec](_spec/README.md).

## Next

- **Benchmark: bonding by distance** (`--connectivity distance`, plan §3.3): `chem_comp_bond` removed, the bond graph
  compared with the CCD's before the orders, a `connectivity` bucket; in the viewer too (plan §7). The rest of the
  benchmark is done (`_spec §1.10`).
- **Kekulé assignment of aromatic sets inside Hückel**: the Hückel typing (which atoms take a ring double) does not
  reach step 8 of `kekule.ts`; the benchmark's baseline first, then the change. [Plan](plans/aromatic-kekulization.md).
- **Flag `OrderUnknown` in the bond-table readers** where the file gives no order: mol2 `un`, LAMMPS, topologies (PSF,
  PRMTOP, TOP), CIF core without `_geom_bond_valence` (core `formats/structure/`). Then `auto` can perceive those
  tables; the table fast path in `perceive.ts` (`_spec §1.9`) stays, for the tables none of whose bonds is
  `OrderUnknown` (checked once per model).

## Later

- **Doubles on borderline CH2 in saturated rings**: with H removed, a ring CH2 (degree 2, ~110°) stays ambiguous when
  one of its bonds passes the dihedral test (5-rings, or just under 15° in a half-chair), and the general Kekulé step
  can place a double on it (59H, 8DA, 1QB: 40 tier A and 78 tier B regressions once the stranded-atom demotion checks
  for unambiguous singles, `hybridization.ts` `markAmbiguous`). The false aromatic set they used to fall into hid it.
  Idea: count the ambiguity status in the Kekulé matching's scoring (`edgeWeight`, `kekule.ts`), so a double between
  trigonal atoms is preferred over one on an ambiguous atom.
- **Kekulé matching beyond the ring**: step 9a matches the remaining in-ring sp2 atoms over ring bonds only
  (`isBetweenRingAtoms`, `kekule.ts`), before any exocyclic double is considered (9b–9d). A ring atom whose double is
  exocyclic takes a ring bond instead, and its exocyclic partner is stranded: 42V tier A (a 5-arylidene thiohydantoin,
  C02=C04 1.358 Å planar, C02=N02 1.402 Å placed), WAZ (C12=C13 expected, C12=N11 placed). Idea: one matching over the
  in-ring and exocyclic sp2 bonds, ranked by length (`edgeWeight`). Hückel sees the same motif from its side: a ring the
  reference draws non-aromatic with an exocyclic double on a ring C (benzothiazoline and thiazoline ylidenes EAE,
  A1AEC-A1AEF; thiamine ylides THD, TDM, TDN, TD7, TOT) is made aromatic, as the C counts 1 electron before its double
  is placed. Reaching for the exocyclic bond in Hückel is not the answer (the ring would not be aromatic): a scoring
  scheme instead, penalizing a stranded C and an N⁺ (the thiazolium).
- **Linear (sp) atoms**: no step places two doubles on an sp atom (1X2, SZH, 0CN, NCS). The anti-aliasing pass even
  demotes an sp atom whose neighbours are all sp2 to sp2, and the open-valence check keeps an sp N from two doubles or a
  triple and a single (it would need a + charge). Labute (2005): once the candidate multiple bonds are placed, the sp
  atoms are inspected first: a bond compatible with a triple takes it and the other is single; otherwise both are
  doubles.
- **S=O on a four-substituent S with one terminal O** (sulfoximine `*S(=O)(=N*)*`, sulfonimidamide, sulfonate-like with
  a single terminal O): no pattern, and after the functional groups only sp2 atoms are considered for doubles, so the
  S=O is never placed (11 tier A failures in a 1,000 sample half made of failures: 6AF, BSC, LNI, ...). The
  three-substituent case is the `sulfinyl` pattern.
- **C–S single-bond threshold**: Labute's 1.75 Å (`thresholds.ts`) sits below Allen et al. (1987) Car–S 1.76 Å and only
  a few hundredths above aromatic C–S (thiophene, thiazole ~1.71–1.74 Å): a thiophene C–S over it is assigned single
  (8C3: 1.755 and 1.760 Å, ideal coordinates). Right in any Kekulé structure, and a ring S no longer leaves the aromatic
  candidates for it (`isRingLonePairDonor`, `markAmbiguous`); but the threshold separates C–S single from aromatic
  poorly. Labute (2005) is less exposed: sulfur is standardized in a post-processing step.
- **Stranded planar C next to a long C–O**: UF8 tier B, the ring C2=O1 is 1.399 Å in the model coordinates (no carbonyl
  by distance, no keto typing in Hückel), so C2 ends planar with single bonds only and its ring is not aromatic.
  4FAB_FLU (Labute 2005, fluorescein): the xanthene's C1–O1 and C6–O3 are 1.358 and 1.359 Å, so neither takes the C=O
  (either would do, the reference has C6=O3). A post-processing step could give such a stranded C its double to the
  terminal O despite the length: it fixes the stranded atom and makes the ring aromatic. Check why
  `assignStrandedToTerminal` (the last pass) does not take it.
- **Benchmark report: no highlight for Kekulé swaps**: the L0 diff highlights every bond whose order differs, the
  swapped doubles of an aromatic ring and of a carboxylate included (197 in tier C: three phenyls lit, the failure is
  the thioacid's C71-O72). Highlight only what the canonical SMILES does not absorb.
- **Perception over the whole PDB**: every entry, not one instance per component; on the benchmark's pipeline.
- **Protonation and charge** (deferred: decide on the benchmark, which shows how often they cause errors; no
  case-by-case rule before then):
  - Functional groups check one multiple bond per neighbour, not its open valence, so a stated H does not keep a
    pattern's double off its atom. Right for a protonated guanidinium or amidinium (the H make the N+). A protonated
    carboxylic acid is left to the geometry (C=O shorter than C–OH): the test with the H on the nearer O was removed, a
    geometry that does not occur.
  - The Kekulé steps and Hückel's demand use the octet valence, so an sp2 N with three σ bonds and no stated charge
    (iminium, N-alkylpyridinium as NAD's N1, imidazolium with stated H) takes no double bond. The evidence for a cation
    would be a stated charge, a pattern, or the ring's electron count.
- **Perceive bonds across residues and units** (`_spec §1.11`): today a bond leaving a residue keeps its order (counted
  in the valence, never written), so a multiple bond between residues (a Schiff base, a crosslink) is not found, and
  `forceCompute` drops a stated one between residues of a unit. Writing them needs `assignedBonds` per unit (a decision
  must survive the next residue), the links back in the pattern cache's key with those bonds in the pattern
  (`_spec §1.5`: left out while they are never written), and a check of the partner's state before a multiple bond is
  placed (a result independent of residue order).
- **Bonds between symmetry copies** (`_spec §1.3`): core-CIF files whose `geom_bond` uses `site_symmetry` codes
  (molecules on special positions, polymeric networks) bond across copies; the model structure does not have those
  bonds. Detect and warn.
