/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Paul Pillot <paul.pillot@tandemai.com>
 *
 * Aromaticity perception based on Huckel theory, following the algorithm from Sayle (2001).
 * A ring of sp2 or sp3-ambiguous atoms is candidate for aromaticity perception, alone or fused with others.
 * The algorithm tries to find whether a combination of atomic π-electron contributions
 * can satisfy the 4n+2 rule, and if so:
 * - assigns the bonds as aromatic.
 * - assigns the atoms as sp2 (trigonal).
 * - kekulizes the ring system by taking into account the degree of freedom of certain configurations:
 *   e.g. the contribution of a nitrogen can be 1 or 2 electrons, and only one may be compatible with
 *   the 4n+2 rule.
 */

import { Elements } from '@molstar/model/model/structure/model/properties/atomic/types';
import { BondType, type ElementSymbol } from '@molstar/model/model/structure/model/types';
import { isDebugMode } from '@molstar/core/util/debug';
import { AtomGeometry } from '@molstar/model/props/computed/chemistry/geometry';
import { atomId } from '@molstar/model/props/computed/chemistry/util';
import {
  Ambiguity,
  type State,
  computeOpenValence,
  distSq,
  getOrder,
  groupRingsBySharedAtoms,
  hasMultipleBond,
  isAssignedBond,
  setBond,
} from './common.js';
import { exceedsMaxDoubleLength, getUnambiguousSingleBondThreshold, hasPlanarDihedral } from './thresholds.js';
import { getElementIdx } from '@molstar/model/model/structure/structure/unit/bonds/common';

type RingAtomType = { electrons: number; ambiguous: 'N' | null };

type ExoSpec =
  | { order: 0 } // no exocyclic heavy bond (implicit H / 2-connected)
  | { order: 1 | 2; el: 'O' | 'S' | 'N' | '*' }; // exocyclic single/double; partner a terminal O, S or N, or any heavy

interface AromaticAtomConfig {
  name: string;
  el: Elements; // C | N | O | S | SE
  charge?: 1; // the two N+ motifs
  ringDoubles: 0 | 1; // # in-ring double bonds (each ring atom has exactly 2 ring bonds)
  exo: ExoSpec;
  electrons: number | [number, number]; // π contribution; [lo,hi] = ambiguous
}

// Order matters: most restrictive motifs come before equivalent wildcards
const AromaticAtomConfigs: AromaticAtomConfig[] = [
  // carbon, ringDoubles 0
  { name: '*C*', el: Elements.C, ringDoubles: 0, exo: { order: 0 }, electrons: 1 },
  { name: '*C(*)*', el: Elements.C, ringDoubles: 0, exo: { order: 1, el: '*' }, electrons: 1 },
  { name: '*C(=O)*', el: Elements.C, ringDoubles: 0, exo: { order: 2, el: 'O' }, electrons: 0 },
  // a thione, as a ketone: the exocyclic π bond leaves the ring carbon no electron (the thio patterns place its C=S)
  { name: '*C(=S)*', el: Elements.C, ringDoubles: 0, exo: { order: 2, el: 'S' }, electrons: 0 },
  // an imine, as a ketone (RDKit: an exocyclic double to a more electronegative atom leaves the carbon vacant); a
  // terminal N, as the O and S: a ring N's double belongs to a fused ring (RDKit counts only acyclic doubles)
  { name: '*C(=N)*', el: Elements.C, ringDoubles: 0, exo: { order: 2, el: 'N' }, electrons: 0 },
  { name: '*C(=*)*', el: Elements.C, ringDoubles: 0, exo: { order: 2, el: '*' }, electrons: 1 },
  // carbon, ringDoubles 1
  { name: '*C=*', el: Elements.C, ringDoubles: 1, exo: { order: 0 }, electrons: 1 },
  { name: '*C(O)=*', el: Elements.C, ringDoubles: 1, exo: { order: 1, el: 'O' }, electrons: 1 },
  { name: '*C(*)=*', el: Elements.C, ringDoubles: 1, exo: { order: 1, el: '*' }, electrons: 1 },
  // nitrogen, ringDoubles 0  (neutral *N(*)* before charged *[N+](*)*)
  { name: '*N*', el: Elements.N, ringDoubles: 0, exo: { order: 0 }, electrons: [1, 2] },
  { name: '*N(=O)*', el: Elements.N, ringDoubles: 0, exo: { order: 2, el: 'O' }, electrons: 1 }, // To be clarified: there are consequences on the N charge
  { name: '*N(*)*', el: Elements.N, ringDoubles: 0, exo: { order: 1, el: '*' }, electrons: 2 },
  // The following seems like a standardization issue, i.e. this config should be post-processed to '*[N+](*)=*' (with a ring double)
  // { name: '*[N+](*)*', el: Elements.N, ringDoubles: 0, exo: { order: 1, el: '*' }, charge: 1, electrons: 1 },
  // nitrogen, ringDoubles 1
  { name: '*N=*', el: Elements.N, ringDoubles: 1, exo: { order: 0 }, electrons: 1 },
  // The following is mentionned in Sayle (2001), but it probably refers to a standardization issue
  // and cannot happen in this code path.
  // See: https://doi.org/10.1186/s13321-018-0293-8
  // { name: '*N(=*)=*', el: Elements.N, ringDoubles: 1, exo: { order: 2, el: '*' }, electrons: 1 },
  { name: '*[N+](*)=*', el: Elements.N, ringDoubles: 1, exo: { order: 1, el: '*' }, charge: 1, electrons: 1 },
  // chalcogens
  { name: '*O*', el: Elements.O, ringDoubles: 0, exo: { order: 0 }, electrons: 2 },
  { name: '*S*', el: Elements.S, ringDoubles: 0, exo: { order: 0 }, electrons: 2 },
  { name: '*[Se]*', el: Elements.SE, ringDoubles: 0, exo: { order: 0 }, electrons: 2 },
];

/**
 * Type a ring atom against `AromaticAtomConfigs` and return its π-electron contribution (Sayle 2001, step 8).
 * One ambiguous case: N with no exo-cyclic heavy atom. With no H, it contributes 2 (lone pair), with H it contributes 1 (pyrrole-like).
 * Returns null when no configuration matches.
 */
function typeRingAtom(state: State, ringSet: Set<number>, i: number): RingAtomType | null {
  const el = state.el[i];

  // honor an explicit formal charge: a pyridinium N⁺ donates 1 electron (one ring double)
  if (el === Elements.N && state.charge[i] === 1) return { electrons: 1, ambiguous: null };

  // in-ring double bonds already on this atom (e.g. placed by a step-7 functional group)
  let ringDoubles = 0;
  // exocyclic bond (at most one for an sp2 ring atom); prefer a double if present
  let exoOrder = 0;
  let exoPartner: ElementSymbol | undefined;
  let exoTerminal = false;
  const u = state.unitIndices[i];

  for (const j of state.allNeighbours[i]) {
    const v = state.unitIndices[j];
    const bo = getOrder(state.bonds, u, v);
    if (ringSet.has(j)) {
      if (bo > 1) ringDoubles++;
      continue;
    }
    // exo-cyclic bond
    exoOrder = bo;
    exoPartner = state.el[j];
    exoTerminal = state.degree[j] - state.hCount[j] === 1;
  }
  // or an exo-cyclic bond leaving the residue: its order is fixed (_spec §1.11); a ring atom has at most one
  // exo-cyclic bond, so more than one bond leaving the residue matches no configuration
  const local = state.neighbourLocal[i];
  let outside = -1;
  for (let k = 0; k < local.length; k++) {
    if (local[k] !== -1) continue;
    if (outside !== -1) return null;
    outside = k;
  }
  if (outside !== -1) {
    exoOrder = state.outsideValence[i];
    exoPartner = state.neighbourEl[i][outside];
    // a partner outside the residue has another heavy neighbour there
    exoTerminal = false;
  }
  // the O-, S- and N-specific configurations (ketone, thione, imine) need a terminal partner
  const terminalPartner = exoTerminal ? exoPartner : undefined;

  for (const cfg of AromaticAtomConfigs) {
    if (cfg.el !== el || cfg.ringDoubles !== ringDoubles || cfg.exo.order !== exoOrder) continue;
    if (cfg.exo.order !== 0 && cfg.exo.el !== '*' && terminalPartner !== cfg.exo.el) continue;
    const { electrons } = cfg;
    if (Array.isArray(electrons)) return { electrons: 1, ambiguous: 'N' };
    return { electrons, ambiguous: null };
  }
  return null;
}

/**
 * Filter out rings (or fused rings) that cannot be aromatic candidates:
 *  - every atom of the set is sp2 (planar) or geometrically ambiguous (a ring S or Se is, `markAmbiguous`).
 *  - every ring bond is not an unambiguous single bond.
 */
export function isAromaticCandidate(state: State, atoms: number[]): boolean {
  const { geometry, unitIndices, ambiguous, bonds } = state;
  const ringSet = new Set(atoms);
  for (const i of atoms) {
    const u = unitIndices[i];
    if (geometry[i] !== AtomGeometry.Trigonal && ambiguous[i] === Ambiguity.None) return false;

    for (const j of state.heavyNeighbours[i]) {
      if (!ringSet.has(j) || j <= i) continue; // each ring bond once
      const v = unitIndices[j];
      // Note: this is more lenient than the hybridization code: both exclusion criteria must be satisfied
      if (
        isAssignedBond(state, u, v) &&
        getOrder(bonds, u, v) === 1 &&
        exceedsMaxDoubleLength(state, u, v) &&
        !hasPlanarDihedral(state, u, v)
      ) {
        return false;
      }
    }
  }
  return true;
}

/**
 * Original Sayle (2001) algorithm considers only single aromatic rings (vs aromatic systems), and resolves the ambiguous
 * atoms greedily (steps 8b and 8c: the first ambiguous N, the first ambiguous C, the latter not typed here). In a ring system the choice matters:
 * the 4n+2 count does not tell which N is pyrrole-like, the Kekulé structure does. So the ambiguous atoms are resolved
 * together: the assignments are tried by the number of atoms taking their alternative (fewest first, Sayle's single
 * flip included). Of those with the fewest that reach 4n+2 and have a Kekulé structure, the one with the most rings
 * 4n+2 on their own is kept (`ownAromaticRings`: 1LZ's NH in the 5-ring, 6 + 6, not in the 6-ring, 5 + 7), then the one
 * whose doubles are the shortest (`shortness`: the tautomer the bond lengths show, WBE's triazole), with its matching.
 */
function resolveAromaticDOF(
  state: State,
  atoms: number[],
  ringSet: Set<number>,
  ringAtomTypes: RingAtomType[],
): { typed: RingAtomType[]; doubles: [number, number][] } | null {
  const ambIdx: number[] = [];
  let sumFixed = 0;
  for (let i = 0; i < atoms.length; i++) {
    if (ringAtomTypes[i].ambiguous) ambIdx.push(i);
    else sumFixed += ringAtomTypes[i].electrons;
  }
  const k = ambIdx.length;
  const electrons = atoms.map((_, i) => ringAtomTypes[i].electrons);
  for (const i of ambIdx) electrons[i] = 1;
  // the set's 5- and 6-rings, as indices into `atoms`
  const idxOf = new Map(atoms.map((a, idx) => [a, idx]));
  const rings = state.localRings5or6
    .filter((r) => r.every((a) => ringSet.has(a)))
    .map((r) => r.map((a) => idxOf.get(a)!));

  // the subsets of `flips` ambiguous atoms taking their alternative, from `from` on; at most 2^16 tries in all
  let budget = 1 << 16;
  type Best = { electrons: number[]; doubles: [number, number][]; own: number; score: number };
  let best: Best | null = null;
  const tryFlips = (flips: number, from: number, total: number) => {
    if (flips === 0) {
      if (total % 4 !== 2 || budget-- <= 0) return best;
      const doubles = feasibleRingKekule(state, atoms, ringSet, electrons);
      if (!doubles) return best;
      const own = ownAromaticRings(rings, electrons);
      if (best && own < best.own) return best;
      const score = shortness(state, doubles);
      if (!best || own > best.own || score > best.score) best = { electrons: electrons.slice(), doubles, own, score };
      return best;
    }
    for (let j = from; j <= k - flips; j++) {
      const i = ambIdx[j];
      electrons[i] = 2; // an ambiguous N: 1 electron (pyridine-like) or 2 (pyrrole-like)
      tryFlips(flips - 1, j + 1, total + 1);
      electrons[i] = 1;
    }
    return best;
  };
  for (let flips = 0; flips <= k && budget > 0; flips++) {
    best = tryFlips(flips, 0, sumFixed + k);
    if (!best) continue;
    const { electrons, doubles } = best;
    return { typed: electrons.map((electrons) => ({ electrons, ambiguous: null })), doubles };
  }
  return null;
}

/** The rings whose own π count, the electrons of their atoms as typed, is 4n+2: aromatic alone, not only fused. */
function ownAromaticRings(rings: number[][], electrons: number[]) {
  let count = 0;
  for (const ring of rings) {
    let e = 0;
    for (const k of ring) e += electrons[k];
    if (e % 4 === 2) count++;
  }
  return count;
}

/**
 * How short the doubles are: the sum of their lengths below the unambiguous single bond threshold (Labute 2005)
 */
function shortness(state: State, doubles: [number, number][]) {
  let score = 0;
  for (const [i, j] of doubles) {
    const t = getUnambiguousSingleBondThreshold(getElementIdx(state.el[i]), getElementIdx(state.el[j]));
    if (t >= 0) score += t * t - distSq(state, i, j);
  }
  return score;
}

/**
 * Each atom that contributes 1 electron to the ring and has no multiple bond yet must be perfectly matched with another
 * such atom over the ring bonds not assigned: the matching (pairs of atoms, the ring's doubles) or null. A 1e atom with
 * no valence left has no Kekulé structure. Above 60 such atoms, no search: an empty matching, step 8 of `kekule.ts`
 * places the doubles.
 */
function feasibleRingKekule(
  state: State,
  atoms: number[],
  ringSet: Set<number>,
  electrons: number[],
): [number, number][] | null {
  const idxOf = new Map<number, number>();
  atoms.forEach((a, idx) => idxOf.set(a, idx));
  const demand: number[] = [];
  for (let k = 0; k < atoms.length; k++) {
    if (electrons[k] !== 1 || hasMultipleBond(state, atoms[k])) continue;
    if (state.open[atoms[k]] === 0) return null;
    demand.push(k);
  }
  if (demand.length % 2 !== 0) return null;
  if (demand.length > 60) return []; // safety valve: the matcher of kekule.ts decides
  const inDemand = new Set(demand);

  const adj = new Map<number, number[]>(); // acceptors for each demand atom
  for (const i of demand) {
    const nbrs: number[] = [];
    const u = state.unitIndices[atoms[i]];
    for (const v of state.heavyNeighbours[atoms[i]]) {
      if (!ringSet.has(v)) continue;
      const j = idxOf.get(v);
      if (j === undefined || !inDemand.has(j) || isAssignedBond(state, u, state.unitIndices[v])) continue;
      nbrs.push(j);
    }
    if (nbrs.length === 0) return null; // stranded demand atom
    adj.set(i, nbrs);
  }

  const mate = new Map<number, number>();
  const rec = (): boolean => {
    let pick = -1,
      pickDeg = Infinity;
    for (const i of demand) {
      if (mate.has(i)) continue;
      let d = 0;
      for (const j of adj.get(i)!) if (!mate.has(j)) d++;
      if (d < pickDeg) {
        pickDeg = d;
        pick = i;
      }
    }
    if (pick === -1) return true; // all matched
    if (pickDeg === 0) return false; // stranded demand atom
    for (const j of adj.get(pick)!) {
      if (mate.has(j)) continue;
      mate.set(pick, j);
      mate.set(j, pick);
      if (rec()) return true;
      mate.delete(pick);
      mate.delete(j);
    }
    return false;
  };
  if (!rec()) return null;
  const doubles: [number, number][] = [];
  for (const [i, j] of mate) if (i < j) doubles.push([atoms[i], atoms[j]]);
  return doubles;
}

function perceiveAromaticSet(state: State, atoms: number[]): boolean {
  const { open, unitIndices } = state;
  const ringSet = new Set(atoms);
  // ring neighbours of each atom = its heavy neighbours that are also in the set
  const ringNeighbours = (i: number) => state.heavyNeighbours[i].filter((j) => ringSet.has(j));

  const typed: RingAtomType[] = [];
  for (const i of atoms) {
    const t = typeRingAtom(state, ringSet, i);
    if (t === null) return false;
    typed.push(t);
  }

  // A ring atom that cannot accept a double bond with the current source atom
  const cannotAcceptDoubleBond = (acceptor: number, src: number) =>
    open[acceptor] === 0 ||
    hasMultipleBond(state, acceptor) ||
    isAssignedBond(state, unitIndices[acceptor], unitIndices[src]);

  // Sayle (2001) step 8a: an ambiguous N whose ring neighbours cannot accept a double bond resolves to the pyrrole
  // form N-H. Sayle's ambiguous C-O (keto or enol) is not typed: a ring C=O is placed before Hückel (the functional
  // groups, `assignCarbonylsByDistance`), so a C-O left single is an enol by its geometry
  for (let k = 0; k < atoms.length; k++) {
    const t = typed[k];
    if (!t.ambiguous) continue;
    const i = atoms[k];
    const nbs = ringNeighbours(i);
    if (nbs.every((j) => cannotAcceptDoubleBond(j, i))) {
      t.electrons = 2;
      t.ambiguous = null;
    }
  }
  let sum = typed.reduce((s, t) => s + t.electrons, 0);

  // Sayle (2001) step 8d: count ≡ 3 (mod 4) and the ring holds an uncharged pyrrole-like N → charge it to a
  // pyridinium (2→1 electron). Undone if the set is not aromatic after all.
  let charged = -1;
  if (sum % 4 === 3) {
    const k = typed.findIndex(
      (t, k) =>
        t.ambiguous === null && t.electrons === 2 && state.el[atoms[k]] === Elements.N && state.charge[atoms[k]] === 0,
    );
    if (k > -1) {
      typed[k].electrons = 1;
      charged = atoms[k];
      state.charge[charged] = 1;
      computeOpenValence(state);
      sum--;
    }
  }

  // Sayle (2001) steps 8b and 8c, for a ring system: the ambiguous atoms resolved together, checked by a Kekulé structure
  const resolved = resolveAromaticDOF(state, atoms, ringSet, typed);
  if (!resolved) {
    if (charged >= 0) {
      state.charge[charged] = 0;
      computeOpenValence(state);
    }
    return false; // no assignment reaches 4n+2 with a valid Kekulé → not aromatic
  }
  sum = 0;
  for (let i = 0; i < atoms.length; i++) {
    typed[i] = resolved.typed[i];
    sum += typed[i].electrons;
  }

  // Sayle (2001) step 8e: Hückel 4n+2 → flag every intra-set ring bond as perceived-aromatic, its order kept (a double
  // placed by a functional group, e.g. guanidine's in-ring C=N, or an authoritative order). Exocyclic doubles (e.g.
  // carbonyls) are never touched - this loop only visits ring bonds.
  isDebugMode &&
    console.log('Aromatic set ', atoms.map((a) => atomId(state.unit, state.unitIndices[a])).join('-'), ' π=', sum);
  for (const i of atoms) {
    const u = state.unitIndices[i];
    for (const j of state.heavyNeighbours[i]) {
      if (!ringSet.has(j) || j < i) continue;
      const v = state.unitIndices[j];
      const keptOrder = getOrder(state.bonds, u, v);
      setBond(state.bonds, u, v, keptOrder, BondType.Flag.Aromatic);
    }
  }

  // Enforce the typing. Each atom contributes 0, 1 or 2 π-electrons to the ring system.
  // The cases of 0 (Carbonyl) or 2 (lone-pair donor: pyrrole N / furan O / thiophene S) constrain the ring bonds to be
  // single. The 1e atoms take the doubles of the Kekulé structure found with the typing.
  for (let k = 0; k < atoms.length; k++) {
    const t = typed[k];
    if (t.electrons === 1) continue; // its double is in the Kekulé structure
    const i = atoms[k];
    const u = state.unitIndices[i];
    for (const j of ringNeighbours(i)) {
      setBond(state.bonds, u, state.unitIndices[j], 1, BondType.Flag.Aromatic, state.assignedBonds);
    }
    if (t.electrons === 2) {
      // pyrrole-like N: enforce implicit H
      if (state.el[i] === Elements.N && state.heavyNeighbours[i].length === 2) state.hCount[i] = 1;
    } else if (!hasMultipleBond(state, i)) {
      // carbonyl (electrons 0): enforce C=O double
      const o = state.heavyNeighbours[i].find((j) => !ringSet.has(j) && state.el[j] === Elements.O);
      if (o !== undefined) setBond(state.bonds, u, state.unitIndices[o], 2, 0, state.assignedBonds);
    }
  }
  // the Kekulé structure found for the typing: the ring's doubles
  for (const [i, j] of resolved.doubles) {
    setBond(state.bonds, state.unitIndices[i], state.unitIndices[j], 2, BondType.Flag.Aromatic, state.assignedBonds);
  }
  computeOpenValence(state);
  return true;
}

/**
 * Aromatic perception on the candidate rings of each ring system (`isAromaticCandidate`): those fused together
 * (sharing atoms) are tried as one set, never split into smaller sets; a set that is not aromatic falls back to its
 * rings of 5 atoms or more, each alone (a 3- or 4-ring is never aromatic alone: the benzene of a benzocyclobutene is).
 * A ring that is not a candidate (a saturated one) leaves the set: what is fused through it is tried apart.
 */
export function perceiveAromaticRings(state: State) {
  computeOpenValence(state);
  for (const system of state.localRingSystems) {
    const candidates = system.rings.filter((ring) => isAromaticCandidate(state, ring));
    for (const fused of groupRingsBySharedAtoms(candidates, state.n)) {
      if (fused.rings.length > 1 && perceiveAromaticSet(state, fused.atoms)) continue;
      for (const ring of fused.rings) {
        if (ring.length >= 5) perceiveAromaticSet(state, ring);
      }
    }
  }
}
