/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Which numbers and which chain a typed address was read in, and the text that says the other reading (plugin › Targets
// › Resolution, Numbering): said only where a chain the text names has two numbers a residue, or its letter is another
// chain's (or a chain only) in the other numbering. The sequence's ruler may show the file's numbers while a typed range reads the
// author's: the answer says which it took.

import type { Model } from '@molstar/model/model/structure/model/model';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { type AddressItem, AnyResidueName, parseAddress } from './address.js';
import type { StructTargetReader } from './reader.js';
import type { Address, TargetInput } from './types.js';
import { chainNames, inRow, type Numbering, NumberingWords } from './words.js';

/** An address as read: by which numbers, of which chains; and what the same digits (or letter) read as in the other. */
export interface NumbersRead {
  readonly read: Numbering;
  /** A chain it names has two numbers a residue: its numbers are `read`'s. */
  readonly numbers: boolean;
  /** The chains taken whose letter is another's in the other numbering, as `inRow` names them ("A [C in the file]"). */
  readonly chains: readonly string[];
  readonly other?: string;
  /** Nothing is read so, and `other` selects this ("3 atoms"): its letter is a chain in that numbering only. */
  readonly selects?: string;
}

/** A polymer chain's two ids, and whether a residue of it has two numbers. */
interface ChainIds {
  readonly auth: string;
  readonly label: string;
  readonly numbers: boolean;
}

/** By model, once: its polymer chains (a pass over their residues, to the first with two numbers). */
const Chains = new WeakMap<Model['atomicHierarchy'], readonly ChainIds[]>();

function chainsOf({ atomicHierarchy: h }: Model): readonly ChainIds[] {
  let out = Chains.get(h) as ChainIds[] | undefined;
  if (out) return out;
  Chains.set(h, (out = []));
  const { chainAtomSegments, residueAtomSegments, residues, chains } = h;
  for (let c = 0; c < chainAtomSegments.count; c++) {
    const from = residueAtomSegments.index[chainAtomSegments.offsets[c]];
    const to = residueAtomSegments.index[chainAtomSegments.offsets[c + 1] - 1];
    let polymer = false;
    let numbers = false;
    for (let r = from; r <= to && !numbers; r++) {
      const n = residues.label_seq_id.value(r);
      // no polymer's residue: no place in a sequence
      if (n === 0) continue;
      polymer = true;
      numbers = n !== residues.auth_seq_id.value(r) || !!residues.pdbx_PDB_ins_code.value(r);
    }
    if (polymer) out.push({ auth: chains.auth_asym_id.value(c), label: chains.label_asym_id.value(c), numbers });
  }
  return out;
}

const otherOf = (read: Numbering): Numbering => (read === 'auth' ? 'label' : 'auth');

/**
 * An address's item in the other numbering: the same numbers, of its own chain by its other id (`own`) or of the chain
 * its letter is there; none where the other has no such form.
 */
function otherItem(item: AddressItem, read: Numbering, chains: readonly ChainIds[], own: boolean): string | undefined {
  if ('entity' in item) return item.entity;
  if ('residueName' in item) return item.residueName;
  const { from, to, atom } = item;
  // a code is the author's, and so is a number before the first
  if (read === 'auth' && (from?.ins || to?.ins || (from && from.seq < 1))) return undefined;
  const chain = (own && chains.find((c) => c[read] === item.chain)?.[otherOf(read)]) || item.chain;
  const range = !from || !to ? '' : from.seq === to.seq ? `:${from.seq}` : `:${from.seq}-${to.seq}`;
  return `${chain}${item.copy ? ` (${item.copy})` : ''}${range}${atom ? `.${atom}` : ''}`;
}

/**
 * How an address's text was read over `structures`; undefined for one that reads the same in both numberings.
 * `numbering`: what an address with no prefix reads (`config.targets.numbering`).
 */
export function numbersRead(
  select: Address,
  numbering: Numbering,
  structures: Iterable<Structure>,
): NumbersRead | undefined {
  if (!('address' in select)) return undefined;
  const parsed = parseAddress(select.address, select.numbering ?? numbering, AnyResidueName);
  if (!parsed) return undefined;
  const read = parsed.numbering;
  const chains: ChainIds[] = [];
  for (const s of structures) for (const m of s.models) chains.push(...chainsOf(m));
  const numbers = parsed.items.some(
    (i) => 'chain' in i && !!i.from && chains.some((c) => c.numbers && c[read] === i.chain),
  );
  const taken = new Set<string>();
  for (const i of parsed.items) {
    if (!('chain' in i)) continue;
    const is = chains.filter((c) => c[read] === i.chain);
    const there = chains.filter((c) => c[otherOf(read)] === i.chain);
    // another chain's letter in the other numbering, never its own
    if (!is.length || !there.length || is.some((c) => c.auth === c.label)) continue;
    taken.add(inRow(chainNames(is[0].label, is[0].auth, read)));
  }
  if (!numbers && !taken.size) return undefined;
  const said = { read, numbers, chains: [...taken] };
  // the author's has no prefix of its own: said only where a text without one reads it
  if (read === 'label' && numbering === 'label') return said;
  const items = parsed.items.map((i) => otherItem(i, read, chains, numbers));
  if (items.includes(undefined)) return said;
  return { ...said, other: `${read === 'auth' ? 'label:' : ''}${items.join(', ')}` };
}

/** The same digits and letters read in the other numbering, whichever chains there are; undefined: it has no such form. */
export function inOther(
  select: Address,
  numbering: Numbering,
): { readonly read: Numbering; readonly other: string } | undefined {
  const parsed =
    'address' in select ? parseAddress(select.address, select.numbering ?? numbering, AnyResidueName) : undefined;
  // the author's has no prefix of its own: said only where a text without one reads it
  if (!parsed || (parsed.numbering === 'label' && numbering === 'label')) return undefined;
  const read = parsed.numbering;
  const items = parsed.items.map((i) => otherItem(i, read, [], false));
  return items.includes(undefined)
    ? undefined
    : { read, other: `${read === 'auth' ? 'label:' : ''}${items.join(', ')}` };
}

const ChainIdWords: Readonly<Record<Numbering, string>> = {
  auth: 'the author’s chain ids',
  label: 'the file’s chain ids',
};

/** What it was read as: "author numbers", "author numbers, chain A [C in the file]", "chain A [B in the file]". */
export function readAs({ read, numbers, chains, selects }: NumbersRead): string {
  if (selects) return ChainIdWords[read];
  const of = chains.length ? `${chains.length > 1 ? 'chains' : 'chain'} ${chains.join(' and ')}` : '';
  return [numbers ? `${NumberingWords[read]} numbers` : '', of].filter(Boolean).join(', ');
}

/** What its `other` form reads: "sequence numbers", or where only the letter tells them apart "the file’s chain ids". */
export function otherAs({ read, numbers }: NumbersRead): string {
  if (numbers) return `${NumberingWords[otherOf(read)]} numbers`;
  return ChainIdWords[otherOf(read)];
}

/** "author numbers (label:A:43-50 reads sequence numbers)", "chain A [B in the file] (label:A reads the file’s chain ids)". */
export function numbersWords(n: NumbersRead): string {
  if (!n.other) return readAs(n);
  return `${readAs(n)} (${n.other} ${n.selects ? `selects ${n.selects}, by` : 'reads'} ${otherAs(n)})`;
}

/** "248 selects nothing", "B:248 and B:273 select nothing": an address list's parts (`emptyParts`). */
export function nothingWords(parts: readonly string[]): string {
  if (parts.length < 2) return parts.length ? `${parts[0]} selects nothing` : '';
  return `${parts.slice(0, -1).join(', ')} and ${parts.at(-1)} select nothing`;
}

/**
 * The parts that select nothing where others do, of every target among a run's `args` (plugin › Commands › Runner, What
 * a target leaves out): an argument, at any place, that the run read as one (`read`); "": none.
 */
export function leftOut(targets: StructTargetReader, args: object, read: { has(input: unknown): boolean }): string {
  const { structure, structures = structure } = args as { structure?: unknown; structures?: unknown };
  const named = typeof structures === 'string' && structures ? [structures] : structures;
  const parts = new Set<string>();
  const walk = (v: unknown, depth: number) => {
    if (read.has(v)) {
      try {
        const target = targets.readInput(v as TargetInput);
        // the structures the command was given beside it, where it names none
        const within = Array.isArray(named) && named.length ? { structures: named as string[] } : {};
        const r = targets.resolveLoci({ ...within, ...target });
        // nothing at all: the command's own answer
        if ([...r.loci.values()].some((l) => !StructureElement.Loci.isEmpty(l)))
          for (const p of targets.emptyParts(r)) parts.add(p);
      } catch {
        // gone with what the run did
      }
    } else if (depth && Array.isArray(v)) for (const x of v) walk(x, depth - 1);
    else if (depth && v && Object.getPrototypeOf(v) === Object.prototype)
      for (const x of Object.values(v)) walk(x, depth - 1);
  };
  walk(args, 3);
  return nothingWords([...parts]);
}

/** The end of an answer's sentence: ", by author numbers (…)", ", chain A [B in the file] (…)"; nothing to tell: "". */
export const byNumbers = (n: NumbersRead | undefined): string =>
  n ? `, ${n.numbers || n.selects ? 'by ' : ''}${numbersWords(n)}` : '';
