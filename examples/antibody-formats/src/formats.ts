/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

/** Where a domain is from; none: a part that only carries. */
export type Origin = 'trastuzumab' | 'pertuzumab';

export interface Domain {
  readonly kind: 'VH' | 'VL' | 'VHH' | 'CH1' | 'CL' | 'CH2' | 'CH3';
  readonly of?: Origin;
  /** Its first and last residue in the chain, counted from 1. */
  readonly from: number;
  readonly to: number;
  /** Where the drawing has it: its middle and its turn in degrees. */
  readonly at: readonly [x: number, y: number, turn: number];
}

export interface Chain {
  readonly id: string;
  readonly sequence: string;
  /** The runs of residues that the model has. */
  readonly modelled: readonly (readonly [number, number])[];
  readonly domains: readonly Domain[];
}

export interface Format {
  readonly id: string;
  readonly name: string;
  readonly entry: string;
  readonly file: string;
  readonly method: string;
  readonly what: string;
  readonly about: string;
  /** What is seen with HER2 beside it. */
  readonly target: string;
  readonly note?: string;
  readonly assembly?: string;
  /** The chain of a HER2 of its own. */
  readonly own?: string;
  readonly chains: readonly Chain[];
  /**
   * The chains of its site (where it has two, of the one laid on the reference's), and how far each residue then is from
   * its place in the reference, Å; none where the model lacks it.
   */
  readonly site: Readonly<Record<Kind, { readonly chain: string; readonly shift?: readonly (number | null)[] }>>;
}

/** The two domains of a site. */
export const Kinds = ['VH', 'VL'] as const;
export type Kind = (typeof Kinds)[number];

/** The table the whole page is made from: a format added to it is drawn, aligned and laid on the others. */
export interface Formats {
  /** The format that the others are laid on, with HER2 in it. */
  readonly reference: string;
  readonly target: { readonly name: string; readonly chain: string };
  readonly loops: Readonly<Record<Kind, Readonly<Record<string, readonly [number, number]>>>>;
  /** What the target covers of each residue of the reference, Å². */
  readonly buried: Readonly<Record<Kind, readonly number[]>>;
  /** The side they are seen from. */
  readonly view: {
    readonly position: [number, number, number];
    readonly target: [number, number, number];
    readonly up: [number, number, number];
  };
  readonly formats: readonly Format[];
}

/** A domain, with the chain it is in. */
export interface Part {
  readonly chain: Chain;
  readonly domain: Domain;
}

export const partsOf = (format: Format): Part[] =>
  format.chains.flatMap((chain) => chain.domains.map((domain) => ({ chain, domain })));

/** The first domain of a kind and an origin: the site's, where a format has it twice. */
export const partOf = (format: Format, kind: Domain['kind'], of: Origin) =>
  partsOf(format).find(({ domain }) => domain.kind === kind && domain.of === of);

/** A domain of the site that is laid on the reference's. */
export const siteOf = (format: Format, kind: Kind) =>
  partsOf(format).find(
    ({ chain, domain }) => domain.kind === kind && domain.of === 'trastuzumab' && chain.id === format.site[kind].chain,
  )!;

export const isModelled = ({ chain, domain }: Part) =>
  chain.modelled.some(([from, to]) => from <= domain.to && to >= domain.from);

/** Heavy and light of each origin; everything that only carries is gray. */
export const Colors = {
  trastuzumab: { heavy: '#2563c9', light: '#7fb0f0' },
  pertuzumab: { heavy: '#0b8a72', light: '#74cdb9' },
  other: '#c3cad7',
  mask: '#ec8a2f',
  loops: '#d6286e',
  differs: '#ffbf5e',
  target: '#e8d6b4',
  covered: '#b98f45',
  shift: '#8492ab',
};

export function colorOf({ kind, of }: Domain): string {
  if (kind === 'VHH') return Colors.mask;
  return of ? Colors[of][kind === 'VH' ? 'heavy' : 'light'] : Colors.other;
}
