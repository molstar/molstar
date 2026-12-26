/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Sequence node's words and actions (viewer › Sequence), shared by its Scene row and its inspector: its facts
// ("3 tracks · auto", "whole chains" past the size gate), the band shown for it and its eye, the styles and letter
// schemes offered, the tracks in the composition's order, and its row's "…" (F-SEQ-3). Eager and small: Scene draws
// the row before the inspector's chunk loads.

import { derive, type ReadonlyState } from '@molstar/core/reactive';
import type { MenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import {
  type BandKind,
  BandKindLabels,
  BandKindList,
  bandKinds,
  type Numbering,
  type SequenceBand,
  type SequenceLens,
  type SequenceStyle,
  type StructSequenceModel,
} from '@molstar/struct-plugin/features/sequence';

/** Runs a command as the person's. */
export type SequenceRun = (id: string, args?: object) => Promise<StructResult>;

export const FollowBehavior = 'sequence.behavior.follow';

const plural = (n: number, word: string) => `${n} ${word}${n === 1 ? '' : 's'}`;

/** Whether the band follows the focus and a load (`sequence.behavior.follow` on): "auto" on the row. */
export function followsState(plugin: StructPlugin): ReadonlyState<boolean> {
  return derive(plugin.models.behaviors, (list) => list.find((b) => b.id === FollowBehavior)?.enabled === true);
}

/**
 * The Sequence node's facts (EC-125): its tracks shown, "auto" while it follows, "whole chains" while the band shows
 * this structure past the size gate.
 */
export function sequenceFacts(plugin: StructPlugin, seq: StructSequenceModel, structure: Ref): ReadonlyState<string> {
  return derive([seq.bands, followsState(plugin), seq.wholeChains, seq.structure], (_bands, auto, whole, shown) =>
    [
      plural(seq.band(structure).tracks.length, 'track'),
      ...(auto ? ['auto'] : []),
      ...(whole && shown === structure ? ['whole chains'] : []),
    ].join(' · '),
  );
}

/**
 * The styles offered, in order (`none`: the band hidden): two kinds, Tracks and Text; Compact is Text's option (its
 * shorter lines, `compact`), never a style beside it (the author, 2026-12-01).
 */
export const StyleOptions: readonly (readonly [StyleKind, string])[] = [
  ['tracks', 'Tracks'],
  ['text', 'Text'],
  ['none', 'None'],
];

/** A style's kind: `compact` is Text's. */
export type StyleKind = Exclude<SequenceStyle, 'compact'>;
export const styleKind = (s: SequenceStyle): StyleKind => (s === 'compact' ? 'text' : s);

/** Whether Text was last compact, per sequence model: kept across another style (Tracks, None), never saved. */
const LastCompact = new WeakMap<StructSequenceModel, { compact: boolean }>();
function lastCompact(seq: StructSequenceModel): { compact: boolean } {
  let m = LastCompact.get(seq);
  if (!m) {
    const kept = { compact: seq.style.value === 'compact' };
    m = kept;
    LastCompact.set(seq, kept);
    seq.style.listen((s) => {
      if (s === 'text' || s === 'compact') kept.compact = s === 'compact';
    });
  }
  return m;
}

/** A kind picked: Text as it was last (Compact kept across Tracks and back). */
export function styleOf(kind: StyleKind, seq: StructSequenceModel): SequenceStyle {
  return kind === 'text' && lastCompact(seq).compact ? 'compact' : kind;
}

/** The letters' color schemes offered (Seq*'s, by name; `default` the alphabet's own). */
export const LetterSchemes: readonly (readonly [string, string])[] = [
  ['default', 'Plain'],
  ['classes', 'Residue classes'],
  ['hydrophobicity', 'Hydrophobicity'],
];

/** The kinds offered, in order (`BandKinds`'): the band's non-polymers, each on or off. */
export const KindOptions: readonly (readonly [BandKind, string])[] = BandKindList.map((k) => [k, BandKindLabels[k]]);

/** A band's kinds with `kind` turned on or off (`sequence.set-kinds`' list). */
export function toggledKinds(band: SequenceBand, kind: BandKind): readonly BandKind[] {
  const kinds = bandKinds(band);
  return kinds.includes(kind) ? kinds.filter((k) => k !== kind) : [...kinds, kind];
}

/** v5's Everything: every kind shown. */
export const showsEverything = (band: SequenceBand) => bandKinds(band).length === BandKindList.length;

/** Whether a structure has a Sequence node: the feature composed and a polymer in its facts (EC-44: none, no node). */
export function hasSequenceNode(
  plugin: StructPlugin,
  facts: { readonly entities: readonly { readonly kind: string }[] } | 'pending',
): boolean {
  const seq = (plugin.models as { readonly sequence?: StructSequenceModel }).sequence;
  return !!seq && facts !== 'pending' && facts.entities.some((e) => e.kind === 'polymer');
}

/** Whether the band shows this structure, or is about to (and some style): the Sequence node's eye. */
export function bandShownFor(seq: StructSequenceModel, structure: Ref): ReadonlyState<boolean> {
  return derive([seq.asked, seq.style], (s, style) => s === structure && style !== 'none');
}

/** The eye: the band hidden (`sequence.show` none), or shown for this structure (from style `none`, tracks first). */
export function toggleBand(seq: StructSequenceModel, run: SequenceRun, structure: Ref): Promise<unknown> {
  if (bandShownFor(seq, structure).value) return run('sequence.show', { structure: null });
  if (seq.style.value === 'none') void run('sequence.set-style', { style: 'tracks' });
  return run('sequence.show', { structure });
}

/** The lens's places and its sizes in residues, as offered. */
export const LensPlaces: readonly (readonly [SequenceLens['place'], string])[] = [
  ['pointer', 'At the pointer'],
  ['under', 'Under the tracks'],
];
export const LensSizes: readonly (readonly [SequenceLens['positions'], string])[] = [
  ['auto', 'Automatic'],
  [15, '15 residues'],
  [31, '31 residues'],
  [61, '61 residues'],
];

/** The numbers the band's ruler counts by, as offered: the words a residue's two numbers are told apart by. */
export const NumberOptions: readonly (readonly [Numbering, string])[] = [
  ['label', 'Sequence'],
  ['auth', 'Author'],
];

/**
 * The Sequence row's "…" (F-SEQ-3; viewer › Sequence): Add track, Style, Letter colors, Chains (with Every chain
 * apart), Ligands and water (the kinds, then Everything), Follow automatically, Legend, Numbers, Lens; each its command, on this
 * structure.
 */
export function sequenceMenu(plugin: StructPlugin, run_: SequenceRun, structure: Ref): MenuItem[] {
  const seq = plugin.models.sequence;
  const band = seq.band(structure);
  const run = (id: string, args: object) => () => void run_(id, args);
  const hidden = seq.tracksOf(structure).value.filter((t) => !band.tracks.includes(t.id));
  const style = seq.style.value;
  const colors = band.colors?.theme ?? 'default';
  const chains = band.chains;
  const kinds = bandKinds(band);
  const lens = seq.lens.value;
  return [
    {
      id: 'add-track',
      label: 'Add track',
      icon: 'plus',
      run: () => {},
      ...(hidden.length ? {} : { reason: 'Every track shows' }),
      items: hidden.map((t) => ({
        id: `track:${t.id}`,
        label: t.label,
        run: run('sequence.add-track', { structure, track: t.id }),
      })),
    },
    {
      id: 'style',
      label: 'Style',
      icon: 'chart-gantt',
      run: () => {},
      items: [
        ...StyleOptions.flatMap(([value, label]) => [
          {
            id: `style:${value}`,
            label,
            choice: true,
            on: styleKind(style) === value,
            run: run('sequence.set-style', { style: styleOf(value, seq) }),
          },
          // Text's option, right under it, only while Text is the style
          ...(value === 'text' && styleKind(style) === 'text'
            ? [
                {
                  id: 'style:compact',
                  label: 'Compact',
                  on: style === 'compact',
                  run: run('sequence.set-style', { style: style === 'compact' ? 'text' : 'compact' }),
                },
              ]
            : []),
        ]),
      ],
    },
    {
      id: 'colors',
      label: 'Letter colors',
      icon: 'palette',
      run: () => {},
      items: LetterSchemes.map(([theme, label]) => ({
        id: `colors:${theme}`,
        label,
        choice: true,
        on: colors === theme,
        run: run('sequence.set-colors', { structure, theme }),
      })),
    },
    {
      id: 'chains',
      label: 'Chains',
      icon: 'link',
      run: () => {},
      items: [
        {
          id: 'chains:all',
          label: 'All',
          choice: true,
          on: chains === 'all',
          run: run('sequence.set-chains', { structure, chains: 'all' }),
        },
        {
          id: 'chains:none',
          label: 'None',
          choice: true,
          on: chains !== 'all' && chains.length === 0,
          run: run('sequence.set-chains', { structure, chains: [] }),
        },
        {
          id: 'chains:apart',
          label: 'Every chain apart',
          separated: true,
          run: run('sequence.set-chains', { structure, chains, apart: !band.apart }),
          on: band.apart,
        },
      ],
    },
    {
      // the band's kinds (viewer › Sequence): a toggle each, then v5's Everything (every kind on, or none)
      id: 'kinds',
      label: 'Ligands and water',
      icon: 'ligand',
      run: () => {},
      items: [
        ...KindOptions.map(([kind, label]) => ({
          id: `kinds:${kind}`,
          label,
          on: kinds.includes(kind),
          run: run('sequence.set-kinds', { structure, kinds: toggledKinds(band, kind) }),
        })),
        {
          id: 'kinds:everything',
          label: 'Everything',
          separated: true,
          on: showsEverything(band),
          run: run('sequence.set-everything', { structure, on: !showsEverything(band) }),
        },
      ],
    },
    {
      id: 'follow',
      label: 'Follow automatically',
      icon: 'focus',
      separated: true,
      on: followsState(plugin).value,
      run: run('sequence.follow', { on: !followsState(plugin).value }),
    },
    {
      id: 'legend',
      label: 'Legend',
      icon: 'list',
      on: seq.legend.value,
      run: run('sequence.set-legend', { visible: !seq.legend.value }),
    },
    {
      id: 'numbers',
      label: 'Numbers',
      icon: 'ruler',
      run: () => {},
      items: NumberOptions.map(([numbering, label]) => ({
        id: `numbers:${numbering}`,
        label,
        choice: true,
        on: seq.numbering.value === numbering,
        run: run('sequence.set-numbering', { numbering }),
      })),
    },
    {
      id: 'lens',
      label: 'Lens',
      icon: 'zoom-in',
      run: () => {},
      items: [
        { id: 'lens:on', label: 'Show', on: lens.on, run: run('sequence.set-lens', { on: !lens.on }) },
        {
          id: 'lens:values',
          label: 'Values',
          on: lens.values,
          run: run('sequence.set-lens', { values: !lens.values }),
        },
        ...LensSizes.map(([positions, label], i) => ({
          id: `lens:${positions}`,
          label,
          choice: true,
          separated: i === 0,
          on: lens.positions === positions,
          run: run('sequence.set-lens', { positions }),
        })),
        ...LensPlaces.map(([place, label], i) => ({
          id: `lens:${place}`,
          label,
          choice: true,
          separated: i === 0,
          on: lens.place === place,
          run: run('sequence.set-lens', { place }),
        })),
      ],
    },
  ];
}
