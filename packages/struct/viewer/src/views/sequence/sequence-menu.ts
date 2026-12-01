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
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { SequenceStyle, StructSequenceModel } from '@molstar/struct-plugin/default';

/** Runs a command as the person's. */
export type SequenceRun = (id: string, args?: object) => Promise<StructResult>;

export const FollowBehavior = 'sequence.behavior.follow';

/**
 * The tracks the band can show, in the composition's order (the built-ins, then the extensions': plugin › Sequence ›
 * Tracks), each with its name (viewer › Places, Sequence track).
 */
export function bandTrackList(seq: StructSequenceModel): readonly { readonly id: string; readonly label: string }[] {
  return seq.tracks;
}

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

/** A kind picked: Text keeps Compact when it is on. */
export const styleOf = (kind: StyleKind, now: SequenceStyle): SequenceStyle =>
  kind === 'text' && now === 'compact' ? 'compact' : kind;

/** The letters' color schemes offered (Seq*'s, by name; `default` the alphabet's own). */
export const LetterSchemes: readonly (readonly [string, string])[] = [
  ['default', 'Plain'],
  ['classes', 'Residue classes'],
  ['hydrophobicity', 'Hydrophobicity'],
];

/** Whether a structure has a Sequence node: the feature composed and a polymer in its facts (EC-44: none, no node). */
export function hasSequenceNode(
  plugin: StructPlugin,
  facts: { readonly entities: readonly { readonly kind: string }[] } | 'pending',
): boolean {
  const seq = (plugin.models as { readonly sequence?: StructSequenceModel }).sequence;
  return !!seq && facts !== 'pending' && facts.entities.some((e) => e.kind === 'polymer');
}

/** Whether the band shows this structure (and some style): the Sequence node's eye. */
export function bandShownFor(seq: StructSequenceModel, structure: Ref): ReadonlyState<boolean> {
  return derive([seq.structure, seq.style], (s, style) => s === structure && style !== 'none');
}

/** The eye: the band hidden (`sequence.show` none), or shown for this structure (from style `none`, tracks first). */
export function toggleBand(seq: StructSequenceModel, run: SequenceRun, structure: Ref) {
  if (bandShownFor(seq, structure).value) return void run('sequence.show', { structure: null });
  if (seq.style.value === 'none') void run('sequence.set-style', { style: 'tracks' });
  void run('sequence.show', { structure });
}

/**
 * The Sequence row's "…" (F-SEQ-3; viewer › Sequence): Add track, Style, Letter colors, Chains (with Every chain
 * apart), Follow automatically, Legend; each its command, on this structure.
 */
export function sequenceMenu(plugin: StructPlugin, run_: SequenceRun, structure: Ref): ContextMenuItem[] {
  const seq = plugin.models.sequence;
  const band = seq.band(structure);
  const run = (id: string, args: object) => () => void run_(id, args);
  const hidden = bandTrackList(seq).filter((t) => !band.tracks.includes(t.id));
  const style = seq.style.value;
  const colors = band.colors?.theme ?? 'default';
  const chains = band.chains;
  return [
    {
      id: 'add-track',
      label: 'Add track',
      icon: 'plus',
      run: () => {},
      ...(hidden.length ? {} : { disabled: 'Every track shows' }),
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
        ...StyleOptions.map(([value, label]) => ({
          id: `style:${value}`,
          label,
          checked: styleKind(style) === value,
          run: run('sequence.set-style', { style: styleOf(value, style) }),
        })),
        // Text's option, only while Text is the style
        ...(styleKind(style) === 'text'
          ? [
              {
                id: 'style:compact',
                label: 'Compact',
                checked: style === 'compact',
                run: run('sequence.set-style', { style: style === 'compact' ? 'text' : 'compact' }),
              },
            ]
          : []),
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
        checked: colors === theme,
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
          checked: chains === 'all',
          run: run('sequence.set-chains', { structure, chains: 'all' }),
        },
        {
          id: 'chains:none',
          label: 'None',
          checked: chains !== 'all' && chains.length === 0,
          run: run('sequence.set-chains', { structure, chains: [] }),
        },
        {
          id: 'chains:apart',
          label: 'Every chain apart',
          separated: true,
          run: run('sequence.set-chains', { structure, chains, apart: !band.apart }),
          ...(band.apart ? { checked: true } : {}),
        },
      ],
    },
    {
      id: 'follow',
      label: 'Follow automatically',
      icon: 'focus',
      separated: true,
      ...(followsState(plugin).value ? { checked: true } : {}),
      run: run('sequence.follow', { on: !followsState(plugin).value }),
    },
    {
      id: 'legend',
      label: 'Legend',
      icon: 'list',
      ...(seq.legend.value ? { checked: true } : {}),
      run: run('sequence.set-legend', { visible: !seq.legend.value }),
    },
  ];
}
