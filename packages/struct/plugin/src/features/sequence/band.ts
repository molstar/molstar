/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The band's settings (plugin › Sequence, Band): per structure the chains shown, apart or together, the tracks and the
// letters' colors (the document's: the `sequence-bands` checkpoint level, so undone; a change re-describes the
// structure the band shows), and the view's style and legend (never saved). Eager and small: Seq* loads only when the
// band shows something.

import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { ReadonlyState, State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { StructCommand } from '../../commands/types.js';
import { optional, sameValue, Unchanged } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codedError } from '../../reporting/errors.js';
import type { SequenceTrackProvider, StructFeatureContext } from '../../spec.js';
/** The command menu's group of the band's commands. */
export const SequenceGroup = { id: 'sequence', title: 'Sequence', icon: 'sequence' } as const;

/**
 * The band's built-in tracks (F-SEQ-4) and the layer each draws: the ruler (residue numbers, its rail the band's range
 * brush), the residues (a box a residue, its letter where it fits) and the secondary structure (helices, strands, turns).
 */
export const BandTracks = { ruler: 'ruler', letters: 'letters', secondary: 'secondary' } as const;
export type BandTrack = keyof typeof BandTracks;

/** How the band shows one structure: a document setting (the `sequence-bands` checkpoint level). */
export interface SequenceBand {
  /** The polymer chains shown (`label_asym_id`), or all. */
  readonly chains: 'all' | readonly string[];
  /** Each chain a section of its own. */
  readonly apart: boolean;
  /** The tracks, in order. */
  readonly tracks: readonly string[];
  /**
   * The non-polymer kinds shown, a chip a unit, in `BandKinds`' order. A new structure's band has `DefaultKinds` (the
   * ligands); a band without it (an older session's or step's) shows none, as it did; one saying `everything` every
   * kind (`bandKinds`).
   */
  readonly kinds?: readonly BandKind[];
  /** v5's Everything, as an older session saved it: every kind shown. Never written: `kinds` says it. */
  readonly everything?: boolean;
  /** The letters' color scheme (Seq*'s, by name) and its params; none: the alphabet's default. */
  readonly colors?: { readonly theme: string; readonly params?: object };
}

/**
 * The non-polymer kinds the band can show (plugin › Sequence, Band, Kinds), in their order, each with the Seq* molecule
 * class it is described as: ligands, ions (a single-atom residue), water and the branched sugars.
 */
export const BandKinds = { ligands: 'ligand', ions: 'ion', water: 'water', sugars: 'branched' } as const;
export type BandKind = keyof typeof BandKinds;
export const BandKindList = Object.keys(BandKinds) as readonly BandKind[];
/** The kinds' words (a menu's rows, a message). */
export const BandKindLabels: Readonly<Record<BandKind, string>> = {
  ligands: 'Ligands',
  ions: 'Ions',
  water: 'Water',
  sugars: 'Sugars',
};
/** A new structure's band: the ligands only (what binds is what a sequence is read beside); the rest on request. */
export const DefaultKinds: readonly BandKind[] = ['ligands'];
const NoKinds: readonly BandKind[] = [];

/**
 * The kinds a band shows: `everything` (an older session's) every kind, else its `kinds`, else none: a band saved
 * before the kinds showed the polymers alone and keeps its look (the default is a new structure's, `DefaultBand`).
 */
export function bandKinds(band: SequenceBand): readonly BandKind[] {
  return band.everything ? BandKindList : (band.kinds ?? NoKinds);
}

/** Every built-in track shown, in their order (plugin › Sequence, Band: the ruler, the residues, the secondary structure). */
export const DefaultBand: SequenceBand = {
  chains: 'all',
  apart: false,
  tracks: ['ruler', 'letters', 'secondary'],
  kinds: DefaultKinds,
};

/** `sequence.set-chains`: the structure (default the band's), its chains shown, apart or together. */
export interface SequenceChains {
  readonly structure?: Ref;
  readonly chains: 'all' | readonly string[];
  readonly apart?: boolean;
}

/** How the band is drawn (a view's choice, never saved): no band, lines of text (compact: shorter), or tracks. */
export type SequenceStyle = 'none' | 'text' | 'compact' | 'tracks';

/** What the band commands reach of the sequence model. */
export interface BandHost {
  readonly structure: ReadonlyState<Ref | undefined>;
  readonly source: ReadonlyState<'structure' | 'svs' | undefined>;
  readonly style: State<SequenceStyle>;
  readonly legend: State<boolean>;
  band(structure: Ref): SequenceBand;
  setBands(bands: ReadonlyMap<Ref, SequenceBand>): void;
  readonly bands: ReadonlyState<ReadonlyMap<Ref, SequenceBand>>;
  /** Describes a structure the band shows again (its runtime's), when it shows it. */
  redescribe(structure: Ref): Promise<void>;
}

const Styles: readonly SequenceStyle[] = ['none', 'text', 'compact', 'tracks'];
const StyleWords: Readonly<Record<SequenceStyle, string>> = {
  none: 'hidden',
  text: 'text',
  compact: 'compact text',
  tracks: 'tracks',
};
/** The band's built-in tracks' words (the residues' track is `letters` by id, "Residues" by name). */
export const BuiltInTrackLabels: Readonly<Record<BandTrack, string>> = {
  ruler: 'Ruler',
  letters: 'Residues',
  secondary: 'Secondary structure',
};

/**
 * The tracks the band can show (plugin › Sequence › Tracks): the built-ins, then each composed part's
 * `sequenceTracks` (eager extensions' too) in the composed order (a provider's `layer` absent for a built-in).
 */
export function bandTracks(
  ctx: Pick<StructFeatureContext, 'sequenceTracks'>,
): readonly { readonly id: string; readonly label: string; readonly provider?: SequenceTrackProvider }[] {
  return [
    ...(Object.keys(BandTracks) as BandTrack[]).map((id) => ({ id, label: BuiltInTrackLabels[id] })),
    ...(ctx.sequenceTracks ?? []).map((t) => ({ id: t.id, label: t.label, provider: t })),
  ];
}

/**
 * A structure's band while none is set (plugin › Sequence › Tracks): the default, with the tracks whose `auto` holds
 * for its data after the built-ins (a model with a confidence score: the confidence track). A provider whose `auto`
 * throws is left out.
 */
export function defaultBand(
  ctx: Pick<StructFeatureContext, 'sequenceTracks'>,
  data: Structure | undefined,
): SequenceBand {
  if (!data) return DefaultBand;
  const auto = (ctx.sequenceTracks ?? []).filter((t) => {
    try {
      return !!t.auto?.(data);
    } catch {
      return false;
    }
  });
  return auto.length ? { ...DefaultBand, tracks: [...DefaultBand.tracks, ...auto.map((t) => t.id)] } : DefaultBand;
}

/** A polymer chain the band can show (`sequence.set-chains`' ids), with what a checklist names it by. */
export interface SequenceChain {
  /** `label_asym_id`: what `sequence.set-chains` takes. */
  readonly id: string;
  /** `auth_asym_id`. */
  readonly auth: string;
  /** Its entity's description, else `Entity <id>`. */
  readonly entity: string;
}

/** A structure's polymer chains, each once, in its order (cached by the structure's data: a frame keeps its list). */
const ChainLists = new WeakMap<object, readonly SequenceChain[]>();

const NoChains: readonly SequenceChain[] = [];

export function polymerChainList(ctx: StructFeatureContext, ref: Ref): readonly SequenceChain[] {
  const s = ctx.models.scene.structureData(ref);
  if (!s) return NoChains;
  const cached = ChainLists.get(s);
  if (cached) return cached;
  const out: SequenceChain[] = [];
  const seen = new Set<string>();
  for (const u of s.units) {
    if (!Unit.isAtomic(u) || !u.elements.length) continue;
    const c = u.chainIndex[u.elements[0]];
    const e = u.model.atomicHierarchy.index.getEntityFromChain(c);
    if (u.model.entities.data.type.value(e) !== 'polymer') continue;
    const id = u.model.atomicHierarchy.chains.label_asym_id.value(c);
    if (seen.has(id)) continue;
    seen.add(id);
    const description = u.model.entities.data.pdbx_description.value(e).join(', ');
    out.push({
      id,
      auth: u.model.atomicHierarchy.chains.auth_asym_id.value(c),
      entity: description || `Entity ${u.model.entities.data.id.value(e)}`,
    });
  }
  ChainLists.set(s, out);
  return out;
}

/** The polymer chains of a structure (`label_asym_id`), in its order. */
function polymerChains(ctx: StructFeatureContext, ref: Ref): Set<string> {
  return new Set(polymerChainList(ctx, ref).map((c) => c.id));
}

export function bandCommands(ctx: StructFeatureContext, host: () => BandHost): StructCommand[] {
  const trackNames = bandTracks(ctx).map((t) => t.id);
  /** A lazy extension's tracks are loaded with it before a band shows them (plugin › Sequence › Tracks). */
  const owners = new Map((ctx.sequenceTracks ?? []).flatMap((t) => (t.owner ? [[t.id, t.owner] as const] : [])));
  const ensure = async (tracks: readonly string[]) => {
    for (const owner of new Set(tracks.flatMap((t) => owners.get(t) ?? []))) {
      const r = await ctx.extensions.load(owner);
      if (!r.ok) throw codedError(r.code, r.message);
    }
  };
  /** The structure a band command acts on: the one named, else the one the band shows. */
  const structureOf = (structure: Ref | undefined): Ref => {
    const ref = structure ?? host().structure.value;
    if (ref === undefined) throw codedError('struct.scene.not-found', 'No structure: the band shows none');
    if (!ctx.models.scene.structureData(ref)) throw codedError('struct.scene.not-found', `No structure '${ref}'`);
    return ref;
  };
  /** The band of a structure changed: one step (the level), the band described again when it shows it. */
  const write = async (ref: Ref, next: SequenceBand, message: string) => {
    const h = host();
    if (sameValue(next, h.band(ref))) return Unchanged('The band is already so');
    const bands = new Map(h.bands.value);
    bands.set(ref, next);
    h.setBands(bands);
    await h.redescribe(ref);
    return { changed: true, message };
  };
  const structureParam = { structure: optional(PD.Text('')) };
  // the command menu's Sequence group: the toolbar's Sequence item opens it (plugin › Sequence, Band)
  const base = { category: 'Sequence', group: SequenceGroup.id, effect: 'commit' } as const;
  const view = { category: 'Sequence', group: SequenceGroup.id, effect: 'view', safe: true } as const;

  const setChains: StructCommand<SequenceChains> = {
    ...base,
    id: 'sequence.set-chains',
    title: 'Sequence chains',
    params: () => ({
      ...structureParam,
      chains: PD.Value<'all' | readonly string[]>('all'),
      apart: optional(PD.Boolean(false)),
    }),
    check(args) {
      const a = args as unknown as SequenceChains;
      if (a.chains === 'all') return undefined;
      const ref = a.structure ?? host().structure.value;
      if (ref === undefined || !ctx.models.scene.structureData(ref)) return undefined;
      const has = polymerChains(ctx, ref);
      const missing = a.chains.filter((c) => !has.has(c));
      return missing.length
        ? `No polymer chain ${missing.join(', ')} in the structure (it has ${[...has].join(', ')})`
        : undefined;
    },
    async run(args) {
      const ref = structureOf(args.structure);
      const band = host().band(ref);
      const chains = args.chains === 'all' ? 'all' : [...new Set(args.chains)];
      const n = chains === 'all' ? 'every chain' : `${chains.length} chain${chains.length === 1 ? '' : 's'}`;
      return write(ref, { ...band, chains, apart: args.apart ?? band.apart }, `The band shows ${n}`);
    },
  };

  const trackCheck = (args: Record<string, unknown>) =>
    trackNames.includes(args.track as string) ? undefined : `No track '${args.track}' (${trackNames.join(', ')})`;

  const addTrack: StructCommand<{ structure?: Ref; track: string }> = {
    ...base,
    id: 'sequence.add-track',
    title: 'Add track',
    params: () => ({ ...structureParam, track: PD.Text('ruler') }),
    check: trackCheck,
    async run(args) {
      const ref = structureOf(args.structure);
      const band = host().band(ref);
      if (band.tracks.includes(args.track)) return Unchanged(`The ${args.track} track is shown already`);
      await ensure([args.track]);
      return write(ref, { ...band, tracks: [...band.tracks, args.track] }, `Added the ${args.track} track`);
    },
  };

  const removeTrack: StructCommand<{ structure?: Ref; track: string }> = {
    ...base,
    id: 'sequence.remove-track',
    title: 'Remove track',
    params: () => ({ ...structureParam, track: PD.Text('ruler') }),
    check: trackCheck,
    async run(args) {
      const ref = structureOf(args.structure);
      const band = host().band(ref);
      if (!band.tracks.includes(args.track)) return Unchanged(`The ${args.track} track is not shown`);
      const tracks = band.tracks.filter((t) => t !== args.track);
      return write(ref, { ...band, tracks }, `Removed the ${args.track} track`);
    },
  };

  const setTracks: StructCommand<{ structure?: Ref; tracks: readonly string[] }> = {
    ...base,
    id: 'sequence.set-tracks',
    title: 'Set tracks',
    params: () => ({ ...structureParam, tracks: PD.Value<readonly string[]>(DefaultBand.tracks) }),
    check: (args) => {
      const unknown = (args.tracks as readonly string[]).filter((t) => !trackNames.includes(t));
      return unknown.length
        ? `No track ${unknown.map((t) => `'${t}'`).join(', ')} (${trackNames.join(', ')})`
        : undefined;
    },
    async run(args) {
      const ref = structureOf(args.structure);
      const tracks = [...new Set(args.tracks)];
      await ensure(tracks);
      const n = `${tracks.length} track${tracks.length === 1 ? '' : 's'}`;
      return write(ref, { ...host().band(ref), tracks }, `The band shows ${n}`);
    },
  };

  /** The kinds written (an older band's `everything` dropped: `kinds` says it), in `BandKinds`' order. */
  const writeKinds = (ref: Ref, kinds: readonly BandKind[], message?: string) => {
    const current = host().band(ref);
    const next = BandKindList.filter((k) => kinds.includes(k));
    // the same kinds read (an older band without `kinds`, the default): no step
    if (sameValue(next, bandKinds(current))) return Unchanged('The band shows these kinds already');
    const { everything: _, ...band } = current;
    const words = next.map((k) => BandKindLabels[k].toLowerCase());
    return write(
      ref,
      { ...band, kinds: next },
      message ??
        (next.length
          ? `The band shows ${words.length > 1 ? `${words.slice(0, -1).join(', ')} and ${words.at(-1)}` : words[0]} too`
          : 'The band shows polymers only'),
    );
  };

  const setKinds: StructCommand<{ structure?: Ref; kinds: readonly BandKind[] }> = {
    ...base,
    id: 'sequence.set-kinds',
    title: 'Sequence: ligands, ions, water, sugars',
    params: () => ({ ...structureParam, kinds: PD.Value<readonly BandKind[]>(DefaultKinds) }),
    check: (args) => {
      const kinds = args.kinds as unknown;
      if (!Array.isArray(kinds)) return `Kinds are a list (${BandKindList.join(', ')})`;
      const unknown = kinds.filter((k) => !(BandKindList as readonly unknown[]).includes(k));
      return unknown.length
        ? `No kind ${unknown.map((k) => `'${k}'`).join(', ')} (${BandKindList.join(', ')})`
        : undefined;
    },
    async run(args) {
      return writeKinds(structureOf(args.structure), args.kinds);
    },
  };

  // v5's Everything: every kind on, or none (v5's Polymers), one step of `kinds` as `set-kinds` writes it
  const setEverything: StructCommand<{ structure?: Ref; on: boolean }> = {
    ...base,
    id: 'sequence.set-everything',
    title: 'Sequence: everything',
    params: () => ({ ...structureParam, on: PD.Boolean(true) }),
    async run(args) {
      const ref = structureOf(args.structure);
      return writeKinds(
        ref,
        args.on ? BandKindList : [],
        args.on ? 'The band shows ligands, ions, water and sugars too' : 'The band shows polymers only',
      );
    },
  };

  const setColors: StructCommand<{ structure?: Ref; theme: string; params?: object }> = {
    ...base,
    id: 'sequence.set-colors',
    title: 'Sequence colors',
    params: () => ({ ...structureParam, theme: PD.Text('default'), params: optional(PD.Value<object>({})) }),
    check: (args) => ((args.theme as string).trim() ? undefined : 'A theme needs a name'),
    async run(args) {
      const ref = structureOf(args.structure);
      const { colors: _, ...band } = host().band(ref);
      const theme = args.theme.trim();
      const next: SequenceBand =
        theme === 'default' ? band : { ...band, colors: { theme, ...(args.params ? { params: args.params } : {}) } };
      return write(
        ref,
        next,
        theme === 'default' ? 'The letters in their default colors' : `The letters colored by ${theme}`,
      );
    },
  };

  const setStyle: StructCommand<{ style: SequenceStyle }> = {
    ...view,
    id: 'sequence.set-style',
    title: 'Sequence style',
    params: () => ({ style: PD.Select<SequenceStyle>('tracks', PD.arrayToOptions([...Styles])) }),
    async run(args) {
      const s = host().style;
      if (s.value === args.style) return Unchanged(`The sequence is ${StyleWords[args.style]} already`);
      // text and tracks are two views of the description: the runtime shows the style's (no change of the spec)
      s.set(args.style);
      return {
        changed: true,
        message: args.style === 'none' ? 'Sequence hidden' : `Sequence shown as ${StyleWords[args.style]}`,
      };
    },
  };

  const setLegend: StructCommand<{ visible: boolean }> = {
    ...view,
    id: 'sequence.set-legend',
    title: 'Sequence legend',
    params: () => ({ visible: PD.Boolean(true) }),
    async run(args) {
      const l = host().legend;
      if (l.value === args.visible) return Unchanged(`The legend is ${args.visible ? 'shown' : 'hidden'} already`);
      l.set(args.visible);
      return { changed: true, message: args.visible ? 'Legend shown' : 'Legend hidden' };
    },
  };

  const follow: StructCommand<{ on: boolean }> = {
    ...view,
    id: 'sequence.follow',
    title: 'Sequence follows',
    // a behavior's switch is no link's to flip (`behavior.set-enabled` is never safe)
    safe: false,
    params: () => ({ on: PD.Boolean(true) }),
    async run(args, _c, signal, options) {
      // the behavior's switch as this run asks it: a person's kept, a link's or a host's held for the run
      const r = await ctx.commands.run(
        'behavior.set-enabled',
        { id: 'sequence.behavior.follow', on: args.on },
        {
          signal: options.signal ?? signal,
          ...(options.origin ? { origin: options.origin } : {}),
          ...(options.scope ? { scope: options.scope } : {}),
        },
      );
      if (!r.ok) throw codedError(r.detail?.code ?? 'struct.behavior.unknown', r.message);
      return { changed: r.result.changed !== false, message: args.on ? 'The sequence follows' : 'The sequence stays' };
    },
  };

  return [setChains, setKinds, setEverything, addTrack, removeTrack, setTracks, setColors, setStyle, setLegend, follow];
}
