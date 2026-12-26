/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { Node, Value } from '@molstar/core/repr/tree';
import type { StaticModel } from '@molstar/seq-core/resolve';
import {
  type LayerKinds,
  type ResolvedBlock,
  type ResolvedLayer,
  type ResolvedSection,
  type ResolvedView,
  resolveViewNode,
  type SpecTrack,
  tracksOf,
} from '@molstar/seq-core/view';
import type { RenderConfig } from './config.js';
import { nodeAt } from './navigator-parts.js';

// A lens's picture (_spec/render-layout.md "Render", Lens): what a small view over a place of another view draws, as spec
// tracks, by the navigator pictures' contract; resolved off the spec into a view of one section on the place's own
// system, its axis the place's (its direction, its pieces), its layers the spec's.

/** What a picture is asked for: the place under the pointer and the section it is in. */
export interface LensPictureContext {
  readonly model: StaticModel;
  /** The view the lens stands over. */
  readonly view: ResolvedView;
  readonly section: ResolvedSection;
  readonly sectionNode: Node | undefined;
  /** The block the place is in, in a section of blocks. */
  readonly block?: ResolvedBlock;
  /** The place's own system: the block's, else the section's. */
  readonly system: string;
  /** The track under the pointer, by its address; undefined where there is none (a lens put on a position). */
  readonly track?: string;
  /**
   * The section's tracks to draw (the application's choice, `lens.tracks`), by address and node: no ruler, no letters,
   * none of a shape with a second axis or an arc's end elsewhere.
   */
  readonly tracks: readonly SpecTrack[];
  /** Whether the system has letters to draw. */
  readonly hasLetters: boolean;
  readonly config: RenderConfig;
}

/**
 * A picture: its tracks, in order. A node of the section's as it stands is that track (its values read under its name,
 * its colors by the view's domains, its height the lens's); another is the picture's own (its own height).
 */
export interface LensPictureTracks {
  readonly tracks: readonly Node[];
}

/** A lens's picture (a registry entry, `lens-picture`). */
export interface LensPicture {
  /** A built-in's bare name, or `<id>:<name>`. */
  readonly name: string;
  /** Lower first (0); the first whose `picture` answers draws. */
  readonly order?: number;
  /** Undefined: not its place, the next is asked. `null`: no lens here. */
  picture(ctx: LensPictureContext): LensPictureTracks | null | undefined;
}

/** The rows' heights, px: a section's track the same whatever it holds, so the lens keeps its size as it moves. */
export const LensRows = { ruler: 20, letters: 20, track: 26, tracks: 18 } as const;

/** Whether a lens over a linear place draws a layer: none with a second axis, none whose marks end elsewhere. */
const drawable = (l: ResolvedLayer) =>
  l.placed && l.shape !== undefined && l.shape !== 'pairs' && l.shape !== 'grid' && l.type !== 'rows';

const layerTypes = (t: Node) => (t.children ?? []).filter((l) => l.kind === 'layer').map((l) => l.params);
const isRuler = (t: Node) => layerTypes(t).every((p) => p?.type === 'ruler');
/** The section's letters: a letters track of another sequence's (`data`) is a feature. */
const isLetters = (t: Node) => layerTypes(t).every((p) => p?.type === 'letters' && p.data === undefined);

const own = (id: string, height: number, layer: Readonly<Record<string, Value>>): Node => ({
  kind: 'track',
  id,
  params: { label: '', height },
  children: [{ kind: 'layer', id, params: layer }],
});

/**
 * The ruler and the letters of the section (the system's own where the section shows none), then its tracks. Nothing where
 * there is neither a letter nor a track to show: never an empty box.
 */
export const TracksLensPicture: LensPicture = {
  name: 'tracks',
  picture(ctx) {
    if (!ctx.hasLetters && !ctx.tracks.length) return undefined;
    const all = tracksOf(ctx.sectionNode, ctx.section.address);
    const shown = new Set(ctx.section.tracks.map((t) => t.address));
    const find = (is: (t: Node) => boolean) => all.find((t) => shown.has(t.address) && is(t.node))?.node;
    return {
      tracks: [
        find(isRuler) ?? own('ruler', LensRows.ruler, { type: 'ruler' }),
        ...(ctx.hasLetters ? [find(isLetters) ?? own('letters', LensRows.letters, { type: 'letters' })] : []),
        ...ctx.tracks.map((t) => t.node),
      ],
    };
  },
};

/**
 * The tracks of a section a lens can draw at a place, by address and node: shown, reaching the block, with a layer that
 * has no second axis and no arcs; never the ruler or the letters, which a picture has.
 */
export function lensTracks(model: StaticModel, section: ResolvedSection, block?: ResolvedBlock): SpecTrack[] {
  const nodes = new Map(tracksOf(nodeAt(model.spec, section.address), section.address).map((t) => [t.address, t]));
  const out: SpecTrack[] = [];
  for (let i = 0; i < section.tracks.length; i++) {
    const t = section.tracks[i];
    const at = nodes.get(t.address);
    if (!at || t.summaryOf || isRuler(at.node) || isLetters(at.node)) continue;
    const layers = block ? (block.layers[i] ?? []) : t.layers;
    if (t.template || layers.some(drawable)) out.push(at);
  }
  return out;
}

/** A picture resolved (`resolveLensPicture`). */
export interface ResolvedLensPicture {
  /** The picture's name. */
  readonly name: string;
  /** One view of one section. */
  readonly view: ResolvedView;
  readonly section: ResolvedSection;
  /** The spec's track each of its tracks is, by its address here: none for the picture's own. */
  readonly tracks: ReadonlyMap<string, string>;
  /** A layer's key (or what is under it) here, as the view the lens stands over says it (`RendererOptions.domains`). */
  viewKey(key: string): string;
}

/**
 * The first picture that answers for a place, resolved as a view at `address` (one no view of the spec has); undefined
 * for none. Its section stands on the place's own system with the place's axis, in the tracks layout whatever the
 * section's own is, and stands for the place's block (`ResolvedSection.stands`: a color by block is the same in both).
 */
export function resolveLensPicture(
  pictures: readonly LensPicture[],
  ctx: LensPictureContext,
  address: string,
  kinds?: LayerKinds,
): ResolvedLensPicture | undefined {
  let drawn: LensPictureTracks | null | undefined;
  let name = '';
  for (const p of pictures) {
    drawn = p.picture(ctx);
    if (drawn === undefined) continue;
    name = p.name;
    break;
  }
  if (!drawn?.tracks.length) return undefined;
  const { section, sectionNode, block } = ctx;
  const known = new Map(tracksOf(sectionNode, section.address).map((t) => [t.node, t.address]));
  const features = drawn.tracks.filter((t) => known.has(t) && !isRuler(t) && !isLetters(t)).length;
  const at = `${address}/at`;
  const from = new Map<string, string>();
  const tracks = drawn.tracks.map((t, i): Node => {
    const spec = known.get(t);
    if (spec === undefined) return t;
    const id = `t${i}`;
    from.set(`${at}/${id}`, spec);
    const height = isRuler(t)
      ? LensRows.ruler
      : isLetters(t)
        ? LensRows.letters
        : features > 1
          ? LensRows.tracks
          : LensRows.track;
    return { ...t, id, params: { ...t.params, label: '', height } };
  });
  const via = sectionNode?.params?.via;
  const node: Node = {
    kind: 'view',
    id: address.slice(address.lastIndexOf('/') + 1),
    params: { layout: 'tracks' },
    children: [
      {
        kind: 'section',
        id: 'at',
        params: { of: ctx.system, ...(via !== undefined ? { via } : {}) },
        children: tracks,
      },
    ],
  };
  const view = resolveViewNode(ctx.model, node, address, kinds);
  const made = view.sections[0];
  const placed: ResolvedSection = {
    ...made,
    axis: block?.axis ?? section.axis,
    ...(block ? { stands: block } : {}),
    ...(section.domains ? { domains: section.domains } : {}),
  };
  return {
    name,
    view: { ...view, sections: [placed] },
    section: placed,
    tracks: from,
    viewKey(key) {
      const start = key.indexOf(`${at}/`);
      if (start < 0) return key;
      const rest = start + at.length + 1;
      let end = rest;
      while (end < key.length && key.charCodeAt(end) !== 47 /* '/' */) end++;
      const spec = from.get(key.slice(start, end));
      return spec === undefined ? key : key.slice(0, start) + spec + key.slice(end);
    },
  };
}
