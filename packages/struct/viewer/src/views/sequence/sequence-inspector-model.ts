/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The Sequence node's inspector as data (viewer › Sequence, Inspector), headless: up top the style, the letters' colors
// and the chains (all, none, or a checklist searched by chain id: a structure of 1,000 chains is usable), the band's
// non-polymer kinds (ligands, ions, water, sugars), then follow, the legend and the lens, then the tracks in the composition's
// order with "N hidden". Every edit a command: the chains one `sequence.set-chains { structure, chains, apart }`, the
// kinds `sequence.set-kinds`, the tracks `sequence.add-track` / `remove-track`, the colors `sequence.set-colors`
// (each a step of the one stack), the style, legend, lens and follow the view's.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { Ref, StructPlugin, StructResult } from '@molstar/struct-plugin';
import {
  type Numbering,
  type BandKind,
  bandKinds,
  type SequenceBand,
  type SequenceChain,
  type SequenceLens,
  type SequenceStyle,
  type StructSequenceModel,
} from '@molstar/struct-plugin/features/sequence';
import { followsState, sequenceFacts, showsEverything, toggledKinds } from './sequence-menu.js';

export interface SequenceInspectorHost {
  readonly plugin: StructPlugin;
  /** Runs a command as the person's (the viewer's `run`). */
  run(id: string, args?: object): Promise<StructResult>;
}

/** The chains shown: every polymer chain, none (EC-124: no band), or those the checklist picked. */
export type ChainsMode = 'all' | 'none' | 'some';

/** A track's row: its name and whether it shows. */
export interface TrackRow {
  readonly id: string;
  readonly label: string;
  readonly shown: boolean;
}

export class SequenceInspectorModel {
  readonly seq: StructSequenceModel;
  /** The structure's band (its chains, tracks, colors). */
  readonly band: ReadonlyState<SequenceBand>;
  readonly style: ReadonlyState<SequenceStyle>;
  readonly legend: ReadonlyState<boolean>;
  readonly lens: ReadonlyState<SequenceLens>;
  readonly numbering: ReadonlyState<Numbering>;
  readonly follows: ReadonlyState<boolean>;
  /** The header's facts ("3 tracks · auto"). */
  readonly facts: ReadonlyState<string>;
  /** Past the size gate while the band shows this structure (EC-125): the muted "whole chains" line. */
  readonly wholeChains: ReadonlyState<boolean>;
  readonly colors: ReadonlyState<string>;
  /** Every polymer chain of the structure, in its order (read again when its data arrives or is rebuilt). */
  readonly chains: ReadonlyState<readonly SequenceChain[]>;
  readonly chainsMode: ReadonlyState<ChainsMode>;
  /** "2 of 4" while picked by hand; empty otherwise (a segment says it). */
  readonly chainsCount: ReadonlyState<string>;
  readonly apart: ReadonlyState<boolean>;
  /** The non-polymer kinds shown (ligands, ions, water, sugars), in their order. */
  readonly kinds: ReadonlyState<readonly BandKind[]>;
  /** v5's Everything: every kind shown. */
  readonly everything: ReadonlyState<boolean>;
  /** The search's text over the chain ids (label and author). */
  readonly query = new State('');
  /** The checklist's rows: the chains the search keeps. */
  readonly rows: ReadonlyState<readonly SequenceChain[]>;
  /** The chains shown, as a set (every chain for `all`). */
  readonly shown: ReadonlyState<ReadonlySet<string>>;
  readonly tracks: ReadonlyState<readonly TrackRow[]>;
  /** How many tracks are turned off ("2 hidden"). */
  readonly hidden: ReadonlyState<number>;

  constructor(
    private readonly host: SequenceInspectorHost,
    readonly structure: Ref,
  ) {
    const seq = host.plugin.models.sequence;
    this.seq = seq;
    this.band = derive(seq.bands, () => seq.band(structure));
    this.style = seq.style;
    this.legend = seq.legend;
    this.lens = seq.lens;
    this.numbering = seq.numbering;
    this.follows = followsState(host.plugin);
    this.facts = sequenceFacts(host.plugin, seq, structure);
    this.wholeChains = derive([seq.wholeChains, seq.structure], (w, s) => w && s === structure);
    this.colors = derive(this.band, (b) => b.colors?.theme ?? 'default');
    this.chains = seq.chainsOf(structure);
    const all = derive(this.chains, (c) => new Set(c.map((x) => x.id)));
    this.shown = derive([this.band, all], (b, a) => (b.chains === 'all' ? a : new Set(b.chains)));
    this.chainsMode = derive([this.band, all], (b, a) =>
      b.chains === 'all' ? 'all' : b.chains.length === 0 ? 'none' : b.chains.length >= a.size ? 'all' : 'some',
    );
    this.chainsCount = derive([this.chainsMode, this.shown, all], (m, s, a) =>
      m === 'some' ? `${s.size.toLocaleString('en-US')} of ${a.size.toLocaleString('en-US')}` : '',
    );
    this.apart = derive(this.band, (b) => b.apart);
    this.kinds = derive(this.band, bandKinds);
    this.everything = derive(this.band, showsEverything);
    this.rows = derive([this.query, this.chains], (q, chains) => {
      const t = q.trim().toLowerCase();
      if (!t) return chains;
      return chains.filter((c) => c.id.toLowerCase().includes(t) || c.auth.toLowerCase().includes(t));
    });
    this.tracks = derive([this.band, seq.tracksOf(structure)], (b, tracks) =>
      tracks.map(({ id, label }) => ({ id, label, shown: b.tracks.includes(id) })),
    );
    this.hidden = derive(this.tracks, (t) => t.filter((r) => !r.shown).length);
  }

  #run(id: string, args: object) {
    return this.host.run(id, args);
  }

  setStyle(style: SequenceStyle) {
    return this.#run('sequence.set-style', { style });
  }

  /** Text's option: its compact lines on or off (a style of Text only). */
  setCompact(on: boolean) {
    return this.setStyle(on ? 'compact' : 'text');
  }

  setLens(change: Partial<SequenceLens>) {
    return this.#run('sequence.set-lens', change);
  }

  setNumbering(numbering: Numbering) {
    return this.#run('sequence.set-numbering', { numbering });
  }

  setColors(theme: string) {
    return this.#run('sequence.set-colors', { structure: this.structure, theme });
  }

  search(text: string) {
    this.query.set(text);
  }

  /** Every chain, none, or (from a segment) back to all: one `sequence.set-chains`. */
  setChainsMode(mode: Exclude<ChainsMode, 'some'>) {
    return this.#setChains(mode === 'all' ? 'all' : []);
  }

  /** A chain on or off in the checklist: the chains shown with it, or without it, in the structure's order. */
  toggleChain(id: string) {
    const shown = new Set(this.shown.value);
    if (shown.has(id)) shown.delete(id);
    else shown.add(id);
    const chains = this.chains.value;
    const list = chains.filter((c) => shown.has(c.id)).map((c) => c.id);
    return this.#setChains(list.length === chains.length ? 'all' : list);
  }

  setApart(apart: boolean) {
    return this.#run('sequence.set-chains', { structure: this.structure, chains: this.band.value.chains, apart });
  }

  /** A kind on or off (`sequence.set-kinds`: the band's kinds with it, or without it). */
  toggleKind(kind: BandKind) {
    return this.#run('sequence.set-kinds', { structure: this.structure, kinds: toggledKinds(this.band.value, kind) });
  }

  /** v5's Everything: every kind on, or none (`sequence.set-everything`). */
  setEverything(on: boolean) {
    return this.#run('sequence.set-everything', { structure: this.structure, on });
  }

  #setChains(chains: 'all' | readonly string[]) {
    return this.#run('sequence.set-chains', { structure: this.structure, chains, apart: this.band.value.apart });
  }

  setFollow(on: boolean) {
    return this.#run('sequence.follow', { on });
  }

  setLegend(visible: boolean) {
    return this.#run('sequence.set-legend', { visible });
  }

  /** A track's eye: added at the band's end, or removed. */
  toggleTrack(id: string) {
    const shown = this.band.value.tracks.includes(id);
    return this.#run(shown ? 'sequence.remove-track' : 'sequence.add-track', { structure: this.structure, track: id });
  }

  /** Show all: the hidden tracks added after the shown ones, in the composition's order; one step. */
  showAllTracks() {
    const shown = this.band.value.tracks;
    const hidden = this.tracks.value.filter((t) => !t.shown).map((t) => t.id);
    return this.#run('sequence.set-tracks', { structure: this.structure, tracks: [...shown, ...hidden] });
  }
}
