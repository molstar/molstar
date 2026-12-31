/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `hover` feature (plugin › Interaction): `plugin.models.hover` (one hover target from every surface) and
// `plugin.models.highlight` (channels and marks), the label-line registry with the core's lines, the `hover.*` and
// `highlight.*` commands (transient: never a step), and the one 3D highlight written once a microtask however many
// changes came (coalesced; `settle` waits for it). The canvas's hover reaches it through its registration with the
// pointer input; what names a structure that left the scene is cleared.

import { MarkerAction } from '@molstar/core/util/marker-action';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { EveryLoci, type Loci } from '@molstar/model/model/loci';
import type { PluginContext } from '@molstar/engine/context';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import type { PendingWork, SettleSource } from '../../engine/settle.js';
import type { InteractionSurface } from '../../events/types.js';
import { type HighlightMark, HighlightModel, type StructHighlightModel } from '../../models/highlight.js';
import { HoverModel, type StructHoverModel } from '../../models/hover.js';
import { LabelRegistry } from '../../models/hover-labels.js';
import { optional, Unchanged } from '../../models/scene-edit.js';
import { followStructures } from '../../selection/places.js';
import type { StructSelectionModel } from '../../selection/model.js';
import { engineGranularity, pickingLevel, structureRef } from '../../selection/pick.js';
import type { LociResolution, StructTargetReader } from '../../selection/reader.js';
import { defaultLevels, loadKinds, nodeData } from '../../selection/node-parts.js';
import type { NodeKind, NodePart, SelectionLevels, Target, TargetInput } from '../../selection/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';
import { CoreLabels, engineLabels } from './labels.js';

declare module '../../commands/types.js' {
  interface StructModels {
    /** What is hovered, per surface and view (plugin › Interaction). */
    readonly hover: StructHoverModel;
    /** Lit targets by channel, marks by owner (plugin › Interaction › Channels). */
    readonly highlight: StructHighlightModel;
  }
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** A surface without a canvas pointer (a row, the band, a plot's crosshair) or a host sets the hover. */
    'hover.set': Cmd<{ target: TargetInput | null; surface?: string }>;
    /** A surface's hover, or every surface's. */
    'hover.clear': Cmd<{ surface?: string }>;
    /** Shift held or let go (the one Shift gesture: the hover's highlight previews what a Shift+click adds). */
    'hover.shift': Cmd<{ on: boolean }>;
    /** Atoms (`target`), or a part of a volume, a shape or a particle list (`part`, as a selection command takes it). */
    'highlight.set': Cmd<{ channel: string; target?: TargetInput; part?: NodePart }>;
    /** A channel, or every commanded channel. */
    'highlight.clear': Cmd<{ channel?: string }>;
    /** A plot's box: one owner, two tones. */
    'highlight.mark': Cmd<{
      owner: string;
      target: TargetInput;
      tone?: 'primary' | 'secondary';
      dim?: boolean;
      name?: string;
    }>;
    /** Closing a pane clears its owner's marks. */
    'highlight.unmark': Cmd<{ owner: string; target?: TargetInput }>;
  }
}

/** Internal: the hover model with its writes (the commands', the pointer's). */
interface Models {
  readonly hover: HoverModel;
  readonly highlight: HighlightModel;
  readonly scene: { get(ref: string): { readonly kind: string } | undefined };
}

const read = (targets: StructTargetReader, input: TargetInput): Target => targets.readInput(input);

function hoverCommands(ctx: StructFeatureContext): StructCommand[] {
  const m = () => ctx.models as unknown as Models;
  const target = () => PD.Value<TargetInput>('selection');
  const base = { category: 'Highlight', effect: 'transient', safe: true, record: false } as const;
  const changed = (yes: boolean, message: string) => (yes ? { changed: true, message } : Unchanged(message));
  return [
    {
      ...base,
      id: 'hover.set',
      title: 'Hover',
      params: () => ({ target: PD.Value<TargetInput | null>(null), surface: optional(PD.Text('command')) }),
      run: async (a: { target: TargetInput | null; surface?: string }) => {
        const t = a.target === null ? undefined : read(ctx.targets as StructTargetReader, a.target);
        return changed(m().hover.set(a.surface ?? 'command', t), t ? 'Hovered' : 'Hover left');
      },
    },
    {
      ...base,
      id: 'hover.clear',
      title: 'Clear the hover',
      params: () => ({ surface: optional(PD.Text('command')) }),
      run: async (a: { surface?: string }) => changed(m().hover.clear(a.surface), 'Hover left'),
    },
    {
      ...base,
      id: 'hover.shift',
      title: 'Shift held',
      params: () => ({ on: PD.Boolean(false) }),
      run: async (a: { on: boolean }) =>
        changed(
          m().hover.setShift(a.on),
          a.on ? 'Shift held: the hover shows what a Shift+click adds' : 'Shift let go',
        ),
    },
    {
      ...base,
      id: 'highlight.set',
      title: 'Highlight',
      params: () => ({
        channel: PD.Text('preview'),
        target: optional(target()),
        part: optional(PD.Value<NodePart | undefined>(undefined)),
      }),
      run: async (a: { channel: string; target?: TargetInput; part?: NodePart }) =>
        changed(
          a.part
            ? m().highlight.setPart(a.channel, a.part)
            : m().highlight.set(a.channel, read(ctx.targets as StructTargetReader, a.target ?? 'selection')),
          `Highlighted (${a.channel})`,
        ),
    },
    {
      ...base,
      id: 'highlight.clear',
      title: 'Clear a highlight',
      params: () => ({ channel: optional(PD.Text('preview')) }),
      run: async (a: { channel?: string }) => changed(m().highlight.clear(a.channel), 'Highlight cleared'),
    },
    {
      ...base,
      id: 'highlight.mark',
      title: 'Mark',
      params: () => ({
        owner: PD.Text('host'),
        target: target(),
        tone: optional(PD.Select<'primary' | 'secondary'>('primary', PD.arrayToOptions(['primary', 'secondary']))),
        dim: optional(PD.Boolean(false)),
        name: optional(PD.Text('')),
      }),
      run: async (a: {
        owner: string;
        target: TargetInput;
        tone?: 'primary' | 'secondary';
        dim?: boolean;
        name?: string;
      }) =>
        changed(
          m().highlight.mark(a.owner, read(ctx.targets as StructTargetReader, a.target), a.tone, a.dim, a.name),
          'Marked',
        ),
    },
    {
      ...base,
      id: 'highlight.unmark',
      title: 'Unmark',
      params: () => ({ owner: PD.Text('host'), target: optional(target()) }),
      run: async (a: { owner: string; target?: TargetInput }) =>
        changed(
          m().highlight.unmark(
            a.owner,
            a.target === undefined ? undefined : read(ctx.targets as StructTargetReader, a.target),
          ),
          'Unmarked',
        ),
    },
  ] as StructCommand[];
}

/**
 * The one 3D highlight (plugin › Interaction › Channels): the channel of the highest priority, its atoms written to
 * the engine's highlight mark once a microtask however many changes came, and only when what wins changed (its kind,
 * name and version, and the scene's revision: a scene change redraws, an undo or a redo too). The comparison reads
 * numbers and names only; what a write makes is the engine's (the level's atoms, its marks).
 */
export class MarksWriter implements SettleSource {
  #scheduled = false;
  #disposed = false;
  /** What is drawn: 0 nothing, 1 the hover, 2 a commanded channel's atoms, 3 its node's part; its name, version, scene revision. */
  #kind = 0;
  #name = '';
  #version = -1;
  #scene = -1;
  /** The marks last drawn, and the scene's revision then */
  #marks: ReadonlyMap<string, readonly HighlightMark[]> | undefined = undefined;
  #marksScene = -1;
  /** The scene's revision (raised by every engine update). */
  scene = 0;
  /** One wrapper for the engine's call: it copies what it keeps. */
  readonly #repr: { loci: StructureElement.Loci; repr?: undefined } = { loci: undefined as never };
  readonly #other: { loci: Loci; repr?: undefined } = { loci: undefined as never };
  readonly #listeners = new Set<() => void>();
  readonly #offs: (() => void)[];
  readonly flush = () => this.#flush();
  readonly schedule = () => {
    if (this.#scheduled || this.#disposed) return;
    this.#scheduled = true;
    queueMicrotask(this.flush);
    this.#tell();
  };

  constructor(
    private readonly engine: PluginContext,
    private readonly models: Models,
    private readonly targets: StructTargetReader,
    private readonly channels: Readonly<Record<string, { readonly priority: number }>>,
  ) {
    this.#offs = [models.highlight.channels.listen(this.schedule), models.highlight.marks.listen(this.schedule)];
  }

  collect(out: PendingWork[]) {
    if (this.#scheduled) out.push({ kind: 'derived', label: 'highlight: marks' });
  }

  onChange(fn: () => void) {
    this.#listeners.add(fn);
    return () => {
      this.#listeners.delete(fn);
    };
  }

  dispose() {
    this.#disposed = true;
    for (const off of this.#offs) off();
    this.#listeners.clear();
  }

  /**
   * A view attached (again): its representations may carry a highlight from before (one cleared while detached reached
   * no canvas): cleared on the canvas, and what wins written again.
   */
  attached() {
    this.engine.canvas3d?.mark(EveryHighlight, MarkerAction.RemoveHighlight);
    this.engine.canvas3d?.mark(EveryHighlight, MarkerAction.UnmarkPrimary);
    this.engine.canvas3d?.mark(EveryHighlight, MarkerAction.UnmarkSecondary);
    this.engine.managers.interactivity?.lociHighlights.clearHighlights(true);
    this.engine.managers.interactivity?.lociHighlights.clearMarkTones(true);
    this.#kind = -1;
    this.#marks = undefined;
    this.schedule();
  }

  #priority(channel: string): number {
    return this.channels[channel]?.priority ?? 0;
  }

  #tell() {
    if (this.#listeners.size) for (const fn of this.#listeners) fn();
  }

  #flush() {
    this.#scheduled = false;
    if (this.#disposed) return;
    const { hover, highlight } = this.models;
    let kind = 0;
    let name = '';
    let top = -Infinity;
    if (hover.current.value) {
      kind = 1;
      top = this.#priority('hover');
    }
    if (highlight.own.size)
      for (const channel of highlight.own.keys()) {
        const p = this.#priority(channel);
        if (p > top) [kind, name, top] = [2, channel, p];
      }
    for (const channel of highlight.parts.keys()) {
      const p = this.#priority(channel);
      if (p > top) [kind, name, top] = [3, channel, p];
    }
    const version = kind === 1 ? hover.version : highlight.version;
    if (kind !== this.#kind || name !== this.#name || version !== this.#version || this.scene !== this.#scene) {
      this.#kind = kind;
      this.#name = name;
      this.#version = version;
      this.#scene = this.scene;
      this.#write(kind, name);
    }
    // the marks: their own bits, drawn while their owners have them, under the highlight (a hover over them)
    const marks = highlight.marks.value;
    if (marks !== this.#marks || this.scene !== this.#marksScene) {
      this.#marks = marks;
      this.#marksScene = this.scene;
      this.#writeMarks(marks);
    }
    this.#tell();
  }

  #writeMarks(marks: ReadonlyMap<string, readonly HighlightMark[]>) {
    const h = this.engine.managers.interactivity?.lociHighlights;
    if (!h) return;
    // every owner's marks in their tones (the look's `marking` tones; plugin › Interaction › Channels), resolved
    // first: the clear renders unless a mark follows (each renders), so a stale tone never stays when none resolves
    const drawn: [StructureElement.Loci, 'primary' | 'secondary'][] = [];
    for (const list of marks.values())
      for (const m of list)
        for (const loci of this.#resolve(m.target))
          if (!StructureElement.Loci.isEmpty(loci)) drawn.push([loci, m.tone]);
    h.clearMarkTones(drawn.length > 0);
    for (const [loci, tone] of drawn) this.#draw(h, loci, tone);
  }

  #write(kind: number, name: string) {
    const h = this.engine.managers.interactivity?.lociHighlights;
    if (!h) return;
    if (kind === 0) {
      h.clearHighlights();
      return;
    }
    h.clearHighlights(true);
    if (kind === 1) {
      const hover = this.models.hover;
      const other = hover.engineLoci;
      if (other) {
        // not atoms (a volume, a shape): lit as the engine gave it, its own kind's mark
        this.#other.loci = other;
        h.highlight(this.#other, false);
        return;
      }
      // Shift held: what a Shift+click would add, the span from the last pick (the selection's `extendSpan`)
      if (hover.shift.value && this.#extendPreview(h)) return;
      const pick = hover.pick;
      if (!pick) {
        // a given target: its atoms in every structure it reads in, as a channel's
        const t = hover.current.value?.target;
        if (t) this.#target(h, t);
        return;
      }
      // the pick as the engine gave it, its level the highlight's: the engine makes the level's atoms
      const level = engineGranularity(hover.pickLevel);
      if (h.props.granularity !== level) h.setProps({ granularity: level });
      this.#repr.loci = pick;
      h.highlight(this.#repr, true);
      return;
    }
    if (kind === 3) return this.#part(h, this.models.highlight.parts.get(name));
    const t = this.models.highlight.own.get(name);
    if (t) this.#target(h, t);
  }

  #kinds: Awaited<ReturnType<typeof loadKinds>> | undefined;

  /** A part of a node lit at the level a selection of it has: what Select on it would select. */
  #part(h: Highlights, part: NodePart | undefined) {
    const kind = part && (this.models.scene.get(part.node)?.kind as NodeKind | undefined);
    if (!part || !kind) return;
    if (!this.#kinds) {
      // the kinds' code comes with the first: drawn then, if it is what is lit still
      void loadKinds().then(
        (k) => {
          this.#kinds = k;
          this.#kind = -1;
          this.schedule();
        },
        () => {},
      );
      return;
    }
    const { selection } = this.models as { selection?: { levels: { value: SelectionLevels } } };
    const level = (selection?.levels.value ?? defaultLevels('residue'))[kind];
    let loci: Loci | undefined;
    try {
      loci = this.#kinds.KindAdapters[kind]?.fromInput(part, nodeData(this.engine, part.node, kind), level);
    } catch {
      return; // an index the data has no more
    }
    if (!loci) return;
    this.#other.loci = loci;
    h.highlight(this.#other, false);
  }

  /** The Shift preview drawn: the span from the selection's last pick to the hovered atoms; false when there is none. */
  #extendPreview(h: Highlights): boolean {
    const selection = (this.models as { selection?: StructSelectionModel }).selection;
    const loci = selection && this.models.hover.loci();
    if (!loci) return false;
    const ref = structureRef(this.engine, loci.structure);
    if (ref === undefined) return false;
    this.#draw(h, selection.extendSpan(ref, loci));
    return true;
  }

  #target(h: Highlights, t: Target) {
    for (const loci of this.#resolve(t)) this.#draw(h, loci);
  }

  #resolve(t: Target): Iterable<StructureElement.Loci> {
    let r: LociResolution;
    try {
      r = this.targets.resolveLoci(t);
    } catch {
      return [];
    }
    return r.loci.values();
  }

  #draw(h: Highlights, loci: StructureElement.Loci, tone?: 'primary' | 'secondary') {
    this.#repr.loci = loci;
    if (tone) h.markTone(this.#repr, tone, false);
    else h.highlight(this.#repr, false);
  }
}

type Highlights = PluginContext['managers']['interactivity']['lociHighlights'];

const EveryHighlight = { loci: EveryLoci };

export const Hover: StructFeature = {
  id: 'hover',
  title: 'Hover and highlight',
  labels: CoreLabels,
  models(ctx) {
    const config = ctx.config.interaction;
    // the providers' budget timed on the clock port (plugin › Interaction › Labels): a test's manual clock bounds nothing
    const labels = new LabelRegistry(
      [...ctx.labels, engineLabels(ctx.engine)],
      config.labels,
      (issue) => ctx.report(issue),
      () => ctx.clock.now(),
    );
    const hover = new HoverModel({
      engine: ctx.engine,
      targets: ctx.targets as StructTargetReader,
      labels,
      // the picking level is one, as v5's: the selection's (the toolbar's) when composed, else the hover's own
      // (plugin › Interaction › Granularity); read a move, a field read
      granularity: () => pickingLevel(ctx.models, config.granularity.hover),
      numbering: ctx.config.targets.numbering,
      viewId: ctx.config.views.defaultId,
    });
    const highlight = new HighlightModel(hover);
    hover.onChange = () => highlight.hoverChanged();
    return { hover, highlight };
  },
  commands: hoverCommands,
  init(ctx) {
    const models = ctx.models as unknown as Models;
    const registration = ctx.input.registerHover(
      {
        hover: (e) => models.hover.fromEngine(e),
        labelOf: (target: Target, surface: InteractionSurface) => models.hover.labelOf(target, surface),
      },
      'hover',
    );
    models.hover.events = registration;
    const writer = new MarksWriter(
      ctx.engine,
      models,
      ctx.targets as StructTargetReader,
      ctx.config.interaction.channels,
    );
    models.highlight.writer = writer;
    const offSettle = ctx.settle.add(writer);
    let views = ctx.views.value.length;
    const offViews = ctx.views.listen((list) => {
      if (list.length > views) writer.attached();
      views = list.length;
    });
    // the structures changed (one went, another entry came under its ref, an undo, a redo): what names one no longer
    // there leaves, exact atoms are found again by name (plugin › Selection, Structures change), and the 3D is redrawn
    const cells = ctx.engine.state.data.cells;
    const follow = followStructures(
      (ref) => ctx.models.scene.structureData(ref),
      (other, move) => {
        const has = (ref: string) => cells.has(ref) && !other.has(ref);
        models.hover.sync(has, move);
        models.highlight.sync(has, move);
      },
    );
    const offData = ctx.engineData.listen((change) => {
      follow(change);
      writer.scene++;
      if (
        models.hover.current.value ||
        models.highlight.own.size ||
        models.highlight.parts.size ||
        models.highlight.marks.value.size
      )
        writer.schedule();
    });
    return () => {
      offViews();
      offData();
      offSettle();
      writer.dispose();
      models.highlight.writer = undefined;
      registration?.dispose();
      models.hover.dispose();
    };
  },
};
