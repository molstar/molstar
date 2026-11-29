/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.canvas` (plugin › Canvas › Look and device): the look per view (the document's: committed by
// `canvas.set`, undone, saved as the session's `look` per view) and the background shown over it (a view effect: never
// saved, no undo step). A second view starts with a copy of the first's look.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import { type CanvasLook, type MarkTones, markTonesOf } from './look.js';

/** The selection's mark drawn over the look's (plugin › Selection › Marks): never saved, no undo step. */
export interface ShownMark {
  readonly selectColor: number;
  readonly selectEdgeColor: number;
  readonly selectStrength: number;
}

interface ViewLook {
  readonly look: State<CanvasLook>;
  /** The look's mark tones, moved only when they change. */
  readonly tones: State<MarkTones>;
  readonly shown: State<number | undefined>;
  /** A person set the look's background (any color: white chosen on purpose too). */
  readonly backgroundSet: State<boolean>;
}

export class CanvasModel {
  private readonly views = new Map<string, ViewLook>();
  private _revision = 0;
  /** The selection's mark over the main view's look, none: the look's own (the selection feature's reaction). */
  readonly shownMark = new State<ShownMark | undefined>(undefined);

  constructor(
    private readonly initial: () => CanvasLook,
    private readonly defaultView = 'main',
  ) {}

  private of(id = this.defaultView): ViewLook {
    let v = this.views.get(id);
    if (!v) {
      const first = this.views.values().next().value as ViewLook | undefined;
      const look = first ? first.look.value : this.initial();
      v = {
        look: new State(look),
        tones: new State(markTonesOf(look)),
        shown: new State<number | undefined>(undefined),
        backgroundSet: new State(first ? first.backgroundSet.value : false),
      };
      this.views.set(id, v);
    }
    return v;
  }

  /** The look a view starts with (`config.canvas.lookDefaults`): what a person's change differs from. */
  defaults(): CanvasLook {
    return this.initial();
  }

  /** The look of view `id` (default the main one): `StructView.canvas`. */
  look(id?: string): ReadonlyState<CanvasLook> {
    return this.of(id).look.asReadonly;
  }

  /**
   * View `id`'s mark tones (the look's `marking.markPrimaryColor`, `markSecondaryColor`; plugin › Interaction ›
   * Channels): what the PAE plot and the band read, told only when a tone changes.
   */
  markTones(id?: string): ReadonlyState<MarkTones> {
    return this.of(id).tones.asReadonly;
  }

  /** The background drawn over the look's own (`canvas.set-shown-background`), none when the look's shows. */
  shownBackground(id?: string): ReadonlyState<number | undefined> {
    return this.of(id).shown.asReadonly;
  }

  /**
   * Whether a person set view `id`'s background (`canvas.set` of origin `person` with a background color): what the
   * background behavior keeps; a look restored (undo, redo, a session) says it by its color (the defaults' is unset).
   */
  backgroundSet(id?: string): ReadonlyState<boolean> {
    return this.of(id).backgroundSet.asReadonly;
  }

  /** @internal `canvas.set`'s: a person's background edit. */
  markBackgroundSet(id: string | undefined, set: boolean) {
    this.of(id).backgroundSet.set(set);
  }

  /** Raised by every change of a look: the checkpoint's level (plugin › History › Checkpoint). */
  get revision() {
    return this._revision;
  }

  setLook(id: string | undefined, look: CanvasLook) {
    const v = this.of(id);
    if (v.look.value === look) return;
    this._revision += 1;
    v.look.set(look);
    const t = markTonesOf(look);
    if (t.primary !== v.tones.value.primary || t.secondary !== v.tones.value.secondary) v.tones.set(t);
  }

  setShown(id: string | undefined, color: number | undefined) {
    this.of(id).shown.set(color);
  }

  /** Every view's look, by id: what the checkpoint and the session keep. */
  all(): Readonly<Record<string, CanvasLook>> {
    const out: Record<string, CanvasLook> = {};
    for (const [id, v] of this.views) out[id] = v.look.value;
    if (!this.views.size) out[this.defaultView] = this.of().look.value;
    return out;
  }

  restore(looks: Readonly<Record<string, CanvasLook>>) {
    const standard = this.initial().background.color;
    for (const [id, look] of Object.entries(looks)) {
      this.setLook(id, look);
      this.markBackgroundSet(id, look.background.color !== standard);
    }
  }
}
