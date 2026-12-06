/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.canvas` (plugin › Canvas › Look and device): the look per view (the document's: committed by
// `canvas.set`, undone, saved as the session's `look` per view) and the background shown over it (a view effect: never
// saved, no undo step). A second view starts with a copy of the first's look.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Transaction, Transactions, TxSent } from '@molstar/ui/commands/transactions';
import { atDotted, overlay, withDotted } from '../../models/overlay.js';
import { type CanvasLook, type MarkTones, markTonesOf } from './look.js';

/**
 * A background style offered beside the background's own params (plugin › Canvas › Background styles): a named value
 * of the look's `background.style` (an image, a skybox: its files loaded by the engine only when it is drawn).
 */
export interface BackgroundStyle {
  readonly id: string;
  readonly label: string;
  readonly style: CanvasLook['background']['style'];
}

/** The selection's mark drawn over the look's (plugin › Selection › Marks): never saved, no undo step. */
export interface ShownMark {
  readonly selectColor: number;
  readonly selectEdgeColor: number;
  readonly selectStrength: number;
}

/**
 * What the main view's canvas draws (plugin › Canvas › Look and device): the effects it lists and the optional
 * passes its context composes (the canvas's own, never the engine's lists), what this device cannot draw of them, and
 * the display range in effect. A view's settings hide what is not composed and disable what cannot be drawn.
 */
export interface CanvasDrawn {
  /** The effects the canvas lists (`Canvas3D.effects`), by id (its key in the canvas's post-processing props). */
  readonly effects: readonly string[];
  /** The optional passes its context composes (`Canvas3DContext.Attribs.passes`), by kind (`illumination`, `volume`…). */
  readonly passes: readonly string[];
  /** Why the device cannot draw a feature (`getUnsupportedReasons`), by effect id or pass kind; drawn ones absent. */
  readonly unsupported: Readonly<Record<string, string>>;
  /**
   * The order of the output chain's effects the canvas lists (`postprocessing.priority`, the engine's param: a field per
   * effect, its own order by default); none where it lists no effect of the chain.
   */
  readonly order?: PD.Any;
  /** The display range in effect, said as the engine says it (`describeDisplayRange`: `HDR: on (this screen)`…). */
  readonly displayRange: string;
}

interface ViewLook {
  readonly look: State<CanvasLook>;
  /** Committed ⊕ pending (plugin › Models › Overlay): made at the first read once the transactions are set. */
  composed?: ReadonlyState<CanvasLook>;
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
  readonly #styles = new State<readonly BackgroundStyle[]>([]);
  readonly #drawn = new State<CanvasDrawn | undefined>(undefined);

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

  /**
   * The look of view `id` (default the main one): `StructView.canvas`, committed ⊕ pending (an open edit of a look's
   * item, `look:<view>/<section>.<item>`, laid over: plugin › Models › Overlay).
   */
  look(id?: string): ReadonlyState<CanvasLook> {
    const v = this.of(id);
    const t = this.#transactions;
    if (!t) return v.look.asReadonly;
    v.composed ??= overlay(v.look.asReadonly, t, `look:${id ?? this.defaultView}/`, (look, key, value) => {
      const path = key.slice(key.indexOf('/') + 1).split('.');
      return withDotted(look, path, value) as CanvasLook;
    });
    return v.composed;
  }

  /** The look the engine draws and a checkpoint keeps: no edit laid over. */
  committedLook(id?: string): ReadonlyState<CanvasLook> {
    return this.of(id).look.asReadonly;
  }

  #transactions: Transactions | undefined;
  #commands: (() => { run(id: string, args: object, options: object): Promise<TxSent> }) | undefined;

  /** The transactions and commands a look's edit runs through (set once by the feature). */
  attach(transactions: Transactions, commands: () => { run(id: string, args: object, o: object): Promise<TxSent> }) {
    this.#transactions = transactions;
    this.#commands = commands;
  }

  /**
   * A look item's edit (ui commands §4.8): `look:<view>/<section>.<item>`, sent as `canvas.set { view, look: patch }`
   * with the transaction's gesture (it coalesces: a drag is one step).
   */
  edit(view: string | undefined, path: string): Transaction<unknown> {
    const t = this.#transactions;
    const commands = this.#commands;
    if (!t || !commands) throw new Error('The canvas model has no transactions');
    const id = view ?? this.defaultView;
    const steps = path.split('.');
    return t.begin<unknown>({
      key: `look:${id}/${path}`,
      read: derive(this.of(id).look, (look) => atDotted(look, steps)),
      label: 'Look',
      send: (value, { gesture }) =>
        commands().run('canvas.set', { view: id, look: withDotted({}, steps, value) }, { gesture }),
    });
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

  /** The background styles offered (plugin › Canvas › Background styles), in registration order. */
  get backgroundStyles(): ReadonlyState<readonly BackgroundStyle[]> {
    return this.#styles.asReadonly;
  }

  /**
   * Offers background styles (an extension's registry entries: its `init`); a style of an id offered already is
   * refused. Returns their removal.
   */
  addBackgroundStyles(styles: readonly BackgroundStyle[]): () => void {
    const have = new Set(this.#styles.value.map((s) => s.id));
    const dup = styles.find((s) => have.has(s.id));
    if (dup) throw new Error(`A background style '${dup.id}' is offered already`);
    this.#styles.set([...this.#styles.value, ...styles]);
    return () => this.#styles.set(this.#styles.value.filter((s) => !styles.includes(s)));
  }

  /** What the main view's canvas draws; none while no view is attached (plugin › Canvas › Look and device). */
  get drawn(): ReadonlyState<CanvasDrawn | undefined> {
    return this.#drawn.asReadonly;
  }

  /** @internal The canvas feature's: what the attached canvas draws, told when it changes. */
  setDrawn(drawn: CanvasDrawn | undefined) {
    // the order param as JSON: its fields' labels, defaults and descriptions (its `hideIf` is the engine's, the same)
    if (JSON.stringify(drawn) === JSON.stringify(this.#drawn.value)) return;
    this.#drawn.set(drawn);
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
