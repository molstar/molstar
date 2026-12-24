/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `plugin.models.canvas` (plugin › Canvas › Look and device): the look per view (the document's: committed by
// `canvas.set`, undone, saved as the session's `look` per view) and the background shown over it (a view effect: never
// saved, no undo step). A second view starts with a copy of the first's look.

import type { BackendChoice, CanvasBackend } from './backend.js';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Transaction, Transactions, TxSent } from '@molstar/ui/commands/transactions';
import { atDotted, overlay, withDotted } from '../../models/overlay.js';
import { type HelperRaise, NoRaise } from './helper-place.js';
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
  /** The optional passes its context composes (`Canvas3DContext.Attribs.passes`), by kind (`illumination`…). */
  readonly passes: readonly string[];
  /** Why the device cannot draw a feature (`getUnsupportedReasons`), by effect id or pass kind; drawn ones absent. */
  readonly unsupported: Readonly<Record<string, string>>;
  /**
   * The order of the output chain's effects the canvas lists (`postprocessing.priority`, the engine's param: a field
   * per effect, its own order by default); none where it lists no effect of the chain.
   */
  readonly order?: PD.Any;
  /** The display range in effect, said as the engine says it (`describeDisplayRange`: `HDR: on (this screen)`…). */
  readonly displayRange: string;
  /** The effects and passes on their way (a lazy part first needed), by id: listed, not drawn yet. */
  readonly loading?: readonly string[];
  /** Why an effect or pass that is asked for could not be loaded, by id: listed, not drawn. */
  readonly failed?: Readonly<Record<string, string>>;
  /** What the device's Backend setting offers here: the composition's backends (plugin › Canvas › Backends). */
  readonly backends?: readonly BackendChoice[];
}

/** What a look's edit runs its command through. */
interface LookCommands {
  run(id: string, args: object, options: object): Promise<TxSent>;
}

/** The look's item a theme's color may be shown over: its edit's base is what is shown (`#backgroundEdit`). */
const BackgroundColor = 'background.color';

/** The background as a person edits it: the color shown, and whether it is theirs (`backgroundSet`). */
interface Background {
  readonly color: unknown;
  readonly own: boolean;
}

interface ViewLook {
  /**
   * It always says whose its background is (`background.own`): what a checkpoint takes is this very look, so a restore
   * of a look nothing changed since writes nothing to the canvas.
   */
  readonly look: State<CanvasLook>;
  /** Committed ⊕ pending (plugin › Models › Overlay): made at the first read once the transactions are set. */
  composed?: ReadonlyState<CanvasLook>;
  /** The look's mark tones, moved only when they change. */
  readonly tones: State<MarkTones>;
  readonly shown: State<number | undefined>;
  /** A person set the look's background (any color: white chosen on purpose too). */
  readonly backgroundSet: State<boolean>;
}

/** `look` saying whose its background is: itself when it says so already. */
function owned(look: CanvasLook, own: boolean): CanvasLook {
  return look.background.own === own ? look : { ...look, background: { ...look.background, own } };
}

export class CanvasModel {
  private readonly views = new Map<string, ViewLook>();
  private _revision = 0;
  /** The selection's mark over the main view's look, none: the look's own (the selection feature's reaction). */
  readonly shownMark = new State<ShownMark | undefined>(undefined);
  readonly #styles = new State<readonly BackgroundStyle[]>([]);
  readonly #drawn = new State<CanvasDrawn | undefined>(undefined);
  readonly #raise = new State<HelperRaise>(NoRaise);
  /**
   * How far up the main view draws the camera's helper from the canvas's bottom edge (plugin › Canvas › Look and device):
   * what lies over the canvas there says it. No setting, never saved, not in an image.
   */
  readonly helperRaise: ReadonlyState<HelperRaise> = this.#raise.asReadonly;

  constructor(
    private readonly initial: () => CanvasLook,
    private readonly defaultView = 'main',
    /** The graphics backends a page's canvas may be made with, in the order tried (plugin › Canvas › Backends). */
    readonly backends: readonly CanvasBackend[] = [],
  ) {}

  #ready: (look: CanvasLook, image: boolean) => Promise<void> = async () => {};

  /** @internal The canvas feature's: how its lazy parts are waited for (`ready`). */
  setReady(ready: (look: CanvasLook, image: boolean) => Promise<void>) {
    this.#ready = ready;
  }

  /**
   * @internal Resolves once every lazy canvas part `look` (default the main view's) draws with is loaded, for an image
   * with what every image needs; rejects with `struct.canvas.part-failed` (plugin › Canvas › Parts).
   */
  ready(options: { readonly look?: CanvasLook; readonly image?: boolean } = {}): Promise<void> {
    return this.#ready(options.look ?? this.of().look.value, !!options.image);
  }

  setHelperRaise(raise: HelperRaise): void {
    const now = this.#raise.value;
    if (now.left !== raise.left || now.middle !== raise.middle || now.right !== raise.right) this.#raise.set(raise);
  }

  private of(id = this.defaultView): ViewLook {
    let v = this.views.get(id);
    if (!v) {
      const first = this.views.values().next().value as ViewLook | undefined;
      const own = first ? first.backgroundSet.value : false;
      const look = owned(first ? first.look.value : this.initial(), own);
      v = {
        look: new State(look),
        tones: new State(markTonesOf(look)),
        shown: new State<number | undefined>(undefined),
        backgroundSet: new State(own),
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
      const path = key.slice(key.indexOf('/') + 1);
      const v = path === BackgroundColor ? (value as Background).color : value;
      return withDotted(look, path.split('.'), v) as CanvasLook;
    });
    return v.composed;
  }

  /** The look the engine draws and a checkpoint keeps: no edit laid over. */
  committedLook(id?: string): ReadonlyState<CanvasLook> {
    return this.of(id).look.asReadonly;
  }

  #transactions: Transactions | undefined;
  #commands: (() => LookCommands) | undefined;

  /** The transactions and commands a look's edit runs through (set once by the feature). */
  attach(transactions: Transactions, commands: () => LookCommands) {
    this.#transactions = transactions;
    this.#commands = commands;
  }

  /**
   * A look item's edit (ui commands §4.8): `look:<view>/<section>.<item>`, sent as `canvas.set { view, look: patch }`
   * with the transaction's gesture (it coalesces: a drag is one step). The background's color is edited from the one
   * shown (`#backgroundEdit`).
   */
  edit(view: string | undefined, path: string): Transaction<unknown> {
    const t = this.#transactions;
    const commands = this.#commands;
    if (!t || !commands) throw new Error('The canvas model has no transactions');
    const id = view ?? this.defaultView;
    if (path === BackgroundColor) return this.#backgroundEdit(id, t, commands);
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
   * The background color's edit: from the color shown (the theme's over a look's no person set), and whether it is the
   * person's is part of the value. So the look's own color picked while the theme's shows is a change (black in a light
   * theme), as is the theme's own picked on purpose; cancelled, the background is the theme's again.
   */
  #backgroundEdit(id: string, t: Transactions, commands: () => LookCommands): Transaction<unknown> {
    const v = this.of(id);
    const before = v.look.value.background.color;
    const tx = t.begin<Background>({
      key: `look:${id}/${BackgroundColor}`,
      read: derive([v.look, v.shown, v.backgroundSet], (look, shown, own): Background => {
        return { color: own ? look.background.color : (shown ?? look.background.color), own };
      }),
      equals: (a, b) => a.own === b.own && Object.is(a.color, b.color),
      label: 'Look',
      send: async ({ color, own }, { gesture }) => {
        // not the person's: a cancel's put-back, the look's own color under the theme's
        const look = { background: { color: own ? color : before, own } };
        return commands().run('canvas.set', { view: id, look }, { gesture });
      },
    });
    return {
      get key() {
        return tx.key;
      },
      get gesture() {
        return tx.gesture;
      },
      get base() {
        return tx.base.color;
      },
      get value() {
        return tx.value.color;
      },
      get committed() {
        return tx.committed.color;
      },
      get phase() {
        return tx.phase;
      },
      update: (color) => tx.update({ color, own: true }),
      commit: () => tx.commit(),
      cancel: (reason) => tx.cancel(reason),
      outcome: tx.outcome,
    };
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
   * background behavior keeps, undone, redone and saved with the look (`background.own`); a look restored without it (an
   * older session's) says it by its color (the defaults' is unset).
   */
  backgroundSet(id?: string): ReadonlyState<boolean> {
    return this.of(id).backgroundSet.asReadonly;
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

  setLook(id: string | undefined, next: CanvasLook) {
    const v = this.of(id);
    // a look that does not say whose its background is (an engine props object's) leaves it as it was
    const own = next.background.own ?? v.backgroundSet.value;
    const look = owned(next, own);
    if (v.look.value === look) return;
    this._revision += 1;
    v.backgroundSet.set(own);
    v.look.set(look);
    const t = markTonesOf(look);
    if (t.primary !== v.tones.value.primary || t.secondary !== v.tones.value.secondary) v.tones.set(t);
  }

  setShown(id: string | undefined, color: number | undefined) {
    this.of(id).shown.set(color);
  }

  /** Every view's look, by id, each saying whose its background is: what the checkpoint and the session keep. */
  all(): Readonly<Record<string, CanvasLook>> {
    if (!this.views.size) this.of();
    const out: Record<string, CanvasLook> = {};
    for (const [id, v] of this.views) out[id] = v.look.value;
    return out;
  }

  restore(looks: Readonly<Record<string, CanvasLook>>) {
    const standard = this.initial().background.color;
    for (const [id, look] of Object.entries(looks))
      this.setLook(id, owned(look, look.background.own ?? look.background.color !== standard));
  }
}
