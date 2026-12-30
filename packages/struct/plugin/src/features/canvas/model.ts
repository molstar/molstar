/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// `plugin.models.canvas` (plugin › Canvas › Look and device): the look per view (the document's: committed by
// `canvas.set`, undone, saved as the session's `look` per view) and the background shown over it (a view effect: never
// saved, no undo step). A second view starts with a copy of the first's look.

import type { BackendChoice, CanvasBackend } from './backend.js';
import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3DProps } from '@molstar/graphics/canvas3d/canvas3d-params';
import type { Transaction, Transactions, TxSent } from '@molstar/ui/commands/transactions';
import {
  type CanvasImageOwners,
  type CanvasImages,
  type CanvasOwner,
  lookImages,
} from '../../security/canvas-owner.js';
import type { ReadScope } from '../../security/policy.js';
import { atDotted, overlay, withDotted } from '../../models/overlay.js';
import { type HelperRaise, NoRaise } from './helper-place.js';
import { type CanvasLook, type MarkTones, markTonesOf, type ShownLook, withShown } from './look.js';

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
  /** The page's color over the look's background. */
  readonly shown: State<number | undefined>;
  /** A reader's own over both (`canvas.set-shown-look`). */
  readonly over: State<ShownLook>;
  /** The background that shows over the look's: the reader's, else the page's. */
  readonly behind: ReadonlyState<number | undefined>;
  /** The look with the reader's over it. */
  readonly drawn: ReadonlyState<CanvasLook>;
  /** A person set the look's background (any color: white chosen on purpose too). */
  readonly backgroundSet: State<boolean>;
  /** The same, or a document says it. */
  isBackgroundSaid?: ReadonlyState<boolean>;
}

/** The defaults' own images: the host's. */
export const HostScope: ReadScope = { origin: 'host' };
const HostOwners: CanvasImageOwners = { background: HostScope, light: HostScope };

/** `look` saying whose its background is: itself when it says so already. */
function owned(look: CanvasLook, own: boolean): CanvasLook {
  return look.background.own === own ? look : { ...look, background: { ...look.background, own } };
}

export class CanvasModel {
  private readonly views = new Map<string, ViewLook>();
  private _revision = 0;
  /** The selection's mark over the main view's look, none: the look's own (the selection feature's reaction). */
  readonly shownMark = new State<ShownMark | undefined>(undefined);
  /** A document of the scene says the main view's background (the MolViewSpec feature's). */
  readonly documentBackground = new State(false);
  readonly #styles = new State<readonly BackgroundStyle[]>([]);
  readonly #drawn = new State<CanvasDrawn | undefined>(undefined);
  readonly #raise = new State<HelperRaise>(NoRaise);
  /**
   * How far up the main view draws the camera's axes from the canvas's bottom edge (plugin › Canvas › Look and device):
   * what lies over the canvas there says it. No setting, never saved, not in an image.
   */
  readonly helperRaise: ReadonlyState<HelperRaise> = this.#raise.asReadonly;
  readonly #scales = new State(0);
  /**
   * Whether the page shows the main view's scale (`showScaleOnPage`): the canvas's own line is not drawn then, whatever
   * its setting. No setting, never saved: the canvas's props and an image have the line as it was asked for.
   */
  readonly scaleOnPage: ReadonlyState<boolean> = derive(this.#scales, (n) => n > 0);

  constructor(
    private readonly initial: () => CanvasLook,
    private readonly defaultView = 'main',
    /** The graphics backends a page's canvas may be made with, in the order tried (plugin › Canvas › Backends). */
    readonly backends: readonly CanvasBackend[] = [],
    /** Whose the images of the background and of the light are (plugin › Security › The canvas's images). */
    private readonly owner?: CanvasOwner,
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
    return this.#ready(options.look ?? this.of().drawn.value, !!options.image);
  }

  #lookProps: () => Canvas3DProps | undefined = () => undefined;

  /** @internal The canvas feature's. */
  setLookProps(props: () => Canvas3DProps | undefined) {
    this.#lookProps = props;
  }

  /**
   * @internal The canvas's props without what a reader has over the look, for a document made from them; none: the
   * canvas's own are that.
   */
  lookProps(): Canvas3DProps | undefined {
    return this.#lookProps();
  }

  readonly #waits = new State(false);
  /**
   * A reader's own illumination waits: what plays (a step's animation, a scene that spins) moves the scene each frame, which starts the
   * light anew and would show its first, grainy round for as long as it plays. A story's own is its author's, and stays.
   */
  readonly illuminationWaits: ReadonlyState<boolean> = this.#waits.asReadonly;

  /** @internal The canvas feature's. */
  setIlluminationWaits(waits: boolean) {
    this.#waits.set(waits);
  }

  #refining: () => { readonly done: number; readonly total: number } | undefined = () => undefined;

  /** @internal The canvas feature's. */
  setRefining(refining: () => { readonly done: number; readonly total: number } | undefined) {
    this.#refining = refining;
  }

  /**
   * How far the picture that accumulates over frames has come (illumination's iterations, temporal samples); none where
   * none does. Read by whoever shows it, at its own rate: it changes every frame.
   */
  refining(): { readonly done: number; readonly total: number } | undefined {
    return this.#refining();
  }

  setHelperRaise(raise: HelperRaise): void {
    const now = this.#raise.value;
    if (now.left !== raise.left || now.middle !== raise.middle || now.right !== raise.right) this.#raise.set(raise);
  }

  /** A scale of the page's own shows while this holds (a `ScaleBar` over `camera.perPixel`): returns its undo. */
  showScaleOnPage(): () => void {
    this.#scales.set(this.#scales.value + 1);
    let held = true;
    return () => {
      if (held) this.#scales.set(this.#scales.value - 1);
      held = false;
    };
  }

  private of(id = this.defaultView): ViewLook {
    let v = this.views.get(id);
    if (!v) {
      const first = this.views.values().next().value as ViewLook | undefined;
      const own = first ? first.backgroundSet.value : false;
      const look = owned(first ? first.look.value : this.initial(), own);
      const state = new State(look);
      const shown = new State<number | undefined>(undefined);
      const over = new State<ShownLook>({});
      v = {
        look: state,
        tones: new State(markTonesOf(look)),
        shown,
        over,
        behind: derive([shown, over], (page, o) => o.background ?? page),
        drawn: derive([state, over], (l, o) => withShown(l, o)),
        backgroundSet: new State(own),
      };
      this.views.set(id, v);
      if (!first) this.owner?.show(lookImages(look), HostOwners);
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
      send: (value, { gesture, signal }) =>
        commands().run('canvas.set', { view: id, look: withDotted({}, steps, value) }, { gesture, signal }),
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
      read: derive([v.look, v.behind, v.backgroundSet], (look, shown, own): Background => {
        return { color: own ? look.background.color : (shown ?? look.background.color), own };
      }),
      equals: (a, b) => a.own === b.own && Object.is(a.color, b.color),
      label: 'Look',
      send: async ({ color, own }, { gesture, signal }) => {
        // not the person's: a cancel's put-back, the look's own color under the theme's
        const look = { background: { color: own ? color : before, own } };
        return commands().run('canvas.set', { view: id, look }, { gesture, signal });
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

  /**
   * The background drawn over the look's own (`canvas.set-shown-look`'s, else `canvas.set-shown-background`'s), none
   * when the look's shows.
   */
  shownBackground(id?: string): ReadonlyState<number | undefined> {
    return this.of(id).behind;
  }

  /** The page's own of these (`canvas.set-shown-background`), whether or not a reader's is over it. */
  pageBackground(id?: string): ReadonlyState<number | undefined> {
    return this.of(id).shown.asReadonly;
  }

  /** What a reader has over the look (`canvas.set-shown-look`): never saved, no undo step, kept from step to step. */
  shownLook(id?: string): ReadonlyState<ShownLook> {
    return this.of(id).over.asReadonly;
  }

  /** The committed look with the reader's over it: what the canvas draws and an image is made of. */
  drawnLook(id?: string): ReadonlyState<CanvasLook> {
    return this.of(id).drawn;
  }

  /**
   * Whether view `id`'s background is somebody's: a person set it (`canvas.set` of origin `person` with a background
   * color), or a document of the scene says it, any color. What the background behavior and a page's color keep. A
   * person's is undone, redone and saved with the look (`background.own`); a look restored without it (an older
   * session's) says it by its color (the defaults' is unset).
   */
  backgroundSet(id = this.defaultView): ReadonlyState<boolean> {
    const v = this.of(id);
    if (id !== this.defaultView) return v.backgroundSet.asReadonly;
    v.isBackgroundSaid ??= derive([v.backgroundSet, this.documentBackground], (own, said) => own || said);
    return v.isBackgroundSaid;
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

  #readAgain = false;
  /** @internal Whether an image of the canvas is to be read again though its address is the same; asked once. */
  takeReadAgain(): boolean {
    const is = this.#readAgain;
    this.#readAgain = false;
    return is;
  }

  /**
   * A command's look: whose its images are, `named` those it names (plugin › Security › The canvas's images). Whether
   * it takes one over. `from`: those its gesture began with, whose addresses keep their owners as they come back.
   */
  names(
    id: string | undefined,
    next: CanvasLook,
    named: Partial<Record<keyof CanvasImages, unknown>>,
    from?: CanvasImages,
  ): boolean {
    const v = this.of(id);
    if (v !== this.of() || !this.owner) return false;
    const isTaken = this.owner.editAll(lookImages(next), lookImages(v.look.value), named, from);
    this.#readAgain ||= isTaken;
    return isTaken;
  }

  /** `by`: whose its images are, where nobody is known (`CanvasOwner.show`). */
  setLook(id: string | undefined, next: CanvasLook, by?: CanvasImageOwners) {
    const v = this.of(id);
    // a look that does not say whose its background is (an engine props object's) leaves it as it was
    const own = next.background.own ?? v.backgroundSet.value;
    const look = owned(next, own);
    if (v.look.value === look) return;
    this._revision += 1;
    v.backgroundSet.set(own);
    if (v === this.of()) this.owner?.show(lookImages(look), by);
    v.look.set(look);
    const t = markTonesOf(look);
    if (t.primary !== v.tones.value.primary || t.secondary !== v.tones.value.secondary) v.tones.set(t);
  }

  setShown(id: string | undefined, color: number | undefined) {
    this.of(id).shown.set(color);
  }

  setShownLook(id: string | undefined, over: ShownLook) {
    this.of(id).over.set(over);
  }

  /** Every view's look, by id, each saying whose its background is: what the checkpoint and the session keep. */
  all(): Readonly<Record<string, CanvasLook>> {
    if (!this.views.size) this.of();
    const out: Record<string, CanvasLook> = {};
    for (const [id, v] of this.views) out[id] = v.look.value;
    return out;
  }

  restore(looks: Readonly<Record<string, CanvasLook>>, by?: CanvasImageOwners) {
    const standard = this.initial().background.color;
    for (const [id, look] of Object.entries(looks))
      this.setLook(id, owned(look, look.background.own ?? look.background.color !== standard), by);
  }
}
