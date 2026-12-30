/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A scene in a page (viewer › Hosts › A scene in a page): `mount(element, document)` over the canvas alone, updated with
// the whole document again. Its own entry (`@molstar/struct-viewer/mount`), with nothing of the viewer's UI.

import type { ReadonlyState } from '@molstar/core/reactive';
import {
  type CanvasHost,
  type ClickEvent,
  codedError,
  type HoverEvent,
  importWords,
  typesAddress,
  type Place,
  type PlaceComponent,
  type DescribeOptions,
  type StructPlugin,
  type StructPluginSpec,
  type Where,
} from '@molstar/struct-plugin';
import type { AtomRow, ResidueRow } from '@molstar/struct-plugin/extension';
import {
  drawnFrame,
  holdFrames,
  MolViewSpec,
  type MvsScene,
  type ReadAs,
  type Scene,
  ScenePluginSpec,
  type SceneSpec,
  type ViewIssue,
  type ViewResult,
} from '@molstar/struct-plugin/mvs';
import { holderOf, holdElement, markElement, type MolstarElement } from '@molstar/seq-viewer/sequence-call';
import {
  type CanvasBackground,
  createStructCanvas,
  failed,
  type StructCanvas,
  type Tooltip,
  type TooltipEvent,
} from './canvas.js';
import { checkTooltip } from './canvas-tooltip.js';
import { firstTouch, pageConfig, pageScrolls } from './mount-input.js';
import { nameCanvas, pageKeys } from './page-keys.js';
import { followBehind } from './page-background.js';
import { any, boolean, checkShape, choice, fields, isPlain, string } from './shape.js';

// one import for a page: what says a scene beside what shows it
export { createMVSBuilder } from '@molstar/mvs-builder/tree/mvs/mvs-builder';
export { MolViewSpec, mvs } from '@molstar/struct-plugin/mvs';
export type {
  AtomRow,
  MvsScene,
  Place,
  PlaceComponent,
  ReadAs,
  ResidueRow,
  Tooltip,
  TooltipEvent,
  ViewIssue,
  ViewResult,
};

/**
 * Whose reads the addresses in a scene are. `file`: anybody's, the page's own folder and public `https:`. `host`: the
 * page wrote it, and may name anything it could read itself.
 */
export type SceneReads = 'file' | ReadAs;

/** What a mount is given last, beside its scene. */
export interface MountOptions {
  /** What the page says of every scene of this view. Default `file`; a scene from elsewhere: `update`'s own `readAs`. */
  readonly readAs?: SceneReads;
  /** `url`: the scene's address came with the page's (a visitor's link), so it is read as one. Default `host`. */
  readonly origin?: 'host' | 'url';
  /** Each problem said in the console as it comes (`true`), none at all (`false`). Default: the first one, once a page. */
  readonly guide?: boolean;
  /** What the picture is, for who cannot see it. */
  readonly name?: string;
  /**
   * Behind the picture: a color, one of the page's own (`var(--…)`), or `transparent`. Default the color the page paints
   * there. Either is followed as the page changes it (its dark theme). A scene's own background shows instead.
   */
  readonly background?: CanvasBackground;
  /**
   * Whose the wheel and a finger's swipe are over the picture. `page` (default): they scroll the page until the person
   * presses in the picture; a pinch, and the wheel with ⌘ or Ctrl, zoom it always. `picture`: always the picture's,
   * for a page that is nothing else.
   */
  readonly scroll?: 'page' | 'picture';
  /**
   * What is under the pointer, said beside it. Default Mol*'s own words; `false`: none; the page's own:
   * `(e) => e.at?.residue === 175 ? 'R175H\nThe most frequent' : e.label`. Its look: `[data-molstar-tooltip]` in CSS.
   */
  readonly tooltip?: Tooltip;
}

export interface UpdateOptions {
  /** For a scene that is not the page's own, in a view that is: `file`. Never more than the view's, and of this one only. */
  readonly readAs?: SceneReads;
}

/** What is under the pointer, as plain data. On nothing (a click beside the molecule, a hover's end) `at` is undefined. */
export type PickEvent = PickedEvent | NothingEvent;

export interface NothingEvent extends Omit<PickedEvent, 'at' | 'component'> {
  readonly at: undefined;
  readonly component: undefined;
}

export interface PickedEvent {
  /** In the author's numbers, as a paper has them. */
  readonly at: Place;
  /** In the file's own names: a MolViewSpec `component`'s selector as it is. */
  readonly component: PlaceComponent;
  /** What Mol* calls it, plain text, a line each. */
  readonly label: string;
  readonly surface: 'picture' | 'sequence';
  readonly modifiers: {
    readonly shift: boolean;
    readonly alt: boolean;
    readonly control: boolean;
    readonly meta: boolean;
  };
}

/** A scene in the page; `T`: what its `update` takes. */
export interface View<T = any> {
  /** What the first scene came to, once its first picture is drawn; never rejects. */
  readonly ready: Promise<ViewResult>;
  /** The whole scene again: what it says differently is changed, the rest is left. Of several, the last wins. */
  update(scene: T | readonly T[], options?: UpdateOptions): Promise<ViewResult>;
  /**
   * What was clicked; on nothing its `at` is undefined. Mol*'s own act on a click goes while the page takes it (a double
   * click still focuses). Returns its removal.
   */
  on(event: 'click', handler: (e: PickEvent) => void): () => void;
  /** Each new thing under the pointer, then one with no `at` as it leaves. */
  on(event: 'hover', handler: (e: PickEvent) => void): () => void;
  /**
   * What is shown and what is wrong, as text; `{ can: true }`: what there is, `{ can: 'representation' }`: that of it.
   * Never a rejection.
   */
  describe(options?: DescribeOptions): Promise<string>;
  /**
   * The residues of a place, all without one, as plain rows for the page's own table or plot: `view.residues('chain A')`.
   * Of what is shown once the updates before it are. A row's `at` is a place, for `focus`, `color` and the rest.
   */
  residues(where?: Where): Promise<ResidueRow[]>;
  /** The atoms of a place, with where each lies in the picture: `view.atoms('resn REA')`. */
  atoms(where?: Where): Promise<AtomRow[]>;
  /** Everything else Mol* does; undefined: disposed before it was made. */
  readonly plugin: Promise<StructPlugin | undefined>;
  /** Nothing of it is left in the element. Twice is once. */
  dispose(): Promise<void>;
}

export interface Mount<T> {
  (element: HTMLElement | string, scene?: T | readonly T[], options?: MountOptions): View<T>;
}

/** One, a list, or either still to come. */
export type PartsGiven<P> = P | readonly PartsGiven<P>[] | PromiseLike<P | readonly PartsGiven<P>[]>;

/** The scenes that specs show: `[Parts, MolViewSpec]`'s are parts and documents. */
export type SceneOf<S> = S extends SceneSpec<infer T> ? T : never;

/** What a flavor of `mount` is made with, beside its specs. */
export interface CreateMountOptions {
  readonly extensions?: PartsGiven<NonNullable<StructPluginSpec['extensions']>[number]>;
  /**
   * Of `@molstar/struct-plugin/default`, beside what a scene needs: whose commands a page runs. Lists of them, and ones
   * still to come (`import(…).then((f) => [f.Tools, f.Measurement])`), as they are had.
   */
  readonly features?: PartsGiven<StructPluginSpec['features'][number]>;
  readonly config?: StructPluginSpec['config'];
  /** Default the page's (`domCanvasHost`): a test's. */
  readonly canvasHost?: (element: HTMLElement) => CanvasHost;
}

/** What a mounted element has (`element.molstar`), for who looks at the page from outside. */
export interface MountedElement extends HTMLElement {
  molstar?: MolstarElement;
}

const reads = choice<SceneReads>({ file: 1, url: 1, person: 1, host: 1 });
const UpdateShape = fields<UpdateOptions>({ readAs: reads }, {});
const OptionsShape = fields<MountOptions>(
  {
    readAs: reads,
    origin: choice<'host' | 'url'>({ host: 1, url: 1 }),
    guide: boolean,
    name: string,
    // (read on the element, refused by its own words)
    background: any,
    scroll: choice<'page' | 'picture'>({ page: 1, picture: 1 }),
    // (looked at in the call, by its own words)
    tooltip: any,
  },
  {},
);

/** Which reads more. */
const Reach: Readonly<Record<SceneReads, number>> = { file: 0, url: 1, person: 2, host: 2 };

/** An element that gives no height gets this one (CSS px): the first thing a page forgets. */
const Height = '320px';
/** How long nothing is said of a load (ms). */
const Quiet = 300;
/** The longest `ready` waits for the first frame (ms). */
const FirstPicture = 3000;
/** How long the first picture takes to appear (ms). */
const Appears = 200;
const Bindings = 'core.behavior.pointer-bindings';

const refuse = (code: string, message: string) => codedError(code, message);

/** A scene as its spec shows it. */
interface Said<T> {
  readonly spec: SceneSpec<T>;
  readonly values: readonly T[];
}
/** How a call's arguments are read: by their place, never by what an options' field looks like. */
interface Reader<T> {
  scene(scene: unknown): Said<T>;
  /** `call`: the line to write. */
  options(call: string, shape: typeof OptionsShape | typeof UpdateShape, options: unknown): void;
}

/** What has no room for a canvas in it. */
const NoRoom = /^(?:canvas|img|video|audio|iframe|object|embed|input|textarea|select|br|hr)$/i;

export function elementOf(target: unknown): HTMLElement {
  const no = (message: string) => refuse('struct.mount.no-element', message);
  if (typeof target === 'string') {
    const id = target.replace(/^#/, '');
    const found = document.getElementById(id);
    if (!found) throw no(`No element with the id "${id}": give one that is in the page already`);
    target = found;
  }
  if (target === null || target === undefined)
    throw no(`The element is not there yet (${target}): mount once the page has it (in React, in an effect)`);
  const { nodeType, tagName } = target as Partial<Element>;
  if (nodeType !== 1 || !(target as Element).append) {
    if (typeof target === 'object' && 'current' in target)
      throw no('This is a ref, not its element: mount(ref.current, scene), in an effect');
    throw no('This is no element: give one of the page, or its id');
  }
  if (NoRoom.test(tagName!))
    throw no(`A <${tagName!.toLowerCase()}> holds no picture: give a <div>, the canvas is made in it`);
  return target as HTMLElement;
}

const isOptions = (v: object) =>
  Object.keys(v).length > 0 && Object.keys(v).every((k) => Object.hasOwn(OptionNames, k));

const isToCome = (v: unknown): v is PromiseLike<unknown> => typeof (v as PromiseLike<unknown>)?.then === 'function';

const MoreOf = {
  features: (names: string) => importWords(names, '@molstar/struct-plugin/default'),
  extensions: () => 'an import of the extension’s own package',
} as const;
type More = keyof typeof MoreOf;

/** Throws at the first of `given` that is no feature or extension; one still to come is looked at when it is there. */
function checkGiven(field: More, given: unknown): void {
  if (isToCome(given)) return;
  if (Array.isArray(given)) return given.forEach((it) => checkGiven(field, it));
  if (typeof given === 'object' && given && typeof (given as { id?: unknown }).id === 'string') return;
  const why =
    typeof given === 'string'
      ? `'${given}' is a name: give the thing itself, ${field}: [${given}], after ${MoreOf[field](given)}`
      : given === undefined
        ? `One of ${field} is undefined: is its import there? They are objects, had by ${MoreOf[field]('Tools')}`
        : `One of ${field} is ${typeof given === 'function' ? 'a function' : typeof given === 'object' && given ? 'an object with no id (a whole module?)' : String(given)}: name those you mean, ${field}: [Tools], after ${MoreOf[field]('Tools')}`;
  throw refuse('struct.mount.not-a-part', why);
}

/** All of `given`, in one list, once those to come are there. */
async function haveGiven<P>(field: More, given: PartsGiven<P> | undefined): Promise<P[]> {
  if (given === undefined) return [];
  if (isToCome(given)) return haveGiven(field, (await given) as PartsGiven<P>);
  if (Array.isArray(given)) return (await Promise.all(given.map((it) => haveGiven<P>(field, it)))).flat();
  checkGiven(field, given);
  return [given as P];
}

const FlavorShape = fields<CreateMountOptions>({ features: any, extensions: any, config: any, canvasHost: any }, {});

/** The scenes' shared specs and flavor made into a page's one call. */
export function createMount<const S extends readonly SceneSpec<any>[]>(
  specs: S,
  flavor: CreateMountOptions = {},
): Mount<SceneOf<S[number]>> {
  type T = SceneOf<S[number]>;
  const line = 'createMount([MolViewSpec], { features: [Tools] })';
  if (!Array.isArray(specs) || !specs.length || !specs.every((s) => typeof s?.is === 'function'))
    throw refuse('struct.mount.not-a-part', `First a list of what says a scene, the things themselves: ${line}`);
  if (!isPlain(flavor))
    throw refuse('struct.mount.not-a-part', `What a mount has more is said by name, { features: [Tools] }: ${line}`);
  checkShape('createMount', FlavorShape, flavor);
  for (const field of ['features', 'extensions'] as const)
    if (flavor[field] !== undefined) checkGiven(field, flavor[field]);
  const specOf = (scene: unknown): SceneSpec<T> => {
    const spec = specs.find((s) => s.is(scene));
    if (spec) return spec;
    const what =
      typeof scene === 'object' && scene
        ? `{ ${Object.keys(scene).slice(0, 4).join(', ')} }`.replace('{  }', '{}')
        : String(scene);
    throw refuse(
      'struct.mount.not-a-scene',
      `${what.slice(0, 80)} is no scene. Write ${specs.map((s) => s.example).join(', or ')}`,
    );
  };
  const reader: Reader<T> = {
    scene(scene) {
      // (a list may be a scene of its own kind)
      if (!Array.isArray(scene) || specs.some((s) => s.is(scene))) return { spec: specOf(scene), values: [scene as T] };
      const [spec] = scene.map(specOf);
      if (scene.length === 1) return { spec, values: scene };
      const many = scene.length ? `a list of ${scene.length}` : 'an empty list';
      throw refuse(
        'struct.mount.not-a-scene',
        `This shows one scene, not ${many}: mount each in an element of its own`,
      );
    },
    options(call, shape, options) {
      const isScene = options !== null && (Array.isArray(options) || specs.some((s) => s.is(options)));
      if (isScene) throw refuse('struct.mount.not-a-scene', `More than one goes in a list: ${call}[a, b], options)`);
      checkShape(call.replace(/\(.*$/, ''), shape, options);
    },
  };
  return (target, scene, options = {}) => {
    const element = elementOf(target);
    // options in the scene's place, told by shape: a scene is asked first
    if (isPlain(scene) && !specs.some((s) => s.is(scene)) && isOptions(scene))
      throw refuse('struct.mount.not-a-scene', `The scene comes before the options: mount(element, scene, options)`);
    reader.options('mount(element, ', OptionsShape, options);
    if (scene !== undefined) reader.scene(scene);
    checkTooltip(options.tooltip);
    const holder = holderOf(element);
    if (holder)
      throw refuse(
        'struct.mount.taken',
        holder === 'scene'
          ? 'There is a scene in this element: change it by `view.update(scene)`, or `view.dispose()` it first'
          : 'There is a sequence in this element: give the scene an element of its own',
      );
    return new MountedView(element, reader, specs, flavor, options, scene);
  };
}

const OptionNames: Record<keyof MountOptions, 1> = {
  readAs: 1,
  origin: 1,
  guide: 1,
  name: 1,
  background: 1,
  scroll: 1,
  tooltip: 1,
};

const Disposed: ViewResult = {
  ok: false,
  issues: [{ code: 'struct.mount.disposed', message: 'The view was disposed before this was shown' }],
};

const EndsWith = new WeakMap<object, (end: () => void) => () => void>();

/** `end` is run as the view is disposed; undefined: `value` is no view of a mount. The returned function takes it back. */
export const endWithView = (value: unknown, end: () => void): (() => void) | undefined =>
  EndsWith.get(value as object)?.(end);

/** The longest a question waits for the plugin to be made, ms. */
const LongestWait = 5000;

class MountedView<T> implements View<T> {
  readonly ready: Promise<ViewResult>;
  readonly plugin: Promise<StructPlugin | undefined>;
  #isReady!: (r: ViewResult) => void;
  #isMade!: (p: StructPlugin | undefined) => void;
  #canvas: Promise<StructCanvas> | undefined;
  /** The scene shown and the spec it is of. */
  #scene: Scene<T> | undefined;
  #spec: SceneSpec<T> | undefined;
  /** The last one asked for, for Retry. */
  #said: { readonly values: readonly T[]; readonly readAs: SceneReads } | undefined;
  #last: ViewResult | undefined;
  /** The number of the last update asked for: an older one's end says nothing of the page. */
  #asked = 0;
  #disposed: Promise<void> | undefined;
  readonly #handlers = {
    click: new Set<(e: PickEvent) => void>(),
    hover: new Set<(e: PickEvent) => void>(),
  };
  readonly #offs: (() => void)[] = [];
  #isClickTaken = false;
  /** What the scene itself says of the tooltip. */
  #tooltip: Tooltip | undefined;
  #message: HTMLElement | undefined;
  readonly #told = new Set<string>();
  /** The updates that wait, and the one line that says so. */
  #loads = 0;
  #line: HTMLElement | undefined;
  /** The first scene is shown: until then its canvas is not seen, an empty or half made picture is nothing to look at. */
  #isShown = false;
  #timer: ReturnType<typeof setTimeout> | undefined;

  constructor(
    private readonly element: HTMLElement,
    private readonly reader: Reader<T>,
    private readonly specs: readonly SceneSpec<any>[],
    private readonly flavor: CreateMountOptions,
    private readonly options: MountOptions,
    scene: T | readonly T[] | undefined,
  ) {
    this.ready = new Promise((r) => (this.#isReady = r));
    this.plugin = new Promise((r) => (this.#isMade = r));
    this.#offs.push(
      markElement(
        element,
        () => this,
        (o) => this.describe(o),
      ),
      holdElement(element, 'scene'),
    );
    EndsWith.set(this, (end) => {
      if (this.#disposed) end();
      else this.#offs.push(end);
      return () => {
        const at = this.#offs.indexOf(end);
        if (at >= 0) this.#offs.splice(at, 1);
      };
    });
    if (options.scroll !== 'picture') this.#offs.push(pageScrolls(element, (isIn) => this.#touches(isIn)));
    if (scene !== undefined) void this.update(scene);
  }

  update(scene: T | readonly T[], options: UpdateOptions = {}): Promise<ViewResult> {
    const { spec, values } = this.reader.scene(scene);
    this.reader.options('view.update(', UpdateShape, options);
    const own = this.options.readAs ?? 'file';
    const { readAs = own } = options;
    if (Reach[readAs] > Reach[own])
      throw refuse(
        'struct.mount.reads-widened',
        `This view reads as '${own}', and an update never as more. If the page writes its scenes: mount(element, scene, { readAs: '${readAs}' })`,
      );
    if (this.#spec && this.#spec !== spec)
      throw refuse('struct.mount.not-a-scene', `This view shows ${this.#spec.id}: mount another for ${spec.id}`);
    this.#spec = spec;
    this.#said = { values, readAs };
    const shown = this.#show(spec, false);
    this.#update = shown;
    return shown;
  }

  async #show(spec: SceneSpec<T>, retry: boolean, restored = false): Promise<ViewResult> {
    if (this.#disposed) return Disposed;
    const { values, readAs } = this.#said!;
    const { origin = 'host' } = this.options;
    this.#scene ??= spec.open({
      plugin: (needs) => this.#make(needs),
      origin,
      aspect: () => this.element.clientWidth / this.element.clientHeight || 1,
      touched: (then) => {
        const end = firstTouch(this.element, then);
        this.#offs.push(end);
        return end;
      },
      tooltip: (how) => {
        this.#tooltip = how;
        void this.#canvas?.then((c) => c.tooltip?.set(how ?? this.options.tooltip ?? true)).catch(() => undefined);
      },
    });
    const asked = ++this.#asked;
    const quiet = this.#sayLoading();
    try {
      const result = await this.#shown(values, readAs, retry, restored);
      if (this.#disposed) return Disposed;
      const canvas = (await this.#noCanvas()) ?? this.#noWidth();
      const all = canvas ? { ...result, ok: false, issues: [canvas, ...result.issues] } : result;
      if (asked === this.#asked) await this.#say(all, !!canvas);
      if (!this.#last && !canvas) await this.#firstPicture();
      // (another view may be in the element by now)
      if (this.#disposed) return Disposed;
      if (!all.overtaken) {
        this.#last = all;
        // (with the line's end, so neither is over the other)
        this.#appear();
        this.#isReady(all);
      }
      return all;
    } finally {
      quiet();
    }
  }

  /** What the scene's showing came to; never rejects. */
  async #shown(values: readonly T[], readAs: SceneReads, retry: boolean, restored: boolean): Promise<ViewResult> {
    try {
      return await this.#scene!.show(values, {
        retry,
        ...(readAs === 'file' ? {} : { readAs }),
        ...(restored ? { restored } : {}),
      });
    } catch (e) {
      const {
        code = 'struct.mount.failed',
        message,
        detail,
      } = e as { code?: string; message: string; detail?: string };
      // (the engine's own words: "could not be created" alone says nothing to act on)
      return { ok: false, issues: [{ code, message: detail ? `${message}: ${detail}` : message }] };
    }
  }

  /**
   * The canvas not seen while the first scene is on its way. A scene of which a part takes long, or never comes, is seen
   * as far as it is.
   */
  #hide(plugin: StructPlugin): void {
    const canvas = this.element.querySelector('canvas');
    if (!canvas || this.#isShown) return;
    canvas.style.opacity = '0';
    let timer: ReturnType<typeof setTimeout> | undefined;
    this.#offs.push(
      onState(plugin.models.scene.roots, (roots) => {
        if (!this.#isShown && roots.some((n) => n.state === 'ok'))
          timer ??= setTimeout(() => this.#appear(), FirstPicture);
      }),
      () => clearTimeout(timer),
    );
  }

  /** The first picture seen, all of it at once. */
  #appear(): void {
    if (this.#isShown) return;
    this.#isShown = true;
    const canvas = this.element.querySelector('canvas');
    if (!canvas) return;
    const isReduced = typeof matchMedia === 'function' && matchMedia('(prefers-reduced-motion: reduce)')?.matches;
    canvas.style.transition = isReduced ? '' : `opacity ${Appears}ms ease-out`;
    canvas.style.opacity = '';
  }

  on(event: 'click', handler: (e: PickEvent) => void): () => void;
  on(event: 'hover', handler: (e: PickEvent) => void): () => void;
  on(event: 'click' | 'hover', handler: (e: never) => void): () => void {
    if (event !== 'click' && event !== 'hover')
      throw refuse('struct.mount.no-event', `No event "${String(event)}": there is click and hover`);
    const handlers = this.#handlers[event] as Set<unknown>;
    handlers.add(handler);
    void this.#takeClicks();
    return () => {
      handlers.delete(handler);
      void this.#takeClicks();
    };
  }

  async describe(options?: DescribeOptions): Promise<string> {
    if (this.#disposed) return Disposed.issues[0].message;
    try {
      const { describe } = await import('./mount-describe.js');
      const plugin = await this.#composed(!!options?.can);
      const areas = async () => (await Promise.all(this.specs.map((s) => s.areas?.() ?? []))).flat();
      return await describe(plugin, this.#last, this.#loads > 0, this.#scene, options, areas);
    } catch (e) {
      return `Not described: ${(e as Error).message}`;
    }
  }

  async residues(where?: Where): Promise<ResidueRow[]> {
    const plugin = await this.#settled();
    return plugin ? (await import('./mount-rows.js')).residueRows(plugin, where) : [];
  }

  async atoms(where?: Where): Promise<AtomRow[]> {
    const plugin = await this.#settled();
    return plugin ? (await import('./mount-rows.js')).atomRows(plugin, where) : [];
  }

  /** The plugin with the page's last update shown; none: nothing was, or it is disposed. */
  async #settled(): Promise<StructPlugin | undefined> {
    for (let u: Promise<unknown> | undefined; u !== this.#update; ) await (u = this.#update);
    return this.#disposed || !this.#canvas ? undefined : this.plugin;
  }

  /**
   * The plugin, for who asks about it: waited for while it is made (`isWaiting`: and while a scene that will make it is on
   * its way), not for good, as a feature given as a promise may never come.
   */
  async #composed(isWaiting: boolean): Promise<StructPlugin | undefined> {
    const making = this.#canvas
      ? this.plugin
      : isWaiting
        ? this.#update?.then(() => this.#canvas && this.plugin)
        : undefined;
    if (!making) return undefined;
    let timer: ReturnType<typeof setTimeout> | undefined;
    const late = new Promise<undefined>((r) => (timer = setTimeout(() => r(undefined), LongestWait)));
    // (once made it is told at once, whatever its scene still loads)
    const plugin = await Promise.race([making.catch(() => undefined), this.plugin, late]);
    clearTimeout(timer);
    return plugin;
  }

  dispose(): Promise<void> {
    this.#disposed ??= (async () => {
      for (const off of this.#offs.splice(0).reverse()) off();
      this.#message?.remove();
      this.#quiet();
      this.#handlers.click.clear();
      this.#handlers.hover.clear();
      if (!this.#canvas) this.#isMade(undefined);
      this.#isReady(Disposed);
      await (await this.#canvas?.catch(() => undefined))?.dispose();
    })();
    return this.#disposed;
  }

  // --- Undo -----------------------------------------------------------------------------------------------------

  /** An undo or a redo since the scene was last written whole. */
  #isBehind = false;
  /** The page's last update. */
  #update: Promise<ViewResult> | undefined;
  #goingBack: Promise<void> | undefined;

  /**
   * An undo or a redo brings back the picture as it was, so the scene the page last said is written again over it: no
   * step itself, as no update of the page's is (viewer › Hosts › A scene in a page, Undo).
   */
  #goBack(plugin: StructPlugin): void {
    if (!this.#spec) return;
    this.#isBehind = true;
    this.#goingBack ??= (async () => {
      // (told while the undo is still running; one that comes meanwhile is written after it)
      while (this.#isBehind && !this.#disposed) {
        await new Promise((done) => setTimeout(done));
        // (an update under way is never overtaken by what it already says)
        for (let u: Promise<unknown> | undefined; u !== this.#update; ) await (u = this.#update);
        this.#isBehind = false;
        if ((await this.#show(this.#spec!, false, true)).overtaken) this.#isBehind = true;
      }
      this.#goingBack = undefined;
    })();
    // what the undo alone leaves, the page's scene as it was then, is not drawn
    holdFrames(plugin, this.#goingBack);
  }

  // --- The plugin, once something is shown ----------------------------------------------------------------------

  /** A microtask after the first scene: one mounted and disposed at once (React's strict mode) makes none. */
  async #make(needs: Pick<StructPluginSpec, 'features' | 'extensions'> | undefined): Promise<StructPlugin> {
    this.#canvas ??= (async () => {
      const { config, canvasHost } = this.flavor;
      const [features, extensions] = await Promise.all([
        haveGiven('features', this.flavor.features),
        haveGiven('extensions', this.flavor.extensions),
      ]);
      if (this.#disposed) {
        this.#isMade(undefined);
        throw refuse('struct.mount.disposed', Disposed.issues[0].message);
      }
      this.#giveHeight();
      const base = ScenePluginSpec().features;
      const own = [...base, ...(needs?.features ?? []).filter((f) => !base.some((o) => o.id === f.id))];
      const theirs = needs?.extensions ?? [];
      const { background } = this.options;
      const canvas = await createStructCanvas(this.element, {
        spec: {
          features: [...own, ...features.filter((f) => !own.some((o) => o.id === f.id))],
          extensions: [...extensions, ...theirs.filter((e) => !extensions.some((o) => o.id === e.id))],
          config: pageConfig(config),
        },
        tooltip: this.#tooltip ?? this.options.tooltip ?? true,
        ...(background === undefined ? {} : { background }),
        ...(canvasHost ? { canvasHost } : {}),
      });
      const { plugin } = canvas;
      if (!this.#disposed) {
        this.#follow(plugin);
        if (background === undefined) {
          const behind = followBehind(this.element, () => canvas.readBackground());
          this.#offs.push(() => behind.stop());
        }
        await this.#takeClicks(plugin);
      }
      this.#isMade(plugin);
      return canvas;
    })();
    // (one that cannot be made: `update` says it)
    this.#canvas.catch(() => this.#isMade(undefined));
    return (await this.#canvas).plugin;
  }

  #giveHeight() {
    const { element } = this;
    const { style } = element;
    /** Whether it was there to be looked at. */
    const give = (): boolean => {
      if (!element.isConnected || !(element.offsetWidth || element.getClientRects().length)) return false;
      if (givesHeight(element)) return true;
      const was = style.height;
      style.height = Height;
      this.#offs.push(() => {
        if (style.height === Height) style.height = was;
      });
      return true;
    };
    if (give() || typeof ResizeObserver === 'undefined') return;
    // hidden, or not in the page yet: as it comes
    const seen = new ResizeObserver(() => {
      if (give()) seen.disconnect();
    });
    seen.observe(element);
    this.#offs.push(() => seen.disconnect());
  }

  #follow(plugin: StructPlugin) {
    let isOver = false;
    const surfaceOf = (e: HoverEvent) =>
      e.surface === 'canvas' ? ('picture' as const) : e.surface === 'sequence' ? ('sequence' as const) : undefined;
    const pickOf = (e: HoverEvent): PickEvent => {
      const place = e.place();
      const { shift, alt, control, meta } = e.modifiers;
      const how = { surface: surfaceOf(e)!, modifiers: { shift, alt, control, meta } };
      return place ? { ...place, label: e.label, ...how } : { at: undefined, component: undefined, label: '', ...how };
    };
    // each handler alone: the page's fault in one is the browser's to print, and stops neither the next nor Mol*
    const tell = <E>(handlers: ReadonlySet<(e: E) => void>, e: E) => {
      for (const handler of [...handlers])
        try {
          handler(e);
        } catch (error) {
          reportError(error);
        }
    };
    this.#offs.push(
      plugin.on('history', ({ kind }) => {
        if (kind !== 'committed') this.#goBack(plugin);
      }),
      plugin.on('click', (e: ClickEvent) => {
        if (!this.#handlers.click.size || !surfaceOf(e)) return;
        const pick = pickOf(e);
        // (a volume or a label is something, with no place to tell)
        if (pick.at || e.onNothing) tell(this.#handlers.click, pick);
      }),
      plugin.on('hover', (e) => {
        if (!this.#handlers.hover.size || !surfaceOf(e)) return;
        const pick = pickOf(e);
        if (!pick.at && !isOver) return;
        isOver = !!pick.at;
        tell(this.#handlers.hover, pick);
      }),
      onState(plugin.canvas, ({ status }) => {
        if (status !== 'ready') return;
        nameCanvas(this.element, this.options.name);
        this.#hide(plugin);
        this.#touches();
      }),
      pageKeys(this.element, plugin),
    );
  }

  /** What the browser does itself of a finger over the canvas: a swipe up or down while that is the page's. */
  #touches(isPressed = false) {
    const canvas = this.element.querySelector('canvas');
    if (canvas && this.options.scroll !== 'picture') canvas.style.touchAction = isPressed ? 'none' : 'pan-y';
  }

  /** While the page has a handler, Mol*'s own act on a click is off; its double click stays. */
  async #takeClicks(made?: StructPlugin): Promise<void> {
    const plugin = made ?? (this.#canvas ? await this.plugin : undefined);
    const isTaken = this.#handlers.click.size > 0;
    if (!plugin || this.#disposed || isTaken === this.#isClickTaken) return;
    this.#isClickTaken = isTaken;
    const act = (command: string) => (isTaken ? null : command);
    await plugin.behaviors.update(Bindings, {
      table: {
        'canvas.click@interact': act('focus.toggle'),
        'canvas.click-empty@interact': act('focus.leave'),
        '*.click+mod': act('selection.toggle'),
        '*.click+shift': act('selection.extend'),
      },
    });
  }

  /** The frame that shows the scene, for `ready`: a canvas nobody can see draws none, and none is waited for long. */
  async #firstPicture(): Promise<void> {
    const { element } = this;
    const canvas = await this.#canvas?.catch(() => undefined);
    if (!canvas || canvas.plugin.canvas.value.status !== 'ready') return;
    if (document.hidden || !element.clientWidth || !element.clientHeight) return;
    const start = performance.now();
    await canvas.plugin.settle({ frames: false, timeoutMs: FirstPicture, onTimeout: 'resolve' });
    await drawnFrame(canvas.plugin, FirstPicture - (performance.now() - start));
  }

  // --- What is said ---------------------------------------------------------------------------------------------

  /** A line in the element once a load takes long, one for all that wait; returns this one's end. */
  #sayLoading(): () => void {
    if (!this.#loads++)
      this.#timer = setTimeout(() => {
        if (this.#disposed || this.#message) return;
        const line = document.createElement('div');
        line.setAttribute('role', 'status');
        line.textContent = 'Loading…';
        // over the canvas, wherever the element's own position puts one that is absolute
        // visual-language-ignore: a mount has no @molstar/ui: plain text in the page's own font
        line.style.cssText =
          'position: relative; z-index: 1; display: grid; place-content: center; height: 100%; opacity: 0.6; pointer-events: none;';
        this.element.append(line);
        this.#line = line;
      }, Quiet);
    return () => {
      if (!--this.#loads) this.#quiet();
    };
  }

  #quiet() {
    clearTimeout(this.#timer);
    this.#line?.remove();
    this.#line = undefined;
  }

  /** The canvas that could not be made, as an issue; the canvas alone has said it in the element, with Retry. */
  async #noCanvas(): Promise<ViewIssue | undefined> {
    const canvas = await this.#canvas?.catch(() => undefined);
    const now = canvas?.plugin.canvas.value;
    if (now?.status !== 'failed' || !now.error) return undefined;
    const { code, message, detail } = now.error;
    return { code, message: detail ? `${message}: ${detail}` : message };
  }

  /** An element with a height and no width (an empty child of a flex row): nothing to see, and no height would mend it. */
  #noWidth(): ViewIssue | undefined {
    const { element } = this;
    if (!element.getClientRects().length || element.getBoundingClientRect().width > 0) return undefined;
    return {
      code: 'struct.view.nothing-drawn',
      message:
        'The element is 0 px wide, so nothing is drawn: give it a width (CSS, "width: 100%"; in a flex row "flex: 1")',
    };
  }

  async #say(result: ViewResult, isCanvas: boolean): Promise<void> {
    this.#message?.remove();
    this.#message = undefined;
    const { issues } = result;
    if (!result.ok && !isCanvas && issues.length) {
      const canvas = await this.#canvas?.catch(() => undefined);
      // with something shown, what is missing is the page's to say
      const isShown = canvas?.plugin.models.scene.roots.value.some((n) => n.state === 'ok');
      if (!isShown && !this.#disposed) {
        this.#quiet();
        this.#message = failed(issues[0].message, () => void this.#show(this.#spec!, true));
        this.element.append(this.#message);
      }
    }
    this.#print(issues);
  }

  /** The console (viewer › Hosts › A scene in a page, What is printed): the first problem, once a page; all by `guide`. */
  #print(all: readonly ViewIssue[]) {
    const { guide, origin } = this.options;
    // (the canvas says itself, by the element's name, that it has no size)
    const issues = all.filter((i) => i.code !== 'struct.view.nothing-drawn');
    if (!issues.length || guide === false || (!guide && origin === 'url')) return;
    const line = ({ message, hint }: ViewIssue) => `[molstar] ${message}${hint ? `. ${hint}` : ''}`;
    if (guide) {
      for (const issue of issues) {
        const text = line(issue);
        if (this.#told.has(text)) continue;
        this.#told.add(text);
        console.warn(text);
      }
      return;
    }
    // (a hint has a line of its own: what is a problem later is still said)
    const issue = issues.find((i) => !i.isHint) ?? issues[0];
    const mark = issue.isHint ? Hinted : Said;
    const page = globalThis as { [Said]?: true; [Hinted]?: true };
    if (page[mark]) return;
    page[mark] = true;
    const types = typesAddress();
    console.warn(
      `${line(issue)}\n[molstar] Said once. Every problem as it comes: mount(element, scene, { guide: true })${types ? `. All there is, in one file: ${types}` : ''}`,
    );
  }
}

/**
 * Whether a page gives `element` a height: the one it would have empty (`contain: size`), for its text, border and
 * padding make a strip. A box made of its padding alone (a ratio's) is one from 100 px on.
 */
function givesHeight(element: HTMLElement): boolean {
  const { style } = element;
  const was = style.contain;
  style.contain = 'size';
  const height = element.clientHeight;
  style.contain = was;
  const { paddingTop, paddingBottom } = getComputedStyle(element);
  const padding = (Number.parseFloat(paddingTop) || 0) + (Number.parseFloat(paddingBottom) || 0);
  return height - padding >= 1 || height >= 100;
}

/** Each value of a state, the one it has first. */
function onState<S>(state: ReadonlyState<S>, fn: (value: S) => void): () => void {
  const s = state.subscribe(fn);
  return () => s.unsubscribe();
}

/** One mark a page: for every view, and a second copy of this code. */
const Said = Symbol.for('molstar.guide-said');
const Hinted = Symbol.for('molstar.guide-hinted');

/** MolViewSpec in a page's element. */
export const mount: Mount<MvsScene> = createMount([MolViewSpec]);
