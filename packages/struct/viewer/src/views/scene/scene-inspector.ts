/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's inspector as data (viewer › Scene › Inspector), headless: the picked node (the tree's), its header (title,
// kind), facts, the quick section (the common types and color themes with their swatches, opacity, size) and the full
// form (a `ParamsFormModel` over the node's own params and definition, read by `scene.read-node`). Every edit is a
// transaction on the node's param at its form path (`models.scene.editParam`: `cell:<ref>/<path>`, sent through the
// node kind's update command): a slider's drag live and one step, a row held by its press never overwritten (params
// §4), the full form and the quick section one value; a new node, a new form.

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { deepEqual } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { FieldGesture } from '@molstar/ui/components/field/field-binding';
import type { SwatchOption } from '@molstar/ui/components/swatches/swatches';
import type { Transaction, Transactions } from '@molstar/ui/commands/transactions';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { through } from '../edit-through.js';
import type { Ref, SceneNode, SceneNodeParams, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { ParticleListInfo } from '@molstar/struct-plugin/default';
import { cellKey } from '@molstar/struct-plugin/models/overlay';
import { isEntitiesRow } from './scene-labels.js';
import { StructureSource } from './scene-source.js';
import { hexOf } from '../volume/volume-words.js';
import { ParticleThemes, particleTypes } from '../particles/particle-words.js';
import { themeSwatch } from '../looks/swatch.js';

export interface SceneInspectorHost {
  readonly plugin: StructPlugin;
  /** Runs a command as the person's (the viewer's `run`); `gesture` makes a drag's runs one step. */
  run(id: string, args?: object, options?: { gesture?: string }): Promise<StructResult>;
  /** The type strip's types, those the node has (viewer › Scene › Inspector). */
  readonly commonTypes?: readonly string[];
  /** The swatches' color themes, those that apply. */
  readonly commonThemes?: readonly string[];
}

export const CommonTypes: readonly string[] = [
  'cartoon',
  'ball-and-stick',
  'spacefill',
  'molecular-surface',
  'gaussian-surface',
];
export const CommonThemes: readonly string[] = [
  'chain-id',
  'entity-id',
  'element-symbol',
  'secondary-structure',
  'uniform',
];
/** A volume representation's Show as strip and swatches (viewer › Volume › Inspector). */
export const VolumeTypes: readonly string[] = ['isosurface', 'direct-volume', 'slice', 'dot'];
export const VolumeThemes: readonly string[] = ['uniform', 'volume-value'];

/** A node kind's words on the header's line. */
const KindWords: Partial<Record<string, string>> = {
  structure: 'Structure',
  component: 'Component',
  representation: 'Representation',
  volume: 'Volume',
  'density-channel': 'Density channel',
  'volume-representation': 'Representation',
  measurement: 'Measurement',
  entity: 'Entity',
  chain: 'Chain',
  shape: 'Shape',
  particles: 'Particles',
  'particles-representation': 'Particle representation',
  'particles-cell': 'Unit cell',
};
/** An extension's node has none (its name says what it is). */
export const kindWord = (n: SceneNode) =>
  KindWords[n.kind] ??
  (n.kind.startsWith('ext:') ? '' : n.kind.charAt(0).toUpperCase() + n.kind.slice(1).replace(/-/g, ' '));

/** The kinds the full form edits, and the command each edits through (`{ ref, path, value }`). */
const Updates: Partial<Record<string, string>> = {
  representation: 'representation.update',
  'volume-representation': 'volume.set-representation',
  'particles-representation': 'particles.set-representation',
};

type Mapped = { name: string; params: Record<string, unknown> };

/** What the inspector shows of a node: the node, and its params and their definition when it has them. */
export interface Inspection {
  readonly node: SceneNode;
  readonly params?: object;
  readonly definition?: PD.Params;
  /** The choices listed but not loaded, by param (`scene.read-node`'s: the plugin's catalog). */
  readonly pending?: Readonly<Record<string, readonly string[]>>;
}

/**
 * What a form is made from (ui › Views, late parts read now): the definition's params, each mapped or select param's
 * choices and those not loaded yet. Another shape is a new definition (a type loaded, a theme registered), and the
 * form is made again; the same shape loads in place (a value edit, EC-38's type switch between loaded types).
 */
export function formShape(i: Inspection): string {
  const def = i.definition;
  if (!def) return '';
  const parts: string[] = [];
  for (const [k, p] of Object.entries(def)) {
    const options = p.type === 'mapped' ? p.select.options : p.type === 'select' ? p.options : undefined;
    parts.push(options ? `${k}:${options.map(([v]) => String(v)).join(',')}` : k);
  }
  for (const [k, names] of Object.entries(i.pending ?? {})) parts.push(`~${k}:${names.join(',')}`);
  return parts.join(';');
}

let gestures = 0;
type Values = Record<string, unknown>;

/**
 * The path of what differs between two values of one form: the deepest key where they part (a mapped value's `name`,
 * or a leaf); undefined when equal. One edit changes one place.
 */
export function changedPath(a: unknown, b: unknown, prefix = ''): string | undefined {
  if (Object.is(a, b)) return undefined;
  const plain = (v: unknown): v is Values =>
    !!v &&
    typeof v === 'object' &&
    !Array.isArray(v) &&
    !ArrayBuffer.isView(v) &&
    Object.getPrototypeOf(v) === Object.prototype;
  if (!plain(a) || !plain(b)) return prefix || undefined;
  if ('name' in a && 'params' in a && a.name !== b.name) return `${prefix}${prefix ? '.' : ''}name`;
  const keys = new Set([...Object.keys(a), ...Object.keys(b)]);
  const differ = [...keys].filter((k) => !Object.is(a[k], b[k]));
  if (differ.length !== 1) return differ.length ? prefix || undefined : undefined;
  const k = differ[0];
  return changedPath(a[k], b[k], `${prefix}${prefix ? '.' : ''}${k}`) ?? `${prefix}${prefix ? '.' : ''}${k}`;
}

/** The inspector of one node: what the view draws while that node is picked. */
export class NodeInspector {
  readonly node: ReadonlyState<SceneNode>;
  readonly kind: string;
  /** The full form (the node's own params), when its kind has an update command. */
  readonly form: ParamsFormModel | undefined;
  /** The quick section's opacity (percent) and size (where the type has a size factor): made again for a new type. */
  readonly quick: ReadonlyState<ParamsFormModel | undefined>;
  /** The current type and color theme, and their lists (the type strip's, the swatches'). */
  readonly type: ReadonlyState<string | undefined>;
  readonly theme: ReadonlyState<string | undefined>;
  /**
   * The uniform theme's color (`0xRRGGBB`): the Uniform tile's paint and its picker's value; the node's while the theme
   * is uniform, else the theme's default.
   */
  readonly uniform: ReadonlyState<number>;
  /** The strip's types; one the node's list cannot have is greyed with why (a particle representation's, EC-375). */
  readonly types: readonly { value: string; label: string; disabled?: string }[];
  /** The node's params as last read (a view of its own kind reads them: a volume's level, a slice's plane). */
  readonly values: ReadonlyState<Readonly<Record<string, unknown>> | undefined>;
  /** A structure's source controls (v5's Source panel: type, model, custom properties); none for another kind. */
  readonly source: StructureSource | undefined;
  readonly swatches = new State<readonly SwatchOption<string>[]>([]);
  readonly #inspection: State<Inspection>;
  readonly #quick = new State<ParamsFormModel | undefined>(undefined);
  readonly #update: string | undefined;
  /** A press on a control that is no form row (a picker's drag, a view's own marker): its runs are one gesture. */
  #gesture: string | undefined;
  /** The press's transactions, by form path: the swatches' picker dragged is one transaction, committed at release. */
  #press: Map<string, Transaction<unknown>> | undefined;
  /**
   * Reads the node again (the model's): a rollback of an edit that is no form row's (the picker's press cancelled or
   * refused) ends its overlay without a new version, and `scene.read-node` composed the pending value.
   */
  reread: (() => void) | undefined;
  /** What the form was made from (`formShape`): another shape read is a new form, once no edit is open. */
  readonly shape: string;
  /** The edits open on this node (`editing`). */
  readonly #open = new Set<Transaction<any>>();
  /** Called when the last open edit ends (the model reads the node again then). */
  idle: (() => void) | undefined;
  /** What the quick section was made for: the type, and whether its params had a size factor. */
  #quickType: string | undefined;
  #quickSize = false;
  /** The quick section's size factor came or went under an open edit: made again when the last one ends. */
  #quickStale = false;
  /** The last read was composed under an edit of the node still open: the node is read again when the last one ends. */
  #readStale = false;
  #disposed = false;

  constructor(
    private readonly host: SceneInspectorHost,
    first: Inspection,
  ) {
    this.#inspection = new State(first);
    this.shape = formShape(first);
    this.node = derive(this.#inspection, (i) => i.node);
    this.kind = kindWord(first.node);
    // a built-in kind's update command, else its kind's own (an extension's: plugin › Scene › Kinds)
    this.#update = Updates[first.node.kind] ?? first.node.update;
    const definition = first.definition;
    const params = first.params as Values | undefined;
    this.form =
      this.#update && definition && params
        ? new ParamsFormModel(definition, params as never, {
            transactions: { begin: (path) => this.#param(path) },
          })
        : undefined;
    const values = derive(this.#inspection, (i) => i.params as Values | undefined);
    this.values = values;
    const volume = first.node.kind === 'volume-representation';
    this.type = derive(values, (v) => (v?.type as Mapped | undefined)?.name);
    this.theme = derive(values, (v) => (v?.colorTheme as Mapped | undefined)?.name);
    const colorDef = definition?.colorTheme as PD.Mapped<PD.NamedParams> | undefined;
    const uniformDef = colorDef?.type === 'mapped' ? colorDef.map('uniform') : undefined;
    const fallback = uniformDef?.type === 'group' ? (uniformDef.params.value?.defaultValue as number) : undefined;
    this.uniform = derive(values, (v) => {
      const theme = v?.colorTheme as Mapped | undefined;
      const own = theme?.name === 'uniform' ? (theme.params as Values | undefined)?.value : undefined;
      return typeof own === 'number' ? own : (fallback ?? 0xcccccc);
    });
    const typeDef = definition?.type as PD.Mapped<PD.NamedParams> | undefined;
    const common = volume ? VolumeTypes : (host.commonTypes ?? CommonTypes);
    const has = typeDef?.type === 'mapped' ? new Set(typeDef.select.options.map(([v]) => v as string)) : undefined;
    this.types =
      this.form && has && first.node.kind === 'particles-representation'
        ? // a particle representation's: the types its list can have (viewer › Particles › Inspector)
          particleTypes(this.#listOf(first.node)).map((t) =>
            t.disabled || has.has(t.value) ? t : { ...t, disabled: 'Not for this list' },
          )
        : this.form && typeDef?.type === 'mapped'
          ? common.flatMap((value) => {
              // the definition lists the plugin's catalog: a type that loads on first use is offered before it is
              const label = typeDef.select.options.find(([v]) => v === value)?.[1];
              return label === undefined ? [] : [{ value, label: label as string }];
            })
          : [];
    this.quick = this.#quick.asReadonly;
    this.source =
      first.node.kind === 'structure' && first.definition
        ? new StructureSource(host, first, (tx) => this.#track(tx))
        : undefined;
    if (this.form) {
      this.#quick.set(this.#quickForm(first));
      void this.#paint();
    }
  }

  /** A particle representation's list (its facts decide the types it can have). */
  #listOf(n: SceneNode) {
    const lists = (this.host.plugin.models as { particles?: ReadonlyState<readonly ParticleListInfo[]> }).particles;
    return lists?.value.find((l) => l.ref === n.parent || l.representations.includes(n.id));
  }

  /** The opacity in percent and the size factor (when the type has one that draws), a small form edited by path. */
  #quickForm(i: Inspection): ParamsFormModel {
    this.#quickType = ((i.params as Values | undefined)?.type as Mapped | undefined)?.name;
    const quick = this.#quickValues(i);
    this.#quickSize = quick.size !== undefined;
    const params: PD.Params = { opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }, { label: 'Opacity' }) };
    // a volume representation's quick section is Opacity only: its size factor is a line's, in the full form
    if (quick.size !== undefined && i.node.kind !== 'volume-representation')
      params.size = PD.Numeric(1, { min: 0.1, max: 3, step: 0.05 }, { label: 'Size' });
    // each the node's type param (the full form's `type` row: one key, `cell:<ref>/type`, so both show one value)
    const key = (path: string) => (path === 'opacity' ? 'alpha' : 'sizeFactor');
    const scale = (path: string) => (path === 'opacity' ? 100 : 1);
    return new ParamsFormModel(params, quick as never, {
      transactions: {
        begin: (path) => {
          const tx = this.#param('type');
          const base = tx.base as Mapped;
          const k = key(path);
          return through<unknown, unknown>(
            tx,
            (v) => ({ ...base, params: { ...base.params, [k]: (v as number) / scale(path) } }),
            (t) => {
              const v = (t as Mapped | undefined)?.params?.[k];
              return typeof v === 'number' ? (path === 'opacity' ? Math.round(v * 100) : v) : undefined;
            },
          );
        },
      },
    });
  }

  #quickValues(i: Inspection): { opacity: number; size?: number } {
    const type = (i.params as Values | undefined)?.type as Mapped | undefined;
    const alpha = type?.params.alpha;
    const size = type?.params.sizeFactor;
    return {
      opacity: Math.round((typeof alpha === 'number' ? alpha : 1) * 100),
      ...(typeof size === 'number' && sizeDrawn(type) ? { size } : {}),
    };
  }

  /**
   * The common themes that apply, each painted with what it applies to what this node draws (`themeSwatch`: its legend
   * over the node's data, Element symbol's present elements as bands, off the frame).
   */
  async #paint() {
    const themes = this.host.plugin.models.themes;
    const colorDef = this.form?.params.colorTheme as PD.Mapped<PD.NamedParams> | undefined;
    if (!themes || colorDef?.type !== 'mapped') return;
    const structure = this.host.plugin.models.scene.structureOf(this.node.value.id);
    const kind = this.node.value.kind;
    const common =
      kind === 'volume-representation'
        ? VolumeThemes
        : kind === 'particles-representation'
          ? ParticleThemes
          : (this.host.commonThemes ?? CommonThemes);
    const listed = colorDef.select.options.filter(([v]) => common.includes(v as string));
    const options = listed
      .filter(([v]) => !structure || themes.appliesNow([structure], v as string) !== 'none')
      .map(([value, label]) => ({
        value: value as string,
        label: label as string,
        colors: [] as readonly string[],
        dot: value === 'uniform',
      }));
    this.swatches.set(options);
    if (!structure) {
      // no structure to paint from (a volume's): a theme's tiles its default color list's
      this.swatches.set(options.map((o) => (o.dot ? o : { ...o, colors: listColors(colorDef, o.value) })));
      return;
    }
    const drawn = [this.node.value.id];
    const painted = await Promise.all(
      options.map(async (o) => {
        if (o.dot) return o;
        const p = await themeSwatch(this.host.plugin, structure, o.value, { drawn }).catch(() => undefined);
        return { ...o, colors: p?.colors ?? [], ...(p?.bands ? { bands: true } : {}) };
      }),
    );
    if (!this.#disposed) this.swatches.set(painted);
  }

  /** What is shown now. */
  get inspection(): Inspection {
    return this.#inspection.value;
  }

  /**
   * The node was read again (an edit, an undo, another command): the forms load in place, committed ⊕ pending (the
   * node's own drag loads back as itself); a row held by its press keeps what is being edited (params §4).
   */
  follow(next: Inspection) {
    this.#inspection.set(next);
    this.source?.follow(next);
    this.#load(next);
  }

  /** The node alone, as the scene has it now (its header, its eye); the forms load with the params read after. */
  takeNode(node: SceneNode) {
    const next = { ...this.#inspection.value, node };
    this.#inspection.set(next);
    // the Source follows the node as the rest of the inspector does (an eye flips with no new version, no read)
    this.source?.follow(next);
  }

  #load(i: Inspection) {
    if (i.params && this.form) this.form.load(i.params as never);
    const quick = this.#quick.value;
    if (!quick) return;
    const type = ((i.params as Values | undefined)?.type as Mapped | undefined)?.name;
    // the quick section follows the type: made again for a new one (Size only where it has a size factor), and for
    // the same type whose size factor came or went (a type picked before it loaded reads with no params of its own
    // until its update lands; an undo back to it reads them all)
    // the same type whose size factor came or went (a type picked before it loaded reads with no params of its own
    // until its update lands; an undo back to it reads them all), never under an open edit: when the last one ends
    const size = this.#quickValues(i).size !== undefined;
    this.#quickStale = type === this.#quickType && size !== this.#quickSize && this.editing;
    if (type !== this.#quickType || (size !== this.#quickSize && !this.editing)) this.#quick.set(this.#quickForm(i));
    else quick.load({ ...quick.values.value, ...this.#quickValues(i) } as never);
  }

  /**
   * The read just loaded was composed under an edit of the node (`scene.read-node`: committed ⊕ pending): what it read
   * is the overlay's (a type picked before it loaded: no params of its own). Read again when this inspector's last open
   * edit ends; with none open and the overlay gone (the edit ended while the node was read: its update landed with the
   * version read, its overlay went with no new one), at once.
   */
  readUnderOverlay() {
    if (this.editing) this.#readStale = true;
    else if (!this.overlaid()) this.reread?.();
  }

  /** An edit of the node's params is open (`overlaid`). */
  overlaid(): boolean {
    return overlaid(this.host.plugin, this.node.value.id);
  }

  /** The last open edit ended: a new definition read meanwhile (`idle`), else a read under its overlay, read again. */
  #ended() {
    if (this.#quickStale && !this.#disposed) {
      this.#quickStale = false;
      this.#quick.set(this.#quickForm(this.#inspection.value));
    }
    const again = this.#readStale;
    this.#readStale = false;
    if (this.idle) this.idle();
    else if (again) this.reread?.();
  }

  /**
   * A param of the node at a form path (`type:slice/dimension`) as a transaction: a view's own control over it (a
   * volume's level marker, its slice's plane) begins one at its press and commits it at its release.
   */
  begin(path: string): Transaction<unknown> {
    return this.#param(path);
  }

  /** One edit at a form path: a transaction committed at once, or within a press one kept until it ends. */
  set(path: string, value: unknown) {
    this.#once(path, value);
  }

  /** The value an open transaction holds at a form path (undefined: none), told by `revision`. */
  pending(path: string): unknown {
    return this.host.plugin.models.scene.pendingParam(this.node.value.id, path);
  }

  /** Moves with every change of the open transactions' values (what `pending` reads). */
  get revision(): ReadonlyState<number> {
    return this.host.plugin.commands.transactions.revision;
  }

  /** The plugin's transactions (a view's own key: a volume's curve). */
  get transactions(): Transactions {
    return this.host.plugin.commands.transactions;
  }

  /** The value an open transaction holds at a key, told when it changes (undefined: none). */
  transactionValue(key: string): ReadonlyState<unknown> {
    return this.host.plugin.commands.transactions.value(key);
  }

  /** The node's param at a form path as a transaction (plugin › Scene, `editParam`), sent as the person's run. */
  #param(path: string): Transaction<unknown> {
    const update = this.#update;
    if (!update) throw new Error(`'${this.node.value.label}' has no update command`);
    const tx = this.host.plugin.models.scene.editParam(this.node.value.id, path, update, () => ({
      run: (id: string, args: object, o: { gesture?: string }) => this.host.run(id, args, o),
    }));
    return this.#track(tx);
  }

  /**
   * An edit open (a drag): the form is never made again under it; once the last one ends, `idle` (a new definition that
   * came meanwhile is read then).
   */
  #track<T>(tx: Transaction<T>): Transaction<T> {
    this.#open.add(tx);
    void tx.outcome.then(() => {
      this.#open.delete(tx);
      if (!this.editing) this.#ended();
    });
    return tx;
  }

  /** An edit of this node is open (a press's transaction, a drag): a new definition waits until it ends. */
  get editing(): boolean {
    return this.#open.size > 0 || this.#press !== undefined;
  }

  /**
   * One edit that is no form row's (a type from the strip, a swatch, the picker): a transaction at its path, committed
   * at once, or within a press (the picker dragged) one transaction kept until the press ends.
   */
  #once(path: string, value: unknown) {
    if (!this.#update) return;
    const held = this.#press?.get(path);
    if (held && held.phase === 'open') {
      held.update(value);
      return;
    }
    const tx = this.#param(path);
    tx.update(value);
    if (this.#press) this.#press.set(path, tx);
    else void tx.commit();
  }

  /**
   * A press began (a picker's drag, a view's own marker): what it edits is one gesture, one undo step. A press still
   * open (a second pointer down before the first's release) is ended first, committed: its transactions never
   * orphaned (`editing` back to false, `transactions.idle()` resolves). Returns the gesture, for `endGesture`.
   */
  beginGesture(): string {
    if (this.#press) this.endGesture();
    const gesture = `scene-inspector:${++gestures}`;
    this.#gesture = gesture;
    this.#press = new Map();
    return gesture;
  }

  /** The press as a field of no form row takes it (the swatches' picker; field §3): Escape puts what it edited back. */
  readonly press: FieldGesture = {
    begin: () => void this.beginGesture(),
    commit: () => this.endGesture(),
    cancel: () => this.endGesture(true),
  };

  /**
   * The press ended: its transactions commit (one step each), or a `pointercancel` cancels them (put back). With a
   * `gesture` (`beginGesture`'s), only that press: a release heard after another press began ends nothing; with
   * no press open, nothing.
   */
  endGesture(cancelled = false, gesture?: string) {
    if (!this.#press || (gesture !== undefined && gesture !== this.#gesture)) return;
    this.#gesture = undefined;
    const press = this.#press;
    this.#press = undefined;
    // a disposed inspector commits nothing: its press is put back
    const cancel = cancelled || this.#disposed;
    if (!this.editing && !this.#disposed) this.#ended();
    for (const tx of press?.values() ?? []) {
      void (cancel ? tx.cancel() : tx.commit()).then((o) => {
        if (!o.ok && !this.#disposed) this.reread?.();
      });
    }
  }

  /**
   * One param by its path through the kind's update command (a view of the kind's own: a volume's level, a slice's
   * plane), a press's runs one gesture.
   */
  edit(path: string, value: unknown): Promise<StructResult> | undefined {
    return this.#run(path, value);
  }

  /** A type from the strip (EC-38: the form is the same, its rows made again in place; EC-249: what carries kept). */
  setType(type: string) {
    if (type === this.type.value) return;
    const carried = this.#carry(type);
    if (carried) this.#once('type', carried);
    else this.#run('type.name', type);
  }

  /** A color theme from the swatches (its case's defaults: the update command's for a mapped `name`). */
  setTheme(theme: string) {
    if (theme !== this.theme.value) this.#run('colorTheme.name', theme);
  }

  /**
   * The Uniform tile's picker: the color, through the node's update (a drag in the picker one gesture, one undo step;
   * a pick or an entered value one step). Uniform is picked first (the tile's first press), so its value is set.
   */
  setUniform(color: number) {
    // a press that began on another theme keeps editing the whole theme (its first move made it Uniform, shown at
    // once): one press, one transaction, one step
    const whole = this.#press?.get('colorTheme');
    if (this.theme.value === 'uniform' && whole?.phase !== 'open') this.#once('colorTheme:uniform/value', color);
    else this.#once('colorTheme', { name: 'uniform', params: { value: color } });
  }

  /**
   * The eye in the header: a node's through `models.scene.edit` (every row of it flips in the flush it is pressed),
   * an entity's or chain's `contents.set-visibility`.
   */
  toggleVisible() {
    const n = this.node.value;
    if (isEntitiesRow(n.kind)) {
      const structure = this.host.plugin.models.scene.structureOf(n.id);
      void this.host.run('contents.set-visibility', { structure, target: `@${n.id}`, visible: !n.visible });
      return;
    }
    const tx = this.host.plugin.models.scene.edit(n.id, 'visible', () => ({
      run: (id: string, args: object, o: { gesture?: string }) => this.host.run(id, args, o),
    }));
    tx.update(!n.visible);
    void tx.commit();
  }

  /** A component's new name (its header title). */
  rename(label: string) {
    const n = this.node.value;
    const text = label.trim();
    if (n.kind === 'component' && text && text !== n.label)
      void this.host.run('component.rename', { ref: n.id, label: text });
  }

  /**
   * A new type's params from its defaults, with the values of the params the current type has too and means the same
   * by: the same default in both (opacity, quality). A param both have with other defaults is the type's own scale
   * (`sizeFactor`: a cartoon's 0.2, a spacefill's 1): the new type's default, or a spacefill from a cartoon draws dots;
   * one changed on purpose carries as a ratio to the old type's default (a cartoon's 0.4, twice its own, a spacefill's 2).
   */
  #carry(name: string): Mapped | undefined {
    const def = this.form?.params.type as PD.Mapped<PD.NamedParams> | undefined;
    const current = (this.#inspection.value.params as Values | undefined)?.type as Mapped | undefined;
    const now = current?.params;
    if (def?.type !== 'mapped' || !now) return undefined;
    const choice = def.map(name);
    if (choice.type !== 'group') return undefined;
    const was = def.map(current.name);
    const before = was.type === 'group' ? (PD.getDefaultValues(was.params) as Record<string, unknown>) : {};
    const params = PD.getDefaultValues(choice.params) as Record<string, unknown>;
    for (const k of Object.keys(params)) {
      const p = choice.params[k];
      if (!(k in now) || p.type === 'group' || p.type === 'mapped') continue;
      if (deepEqual(before[k], params[k])) params[k] = now[k];
      else if (Scales.has(k) && p.type === 'number') params[k] = scaled(p, now[k], before[k], params[k]);
    }
    return { name, params };
  }

  /** A run by a dotted command path (a mapped `name`: its case's defaults, the command's), within the press's gesture. */
  #run(path: string, value: unknown): Promise<StructResult> | undefined {
    if (!this.#update) return undefined;
    const args = { ref: this.node.value.id, path, value };
    const done = this.host.run(this.#update, args, this.#gesture ? { gesture: this.#gesture } : undefined);
    // a refused edit puts the form back to the node's values
    void done.then((r) => {
      if (!r.ok && !this.#disposed) this.#load(this.#inspection.value);
    });
    return done;
  }

  /** Gone (another node picked, the node removed: EC-37): an open press is cancelled, never committed. */
  dispose() {
    this.#disposed = true;
    this.endGesture(true);
    this.source?.dispose();
  }
}

/**
 * The inspector: a `NodeInspector` for the tree's picked node, made again when another node is picked; the node read
 * again (`scene.read-node`) each time its version moves, and none when it goes (EC-37).
 */
export class SceneInspectorModel {
  readonly #current = new State<NodeInspector | undefined>(undefined);
  /** The inspector of the picked node; undefined when none is. */
  readonly current: ReadonlyState<NodeInspector | undefined> = this.#current.asReadonly;
  readonly #stop: () => void;
  #stopNode?: () => void;
  #reads = 0;
  /** The last read: tests and the view await it. */
  reading: Promise<void> = Promise.resolve();

  constructor(
    private readonly host: SceneInspectorHost,
    picked: ReadonlyState<Ref | undefined>,
    /** A row's node (the tree's: an Entities row is no scene model node). */
    private readonly nodeOf: (id: Ref) => ReadonlyState<SceneNode | undefined> = (id) =>
      host.plugin.models.scene.node(id),
  ) {
    this.#pick(picked.value);
    this.#stop = listen(picked, () => this.#pick(picked.value));
  }

  #pick(id: Ref | undefined) {
    if (id !== undefined && id === this.#current.value?.node.value.id) return;
    this.#stopNode?.();
    this.#stopNode = undefined;
    this.#reads++;
    // the inspector shown stays until the next one is read (viewer › Scene › Inspector: no empty frame between two
    // rows); only an unpick, or a node that went (EC-37), empties it
    if (id === undefined) {
      this.#current.value?.dispose();
      this.#current.set(undefined);
      return;
    }
    const node = this.nodeOf(id);
    let version = -1;
    const read = () => {
      const n = node.value;
      if (!n) {
        // EC-37: the node went; the tree unpicks it, and a read in flight lands nowhere
        this.#reads++;
        this.#current.value?.dispose();
        this.#current.set(undefined);
        return;
      }
      const now = this.#current.value;
      if (now?.node.value.id === n.id && now.node.value !== n) {
        // the node itself at once (an eye's transaction flips every reader in its flush); its params read after
        now.takeNode(n);
      }
      if (n.version === version && now?.node.value.id === n.id) return;
      version = n.version;
      this.reading = this.#read(n);
    };
    this.#stopNode = listen(node, read);
    read();
  }

  async #read(n: SceneNode) {
    const seq = ++this.#reads;
    // an edit of the node open as the read starts is laid over what it reads (`scene.read-node`: committed ⊕ pending)
    const under = overlaid(this.host.plugin, n.id);
    const kinds = isEntitiesRow(n.kind);
    const r = kinds
      ? undefined
      : await (
          this.host.plugin.commands as unknown as {
            run(id: string, args: object): Promise<StructResult<SceneNodeParams | null>>;
          }
        ).run('scene.read-node', { node: n.id });
    if (seq !== this.#reads) return;
    const node = this.nodeOf(n.id).value ?? n;
    const data = r?.ok ? (r.value ?? undefined) : undefined;
    const inspection: Inspection = {
      node,
      params: data?.params,
      definition: data?.definition,
      ...(data?.pending ? { pending: data.pending } : {}),
    };
    const now = this.#current.value;
    // the same node on the same definition loads in place; a new definition (a type or theme that loaded) is a new
    // form (ui › Views, late parts read now: the form follows the node's definition, not the first inspection's), but
    // never under an open edit (a drag): it loads in place, and the node is read again when the edit ends
    const same = now?.node.value.id === n.id;
    const shape = formShape(inspection);
    if (same && (now.shape === shape || now.editing)) {
      now.follow(inspection);
      now.idle = now.shape === shape ? undefined : () => now.reread?.();
    } else {
      // the next node's inspector replaces the one shown, in one write
      const next = new NodeInspector(this.host, inspection);
      next.reread = () => {
        const at = this.nodeOf(n.id).value;
        if (at && this.#current.value === next) this.reading = this.#read(at);
      };
      this.#current.set(next);
      now?.dispose();
    }
    if (under) this.#current.value?.readUnderOverlay();
  }

  dispose() {
    this.#stop();
    this.#stopNode?.();
    this.#reads++;
    this.#current.value?.dispose();
  }
}

/** An edit of a node's params is open: a transaction at `cellKey(ref, <form path>)` (plugin › Models › Overlay). */
function overlaid(plugin: StructPlugin, id: Ref): boolean {
  const prefix = cellKey(id, '');
  const visible = cellKey(id, 'visible');
  for (const k of plugin.commands.transactions.optimistic.keys())
    if (k.startsWith(prefix) && k !== visible) return true;
  return false;
}

/** A theme's tiles from its default color list (a few, in order); none for a theme without one. */
function listColors(def: PD.Mapped<PD.NamedParams>, name: string): string[] {
  const choice = def.map(name);
  const list = choice.type === 'group' ? (choice.params.colorList?.defaultValue as { colors?: unknown[] }) : undefined;
  const colors = (list?.colors ?? []).map((c) => (Array.isArray(c) ? c[0] : c) as number);
  const step = Math.max(1, Math.floor(colors.length / 4));
  const out: string[] = [];
  for (let i = 0; i < colors.length && out.length < 4; i += step) out.push(hexOf(colors[i]));
  return out;
}

/** A type's own scale: a value changed on purpose carries as a ratio to the old type's default (EC-249). */
const Scales = new Set(['sizeFactor']);

/** The molecular surface visuals that draw lines, sized by the size factor (the structure's and the single one's). */
const WireframeVisuals: ReadonlySet<string> = new Set([
  'molecular-surface-wireframe',
  'structure-molecular-surface-wireframe',
]);

/**
 * Whether a type's size factor sizes something the type draws now (the quick section's Size row, viewer › Scene ›
 * Inspector): a molecular surface's is its wireframe's line, idle while only its mesh draws. Any other type's draws.
 */
function sizeDrawn(type: Mapped | undefined): boolean {
  if (type?.name !== 'molecular-surface') return true;
  const visuals = type.params.visuals;
  return Array.isArray(visuals) && visuals.some((v) => WireframeVisuals.has(v as string));
}

function scaled(p: PD.Numeric, now: unknown, before: unknown, dflt: unknown): unknown {
  if (typeof now !== 'number' || typeof before !== 'number' || typeof dflt !== 'number' || before <= 0) return dflt;
  if (now === before) return dflt;
  // within the new type's range
  return Math.min(p.max ?? Infinity, Math.max(p.min ?? -Infinity, (dflt * now) / before));
}
