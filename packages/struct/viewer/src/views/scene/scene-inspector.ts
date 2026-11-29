/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's inspector as data (viewer › Scene › Inspector), headless: the picked node (the tree's), its header (title,
// kind), facts, the quick section (the common types and color themes with their swatches, opacity, size) and the full
// form (a `ParamsFormModel` over the node's own params and definition, read by `scene.read-node`). Every edit runs the
// node kind's update command with the changed path, a drag's as one gesture; an edit in flight is never overwritten
// (EC-42); a new node, a new form.

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { deepEqual, isPlainRecord } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { SwatchOption } from '@molstar/ui/components/swatches/swatches';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { Ref, SceneNode, SceneNodeParams, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type { ParticleListInfo } from '@molstar/struct-plugin/default';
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

/** A node kind's word on the header's right. */
const KindWords: Partial<Record<string, string>> = {
  structure: 'Structure',
  component: 'Component',
  representation: 'Representation',
  volume: 'Volume',
  'volume-representation': 'Representation',
  measurement: 'Measurement',
  entity: 'Entity',
  chain: 'Chain',
  shape: 'Shape',
  particles: 'Particles',
  'particles-representation': 'Particle representation',
  'particles-cell': 'Unit cell',
};
export const kindWord = (n: SceneNode) =>
  KindWords[n.kind] ?? (n.kind.startsWith('ext:') ? 'Extension' : n.kind.charAt(0).toUpperCase() + n.kind.slice(1));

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

/**
 * `next` with every part equal to `prev`'s kept as `prev`'s (structural sharing): the engine writes a node's params
 * anew, and the form tells a row by its value's identity, so only the rows whose values changed render again.
 */
export function keepSame<T>(prev: unknown, next: T): T {
  if (Object.is(prev, next)) return prev as T;
  if (isPlainRecord(prev) && isPlainRecord(next)) {
    const keys = Object.keys(next);
    let same = keys.length === Object.keys(prev).length;
    const out: Record<string, unknown> = {};
    for (const k of keys) {
      out[k] = keepSame(prev[k], next[k]);
      if (out[k] !== prev[k]) same = false;
    }
    return (same ? prev : out) as T;
  }
  return (deepEqual(prev, next) ? prev : next) as T;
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
  /** The focus is in the inspector's controls: a change from elsewhere waits (EC-42). */
  #focused = false;
  /** A press in progress (a slider's drag): its runs are one gesture, one step; a change from elsewhere waits. */
  #gesture: string | undefined;
  #pending = false;
  /** The type the quick section was made for. */
  #quickType: string | undefined;
  /** The full form's values as last loaded or edited: an edit's path is found against them. */
  #last: unknown;
  #disposed = false;

  constructor(
    private readonly host: SceneInspectorHost,
    first: Inspection,
  ) {
    this.#inspection = new State(first);
    this.node = derive(this.#inspection, (i) => i.node);
    this.kind = kindWord(first.node);
    // a built-in kind's update command, else its kind's own (an extension's: plugin › Scene › Kinds)
    this.#update = Updates[first.node.kind] ?? first.node.update;
    const definition = first.definition;
    const params = first.params as Values | undefined;
    this.form =
      this.#update && definition && params
        ? new ParamsFormModel(definition, params as never, { onChange: (next) => this.#edit(next) })
        : undefined;
    this.#last = this.form?.values.value;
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
          ? typeDef.select.options
              .filter(([v]) => common.includes(v as string))
              .map(([value, label]) => ({ value: value as string, label: label as string }))
          : [];
    this.quick = this.#quick.asReadonly;
    this.source = first.node.kind === 'structure' && first.definition ? new StructureSource(host, first) : undefined;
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

  /** The opacity in percent and the size factor (when the type has one), a small form edited by path. */
  #quickForm(i: Inspection): ParamsFormModel {
    this.#quickType = ((i.params as Values | undefined)?.type as Mapped | undefined)?.name;
    const quick = this.#quickValues(i);
    const params: PD.Params = { opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }, { label: 'Opacity' }) };
    // a volume representation's quick section is Opacity only: its size factor is a line's, in the full form
    if (quick.size !== undefined && i.node.kind !== 'volume-representation')
      params.size = PD.Numeric(1, { min: 0.1, max: 3, step: 0.05 }, { label: 'Size' });
    return new ParamsFormModel(params, quick as never, {
      onChange: (next, changed) => {
        const v = (next as Values)[changed] as number;
        if (changed === 'opacity') this.#run('type.params.alpha', v / 100);
        else this.#run('type.params.sizeFactor', v);
      },
    });
  }

  #quickValues(i: Inspection): { opacity: number; size?: number } {
    const type = (i.params as Values | undefined)?.type as Mapped | undefined;
    const alpha = type?.params.alpha;
    const size = type?.params.sizeFactor;
    return {
      opacity: Math.round((typeof alpha === 'number' ? alpha : 1) * 100),
      ...(typeof size === 'number' ? { size } : {}),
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

  get #held() {
    return this.#focused || this.#gesture !== undefined;
  }

  /** What is shown now. */
  get inspection(): Inspection {
    return this.#inspection.value;
  }

  /** The node was read again (an edit, an undo, another command): the forms follow unless held (EC-42). */
  follow(next: Inspection) {
    this.#inspection.set(next);
    this.source?.follow(next);
    if (this.#held) {
      this.#pending = true;
      return;
    }
    this.#load(next);
  }

  #load(i: Inspection) {
    if (i.params && this.form) {
      this.form.load(keepSame(this.form.values.value, i.params) as never);
      this.#last = this.form.values.value;
    }
    const quick = this.#quick.value;
    if (!quick) return;
    const type = ((i.params as Values | undefined)?.type as Mapped | undefined)?.name;
    // the quick section follows the type: made again for a new one (Size only where it has a size factor)
    if (type !== this.#quickType) this.#quick.set(this.#quickForm(i));
    else quick.load(keepSame(quick.values.value, { ...quick.values.value, ...this.#quickValues(i) }) as never);
  }

  #release() {
    if (this.#held || !this.#pending) return;
    this.#pending = false;
    this.#load(this.#inspection.value);
  }

  /** The focus entered (true) or left the inspector's controls: while in them, a change from elsewhere waits (EC-42). */
  setEditing(on: boolean) {
    this.#focused = on;
    this.#release();
  }

  /** A press began (a slider's drag): the runs until it ends are one gesture, one undo step (`coalesce`). */
  beginGesture() {
    this.#gesture = `scene-inspector:${++gestures}`;
  }

  /** The press ended: what came from elsewhere meanwhile loads. */
  endGesture() {
    this.#gesture = undefined;
    this.#release();
  }

  /**
   * One param by its path through the kind's update command (a view of the kind's own: a volume's level, a slice's
   * plane), a press's runs one gesture.
   */
  edit(path: string, value: unknown): Promise<StructResult> | undefined {
    return this.#run(path, value);
  }

  /** A type from the strip (EC-38: the form is the same, its rows made again in place). */
  setType(type: string) {
    if (type !== this.type.value) this.#run('type.name', type);
  }

  /** A color theme from the swatches. */
  setTheme(theme: string) {
    if (theme !== this.theme.value) this.#run('colorTheme.name', theme);
  }

  /**
   * The Uniform tile's picker: the color, through the node's update (a drag in the picker one gesture, one undo step;
   * a pick or an entered value one step). Uniform is picked first (the tile's first press), so its value is set.
   */
  setUniform(color: number) {
    if (this.theme.value === 'uniform') this.#run('colorTheme.params.value', color);
    else this.#run('colorTheme', { name: 'uniform', params: { value: color } });
  }

  /** The eye in the header: a node's, an entity's or chain's (`contents.set-visibility`). */
  toggleVisible() {
    const n = this.node.value;
    if (isEntitiesRow(n.kind)) {
      const structure = this.host.plugin.models.scene.structureOf(n.id);
      void this.host.run('contents.set-visibility', { structure, target: `@${n.id}`, visible: !n.visible });
    } else void this.host.run('scene.set-visibility', { node: n.id, visible: !n.visible });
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

  /** The full form's edit: its changed path through the kind's update command. */
  #edit(next: unknown) {
    const path = changedPath(this.#last, next);
    this.#last = next;
    if (path)
      this.#run(
        path,
        path.split('.').reduce<unknown>((v, k) => (v as Values)?.[k], next),
      );
  }

  #run(path: string, value: unknown): Promise<StructResult> | undefined {
    if (!this.#update) return undefined;
    // EC-249: a type switched keeps what carries over (opacity, quality, …: the params both types have)
    const carried = path === 'type.name' ? this.#carry(value as string) : undefined;
    const args = carried
      ? { ref: this.node.value.id, path: 'type', value: carried }
      : { ref: this.node.value.id, path, value };
    const done = this.host.run(this.#update, args, this.#gesture ? { gesture: this.#gesture } : undefined);
    // a refused edit puts the form back to the node's values
    void done.then((r) => {
      if (!r.ok && !this.#disposed) this.#load(this.#inspection.value);
    });
    return done;
  }

  dispose() {
    this.#disposed = true;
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
    this.#current.value?.dispose();
    this.#current.set(undefined);
    this.#reads++;
    if (id === undefined) return;
    const node = this.nodeOf(id);
    let version = -1;
    const read = () => {
      const n = node.value;
      if (!n) {
        // EC-37: the node went; the tree unpicks it
        this.#current.value?.dispose();
        this.#current.set(undefined);
        return;
      }
      const now = this.#current.value;
      if (n.version === version && now) {
        // the same derivation, another state of it (a lazy row's eye): the node follows, its params stay
        now.follow({ ...now.inspection, node: n });
        return;
      }
      version = n.version;
      this.reading = this.#read(n);
    };
    this.#stopNode = listen(node, read);
    read();
  }

  async #read(n: SceneNode) {
    const seq = ++this.#reads;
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
    const inspection: Inspection = { node, params: data?.params, definition: data?.definition };
    const now = this.#current.value;
    if (now) now.follow(inspection);
    else this.#current.set(new NodeInspector(this.host, inspection));
  }

  dispose() {
    this.#stop();
    this.#stopNode?.();
    this.#reads++;
    this.#current.value?.dispose();
  }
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

function scaled(p: PD.Numeric, now: unknown, before: unknown, dflt: unknown): unknown {
  if (typeof now !== 'number' || typeof before !== 'number' || typeof dflt !== 'number' || before <= 0) return dflt;
  if (now === before) return dflt;
  // within the new type's range
  return Math.min(p.max ?? Infinity, Math.max(p.min ?? -Infinity, (dflt * now) / before));
}
