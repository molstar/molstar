/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's inspector as data (viewer › Scene › Inspector), headless: the inspected node (`plugin.models.inspected`), its
// header (title, kind), facts, the quick section (the common types and color themes with their swatches, opacity,
// size) and the full form (a `ParamsFormModel` over the node's own params and definition). Every edit runs the node
// kind's update command with the changed path; an edit in flight is never overwritten (EC-42); a new node, a new form.

import { derive, listen, type ReadonlyState, State } from '@molstar/core/reactive';
import { deepEqual, isPlainRecord } from '@molstar/core/util/object';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { SwatchOption } from '@molstar/ui/components/swatches/swatches';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { SceneInspection, SceneNode, StructPlugin, StructResult } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';

export interface SceneInspectorHost {
  readonly plugin: StructPlugin;
  /** Runs a command as the person's (the viewer's `run`). */
  run(id: string, args?: object): Promise<StructResult>;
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
};
export const kindWord = (n: SceneNode) =>
  KindWords[n.kind] ?? (n.kind.startsWith('ext:') ? 'Extension' : n.kind.charAt(0).toUpperCase() + n.kind.slice(1));

/** The kinds the full form edits, and the command each edits through (`{ ref, path, value }`). */
const Updates: Partial<Record<string, string>> = { representation: 'representation.update' };

type Mapped = { name: string; params: Record<string, unknown> };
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

const hex = (c: number) => `#${c.toString(16).padStart(6, '0')}`;

/** The inspector of one node: what the view draws while that node is inspected. */
export class NodeInspector {
  readonly node: ReadonlyState<SceneNode>;
  readonly kind: string;
  /** The full form (the node's own params), when its kind has an update command. */
  readonly form: ParamsFormModel | undefined;
  /** The quick section's opacity (percent) and size, a form of their own. */
  readonly quick: ParamsFormModel | undefined;
  /** The current type and color theme, and their lists (the type strip's, the swatches'). */
  readonly type: ReadonlyState<string | undefined>;
  readonly theme: ReadonlyState<string | undefined>;
  readonly types: readonly { value: string; label: string }[];
  readonly swatches = new State<readonly SwatchOption<string>[]>([]);
  readonly #inspection: State<SceneInspection>;
  readonly #update: string | undefined;
  /** The person is editing (the focus is in the form): a change from elsewhere waits (EC-42). */
  #editing = false;
  #pending = false;
  /** The full form's values as last loaded or edited: an edit's path is found against them. */
  #last: unknown;
  #disposed = false;

  constructor(
    private readonly host: SceneInspectorHost,
    first: SceneInspection,
  ) {
    this.#inspection = new State(first);
    this.node = derive(this.#inspection, (i) => i.node);
    this.kind = kindWord(first.node);
    this.#update = Updates[first.node.kind];
    const definition = first.definition;
    const params = first.params as Values | undefined;
    this.form =
      this.#update && definition && params
        ? new ParamsFormModel(definition, params as never, { onChange: (next) => this.#edit(next) })
        : undefined;
    this.#last = this.form?.values.value;
    const values = derive(this.#inspection, (i) => i.params as Values | undefined);
    this.type = derive(values, (v) => (v?.type as Mapped | undefined)?.name);
    this.theme = derive(values, (v) => (v?.colorTheme as Mapped | undefined)?.name);
    const typeDef = definition?.type as PD.Mapped<PD.NamedParams> | undefined;
    const common = host.commonTypes ?? CommonTypes;
    this.types =
      this.form && typeDef?.type === 'mapped'
        ? typeDef.select.options
            .filter(([v]) => common.includes(v as string))
            .map(([value, label]) => ({ value: value as string, label: label as string }))
        : [];
    this.quick = this.form ? this.#quickForm(first) : undefined;
    if (this.form) void this.#paint();
  }

  /** The opacity in percent and the size factor (when the type has one), a small form edited by path. */
  #quickForm(first: SceneInspection): ParamsFormModel | undefined {
    const quick = this.#quickValues(first);
    const params: PD.Params = { opacity: PD.Numeric(100, { min: 0, max: 100, step: 1 }, { label: 'Opacity' }) };
    if (quick.size !== undefined) params.size = PD.Numeric(1, { min: 0.1, max: 3, step: 0.05 }, { label: 'Size' });
    return new ParamsFormModel(params, quick as never, {
      onChange: (next, changed) => {
        const v = (next as Values)[changed] as number;
        if (changed === 'opacity') this.#run('type.params.alpha', v / 100);
        else this.#run('type.params.sizeFactor', v);
      },
    });
  }

  #quickValues(i: SceneInspection): { opacity: number; size?: number } {
    const type = (i.params as Values | undefined)?.type as Mapped | undefined;
    const alpha = type?.params.alpha;
    const size = type?.params.sizeFactor;
    return {
      opacity: Math.round((typeof alpha === 'number' ? alpha : 1) * 100),
      ...(typeof size === 'number' ? { size } : {}),
    };
  }

  /** The common themes that apply, each painted from the structure (`models.themes.preview`, off the frame). */
  async #paint() {
    const themes = this.host.plugin.models.themes;
    const colorDef = this.form?.params.colorTheme as PD.Mapped<PD.NamedParams> | undefined;
    if (!themes || colorDef?.type !== 'mapped') return;
    const structure = this.host.plugin.models.scene.structureOf(this.node.value.id);
    const common = this.host.commonThemes ?? CommonThemes;
    const listed = colorDef.select.options.filter(([v]) => common.includes(v as string));
    const options = listed
      .filter(([v]) => !structure || themes.appliesNow([structure], v as string) !== 'none')
      .map(([value, label]) => ({
        value: value as string,
        label: label as string,
        colors: [] as string[],
        dot: value === 'uniform',
      }));
    this.swatches.set(options);
    if (!structure) return;
    const painted = await Promise.all(
      options.map(async (o) => {
        if (o.dot) return o;
        const p = await themes.preview(structure, { kind: 'color', name: o.value }).catch(() => undefined);
        const colors = p?.colors ?? [];
        // a few tiles of the sample, in order
        const step = Math.max(1, Math.floor(colors.length / 4));
        const picked: string[] = [];
        for (let i = 0; i < colors.length && picked.length < 4; i += step) picked.push(hex(colors[i]));
        return { ...o, colors: picked };
      }),
    );
    if (!this.#disposed) this.swatches.set(painted);
  }

  /** The node's inspection moved (an edit, an undo, another command): the forms follow unless edited (EC-42). */
  follow(next: SceneInspection) {
    this.#inspection.set(next);
    if (this.#editing) {
      this.#pending = true;
      return;
    }
    this.#load(next);
  }

  #load(i: SceneInspection) {
    if (i.params && this.form) {
      this.form.load(keepSame(this.form.values.value, i.params) as never);
      this.#last = this.form.values.value;
    }
    this.quick?.load(this.#quickValues(i) as never);
  }

  /** The focus entered (true) or left the inspector's form: while in it, a change from elsewhere waits (EC-42). */
  setEditing(on: boolean) {
    this.#editing = on;
    if (!on && this.#pending) {
      this.#pending = false;
      this.#load(this.#inspection.value);
    }
  }

  /** A type from the strip (EC-38: the form is the same, its rows made again in place). */
  setType(type: string) {
    if (type !== this.type.value) this.#run('type.name', type);
  }

  /** A color theme from the swatches. */
  setTheme(theme: string) {
    if (theme !== this.theme.value) this.#run('colorTheme.name', theme);
  }

  /** The eye in the header. */
  toggleVisible() {
    const n = this.node.value;
    void this.host.run('scene.set-visibility', { node: n.id, visible: !n.visible });
  }

  /** A component's new name (its header title). */
  rename(label: string) {
    const n = this.node.value;
    const text = label.trim();
    if (n.kind === 'component' && text && text !== n.label)
      void this.host.run('component.rename', { ref: n.id, label: text });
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

  #run(path: string, value: unknown) {
    if (!this.#update) return;
    const done = this.host.run(this.#update, { ref: this.node.value.id, path, value });
    // a refused edit puts the form back to the node's values
    void done.then((r) => {
      if (!r.ok && !this.#disposed) this.#load(this.#inspection.value);
    });
  }

  dispose() {
    this.#disposed = true;
  }
}

/** The inspector: a `NodeInspector` per inspected node, made again when another node is inspected. */
export class SceneInspectorModel {
  readonly #current = new State<NodeInspector | undefined>(undefined);
  /** The inspector of the inspected node; undefined when none is (EC-37: its node went). */
  readonly current: ReadonlyState<NodeInspector | undefined> = this.#current.asReadonly;
  readonly #stop: () => void;

  constructor(private readonly host: SceneInspectorHost) {
    const inspected = host.plugin.models.inspected;
    this.#sync(inspected.value);
    this.#stop = listen(inspected, () => this.#sync(inspected.value));
  }

  #sync(i: SceneInspection | undefined) {
    const now = this.#current.value;
    if (i && now && now.node.value.id === i.node.id) {
      now.follow(i);
      return;
    }
    now?.dispose();
    this.#current.set(i ? new NodeInspector(this.host, i) : undefined);
  }

  /** Inspects nothing (the inspector's close). */
  close() {
    void this.host.run('scene.inspect', { node: null });
  }

  dispose() {
    this.#stop();
    this.#current.value?.dispose();
  }
}
