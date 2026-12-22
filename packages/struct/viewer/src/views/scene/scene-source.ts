/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A structure's source controls in Scene's inspector (viewer › Scene › Inspector › Source), headless: v5's Source
// panel's (`packages/ui/v5/src/structure/source.tsx`): the structure's type (the model, an assembly, symmetry: its
// own definition's, read by `scene.read-node`), the model of several, and the custom properties that apply. Each change
// runs a plugin command as the person's (`structure.set-assembly`, `set-symmetry`, `set-model`,
// `compute-properties`); the node read again follows.

import { State } from '@molstar/core/reactive';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import type { Ref, StructResult, StructurePropertyRow } from '@molstar/struct-plugin';
import type { Inspection, SceneInspectorHost } from './scene-inspector.js';

type Mapped = { name: string; params?: Record<string, unknown> };

/** A custom property that applies (the plugin's row) and the form of its own params (v5's per-property params). */
export interface SourceProperty extends StructurePropertyRow {
  /** Its params' form, none when it has none: Compute runs with its values. */
  readonly form: ParamsFormModel | undefined;
}

/** A command's value, or undefined when it failed or is not composed. */
async function valueOf<T>(r: Promise<StructResult>): Promise<T | undefined> {
  const out = await r.catch(() => undefined);
  return out?.ok ? (out.value as T) : undefined;
}

export class StructureSource {
  /** The structure's type, its definition's own (v5's `type`: model, assemblies by id, symmetry); none without one. */
  readonly type: ParamsFormModel | undefined;
  /** The model of several (1-based, as v5's), none for one model. */
  readonly model = new State<ParamsFormModel | undefined>(undefined);
  /**
   * v5's hierarchy preset (its Source panel's Preset): the engine's presets (`structure.apply-hierarchy`'s), applied on
   * Apply; none when the command is not composed.
   */
  readonly hierarchy: ParamsFormModel | undefined;
  /** The custom properties that apply. */
  readonly properties = new State<readonly SourceProperty[]>([]);
  readonly #ref: Ref;
  #disposed = false;
  /** The latest read: an older one's answer is dropped (a read can overtake another). */
  #reads = 0;

  constructor(
    private readonly host: SceneInspectorHost,
    first: Inspection,
  ) {
    this.#ref = first.node.id;
    const def = first.definition?.type as PD.Mapped<PD.NamedParams> | undefined;
    const value = (first.params as { type?: Mapped } | undefined)?.type;
    const params: PD.Params = { type: { ...def, isOptional: undefined, label: 'Type' } as PD.Any };
    // once an edit ends (a radius dragged): each run makes the structure again and is a step
    const onCommit = (next: object) => this.#setType((next as { type: Mapped }).type);
    this.type =
      def?.type === 'mapped' && value ? new ParamsFormModel(params, { type: value } as never, { onCommit }) : undefined;
    const apply = host.plugin.commands.get('structure.apply-hierarchy');
    const preset = apply?.params?.(host.plugin.commands.context.value, {} as never).preset;
    this.hierarchy = preset?.type === 'select' ? new ParamsFormModel({ preset } as PD.Params) : undefined;
    void this.refresh();
  }

  /** The node read again (a change made here or elsewhere): the type follows, the model and properties are read. */
  follow(i: Inspection) {
    const value = (i.params as { type?: Mapped } | undefined)?.type;
    if (this.type && value) this.type.load({ type: value } as never);
    void this.refresh();
  }

  /** The model of several and the custom properties, read again; a stale answer is dropped. */
  async refresh() {
    const ref = this.#ref;
    const seq = ++this.#reads;
    const [frames, rows] = await Promise.all([
      valueOf<{ frame: number; frames: number }>(this.host.run('trajectory.get', { structure: ref })),
      valueOf<readonly StructurePropertyRow[]>(this.host.run('structure.list-properties', { structure: ref })),
    ]);
    if (this.#disposed || seq !== this.#reads) return;
    this.properties.set(
      (rows ?? []).map((r) => ({
        ...r,
        form: Object.keys(r.params ?? {}).length ? new ParamsFormModel(r.params) : undefined,
      })),
    );
    const current = this.model.value;
    if (!frames || frames.frames < 2) this.model.set(undefined);
    else if (current && (current.params.model as PD.Numeric).max === frames.frames)
      current.load({ model: frames.frame + 1 } as never);
    else {
      const params: PD.Params = {
        model: PD.Numeric(1, { min: 1, max: frames.frames, step: 1 }, { label: 'Model' }),
      };
      // once the slider is let go: each run loads a model and is a step
      const onCommit = (next: object) =>
        void this.host.run('structure.set-model', { structure: ref, model: (next as { model: number }).model - 1 });
      this.model.set(new ParamsFormModel(params, { model: frames.frame + 1 } as never, { onCommit }));
    }
  }

  /** v5's type: the model or an assembly (`structure.set-assembly`), else a kind of symmetry (`set-symmetry`). */
  #setType(type: Mapped) {
    const structure = this.#ref;
    // the whole type, as v5's Source panel applies it: its params (dynamic bonds, merge by symmetry, bonds) with it
    const { id: given, ...params } = (type.params ?? {}) as Record<string, unknown>;
    if (type.name === 'model') void this.host.run('structure.set-assembly', { structure, assembly: 'model', params });
    else if (type.name === 'assembly') {
      const def = this.type?.params.type as PD.Mapped<PD.NamedParams>;
      const asm = def.map('assembly');
      const idParam = asm.type === 'group' ? (asm.params.id as PD.Any | undefined) : undefined;
      const first = idParam?.type === 'select' ? (idParam.options[0]?.[0] as string | undefined) : undefined;
      const id = (given as string | undefined) || first;
      if (id) void this.host.run('structure.set-assembly', { structure, assembly: id, params });
    } else void this.host.run('structure.set-symmetry', { structure, symmetry: type.name, params: type.params ?? {} });
  }

  /**
   * The hierarchy preset picked, applied to the structure (`structure.apply-hierarchy`, one step): its trajectory's
   * structures made again, so the inspector closes on the old one (EC-37) as the tree shows the new.
   */
  applyHierarchy() {
    const preset = (this.hierarchy?.values.value as { preset?: string } | undefined)?.preset;
    if (!preset) return Promise.resolve(undefined);
    return this.host.run('structure.apply-hierarchy', { structure: this.#ref, preset });
  }

  /** A custom property computed on the structure, with its form's params (v5's "Custom Structure Properties"). */
  compute(id: string) {
    const form = this.properties.value.find((p) => p.id === id)?.form;
    const params = form ? { params: { [id]: form.values.value } } : {};
    return this.host
      .run('structure.compute-properties', { structure: this.#ref, properties: [id], ...params })
      .then((r) => {
        void this.refresh();
        return r;
      });
  }

  /** Its forms hold no subscription of their own (`ParamsFormModel`): let go, with the reads in flight dropped. */
  dispose() {
    this.#disposed = true;
    this.#reads++;
    this.model.set(undefined);
    this.properties.set([]);
  }
}
