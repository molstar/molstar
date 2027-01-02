/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// DNATCO's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the engine hook registers v5's NtC
// properties (read from the file: nothing is fetched), the confal pyramids and NtC tube representations and their color
// themes, undone with the part. The commands show and hide a view (v5's presets' components: the nucleic acids with
// the view's representation colored by its theme), each a step. Imported only by the stub's `load`.

import { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Structure } from '@molstar/model/model/structure';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import {
  codedError,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
} from '@molstar/struct-plugin';
import { type StructEngineContext, optional } from '@molstar/struct-plugin/extension';
import { ConfalPyramidsColorThemeProvider } from '../confal-pyramids/color.js';
import { ConfalPyramidsProvider } from '../confal-pyramids/property.js';
import { ConfalPyramidsRepresentationProvider } from '../confal-pyramids/representation.js';
import { NtCTubeColorThemeProvider } from '../ntc-tube/color.js';
import { NtCTubeProvider } from '../ntc-tube/property.js';
import { NtCTubeRepresentationProvider } from '../ntc-tube/representation.js';
import { Dnatco as DnatcoProperty } from '../property.js';
import { NtcLabel, NtcTrack } from './track.js';
import { DnatcoCommandIds as Ids, DnatcoId, type HideArgs, type NtcKind, NtcViews, type ShowArgs } from './types.js';

type Engine = StructEngineContext['engine'];

/** The engine of each plugin the part is loaded in (the hook's), by its models. */
const Engines = new WeakMap<object, Engine>();

const Properties = { pyramids: ConfalPyramidsProvider, tube: NtCTubeProvider } as const;

/** A view's component key: its cell tagged `structure-component-dnatco-<kind>`. */
const keyOf = (kind: NtcKind) => `dnatco-${kind}`;

const kindParam = () =>
  optional(
    PD.Select<NtcKind>('pyramids', [
      ['pyramids', 'Confal Pyramids'],
      ['tube', 'NtC Tube'],
    ]),
  );

function commands(ctx: StructExtensionContext): StructCommand[] {
  const engineOf = () => {
    const e = Engines.get(ctx.models);
    if (!e) throw codedError('struct.extension.failed', 'The DNATCO part has no engine');
    return e;
  };
  const structureOf = (ref: string): { s: Structure; name: string } => {
    const s = ctx.models.scene.structureData(ref);
    if (!s) throw codedError('struct.scene.not-found', `No structure '${ref}'`, undefined, undefined, { ref });
    const name = ctx.models.scene.node(ref).value?.label ?? ref;
    if (!s.models.some((m) => DnatcoProperty.isApplicable(m)))
      throw codedError(
        'struct.properties.not-applicable',
        `"${name}" carries no NtC steps: DNATCO annotates nucleic acids in files with its ndb_struct_ntc_step categories`,
      );
    return { s, name };
  };
  /** The view's component under the structure, when it is shown (a component with its representation). */
  const shownRef = (engine: Engine, ref: string, kind: NtcKind) => {
    const cells = engine.state.data.selectQ((q) =>
      q
        .byRef(ref)
        .subtree()
        .withTag(`structure-component-${keyOf(kind)}`),
    );
    return cells.find((c) => engine.state.data.tree.children.get(c.transform.ref).size > 0)?.transform.ref;
  };

  const hide: StructCommand<HideArgs> = {
    id: Ids.hide,
    title: 'Hide the NtC view',
    category: 'DNATCO',
    effect: 'commit',
    params: () => ({ structure: PD.Text(''), kind: kindParam() }),
    async run(args) {
      const kind = args.kind ?? 'pyramids';
      const { name } = structureOf(args.structure);
      const engine = engineOf();
      const ref = shownRef(engine, args.structure, kind);
      if (!ref) return { changed: false, message: `"${name}" shows no ${NtcViews[kind].label}` };
      await engine.state.data.build().delete(ref).commit();
      return { changed: true, message: `Hid the ${NtcViews[kind].label} of "${name}"` };
    },
  };

  const show: StructCommand<ShowArgs> = {
    id: Ids.show,
    title: 'Show the NtC view',
    category: 'DNATCO',
    effect: 'commit',
    params: () => ({ structure: PD.Text(''), kind: kindParam(), visible: optional(PD.Boolean(true)) }),
    async run(args, run, signal, options) {
      if (args.visible === false) return hide.run({ structure: args.structure, kind: args.kind }, run, signal, options);
      const kind = args.kind ?? 'pyramids';
      const { s, name } = structureOf(args.structure);
      const engine = engineOf();
      const view = NtcViews[kind];
      if (shownRef(engine, args.structure, kind))
        return { changed: false, message: `"${name}" already shows its ${view.label}` };
      // the steps read from the file (nothing fetched), first: where they cannot be, nothing is made
      await engine.runTask(
        Task.create(view.label, (runtime) =>
          CustomModelProperty.attachToModels(
            { runtime, assetManager: engine.managers.asset, errorContext: engine.errorContext },
            Properties[kind],
            s.models,
          ),
        ),
      );
      const cell = engine.state.data.cells.get(args.structure);
      if (!cell) throw codedError('struct.scene.not-found', `No structure '${args.structure}'`);
      const builder = engine.builders.structure;
      const component = await builder.tryCreateComponent(
        cell as never,
        { type: { name: 'static', params: 'nucleic' }, nullIfEmpty: true, label: view.label },
        keyOf(kind),
      );
      if (!component) return { changed: false, message: `No nucleic acids in "${name}"` };
      await builder.representation.addRepresentation(component, {
        type: view.name as never,
        color: view.name as never,
      });
      return { changed: true, message: `Showed the ${view.label} of "${name}"` };
    },
  };
  return [show, hide] as StructCommand[];
}

/** DNATCO, loaded: what the stub (`Dnatco`) declares. */
export const DnatcoLoaded: StructExtension = {
  id: DnatcoId,
  title: 'DNATCO NtC annotations',
  engineHook({ engine, registrar, models }) {
    registrar.registryEntry({
      structure: {
        themes: { color: [ConfalPyramidsColorThemeProvider, NtCTubeColorThemeProvider] },
        representations: [ConfalPyramidsRepresentationProvider, NtCTubeRepresentationProvider],
      },
    });
    // read from the file when a view or a theme asks (v5's auto-attach off here: a model never computes it unasked)
    for (const p of [ConfalPyramidsProvider, NtCTubeProvider]) {
      engine.customModelProperties.register(p, false);
      registrar.add(() => engine.customModelProperties.unregister(p.descriptor.name));
    }
    Engines.set(models, engine);
    registrar.add(() => void Engines.delete(models));
  },
  commands,
  labels: [NtcLabel],
  sequenceTracks: [NtcTrack],
};
