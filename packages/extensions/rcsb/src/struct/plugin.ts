/**
 * Copyright (c) 2026-2027 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// RCSB's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the engine hook registers v5's validation
// report (the property, auto-attach off as v5's, and its query symbols; the three themes, which fetch the report when
// applied, through the engine's asset manager the read policy judges in the applying run's scope; the clashes
// representation), undone with the part. The hover lines are v5's; the commands show the clashes (v5's geometry
// preset's components) and select the residues with clashes (v5's "Residues with Clashes"), the report fetched first
// through the run's asset manager. Imported only by the stub's `load`.

import { Task } from '@molstar/core/task';
import type { AssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Model, Structure } from '@molstar/model/model/structure';
import { CustomModelProperty } from '@molstar/model/props/common/custom-model-property';
import { DefaultQueryRuntimeTable } from '@molstar/model/script/runtime/query/compiler';
import { MolScriptBuilder as MS } from '@molstar/struct-query-language/language/builder';
import {
  codedError,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
  type LabelProvider,
} from '@molstar/struct-plugin';
import { stoppedBy, type StructEngineContext } from '@molstar/struct-plugin/extension';
import { DensityFitColorThemeProvider } from '../validation-report/color/density-fit.js';
import { GeometryQualityColorThemeProvider } from '../validation-report/color/geometry-quality.js';
import { RandomCoilIndexColorThemeProvider } from '../validation-report/color/random-coil-index.js';
import { densityFitLabel, geometryQualityLabel, randomCoilIndexLabel } from '../validation-report/labels.js';
import { ValidationReport, ValidationReportProvider } from '../validation-report/prop.js';
import { ClashesRepresentationProvider } from '../validation-report/representation.js';
import { ValidationReportTracks } from './tracks.js';
import {
  ClashesRepresentation,
  RcsbCommandIds as Ids,
  RcsbId,
  type StructureArgs,
  ValidationLabelId,
  ValidationThemes,
} from './types.js';

type Engine = StructEngineContext['engine'];

/** v5's lines (`labelProvider`): geometry quality, density fit and random coil index, where the report is attached. */
export const ValidationLabel: LabelProvider = {
  id: ValidationLabelId,
  priority: 5,
  line(_t, ctx) {
    const loci = ctx.loci();
    if (!loci) return undefined;
    const lines = [geometryQualityLabel(loci), densityFitLabel(loci), randomCoilIndexLabel(loci)].filter((l) => !!l);
    return lines.length ? { text: lines.join('<br>'), format: 'html' } : undefined;
  },
};

/** v5's "Residues with Clashes": whole residues of the atomistic atoms the report lists in a clash. */
export const ClashesExpression = MS.struct.modifier.union([
  MS.struct.modifier.wholeResidues([
    MS.struct.modifier.union([
      MS.struct.generator.atomGroups({
        'chain-test': MS.core.rel.eq([MS.ammp('objectPrimitive'), 'atomistic']),
        'atom-test': ValidationReport.symbols.hasClash.symbol(),
      }),
    ]),
  ]),
]);

/** The clashes' component key (v5's preset's): its cell tagged `structure-component-clashes`. */
const ClashesKey = 'clashes';

/** The engine of each plugin the part is loaded in (the hook's), by its models. */
const Engines = new WeakMap<object, Engine>();

const params = () => ({ structure: PD.Text('') });

function commands(ctx: StructExtensionContext): StructCommand[] {
  const engineOf = () => {
    const e = Engines.get(ctx.models);
    if (!e) throw codedError('struct.extension.failed', 'The RCSB part has no engine');
    return e;
  };
  const structureOf = (ref: string): Structure => {
    const s = ctx.models.scene.structureData(ref);
    if (!s) throw codedError('struct.scene.not-found', `No structure '${ref}'`, undefined, undefined, { ref });
    return s;
  };
  /** The report attached to each model of the structure: fetched once through the run's assets (none: refused). */
  const attach = async ({ models }: Structure, assets: AssetManager | undefined, signal: AbortSignal) => {
    const hasReport = (m: Model) => !!ValidationReportProvider.get(m).value;
    const of = models.filter((m) => ValidationReport.isApplicable(m) || hasReport(m));
    const entry = (of[0] ?? models[0]).entryId;
    if (!of.length) throw codedError('struct.properties.failed', `RCSB PDB has no validation report for "${entry}"`);
    if (of.every(hasReport)) return;
    if (!assets)
      throw codedError(
        'struct.properties.failed',
        'No read policy to fetch the validation report: compose the security feature',
      );
    const engine = engineOf();
    const assetManager = stoppedBy(assets, signal);
    try {
      await engine.runTask(
        Task.create('Validation report', (runtime) =>
          CustomModelProperty.attachToModels(
            { runtime, assetManager, errorContext: engine.errorContext },
            ValidationReportProvider,
            of,
          ),
        ),
      );
      signal.throwIfAborted();
    } catch (e) {
      if (Task.isAbort(e) || signal.aborted) throw e;
      throw codedError(
        'struct.properties.failed',
        `Could not get the validation report of "${entry}" from RCSB PDB: ${e instanceof Error ? e.message : e}`,
      );
    }
  };

  /** The report is fetched before the run waits for its turn (it changes no document); `run` finds it attached. */
  const before: StructCommand<StructureArgs>['before'] = async (args, run, signal) => {
    await attach(structureOf(args.structure), run.assets, signal);
    return undefined;
  };

  const showClashes: StructCommand<StructureArgs> = {
    id: Ids.showClashes,
    title: 'Show the clashes (validation report)',
    category: 'Validation',
    effect: 'commit',
    params,
    before,
    async run(args, run, signal) {
      const s = structureOf(args.structure);
      await attach(s, run.assets, signal);
      const engine = engineOf();
      const cell = engine.state.data.cells.get(args.structure);
      if (!cell) throw codedError('struct.scene.not-found', `No structure '${args.structure}'`);
      // shown already (an earlier run, the geometry preset applied again): nothing to add, never a second copy
      const shown = engine.state.data.selectQ((q) =>
        q.byRef(args.structure).subtree().withTag(`structure-component-${ClashesKey}`),
      );
      if (shown.some((c) => engine.state.data.tree.children.get(c.transform.ref).size > 0))
        return { changed: false, message: `The clashes of "${s.models[0].entryId}" are shown already` };
      const builder = engine.builders.structure;
      // v5's geometry preset's: the clashing residues as ball and stick colored by geometry quality, and the clashes
      const clashes = await builder.tryCreateComponentFromExpression(cell, ClashesExpression, ClashesKey, {
        label: 'Clashes',
      });
      if (!clashes) return { changed: false, message: `No clashes in "${s.models[0].entryId}"` };
      await builder.representation.addRepresentation(clashes, {
        type: 'ball-and-stick',
        color: ValidationThemes.geometryQuality as never,
      });
      await builder.representation.addRepresentation(clashes, { type: ClashesRepresentation as never });
      return { changed: true, message: `Showed the clashes of "${s.models[0].entryId}"` };
    },
  };

  const selectClashes: StructCommand<StructureArgs> = {
    id: Ids.selectClashes,
    title: 'Select residues with clashes',
    category: 'Validation',
    effect: 'view',
    params,
    before,
    async run(args, run, signal, options) {
      const s = structureOf(args.structure);
      await attach(s, run.assets, signal);
      const r = await ctx.commands.run(
        'selection.set',
        { target: { structures: [args.structure], select: { expression: ClashesExpression } } },
        { quiet: true, signal, ...(options?.origin ? { origin: options.origin } : {}) },
      );
      if (!r.ok) throw codedError('struct.properties.failed', r.message);
      return { data: r.value, changed: false, message: r.message };
    },
  };
  return [showClashes, selectClashes] as StructCommand[];
}

/** RCSB, loaded: what the stub (`Rcsb`) declares. */
export const RcsbLoaded: StructExtension = {
  id: RcsbId,
  title: 'RCSB validation report',
  engineHook({ engine, registrar, models }) {
    registrar.registryEntry({
      structure: {
        themes: {
          color: [GeometryQualityColorThemeProvider, DensityFitColorThemeProvider, RandomCoilIndexColorThemeProvider],
        },
        representations: [ClashesRepresentationProvider],
      },
    });
    DefaultQueryRuntimeTable.addCustomProp(ValidationReportProvider.descriptor);
    registrar.add(() => DefaultQueryRuntimeTable.removeCustomProp(ValidationReportProvider.descriptor));
    engine.customModelProperties.register(ValidationReportProvider, false);
    registrar.add(() => engine.customModelProperties.unregister(ValidationReportProvider.descriptor.name));
    Engines.set(models, engine);
    registrar.add(() => void Engines.delete(models));
  },
  commands,
  labels: [ValidationLabel],
  sequenceTracks: ValidationReportTracks,
};
