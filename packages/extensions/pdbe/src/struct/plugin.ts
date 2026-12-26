/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// PDBe's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the engine hook registers v5's structure
// quality report (the property, auto-attach off as v5's; its color theme, which fetches the report for the entry when
// applied, through the engine's asset manager the read policy judges in the applying run's scope), undone with the part;
// the hover line is v5's ("Validation: No Issues"); the reads of the preferred assembly and the domains take the file's
// category, else PDBe's API through the run's asset manager. Imported only by the stub's `load`.

import { Asset } from '@molstar/core/util/assets';
import { OrderedSet } from '@molstar/core/data/int';
import type { CifCategory } from '@molstar/io/reader/cif';
import { MmcifFormat } from '@molstar/model/formats/structure/mmcif';
import type { Model } from '@molstar/model/model/structure';
import { StructureElement } from '@molstar/model/model/structure';
import { ModelSymmetry } from '@molstar/model/formats/structure/property/symmetry';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { shortPdbId } from '@molstar/core/util/pdb-id';
import {
  codedError,
  type StructCommand,
  type StructCommandContext,
  type StructExtension,
  type StructModels,
  type LabelProvider,
} from '@molstar/struct-plugin';
import { StructureQualityReportColorThemeProvider } from '../structure-quality-report/color.js';
import { StructureQualityReport, StructureQualityReportProvider } from '../structure-quality-report/prop.js';
import { QualityTrack } from './track.js';
import {
  type DomainRow,
  PDBeApi,
  PDBeCommandIds as Ids,
  PDBeId,
  type PreferredAssembly,
  QualityLabelId,
  type StructureArgs,
} from './types.js';

/** v5's line (`labelPDBeValidation`): the first atom's residue's issues, where the report is attached. */
export const QualityLabel: LabelProvider = {
  id: QualityLabelId,
  priority: 5,
  line(_t, ctx) {
    const loci = ctx.loci();
    if (!loci || loci.elements.length === 0) return undefined;
    const e = loci.elements[0];
    const u = e.unit;
    if (!u.model.customProperties.hasReference(StructureQualityReportProvider.descriptor)) return undefined;
    // not read yet (another model's just asked for)
    if (!StructureQualityReportProvider.get(u.model).value) return undefined;
    const se = StructureElement.Location.create(loci.structure, u, u.elements[OrderedSet.getAt(e.indices, 0)]);
    return { text: `Validation: ${StructureQualityReport.issuesText(se)}`, format: 'text' };
  },
};

/** A model's mmCIF category, if it has it. */
function categoryOf(model: Model, name: string): CifCategory | undefined {
  if (!MmcifFormat.is(model.sourceData)) return undefined;
  return model.sourceData.data.frame.categories[name];
}

/** PDBe's API answer for the model's entry (`<api>/<id>`: `{ <id>: … }`), read through the run's assets. */
async function fromApi(
  ctx: StructCommandContext,
  model: Model,
  api: string,
  name: string,
  signal: AbortSignal,
): Promise<any> {
  if (!ctx.assets)
    throw codedError(
      'struct.properties.failed',
      `No read policy to ask PDBe for ${name}: compose the security feature`,
    );
  const id = shortPdbId(model.entryId).toLowerCase(); // its answers are keyed by the short id
  const url = `${api}/${id}`;
  try {
    const json = await ctx.assets.resolve(Asset.getUrlAsset(ctx.assets, url), 'json', { signal }).run();
    try {
      return (json.data as Record<string, unknown>)[id];
    } finally {
      json.dispose();
    }
  } catch (e) {
    if (signal.aborted) throw e;
    throw codedError(
      'struct.properties.failed',
      `PDBe has no ${name} for ${model.entryId}: ${e instanceof Error ? e.message : e}`,
    );
  }
}

/** The preferred assembly: the file's `pdbe_preferred_assembly`, else PDBe's entry summary (v5's `asmNameFromJson`). */
async function preferredAssembly(
  ctx: StructCommandContext,
  model: Model,
  signal: AbortSignal,
): Promise<PreferredAssembly> {
  const own = categoryOf(model, 'pdbe_preferred_assembly')?.getField('assembly_id')?.str(0);
  if (own) return { assembly: own, from: 'file' };
  const first = ModelSymmetry.Provider.get(model)?.assemblies[0]?.id ?? '';
  const data = await fromApi(ctx, model, PDBeApi.summary, 'the preferred assembly', signal);
  const assemblies = (data?.[0]?.assemblies ?? []) as { assembly_id: string; preferred?: boolean }[];
  const assembly = assemblies.find((a) => a.preferred)?.assembly_id ?? assemblies[0]?.assembly_id ?? first;
  if (!assembly) throw codedError('struct.properties.failed', `PDBe lists no assembly for ${model.entryId}`);
  return { assembly: `${assembly}`, from: 'PDBe' };
}

/** The domains: the file's `pdbe_struct_ref_domain`, else PDBe's sequence domains (v5's `fromPDBeJson`). */
async function domains(ctx: StructCommandContext, model: Model, signal: AbortSignal): Promise<readonly DomainRow[]> {
  const cat = categoryOf(model, 'pdbe_struct_ref_domain');
  if (cat) {
    const f = (n: string) => cat.getField(n);
    return Array.from({ length: cat.rowCount }, (_, i) => ({
      db: f('db_name')?.str(i) ?? '',
      code: f('db_code')?.str(i) ?? '',
      identifier: f('identifier')?.str(i) ?? '',
      name: f('name')?.str(i) ?? '',
      entity: f('label_entity_id')?.str(i) ?? '',
      chain: f('label_asym_id')?.str(i) ?? '',
      begin: f('beg_label_seq_id')?.int(i) ?? 0,
      end: f('end_label_seq_id')?.int(i) ?? 0,
    }));
  }
  const data = ((await fromApi(ctx, model, PDBeApi.domains, 'domains', signal)) ?? {}) as Record<
    string,
    Record<string, any>
  >;
  const rows: DomainRow[] = [];
  for (const db of Object.keys(data)) {
    for (const code of Object.keys(data[db])) {
      const domain = data[db][code];
      for (const map of domain.mappings ?? []) {
        rows.push({
          db,
          code,
          identifier: domain.identifier,
          name: domain.name,
          entity: `${map.entity_id}`,
          chain: map.struct_asym_id,
          begin: map.start.residue_number,
          end: map.end.residue_number,
        });
      }
    }
  }
  return rows;
}

const params = () => ({ structure: PD.Text('') });

function commands(models: StructModels): StructCommand[] {
  const modelOf = (ref: string) => {
    const model = models.scene.structureData(ref)?.model;
    if (!model) throw codedError('struct.scene.not-found', `No structure '${ref}'`, undefined, undefined, { ref });
    return model;
  };
  const preferred: StructCommand<StructureArgs, PreferredAssembly> = {
    id: Ids.preferredAssembly,
    title: 'Get the preferred assembly (PDBe)',
    category: 'PDBe',
    effect: 'read',
    params,
    async run(args, ctx, signal) {
      const model = modelOf(args.structure);
      const data = await preferredAssembly(ctx, model, signal);
      return { data, changed: false, message: `PDBe prefers assembly ${data.assembly} of ${model.entryId}` };
    },
  };
  const domainList: StructCommand<StructureArgs, readonly DomainRow[]> = {
    id: Ids.domains,
    title: 'Get the domains (PDBe)',
    category: 'PDBe',
    effect: 'read',
    params,
    async run(args, ctx, signal) {
      const model = modelOf(args.structure);
      const data = await domains(ctx, model, signal);
      return {
        data,
        changed: false,
        message: `${data.length} domain range${data.length === 1 ? '' : 's'} of ${model.entryId}`,
      };
    },
  };
  return [preferred, domainList] as StructCommand[];
}

/** PDBe, loaded: what the stub (`PDBe`) declares. */
export const PDBeLoaded: StructExtension = {
  id: PDBeId,
  title: 'PDBe',
  engineHook({ engine, registrar }) {
    registrar.registryEntry({ structure: { themes: { color: [StructureQualityReportColorThemeProvider] } } });
    engine.customModelProperties.register(StructureQualityReportProvider, false);
    registrar.add(() => engine.customModelProperties.unregister(StructureQualityReportProvider.descriptor.name));
  },
  commands: (ctx) => commands(ctx.models),
  labels: [QualityLabel],
  sequenceTracks: [QualityTrack],
};
