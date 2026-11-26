/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `export-files` feature (plugin › Canvas › Export, Files): what the Export view writes besides the image, in the
// default spec only (the minimal one stays as it is). `export.models`: v5's model export, mmCIF or BinaryCIF, a file a
// structure and several zipped, a selection's atoms when asked. `session.upload`: v5's remote states' Upload, the state
// (`session.save`'s tree) posted to `config.session.stateServer`. Their work is a chunk loaded at the first run.

import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { StructureElement } from '@molstar/model/model/structure/structure/element';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { LoadedStructure } from '../../commands/adapter.js';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import type { StructFile } from '../../engine/ports.js';
import { tipOf } from '../../models/scene-cells.js';
import { optional } from '../../models/scene-edit.js';
import { codedError } from '../../reporting/errors.js';
import type { SavedFile } from '../../session/types.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';

/** `export.models`' arguments. */
export interface ModelsArgs {
  /** Default `mmcif`. */
  format?: 'mmcif' | 'bcif';
  /** The selected atoms only (default false: the whole structures). */
  selection?: boolean;
}

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /**
     * The scene's structures as mmCIF or BinaryCIF (v5's model export): a file a structure, several zipped; `selection`
     * the selected atoms only. Multi-model and coarse structures are left out with the reason.
     */
    'export.models': Cmd<ModelsArgs, StructFile>;
    /** The state (`session.save`'s tree, JSON) posted to `config.session.stateServer` (v5's remote states' Upload). */
    'session.upload': Cmd<{ name?: string; description?: string }, { url: string }>;
  }
}

/** The scene's structures (its roots that are structures). */
const structureRoots = (ctx: StructFeatureContext) =>
  ctx.models.scene.roots.value.filter((r) => r.kind === 'structure');

type SelectionLoci = { lociOf(ref: string): StructureElement.Loci | undefined };

/**
 * What `export.models` writes: each structure as drawn (its tip's data), or its selected atoms, remapped onto it in the
 * chunk (a structure with none left out).
 */
function sourcesOf(ctx: StructFeatureContext, selection: boolean) {
  const sel = (ctx.models as { selection?: SelectionLoci }).selection;
  const out: { label: string; data: Structure; selected?: StructureElement.Loci }[] = [];
  const cells = ctx.engine.state.data.cells;
  for (const r of structureRoots(ctx)) {
    // the structure as drawn: its tip's data (after a superposition's or a move's transform), not as loaded
    const tip = cells.get(tipOf(ctx.engine, r.id))?.obj;
    const data = tip?.type.name === 'Structure' ? (tip.data as Structure) : ctx.models.scene.structureData(r.id);
    if (!data) continue;
    const selected = selection ? sel?.lociOf(r.id) : undefined;
    if (selection && (!selected || selected.elements.length === 0)) continue;
    out.push({ label: r.label, data, ...(selected ? { selected } : {}) });
  }
  return out;
}

export function exportFileCommands(ctx: StructFeatureContext): StructCommand[] {
  const models: StructCommand<ModelsArgs, StructFile> = {
    id: 'export.models',
    title: 'Export models',
    category: 'Export',
    effect: 'output',
    params: () => ({
      format: optional(
        PD.Select<'mmcif' | 'bcif'>('mmcif', [
          ['mmcif', 'mmCIF'],
          ['bcif', 'BinaryCIF'],
        ]),
      ),
      selection: optional(PD.Boolean(false)),
    }),
    // nothing loaded: the adapter's "Nothing is loaded." (EC-6)
    needs: [LoadedStructure],
    check: (args) =>
      args.selection && !sourcesOf(ctx, true).length
        ? { message: 'Nothing is selected', code: 'struct.selection.empty', field: 'selection' }
        : undefined,
    async run(args) {
      const [{ modelsFile }, { SyncRuntimeContext }] = await Promise.all([
        import('./models.js'),
        import('@molstar/core/task/execution/synchronous'),
      ]);
      const out = await modelsFile(SyncRuntimeContext, sourcesOf(ctx, !!args.selection), args.format ?? 'mmcif');
      for (const s of out.skipped)
        ctx.report({ code: 'struct.export.skipped', severity: 'warning', message: `Left out ${s.label}: ${s.reason}` });
      if (!out.file)
        throw codedError(
          'struct.export.nothing',
          `Nothing could be exported: ${out.skipped.map((s) => `${s.label}, ${s.reason}`).join('; ')}`,
        );
      return { data: out.file, changed: false, message: `Exported ${out.file.name}` };
    },
  };

  const upload: StructCommand<{ name?: string; description?: string }, { url: string }> = {
    id: 'session.upload',
    title: 'Upload to the state server',
    category: 'Session',
    effect: 'output',
    params: () => ({ name: optional(PD.Text('')), description: optional(PD.Text('')) }),
    needs: [LoadedStructure],
    when: () =>
      ctx.config.session.stateServer
        ? true
        : { message: 'No state server is set (config.session.stateServer)', code: 'struct.session.no-server' },
    async run(args, _ctx, signal, options) {
      // the state through `session.save`, joined to this run (a lane run composing another, commands §4.6)
      let file: SavedFile | undefined;
      const g = await ctx.commands.group(
        'Upload the state',
        async (scope) => {
          const saved = await scope.run('session.save', { form: 'tree' });
          if (!saved.ok) throw codedError('struct.session.upload-failed', saved.message);
          file = saved.value as SavedFile;
        },
        undefined,
        { signal: options.signal ?? signal },
      );
      if (!g.ok || !file) throw codedError('struct.session.upload-failed', g.ok ? 'No state was saved' : g.message);
      // a state with a large column is MessagePack (`config.session.encoding`): the server takes JSON
      if (file.bytes[0] !== 0x7b)
        throw codedError('struct.session.not-json', 'This state is binary (a large column): save it as a file instead');
      const server = ctx.config.session.stateServer!.replace(/\/+$/, '');
      const url = `${server}/set?name=${encodeURIComponent(args.name ?? '')}&description=${encodeURIComponent(args.description ?? '')}`;
      const r = await fetch(url, {
        method: 'POST',
        mode: 'cors',
        referrer: 'no-referrer',
        headers: { 'Content-Type': 'application/json; charset=utf-8' },
        body: new TextDecoder().decode(file.bytes),
      });
      if (!r.ok) throw codedError('struct.session.upload-failed', `The state server answered ${r.status}`);
      return { data: { url }, changed: false, message: 'Uploaded the state' };
    },
  };
  return [models, upload];
}

export const ExportFiles: StructFeature = {
  id: 'export-files',
  title: 'Export files',
  depends: ['export', 'session'],
  commands: exportFileCommands,
};
