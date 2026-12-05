/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `mvs` feature (plugin › Loading › MolViewSpec): `.mvsj` and `.mvsx` as formats and `data.load-mvs`, which runs
// the MolViewSpec runtime on the wrapped engine; its snapshots are the story's (plugin › Session › Snapshots). The
// runtime and its engine part come with the first load (`load.ts`, a chunk of its own): the part registered through a
// registrar (plugin › Engine › Lazy parts), undone at the feature's disposal.

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Cmd } from '../../commands/table.js';
import type { StructCommand } from '../../commands/types.js';
import type { LazyEnginePart } from '../../extensions/lazy-part.js';
import { lazyChunk } from '../../load/made.js';
import type { LoadMvsArgs, LoadResult, StructFormat } from '../../load/types.js';
import { optional } from '../../models/scene-edit.js';
import { codeMessage } from '../../reporting/codes.js';
import type { StructFeature, StructFeatureContext } from '../../spec.js';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    'data.load-mvs': Cmd<LoadMvsArgs, LoadResult>;
  }
}

const loader = lazyChunk(() => import('./load.js'));

/** Each plugin's runtime part (by its composed config): made by the first load, undone at the feature's disposal. */
export interface MvsRuntimeSlot {
  part?: LazyEnginePart;
}
const Runtimes = new WeakMap<object, MvsRuntimeSlot>();

const ascii = (head: Uint8Array, n: number) => String.fromCharCode(...head.subarray(0, n));

/** `.mvsj` (JSON with a tree) and `.mvsx` (a zip holding `index.mvsj`). */
export const MvsFormats: readonly StructFormat[] = [
  {
    id: 'mvsj',
    label: 'MolViewSpec',
    category: 'mvs',
    extensions: ['mvsj'],
    binary: false,
    command: 'data.load-mvs',
    sniff: (h) => /^\s*\{[\s\S]*"(root|snapshots)"\s*:/.test(ascii(h, 4096)) && ascii(h, 4096).includes('"kind"'),
  },
  {
    id: 'mvsx',
    label: 'MolViewSpec archive',
    category: 'mvs',
    extensions: ['mvsx'],
    binary: true,
    command: 'data.load-mvs',
    sniff: (h) => ascii(h, 4) === 'PK\u0003\u0004' && ascii(h, 4096).includes('index.mvsj'),
  },
];

export function mvsCommands(ctx: StructFeatureContext): StructCommand[] {
  const load: StructCommand<LoadMvsArgs, LoadResult> = {
    id: 'data.load-mvs',
    title: 'Load MolViewSpec',
    category: 'Data',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({
      url: optional(PD.Text('')),
      data: optional(PD.Value<string | Uint8Array>('')),
      file: optional(PD.Value<object>({})),
      camera: optional(PD.Select('apply', PD.arrayToOptions(['apply', 'keep', 'orientation'] as const))),
      snapshots: optional(PD.Select('replace', PD.arrayToOptions(['replace', 'append'] as const))),
      firstSnapshot: optional(PD.Value<string | number>(0)),
      extensions: optional(PD.Boolean(true)),
      copy: optional(PD.Boolean(false)),
    }),
    // exactly one source (EC-244)
    check: ((args: LoadMvsArgs) => {
      const given = (['url', 'data', 'file'] as const).filter((k) => args[k] !== undefined && args[k] !== '');
      if (given.length === 1) return undefined;
      const problem = given.length ? `not ${given.join(' and ')}` : 'a URL, data or a file';
      return {
        message: codeMessage('struct.data.source', { problem }),
        code: 'struct.data.source',
        field: given[1] ?? 'url',
      };
    }) as unknown as NonNullable<StructCommand['check']>,
    async run(args, runCtx, signal, options) {
      return (await loader()).loadMvs(ctx, args, Runtimes.get(ctx.config) ?? {}, {
        signal,
        options,
        ...(runCtx.assets ? { assets: runCtx.assets } : {}),
      });
    },
  };
  return [load];
}

export const Mvs: StructFeature = {
  id: 'mvs',
  title: 'MolViewSpec',
  depends: ['data-loads', 'snapshots'],
  formats: MvsFormats,
  commands: mvsCommands,
  init(ctx) {
    const slot: MvsRuntimeSlot = {};
    Runtimes.set(ctx.config, slot);
    return async () => {
      Runtimes.delete(ctx.config);
      await slot.part?.undo();
    };
  },
};
