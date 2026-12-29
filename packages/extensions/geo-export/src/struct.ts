/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

// Geometry export for Struct* (the struct plugin's extension, `export.geometry`): what the canvas shows as glTF (GLB),
// STL, OBJ or USDZ, v5's geo-export. The engine is reached through the extension's engine hook (an extension sees no
// engine otherwise); the exporters are chunks loaded at the first export. This entry imports only core, io, graphics
// and `@molstar/struct-plugin`.

import { Box3D } from '@molstar/core/math/geometry';
import { Task } from '@molstar/core/task';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Canvas3D } from '@molstar/graphics/canvas3d/canvas3d';
import { codedError, type StructCommand, type StructExtension, type StructFile } from '@molstar/struct-plugin';
import { LoadedStructure } from '@molstar/struct-plugin/extension';

export type GeometryFormat = 'glb' | 'stl' | 'obj' | 'usdz';

export const GeometryFormats: readonly (readonly [GeometryFormat, string])[] = [
  ['glb', 'glTF (GLB)'],
  ['stl', 'STL'],
  ['obj', 'OBJ'],
  ['usdz', 'USDZ'],
];

/** `export.geometry`'s arguments. */
export interface GeometryArgs {
  /** Default `glb`. */
  format?: GeometryFormat;
  /** The file's base name; default the loaded entries' ids. */
  name?: string;
}

const MimeTypes: Record<GeometryFormat, string> = {
  glb: 'model/gltf-binary',
  stl: 'model/stl',
  obj: 'application/zip',
  usdz: 'model/vnd.usdz+zip',
};

/** The engine's canvas per plugin (its models are the key): set by the engine hook. */
type EngineOf = { canvas3d?: Canvas3D; runTask<T>(t: Task<T>): Promise<T> };
const Engines = new WeakMap<object, EngineOf>();

/** The format's exporter, from its own chunk. */
async function exporterFor(format: GeometryFormat, name: string, box: Box3D, radius: number) {
  switch (format) {
    case 'glb':
      return new (await import('./glb-exporter.js')).GlbExporter(box);
    case 'stl':
      return new (await import('./stl-exporter.js')).StlExporter(box);
    case 'obj':
      return new (await import('./obj-exporter.js')).ObjExporter(name, box);
    case 'usdz':
      return new (await import('./usdz-exporter.js')).UsdzExporter(box, radius);
  }
}

/** A file's base name: no separators or white space. */
const clean = (s: string) => s.trim().replace(/[^A-Za-z0-9_.-]+/g, '_');

export const GeometryExport: StructExtension = {
  id: 'geo-export',
  title: 'Geometry export',
  version: '1',
  engineHook(ctx) {
    Engines.set(ctx.models, ctx.engine as unknown as EngineOf);
    return () => Engines.delete(ctx.models);
  },
  commands(ctx) {
    const engine = () => Engines.get(ctx.models);
    const geometry: StructCommand<GeometryArgs, StructFile> = {
      id: 'export.geometry',
      title: 'Export geometry',
      category: 'Export',
      effect: 'output',
      params: () => ({
        format: PD.Select<GeometryFormat>('glb', GeometryFormats as [GeometryFormat, string][]),
        name: PD.Text(''),
      }),
      needs: [LoadedStructure],
      when: () => (engine()?.canvas3d ? true : { message: 'No view is attached', code: 'struct.view.none' }),
      async run(args, _ctx, signal) {
        const canvas3d = engine()?.canvas3d;
        if (!canvas3d) throw codedError('struct.view.none', 'No view is attached');
        // what is shown only: hidden objects are not written (EC-196)
        const getObjects = () => canvas3d.getRenderObjects().filter((o) => o.state.visible);
        if (!getObjects().length) throw codedError('struct.export.nothing', 'Nothing is shown to export');
        const format = args.format ?? 'glb';
        const roots = ctx.models.scene.roots.value.filter((r) => r.kind === 'structure');
        const base = clean(args.name ?? '') || clean(roots.map((r) => r.label).join('-')) || 'molstar-model';
        const sphere = canvas3d.boundingSphereVisible;
        const exporter = await exporterFor(format, base, Box3D.fromSphere3D(Box3D(), sphere), sphere.radius);
        const blob = await engine()!.runTask(
          Task.create('Export geometry', async (rt) => {
            // as shown now: the exporter's chunk was waited for
            // levels of detail made as a view wants them: the finest of all, whatever the view
            await rt.update({ message: 'Preparing geometry' });
            const release = await canvas3d.holdFinestLevels(signal);
            try {
              if (signal.aborted) throw signal.reason ?? new Error('Aborted');
              const objects = getObjects();
              if (!objects.length) throw codedError('struct.export.nothing', 'Nothing is shown to export');
              await exporter.addAll(objects, canvas3d.graphics, rt, (i, count) => {
                if (signal.aborted) throw signal.reason ?? new Error('Aborted');
                return rt.update({ message: `Exporting object ${i + 1}/${count}` });
              });
            } finally {
              release();
            }
            return exporter.getBlob(rt);
          }),
        );
        const bytes = new Uint8Array(await blob.arrayBuffer());
        const name = `${base}.${exporter.fileExtension}`;
        return {
          data: { name, bytes, type: MimeTypes[format] },
          changed: false,
          message: `Exported ${name}`,
        };
      },
    };
    return [geometry];
  },
};
