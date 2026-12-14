/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mkdtemp, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import path from 'node:path';
import { Worker } from 'node:worker_threads';
import * as esbuild from 'esbuild';
import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import { computeIsosurface } from '../../../packages/core/src/math/geometry/marching-cubes/isosurface.ts';
import { IsosurfaceClient } from '../../../packages/core/src/math/geometry/marching-cubes/isosurface-worker.ts';
import { sourceJsExtensionPlugin } from '../source-js-extension.mjs';
import { getWorkerOptions, getWorkerOutfile } from '../workers.mjs';

const root = path.resolve(import.meta.dirname, '../../..');

describe('a worker built beside an app', () => {
  it("is a script of its own in the app's folder", () => {
    const out = path.resolve('/app/build');
    expect(getWorkerOutfile(out, 'worker.js', ['molstar.js'])).toBe(path.join(out, 'worker.js'));
    expect(getWorkerOutfile(out, 'workers/a.js', ['molstar.js'])).toBe(path.join(out, 'workers/a.js'));
    for (const name of ['molstar.js', './single.js', '../worker.js', '/tmp/worker.js', '', 'worker.css']) {
      expect(() => getWorkerOutfile(out, name, ['molstar.js', 'single.js']), name).toThrow();
    }
  });

  let dir;
  beforeAll(async () => {
    dir = await mkdtemp(path.join(tmpdir(), 'molstar-worker-'));
  });
  afterAll(() => rm(dir, { recursive: true, force: true }));

  it('is one classic script that serves isosurfaces', { tags: ['medium'] }, async () => {
    const entry = path.join(dir, 'entry.ts');
    const built = path.join(dir, 'isosurface-worker.js');
    await writeFile(
      entry,
      `import { serveIsosurface } from '@molstar/core/math/geometry/marching-cubes/isosurface-worker';\nserveIsosurface(self);\n`,
    );
    // as an app split into modules is built
    const options = {
      absWorkingDir: root,
      // the entry is outside the workspace
      nodePaths: [path.join(root, 'packages/graphics/node_modules')],
      bundle: true,
      platform: 'browser',
      format: 'esm',
      splitting: true,
      outdir: dir,
      chunkNames: 'chunks/[name]-[hash]',
      minify: true,
      conditions: ['molstar-src', 'import', 'default'],
      plugins: [sourceJsExtensionPlugin],
      logLevel: 'silent',
    };
    const { outputFiles } = await esbuild.build({ ...getWorkerOptions(options, entry, built), write: false });
    expect(outputFiles.map((f) => f.path)).toEqual([built]);
    const { text } = outputFiles[0];
    // the computation alone: no geometry, volume or plugin with it
    expect(text.length).toBeLessThan(120_000);
    await writeFile(built, text);

    // a browser's global in Node's worker, and a message that makes it fail
    const shim = `const { parentPort } = require('node:worker_threads');
      globalThis.self = parentPort;
      require(${JSON.stringify(built)});
      parentPort.on('message', (m) => { if (m === 'fail') setTimeout(() => { throw new Error('failed'); }, 5); });`;
    const worker = new Worker(shim, { eval: true });
    try {
      const n = 24;
      const data = Float32Array.from({ length: n ** 3 }, (_, i) => Math.sin(i / 3) + Math.cos(i / n / 5));
      const grid = { data, dimensions: [n, n, n] };
      const params = { isoLevel: 0.5, groups: true };
      const client = new IsosurfaceClient(worker);
      const surface = await client.addGrid(grid).compute(params);
      expect(client.isLocal).toBe(false);
      expect(surface.triangleCount).toBeGreaterThan(1000);
      expect(surface).toEqual(await computeIsosurface(grid, params));

      // a worker that fails with a request in flight: the request computed here
      const large = {
        data: Float32Array.from({ length: 96 ** 3 }, (_, i) => Math.sin(i / 7)),
        dimensions: [96, 96, 96],
      };
      const inFlight = client.addGrid(large).compute({ isoLevel: 0.5 });
      worker.postMessage('fail');
      expect(await inFlight).toEqual(await computeIsosurface(large, { isoLevel: 0.5 }));
      expect(client.isLocal).toBe(true);
    } finally {
      await worker.terminate();
    }
  });
});
