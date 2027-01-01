/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import { readServedFile, withVariantPlugin } from '../visual/cases/shader-variants.js';
import { getBackendProfile } from '../visual/framework/backend.js';
import { type Compiled, type CompiledRecord, recordCompiled } from './count.js';
import { buildSources, compileSource, prepareAllKernels, type SourceName } from './matrix.js';

// The page of `scripts/shader-compiles.mjs`: what the sources of the shader variants compile on a profile of the visual
// suite, and the time each takes alone

/** What compiled while one source was, from `from` to `to` of the list; the first is the canvas's own start */
interface Part {
  readonly name: string;
  readonly from: number;
  readonly to: number;
}

let list: readonly Compiled[] = [];

async function count(profileId: string, names: readonly (SourceName | 'kernels')[]) {
  const parts: Part[] = [];
  let record: CompiledRecord | undefined;
  const problems = await withVariantPlugin(
    getBackendProfile(profileId)!,
    async (plugin, { count }) => {
      const graphics = plugin.canvas3d!.graphics;
      const part = async (name: string, compile: () => Promise<unknown>) => {
        const from = record!.list.length;
        await compile();
        await graphics.resources.pending.whenReady();
        parts.push({ name, from, to: record!.list.length });
      };
      parts.push({ name: 'start', from: 0, to: record!.list.length });
      const sources = await buildSources(plugin, readServedFile);
      parts.push({ name: 'made with the sources', from: parts[0].to, to: record!.list.length });
      for (const name of names) {
        if (name === 'kernels') await part(name, () => prepareAllKernels(graphics));
        else await part(name, () => compileSource(plugin, sources.find((s) => s.name === name)!, count));
      }
    },
    undefined,
    (g) => (record = recordCompiled(g)),
  );
  record?.stop();
  list = record?.list ?? [];
  return { problems, parts, compiled: list.map(({ name, variant, key, text }) => ({ name, variant, key, text })) };
}

/**
 * The times alone, in ms, of what `count` recorded at `indices`, one after the other on a context of its own; with
 * `shared` those of one text have the same again: from the second on (`known`) what their state adds
 */
async function time(profileId: string, indices: readonly number[], unique: number, shared: boolean) {
  const times: { index: number; ms: number; known: boolean; error?: string }[] = [];
  const texts = new Map<string, number>();
  const problems = await withVariantPlugin(getBackendProfile(profileId)!, async (plugin) => {
    const { graphics } = plugin.canvas3d!;
    await graphics.resources.pending.whenReady();
    // the first compile of a context starts the compiler: not counted
    if (indices.length) await list[indices[0]].again(graphics, unique).catch(() => {});
    for (const index of indices) {
      const { text, again } = list[index];
      const known = shared && texts.has(text);
      if (!known) texts.set(text, (unique += 1));
      try {
        times.push({ index, known, ms: await again(graphics, texts.get(text)!) });
      } catch (e) {
        times.push({ index, known, ms: 0, error: e instanceof Error ? e.message : String(e) });
      }
    }
  });
  return { problems, times };
}

(window as unknown as { shaderCompiles: unknown }).shaderCompiles = { count, time };
