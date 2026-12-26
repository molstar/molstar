/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { vi } from 'vitest';
import { DefaultAssetManager } from '@molstar/core/util/assets';
import type { PluginContext } from '@molstar/engine/context';
import type { StructPlugin } from '@molstar/struct-plugin';
import { type SceneHost, ScenePluginSpec, type ShowWhen, type ViewResult } from '@molstar/struct-plugin/mvs';
import { testStructPlugin } from '@molstar/struct-plugin/testing';
import { standInCanvasHost } from '@molstar/struct-plugin/testing-canvas';
import { type Script, Scripts, type ScriptView } from '../struct/scripts.js';

// A page's script over a headless plugin, its entries served from `data/examples` (_spec §12).

const Data = new URL('../../../../../data/examples/', import.meta.url);
export const example = (name: string) => new Uint8Array(readFileSync(new URL(name, Data)));

const Files: readonly (readonly [RegExp, string])[] = [
  [/1cbs[^/]*\.bcif/i, '1cbs_full.bcif'],
  [/2ocj[^/]*\.bcif/i, '2ocj.bcif'],
  [/model\.cif$/, '1crn.cif'],
];

type EnginePlugin = StructPlugin & { readonly host: { readonly engine: PluginContext } };

export class ScriptPage {
  readonly reads: string[] = [];
  /** What a download waits for. */
  held: Promise<void> | undefined;
  #plugin: Promise<StructPlugin> | undefined;
  plugin!: EnginePlugin;
  readonly #scene;
  /** A canvas whose camera moves at its next frame, as a browser's does: `tick` is one. */
  readonly canvas = standInCanvasHost(undefined, { deferredReset: true });

  /** `isStrict`: its reads are judged as a real page's are; `isDrawn`: with a canvas. */
  constructor({
    isStrict,
    isDrawn,
    ...options
  }: Partial<Pick<SceneHost, 'origin'>> & { readonly isStrict?: boolean; readonly isDrawn?: boolean } = {}) {
    // (the real manager over a stand-in `fetch`: what is held is not read again)
    vi.stubGlobal('fetch', async (url: string | URL) => {
      this.reads.push(String(url));
      await this.held;
      const found = Files.find(([name]) => name.test(String(url)));
      return found ? new Response(example(found[1])) : new Response('', { status: 404 });
    });
    this.#scene = Scripts.open({
      origin: 'host',
      ...options,
      plugin: (needs) =>
        (this.#plugin ??= testStructPlugin({
          replace: true,
          features: [...ScenePluginSpec().features, ...(needs?.features ?? [])],
          extensions: needs?.extensions,
          assets: () => ({ manager: new DefaultAssetManager() }),
          config: {
            security: {
              host: 'embedded',
              ...(isStrict ? {} : { embedded: { file: { hosts: 'any' }, host: { hosts: 'any' } } }),
            },
          },
        }).then(async (plugin) => {
          if (isDrawn) await plugin.attachCanvas(this.canvas.host as never);
          return plugin;
        })),
    });
  }

  async show(script: Script, when: ShowWhen = {}): Promise<ViewResult> {
    const r = await this.#scene.show([script], when);
    this.plugin = (await this.#plugin!) as EnginePlugin;
    await this.plugin.settle();
    return r;
  }
  /** Shown whole, or the test says what was wrong. */
  async shown(script: Script, when?: ShowWhen): Promise<ViewResult> {
    const r = await this.show(script, when);
    if (!r.ok) throw new Error(JSON.stringify(r.issues));
    return r;
  }
  /** As a person does. */
  async person(id: string, args: object = {}) {
    const r = await (this.plugin.commands.run as (...a: unknown[]) => Promise<{ ok: boolean; message: string }>)(
      id,
      args,
      { origin: 'person' },
    );
    if (!r.ok) throw new Error(r.message);
    await this.plugin.settle();
  }
  /** As `mount` gives it. */
  get view(): ScriptView {
    return { ready: Promise.resolve(), plugin: this.#plugin! };
  }
  get scene() {
    return this.#scene;
  }
  get steps() {
    return this.plugin.models.history.steps.value;
  }
  get structures() {
    return this.plugin.models.scene.roots.value.filter((n) => n.kind === 'structure');
  }
  /** What is drawn, with no ref in it: two pages alike have the same. */
  get picture(): string[] {
    const { cells } = this.plugin.host.engine.state.data;
    const looks = this.structures.flatMap((s) =>
      this.plugin.models.looks
        .committedLayers(s.id)
        .value.map((l) =>
          JSON.stringify([s.label, l.kind, l.value, l.types, this.plugin.targets.resolve(l.target).count, l.where]),
        ),
    );
    const drawn = [...cells.values()]
      .filter((c) => c.transform.transformer.id.endsWith('representation-3d') && !c.state.isGhost)
      .map((c) => {
        const over = cells.get(c.transform.parent)?.obj as { data?: { elementCount?: number } } | undefined;
        const { type, colorTheme, sizeTheme } = c.transform.params as Record<string, unknown>;
        return JSON.stringify([over?.data?.elementCount, !!c.state.isHidden, type, colorTheme, sizeTheme]);
      });
    const names = this.plugin.models.selection.named.value.map((n) => n.name);
    const { background } = this.plugin.models.canvas.committedLook().value;
    const selected = this.plugin.models.selection.summary.value.count.atoms;
    return [...drawn.sort(), ...looks, ...names, JSON.stringify(background), `${selected} selected`];
  }
  async close() {
    if (this.#plugin) await (await this.#plugin).dispose();
  }
}
