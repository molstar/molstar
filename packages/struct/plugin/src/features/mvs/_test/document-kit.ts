/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import type { StateObjectCell } from '@molstar/core/state';
import { type CuedAssets, cuedPlugin, structureNode } from '../../../_test/cued-assets.js';
import type { LoadMvsArgs, LoadMvsResult } from '../../../load/types.js';
import type { StructPluginInternals } from '../../../plugin.js';
import { standInCanvasHost } from '../../../testing-canvas.js';

// What the tests of an app's document share: a plugin over cued reads, updates of the document `main`, small documents.

export type Answer = {
  ok: boolean;
  code?: string;
  message?: string;
  value?: LoadMvsResult;
  result?: { changed?: boolean };
};
export type Send = Partial<LoadMvsArgs>;

export async function documentPlugin(options: Parameters<typeof cuedPlugin>[0] = {}) {
  const { p, assets } = await cuedPlugin(options);
  return new DocumentPlugin(p, assets);
}

export class DocumentPlugin {
  constructor(
    readonly p: StructPluginInternals,
    readonly assets: CuedAssets,
  ) {}

  get data() {
    return this.p.host.engine.state.data;
  }
  async attach() {
    await this.p.attachCanvas(standInCanvasHost().host as never);
    await this.p.settle();
  }
  send(data: string | Uint8Array, args: Send = {}, options: object = {}) {
    return this.p.api.data.loadMvs(
      { data, document: 'main', readAs: 'host', ...args } as LoadMvsArgs,
      options as never,
    ) as Promise<Answer>;
  }
  async say(data: string | Uint8Array, args: Send = {}, options: object = {}) {
    const r = await this.send(data, args, options);
    if (!r.ok) throw new Error(r.message);
    await this.p.settle();
    return { ...r.value!, changed: r.result?.changed !== false };
  }
  async run(id: string, args: object = {}) {
    const r = await this.p.commands.run(id as 'history.undo', args as never);
    if (!r.ok) throw new Error(`${id}: ${r.message}`);
    await this.p.settle();
    return r as { value?: unknown };
  }
  async save(): Promise<Uint8Array> {
    return ((await this.run('session.save', { form: 'tree' })).value as { bytes: Uint8Array }).bytes;
  }
  /** The lane held until `go`. */
  hold() {
    let go!: () => void;
    const held = new Promise<void>((r) => {
      go = r;
    });
    const done = this.p.commands.group('Hold', async () => held);
    return async () => {
      go();
      await done;
    };
  }
  cells(transformer: string): StateObjectCell[] {
    return [...this.data.cells.values()].filter((c) => c.transform.transformer.id.endsWith(transformer));
  }
  /** The first picture's params, as they are. */
  look() {
    return this.cells('structure-representation-3d')[0].transform.params as {
      type: { name: string; params: Record<string, unknown> };
      colorTheme: { name: string; params: { value: number } };
      sizeTheme: { name: string; params: Record<string, unknown> };
    };
  }
  colors() {
    return this.cells('structure-representation-3d')
      .map((c) => (c.transform.params as ReturnType<DocumentPlugin['look']>).colorTheme.params.value)
      .sort((a, b) => a - b);
  }
  /** Something of the first picture, as a person sets it. */
  set(path: string, params: unknown) {
    const { ref } = this.cells('structure-representation-3d')[0].transform;
    return this.run('state.update', { ref, path, params });
  }
  lookedAt() {
    return this.p.host.engine.canvas3d!.camera.state.target[0];
  }
  urls(from = 0) {
    return this.assets.reads.slice(from).map((r) => r.url);
  }
}

export const Red = 0xff0000;
export const Blue = 0x0000ff;
export const Green = 0x008000;

export const part = (at: number, color = 'red', type = 'ball_and_stick', more: object[] = [], params: object = {}) => ({
  kind: 'component',
  params: { selector: { label_asym_id: 'A', label_seq_id: at } },
  children: [
    { kind: 'representation', params: { type, ...params }, children: [{ kind: 'color', params: { color } }, ...more] },
  ],
});
export const structure = (url: string, children: object[], ref?: string) => {
  const node = structureNode(url) as ReturnType<typeof structureNode>;
  Object.assign(node.children[0].children[0], { children, ...(ref ? { ref } : {}) });
  return node;
};
export const camera = (x: number) => ({
  kind: 'camera',
  params: { target: [x, 0, 0], position: [x, 0, 50], up: [0, 1, 0] },
});
export const sleep = (ms: number) => new Promise((r) => setTimeout(r, ms));

interface SessionNode {
  kind: string;
  params?: Record<string, unknown>;
  children?: SessionNode[];
}
/** A saved session with each of its nodes given to `edit`. */
export function edited(session: Uint8Array, edit: (node: SessionNode) => void): Uint8Array {
  const root = JSON.parse(new TextDecoder().decode(session)) as SessionNode;
  const visit = (n: SessionNode) => {
    edit(n);
    for (const c of n.children ?? []) visit(c);
  };
  visit(root);
  return new TextEncoder().encode(JSON.stringify(root));
}
