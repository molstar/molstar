/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readFileSync } from 'node:fs';
import { clearFontAtlasCache, setCanvasModule } from '@molstar/graphics/geo/geometry/text/font-atlas';
import type { PluginContext } from '@molstar/engine/context';
import type { StructPlugin, StructPluginSpec } from '@molstar/struct-plugin';
import { type SceneHost, ScenePluginSpec, type ShowWhen, type ViewResult } from '@molstar/struct-plugin/mvs';
import { recordingAssets, testStructPlugin } from '@molstar/struct-plugin/testing';
import { Parts } from '../index.js';
import type { Part } from '../parts.js';
import { documentOf } from '../scene/to-mvs.js';

// The parts over a headless plugin and files served from `data/examples`: what they become is read from the document
// and from the scene.

const Data = new URL('../../../../../../data/examples/', import.meta.url);
/** A file of the examples, by its name or the one a page reads it by. */
export const file = (name: string) => readFileSync(new URL(Files[name] ?? name, Data));

export interface Node {
  kind: string;
  ref?: string;
  params?: Record<string, any>;
  custom?: Record<string, any>;
  children?: Node[];
}

const Files: Readonly<Record<string, string>> = {
  '1cbs.bcif': '1cbs_full.bcif',
  '2ocj.bcif': '2ocj.bcif',
  '1tup.bcif': '1tup.bcif',
  'crn.cif': '1crn.cif',
  'AF-P04637-F1-model_v6.bcif': 'AF-P04637-F1-model_v6.bcif',
};

/** (a test looks into the engine) */
type EnginePlugin = StructPlugin & { readonly host: { readonly engine: PluginContext } };

/** A canvas for the letters of a label, where there is none. */
export function textCanvas(before: (f: () => void) => void, after: (f: () => void) => void): void {
  before(() => {
    const context = {
      measureText: () => ({ width: 8 }),
      clearRect() {},
      fillText() {},
      getImageData: (_x: number, _y: number, w: number, h: number) => ({ data: new Uint8ClampedArray(w * h * 4) }),
    };
    setCanvasModule({ createCanvas: () => ({ getContext: () => context }) } as never);
  });
  after(() => {
    setCanvasModule(undefined as never);
    clearFontAtlasCache();
  });
}

export class Page {
  /** The ids of a scene's features. */
  static features: readonly string[] = [];
  private constructor(
    readonly plugin: EnginePlugin,
    readonly reads: readonly string[],
    private readonly scene: ReturnType<typeof Parts.open>,
  ) {}

  static async open(config: StructPluginSpec['config'] = {}): Promise<Page> {
    const assets = recordingAssets((url) => {
      if (url.includes('offline'))
        throw new Error('Failed to download data. Possible reasons: Resource is not available, or CORS is not allowed');
      if (url.startsWith('data:')) return Buffer.from(url.slice(url.indexOf(',') + 1), 'base64');
      if (url.includes('/api/prediction/')) {
        if (!url.endsWith('AF-P04637-F1')) return '[]';
        return JSON.stringify([{ bcifUrl: 'https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.bcif' }]);
      }
      const name = Files[url.split(/[?#]/)[0].split('/').pop()!];
      return name && file(name);
    });
    let plugin: Promise<StructPlugin> | undefined;
    const make = (needs: Parameters<SceneHost['plugin']>[0]) => {
      const features = [...ScenePluginSpec().features, ...(needs?.features ?? [])];
      Page.features = features.map((f) => f.id);
      return testStructPlugin({
        replace: true,
        features,
        extensions: [...(needs?.extensions ?? [])],
        assets,
        // (whose defaults a page's plugin has)
        config: {
          security: { host: 'embedded', embedded: { file: { hosts: 'any' }, host: { hosts: 'any' } } },
          ...config,
        },
      });
    };
    const scene = Parts.open({ plugin: (needs) => (plugin ??= make(needs)), origin: 'host' });
    // (made by the first scene's own needs, as a mount's is)
    await scene.show([], {});
    return new Page((await plugin!) as EnginePlugin, assets.reads, scene);
  }

  show(...parts: Part[]): Promise<ViewResult> {
    return this.showAs({}, ...parts);
  }
  async showAs(when: ShowWhen, ...parts: Part[]): Promise<ViewResult> {
    const r = await this.scene.show(parts, when);
    await this.plugin.settle();
    return r;
  }
  about(ref: string) {
    return this.scene.about?.(ref);
  }
  retry(...parts: Part[]) {
    return this.scene.show(parts, { retry: true });
  }
  /** Shown whole, or the test says what was wrong. */
  async shown(...parts: Part[]): Promise<this> {
    const r = await this.show(...parts);
    if (!r.ok) throw new Error(JSON.stringify(r.issues));
    return this;
  }

  get document(): Node {
    return documentOf(this.plugin).data as unknown as Node;
  }
  get root(): Node {
    return (this.document as unknown as { root: Node }).root;
  }
  /** Every node of a kind, in the document's order. */
  nodes(kind: string, from: Node = this.root): Node[] {
    return [...(from.kind === kind ? [from] : []), ...(from.children ?? []).flatMap((c) => this.nodes(kind, c))];
  }
  primitives(kind: string): Record<string, any>[] {
    return this.nodes('primitive')
      .map((n) => n.params!)
      .filter((p) => p.kind === kind);
  }
  /** What is in the scene: the cells of a transformer, with what they are. */
  cells(transformer = '') {
    return [...this.plugin.host.engine.state.data.cells.values()].filter(
      (c) => c.transform.transformer.id.endsWith(transformer) && !c.state.isGhost,
    );
  }
  /** The tree without the refs' versions: two pages alike have the same. */
  get picture() {
    return this.cells('structure-representation-3d')
      .map((c) => JSON.stringify(c.transform.params))
      .sort();
  }
  get steps() {
    return this.plugin.models.history.steps.value.length;
  }
  get structures() {
    return this.plugin.models.scene.roots.value.filter((n) => n.kind === 'structure');
  }
  async close() {
    await this.plugin.dispose();
  }
}
