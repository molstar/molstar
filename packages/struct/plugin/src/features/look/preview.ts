/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A preset's hover preview (plugin › Presets › Menu): a pure preset's result built (a dry run, no engine edit) and
// shown as a transient overlay on the canvas, the components the mode replaces hidden meanwhile; taken away on leave,
// never a commit. The model says what is previewed (headless, a test reads it); the overlay is drawn only with a canvas.
// Past `config.preview.maxAtoms` a structure has no preview.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { Node } from '@molstar/core/repr/tree';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { Representation } from '@molstar/graphics/repr/representation';
import { Theme } from '@molstar/graphics/theme/theme';
import { createStructureRepresentationParams } from '@molstar/plugin/state/helpers/structure-representation-params';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeatureContext } from '../../spec.js';
import { compileTarget } from '../component/index.js';
import { lociOf, readTarget, type TargetInput } from '../component/target.js';
import { type PresetApplyMode, replaced, structuresFor } from './apply.js';
import type { StructPresetsModel } from './presets-model.js';

/** A result's components that select something in `structure` (an empty one is dropped, as applying drops it). */
export function shownComponents(ctx: StructFeatureContext, structure: Structure, nodes: readonly Node[]): Node[] {
  return nodes.filter(
    (n) =>
      n.kind === 'component' &&
      !StructureElement.Loci.isEmpty(
        lociOf(compileTarget(ctx.engine, readTarget(String(n.params?.query ?? '')).select), structure),
      ),
  );
}

/** What a preview shows: the preset, its structures, what it would make and what it hides meanwhile. */
export interface PresetPreview {
  readonly preset: string;
  readonly title: string;
  readonly mode: PresetApplyMode;
  readonly structures: readonly Ref[];
  /** The result's components per structure: their labels and representation types. */
  readonly components: readonly {
    readonly structure: Ref;
    readonly label: string;
    readonly types: readonly string[];
  }[];
  /** The components the mode replaces: hidden while the preview shows. */
  readonly hides: readonly Ref[];
  /** How long the dry run took (ms): within `config.themes.preview.budgetMs` on a structure of 1CBS's size. */
  readonly ms: number;
}

/** `plugin.models.lookMenu.preview`: the preset previewed now, and its overlay. */
export class PresetPreviewModel {
  readonly #shown = new State<PresetPreview | undefined>(undefined);
  readonly shown: ReadonlyState<PresetPreview | undefined> = this.#shown.asReadonly;
  #token = 0;
  #undraw: (() => void) | undefined;

  constructor(
    private readonly ctx: StructFeatureContext,
    private readonly presets: StructPresetsModel,
  ) {}

  /**
   * Previews a pure preset on the target's structures (or the current ones) in a mode; returns its removal, or nothing
   * when there is nothing to preview (a wrapped preset, nothing under the size bound).
   */
  show(args: { preset: string; target?: TargetInput; mode?: PresetApplyMode }): (() => void) | undefined {
    this.hide();
    const { ctx } = this;
    const t0 = performance.now();
    const mode = args.mode ?? ctx.config.presets.applyMode;
    const structures: Ref[] = [];
    const components: { structure: Ref; label: string; types: string[] }[] = [];
    const hides: Ref[] = [];
    const results: { structure: Ref; nodes: readonly Node[] }[] = [];
    let title = args.preset;
    for (const s of structuresFor(ctx, args.target)) {
      const data = ctx.models.scene.structureData(s);
      if (!data || data.elementCount > ctx.config.preview.maxAtoms) continue;
      if (this.presets.appliesNow(s, args.preset) !== true) continue;
      const { preset, result } = this.presets.resolve(s, args.preset);
      if (!result) return undefined;
      title = this.presets.get(args.preset)?.title ?? preset.title;
      structures.push(s);
      const nodes = shownComponents(ctx, data, result.nodes);
      results.push({ structure: s, nodes });
      for (const n of nodes) {
        const types = (n.children ?? []).map((r) => String(r.params?.type));
        components.push({ structure: s, label: String(n.params?.label), types });
      }
      hides.push(...replaced(ctx, s, preset.adds ? 'add' : mode).components);
    }
    if (structures.length === 0) return undefined;
    const token = ++this.#token;
    this.#shown.set({
      preset: args.preset,
      title,
      mode,
      structures,
      components,
      hides,
      ms: performance.now() - t0,
    });
    // a preview that fails to draw shows nothing; what it drew so far goes with the next hide
    if (ctx.engine.canvas3d) this.#draw(token, results, hides).catch(() => {});
    return () => {
      if (this.#token === token) this.hide();
    };
  }

  /** No preview: the overlay taken away, what it hid shown again. */
  hide() {
    this.#token++;
    this.#undraw?.();
    this.#undraw = undefined;
    if (this.#shown.value) this.#shown.set(undefined);
  }

  /** The overlay: the result's representations over each structure, the replaced components hidden meanwhile. */
  async #draw(token: number, results: readonly { structure: Ref; nodes: readonly Node[] }[], hides: readonly Ref[]) {
    const { engine } = this.ctx;
    const canvas3d = engine.canvas3d!;
    const made: Representation.Any[] = [];
    const hidden: Representation.Any[] = [];
    const undraw = () => {
      for (const r of made) {
        canvas3d.remove(r);
        r.destroy();
      }
      for (const r of hidden) r.setState({ visible: true });
      canvas3d.requestDraw();
    };
    this.#undraw = undraw;
    const state = engine.state.data;
    for (const ref of hides) {
      for (const r of this.ctx.models.scene.children(ref).value) {
        const repr = (state.cells.get(r.id)?.obj?.data as { repr?: Representation.Any } | undefined)?.repr;
        if (repr?.state.visible) {
          repr.setState({ visible: false });
          hidden.push(repr);
        }
      }
    }
    const scope = engine.representation.structure;
    for (const { structure, nodes } of results) {
      const data = this.ctx.models.scene.structureData(structure);
      if (!data) continue;
      for (const n of nodes) {
        const loci = lociOf(compileTarget(engine, readTarget(String(n.params?.query ?? '')).select), data);
        const part: Structure = StructureElement.Loci.toStructure(loci);
        for (const r of n.children ?? []) {
          const p = (r.params ?? {}) as { type?: string; color?: string; typeParams?: object };
          if (!p.type || !scope.registry.has(p.type)) continue;
          const color = p.color && scope.themes.colorThemeRegistry.has(p.color) ? p.color : undefined;
          const params = createStructureRepresentationParams(engine, part, {
            type: p.type as never,
            typeParams: p.typeParams as never,
            ...(color ? { color: color as never } : {}),
          }) as { type: { name: string; params: object } };
          const provider = scope.registry.get(p.type);
          const repr = provider.factory({ graphics: canvas3d.graphics, ...scope.themes }, provider.getParams);
          repr.setTheme(Theme.create(scope.themes, { structure: part }, params as never));
          await repr.createOrUpdate(params.type.params, part).run();
          if (this.#token !== token) {
            repr.destroy();
            return;
          }
          canvas3d.add(repr);
          made.push(repr);
        }
      }
    }
    canvas3d.requestDraw();
  }

  dispose() {
    this.hide();
  }
}
