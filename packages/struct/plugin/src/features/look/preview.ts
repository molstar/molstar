/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A preset's hover preview (plugin › Presets › Menu): a pure preset's result built (a dry run, no engine edit) and
// shown as a transient overlay on the canvas, the components the mode replaces hidden meanwhile; taken away on leave,
// never a commit. The model says what is previewed (headless, a test reads it); the overlay is drawn only with a canvas
// (its port: the engine's, a test's stand-in). Each part is built as applying builds it: a child of the structure (its
// root's properties, its quality), its properties attached. Past `config.preview.maxAtoms` a structure has no preview;
// the dry run and the draw together within `config.presets.previewBudgetMs` (the clock port's time, a type's first build
// not counted), else skipped with the reason, never drawn late; coarse only past `config.presets.previewCoarseAtoms`.
// The mode is the Preset group's shared argument: a change redraws the preview shown.

import { type ReadonlyState, State } from '@molstar/core/reactive';
import type { Node } from '@molstar/core/repr/tree';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Structure } from '@molstar/model/model/structure/structure/structure';
import type { VisualQuality } from '@molstar/graphics/geo/geometry/base';
import type { Representation } from '@molstar/graphics/repr/representation';
import { getStructureQuality } from '@molstar/graphics/repr/util';
import { Theme } from '@molstar/graphics/theme/theme';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import { createStructureRepresentationParams } from '@molstar/engine/state/helpers/structure-representation-params';
import type { Ref } from '../../models/scene-types.js';
import type { StructFeatureContext } from '../../spec.js';
import { compileTarget, readerCompile } from '../component/index.js';
import { lociOf, readTarget, type TargetInput } from '../component/target.js';
import { type PresetApplyMode, replaced, structuresFor } from './apply.js';
import type { StructPresetsModel } from './presets-model.js';

/** What a result's component selects, compiled: its query is a target's text, read as applying reads it. */
const compiledQuery = (ctx: StructFeatureContext, n: Node) =>
  compileTarget(
    ctx.engine,
    readTarget(String(n.params?.query ?? ''), (t) => ctx.targets.readInput(t)).select,
    readerCompile(ctx),
  );

/** A result's components that select something in `structure` (an empty one is dropped, as applying drops it). */
export function shownComponents(ctx: StructFeatureContext, structure: Structure, nodes: readonly Node[]): Node[] {
  return nodes.filter(
    (n) => n.kind === 'component' && !StructureElement.Loci.isEmpty(lociOf(compiledQuery(ctx, n), structure)),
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
  /** The dry run's time, then with the draw's (ms, the clock port's). */
  readonly ms: number;
  /** Why it is not drawn (over the budget even coarse, over the size bound): the row says so. */
  readonly skipped?: string;
  /** Drawn coarse (`coarseQuality`): the applied one was over the budget before, past the size gate. */
  readonly coarse?: boolean;
}

/**
 * A coarse preview's quality for the quality a representation applies: a few steps down, never so low that a type loses
 * its look (the lowest is a cartoon's flat trace); none where the applied one is that low already.
 */
const Coarser: Partial<Record<VisualQuality, VisualQuality>> = {
  highest: 'low',
  higher: 'low',
  high: 'low',
  medium: 'low',
  low: 'lower',
};

/** The quality a representation of `part` applies (`auto`: by its root's size, as the engine resolves it). */
export function appliedQuality(part: Structure, typeParams: { quality?: VisualQuality } | undefined): VisualQuality {
  const q = typeParams?.quality ?? 'auto';
  return q === 'auto' ? getStructureQuality(part.root) : q;
}

/** A coarse preview's quality for a representation of `part`, or none (it applies one as low already). */
export function coarseQuality(
  part: Structure,
  typeParams: { quality?: VisualQuality } | undefined,
): VisualQuality | undefined {
  return Coarser[appliedQuality(part, typeParams)];
}

/**
 * A component's part as applying makes it: a child of the structure (`root` its root), so its root's properties (a
 * cartoon's secondary structure) and its `auto` quality are the applied one's, not those of a structure of its own.
 */
export function partOf(loci: StructureElement.Loci, structure: Structure): Structure {
  return Structure.create(StructureElement.Loci.toStructure(loci).units, { parent: structure.root });
}

/** What the overlay draws on: the engine's canvas, or a test's stand-in. */
export interface PreviewCanvas {
  add(repr: Representation.Any): void;
  remove(repr: Representation.Any): void;
  requestDraw(): void;
  readonly graphics?: unknown;
}

/** The overlay's ports: where it draws, how a representation is made, the time. */
export interface PreviewPorts {
  canvas(): PreviewCanvas | undefined;
  make(type: string, part: Structure, params: object, canvas: PreviewCanvas): Promise<Representation.Any>;
  now(): number;
}

interface PreviewArgs {
  readonly preset: string;
  readonly target?: TargetInput;
  readonly mode?: PresetApplyMode;
}

/** `plugin.models.lookMenu.preview`: the preset previewed now, and its overlay. */
export class PresetPreviewModel {
  readonly #shown = new State<PresetPreview | undefined>(undefined);
  readonly shown: ReadonlyState<PresetPreview | undefined> = this.#shown.asReadonly;
  /** A preview shown and its redraws (a change of mode) are one session: its removal ends it. */
  #session = 0;
  #token = 0;
  #args: PreviewArgs | undefined;
  #undraw: (() => void) | undefined;
  /** Previews over the budget even coarse, by preset, structure and version: skipped at once next time. */
  readonly #slow = new Map<string, string>();
  /** Previews over the budget at full quality, by the same key: drawn coarse at once next time. */
  readonly #coarse = new Set<string>();
  /** The representation types built once: a type's first build (its code, caches, pipelines) is not on the budget. */
  readonly #warm = new Set<string>();
  ports: PreviewPorts;

  constructor(
    private readonly ctx: StructFeatureContext,
    private readonly presets: StructPresetsModel,
  ) {
    const engine = ctx.engine;
    this.ports = {
      canvas: () => engine.canvas3d,
      make: async (type, part, params, canvas) => {
        const scope = engine.representation.structure;
        const provider = scope.registry.get(type);
        const typeParams = (params as { type: { params: object } }).type.params;
        // what it draws, as the state's representation transform takes it (`getData`: a type's own data of the part)
        const drawn = provider.getData?.(part, typeParams as never) ?? part;
        // its properties as applying attaches them (the transform): a cartoon's secondary structure, the theme's; on
        // the root, computed once for the structure
        const props = {
          runtime: SyncRuntimeContext,
          assetManager: engine.managers.asset,
          errorContext: engine.errorContext,
        };
        const data = { structure: drawn };
        // what was attached is released with it, or at once when the build fails part way
        const release: (() => void)[] = [];
        const releaseAll = () => {
          for (const r of release.splice(0).reverse()) r();
        };
        let repr: Representation.Any | undefined;
        try {
          release.push(() => provider.ensureCustomProperties?.detach(drawn));
          await provider.ensureCustomProperties?.attach(props, drawn);
          release.push(() => Theme.releaseDependencies(scope.themes, data, params as never));
          await Theme.ensureDependencies(props, scope.themes, data, params as never);
          const made = provider.factory({ graphics: canvas.graphics as never, ...scope.themes }, provider.getParams);
          repr = made;
          const destroy = made.destroy.bind(made);
          made.destroy = () => {
            destroy();
            releaseAll();
          };
          made.setTheme(Theme.create(scope.themes, data, params as never));
          await made.createOrUpdate(typeParams, drawn).run();
          return made;
        } catch (e) {
          // what it made goes with it, and what it attached
          if (repr) repr.destroy();
          else releaseAll();
          throw e;
        }
      },
      now: () => ctx.clock.now(),
    };
  }

  /** Why a preset on a structure is not previewed now (over the budget before, even coarse), if it is not. */
  slow(preset: string, structure: Ref): string | undefined {
    return this.#slow.get(this.#key(preset, structure));
  }

  /** Whether a preset on a structure is previewed coarse (its full preview was over the budget before). */
  coarse(preset: string, structure: Ref): boolean {
    return this.#coarse.has(this.#key(preset, structure));
  }

  #key(preset: string, structure: Ref) {
    return `${preset}|${structure}|${this.ctx.models.scene.get(structure)?.version}`;
  }

  /**
   * Previews a pure preset on the target's structures (or the current ones) in a mode; returns its removal, or nothing
   * when there is nothing to preview (a wrapped preset, nothing under the size bound).
   */
  show(args: PreviewArgs): (() => void) | undefined {
    const session = ++this.#session;
    if (!this.#show(args)) return undefined;
    return () => {
      if (this.#session === session) this.hide();
    };
  }

  /** The preview shown again in another mode (the group's shared argument changed); nothing shown, nothing. */
  remode(mode: PresetApplyMode) {
    const args = this.#args;
    if (args && this.#shown.value && args.mode !== mode) this.#show({ ...args, mode });
  }

  #show(args: PreviewArgs): boolean {
    this.#clear();
    const { ctx } = this;
    const t0 = this.ports.now();
    const budget = ctx.config.presets.previewBudgetMs;
    const mode = args.mode ?? ctx.config.presets.applyMode;
    const structures: Ref[] = [];
    const components: { structure: Ref; label: string; types: string[] }[] = [];
    const hides: Ref[] = [];
    const results: { structure: Ref; nodes: readonly Node[] }[] = [];
    let title = args.preset;
    let skipped: string | undefined;
    let coarse = false;
    let tooLarge: { structure: Ref; atoms: number } | undefined;
    for (const s of structuresFor(ctx, args.target)) {
      const data = ctx.models.scene.structureData(s);
      if (!data) continue;
      // no dry run of a huge structure per hover: said, not silent
      if (data.elementCount > ctx.config.preview.maxAtoms) {
        tooLarge ??= { structure: s, atoms: data.elementCount };
        continue;
      }
      if (this.presets.appliesNow(s, args.preset) !== true) continue;
      const { preset, result } = this.presets.resolve(s, args.preset);
      if (!result) return false;
      title = this.presets.get(args.preset)?.title ?? preset.title;
      skipped ??= this.slow(args.preset, s);
      coarse ||= this.coarse(args.preset, s);
      structures.push(s);
      const nodes = shownComponents(ctx, data, result.nodes);
      results.push({ structure: s, nodes });
      for (const n of nodes) {
        const types = (n.children ?? []).map((r) => String(r.params?.type));
        components.push({ structure: s, label: String(n.params?.label), types });
      }
      hides.push(...replaced(ctx, s, preset.adds ? 'add' : mode).components);
    }
    if (structures.length === 0) {
      if (!tooLarge) return false;
      const bound = ctx.config.preview.maxAtoms.toLocaleString('en-US');
      structures.push(tooLarge.structure);
      skipped = `No preview: ${tooLarge.atoms.toLocaleString('en-US')} atoms, over the ${bound} bound`;
    }
    const ms = this.ports.now() - t0;
    // the dry run alone over the budget: a coarse drawing would not help
    if (!skipped && ms > budget)
      skipped = this.#tooSlow(args.preset, structures, `No preview: its dry run over ${budget} ms`);
    this.#args = { ...args, mode };
    const token = ++this.#token;
    this.#shown.set({
      preset: args.preset,
      title,
      mode,
      structures,
      components,
      hides,
      ms,
      ...(skipped ? { skipped } : {}),
      ...(coarse && !skipped ? { coarse } : {}),
    });
    const canvas = this.ports.canvas();
    // a preview that fails to draw shows nothing; what it drew so far is taken away
    if (canvas && !skipped)
      this.#draw(token, canvas, results, hides, t0, args.preset, structures, coarse).catch(() => {
        if (this.#token === token) this.#undraw?.();
      });
    return true;
  }

  /** Skipped with `reason` now and at once next time (by preset, structure and version). */
  #tooSlow(preset: string, structures: readonly Ref[], reason: string): string {
    for (const s of structures) this.#slow.set(this.#key(preset, s), reason);
    return reason;
  }

  /** Past the size gate (`config.presets.previewCoarseAtoms`, the structures' atoms together): a preview may be coarse. */
  #gated(structures: readonly Ref[]): boolean {
    let atoms = 0;
    for (const s of structures) atoms += this.ctx.models.scene.structureData(s)?.elementCount ?? 0;
    return atoms > this.ctx.config.presets.previewCoarseAtoms;
  }

  /** No preview: the overlay taken away, what it hid shown again. */
  hide() {
    this.#session++;
    this.#clear();
    this.#args = undefined;
    if (this.#shown.value) this.#shown.set(undefined);
  }

  #clear() {
    this.#token++;
    this.#undraw?.();
    this.#undraw = undefined;
  }

  /** The overlay: the result's representations over each structure, the replaced components hidden meanwhile. */
  async #draw(
    token: number,
    canvas: PreviewCanvas,
    results: readonly { structure: Ref; nodes: readonly Node[] }[],
    hides: readonly Ref[],
    t0: number,
    preset: string,
    structures: readonly Ref[],
    coarse: boolean,
  ): Promise<void> {
    const { engine } = this.ctx;
    const made: Representation.Any[] = [];
    const building: Representation.Any[] = [];
    const hidden: { repr: Representation.Any; visible: boolean }[] = [];
    let added = false;
    const undraw = () => {
      for (const r of made) {
        canvas.remove(r);
        r.destroy();
      }
      for (const r of building) r.destroy();
      made.length = 0;
      building.length = 0;
      // each hidden representation as it was
      for (const h of hidden) h.repr.setState({ visible: h.visible });
      hidden.length = 0;
      canvas.requestDraw();
    };
    this.#undraw = undraw;
    const budget = this.ctx.config.presets.previewBudgetMs;
    const scope = engine.representation.structure;
    // a type's first build is not on the budget (its code, caches and pipelines, once): a small structure's preview is
    // never coarse because it came first
    let warming = 0;
    // built first, added only when all is built within the budget: never drawn late, never half
    for (const { structure, nodes } of results) {
      const data = this.ctx.models.scene.structureData(structure);
      if (!data) continue;
      for (const n of nodes) {
        const loci = lociOf(compiledQuery(this.ctx, n), data);
        const part = partOf(loci, data);
        for (const r of n.children ?? []) {
          const p = (r.params ?? {}) as { type?: string; color?: string; typeParams?: { quality?: VisualQuality } };
          if (!p.type || !scope.registry.has(p.type)) continue;
          const color = p.color && scope.themes.colorThemeRegistry.has(p.color) ? p.color : undefined;
          // coarse: a few quality steps down (a surface's resolution, a cartoon's segments), the type's look kept
          const quality = coarse ? coarseQuality(part, p.typeParams) : undefined;
          const typeParams = quality ? { ...p.typeParams, quality } : p.typeParams;
          const params = createStructureRepresentationParams(engine, part, {
            type: p.type as never,
            typeParams: typeParams as never,
            ...(color ? { color: color as never } : {}),
          });
          const t1 = this.ports.now();
          const repr = await this.ports.make(p.type, part, params, canvas);
          if (!this.#warm.has(p.type)) {
            this.#warm.add(p.type);
            warming += this.ports.now() - t1;
          }
          if (this.#token !== token) {
            // taken away meanwhile: what came after is not kept either
            repr.destroy();
            return;
          }
          building.push(repr);
          if (this.ports.now() - t0 - warming > budget) {
            undraw();
            const shown = this.#shown.value;
            if (!coarse && this.#gated(structures)) {
              // over the budget at the applied quality, past the size gate: once more coarse, on a budget of its own;
              // next time coarse at once
              for (const s of structures) this.#coarse.add(this.#key(preset, s));
              if (shown) this.#shown.set({ ...shown, coarse: true });
              return this.#draw(token, canvas, results, hides, this.ports.now(), preset, structures, true);
            }
            const skipped = this.#tooSlow(
              preset,
              structures,
              coarse ? `No preview: over ${budget} ms, even coarse` : `No preview: over ${budget} ms`,
            );
            if (shown) {
              const { coarse: _, ...rest } = shown;
              this.#shown.set({ ...rest, ms: this.ports.now() - t0, skipped });
            }
            return;
          }
        }
      }
    }
    for (const ref of hides) {
      for (const r of this.ctx.models.scene.children(ref).value) {
        const repr = (engine.state.data.cells.get(r.id)?.obj?.data as { repr?: Representation.Any } | undefined)?.repr;
        if (!repr) continue;
        hidden.push({ repr, visible: repr.state.visible });
        repr.setState({ visible: false });
      }
    }
    for (const r of building) {
      canvas.add(r);
      made.push(r);
      added = true;
    }
    building.length = 0;
    const shown = this.#shown.value;
    if (shown) this.#shown.set({ ...shown, ms: this.ports.now() - t0 });
    if (added || hidden.length) canvas.requestDraw();
  }

  dispose() {
    this.hide();
  }
}
