/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Applying a preset (plugin › Presets › Apply): `structure.apply-preset` is one undo step, a `group` joined by the run's
// signal composing `component.remove` for what the mode replaces, then the result's components and representations
// written with the preset's tags (`preset:<id>` and its params' hash), and `appliedPreset` on the structure. Saved
// presets (plugin › Presets › Saved): `preset.save-current` and `preset.remove-saved` over the `presets` store.

import { hashMurmur32o } from '@molstar/core/data/util/hash-functions';
import type { Node } from '@molstar/core/repr/tree';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import type { PluginContext } from '@molstar/engine/context';
import { createStructureRepresentationParams } from '@molstar/engine/state/helpers/structure-representation-params';
import { StructureComponent } from '@molstar/engine/state/transforms/structure/selection';
import { StructureRepresentation3D } from '@molstar/engine/state/transforms/structure/representation';
import type { Cmd, StructGroupScope } from '../../commands/table.js';
import type { SceneDiff, StructCommand } from '../../commands/types.js';
import type { SavedComponent, SavedPresetData } from '../../models/look-config.js';
import { appliedTag, isAppliedTag, PresetParamsTagPrefix, PresetTagPrefix, presetOf } from '../../models/looks.js';
import { EngineTransformers } from '../../models/scene-kinds.js';
import { Changed, optional } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import type { StructStores } from '../../persistence/stores.js';
import { codedError } from '../../reporting/errors.js';
import type { StructFeatureContext } from '../../spec.js';
import { compileTarget, componentParent, componentTarget, drawnTarget, readerCompile } from '../component/index.js';
import { componentKey, readTarget, type Target, type TargetInput, targetTag } from '../component/target.js';
import type { LookRegistry } from './lazy.js';
import type { WrappedPreset } from './wrapped.js';
import type { StructPresetsModel } from './presets-model.js';
import { type PresetResult, presetValues, type StructPreset } from './presets.js';
import { structuresOf, targetOf } from './targets.js';
import { withPalette } from './themes.js';
import type { PaletteValue } from '../../models/look-config.js';

export type PresetApplyMode = 'keep-mine' | 'replace' | 'add';

declare module '../../commands/table.js' {
  interface StructCommandTable {
    /** One undo step; `mode` default `config.presets.applyMode` (`keep-mine`). */
    'structure.apply-preset': Cmd<
      { target?: TargetInput; preset: string; params?: object; mode?: PresetApplyMode },
      { nodes: readonly Ref[] }
    >;
    'preset.save-current': Cmd<{ target: TargetInput; title: string }, { id: string }>;
    'preset.remove-saved': Cmd<{ id: string }>;
  }
}

/** What the apply needs beside the context. */
export interface ApplyDeps {
  readonly presets: StructPresetsModel;
  readonly wrapped: ReadonlyMap<string, WrappedPreset>;
  readonly registry: LookRegistry;
  readonly palette: () => PaletteValue;
  readonly stores: () => StructStores | undefined;
}

/** The engine's mark on a component its presets made (`structure-component-<key>`): a load's look is a preset's. */
const EnginePresetComponentTag = 'structure-component-';

/** Whether a preset made the component: its `preset:` tag, or the engine's preset key (a load's representation preset). */
function presetMade(tags: readonly string[]): 'plugin' | 'engine' | undefined {
  if (presetOf(tags) !== undefined) return 'plugin';
  return tags.some((t) => t.startsWith(EnginePresetComponentTag)) ? 'engine' : undefined;
}

/**
 * What the mode replaces (plugin › Presets › Apply): all components (`replace`), the presets' (`keep-mine`), none
 * (`add`). Under keep-mine a preset's component that holds the person's own representations (EC-252) stays: only its
 * preset's representations go, and a result's component of the same target is written into it (`reuse`).
 */
export function replaced(
  ctx: StructFeatureContext,
  structure: Ref,
  mode: PresetApplyMode,
): { components: Ref[]; representations: Ref[]; reuse: Map<string, Ref> } {
  const out = { components: [] as Ref[], representations: [] as Ref[], reuse: new Map<string, Ref>() };
  if (mode === 'add') return out;
  const scene = ctx.models.scene;
  for (const c of scene.children(structure, 'components').value) {
    const made = presetMade(c.tags);
    if (mode === 'replace') {
      out.components.push(c.id);
      continue;
    }
    if (!made) continue;
    const reprs = scene.children(c.id).value.filter((n) => n.kind === 'representation');
    // under the engine's preset component every representation is the preset's; under ours, the untagged are the person's
    const mine = made === 'plugin' ? reprs.filter((r) => presetOf(r.tags) === undefined) : [];
    if (mine.length === 0) {
      out.components.push(c.id);
      continue;
    }
    out.representations.push(...reprs.filter((r) => !mine.includes(r)).map((r) => r.id));
    const target = drawnTarget(ctx, c.id);
    if (target)
      out.reuse.set(componentKey(compileTarget(ctx.engine, target.select, readerCompile(ctx, structure))), c.id);
  }
  return out;
}

/** Every cell under `ref` (itself excluded). */
function subtree(engine: PluginContext, ref: Ref, out = new Set<Ref>()): Set<Ref> {
  for (const c of engine.state.data.tree.children.get(ref)?.values() ?? []) {
    out.add(c);
    subtree(engine, c, out);
  }
  return out;
}

const presetTags = (id: string, params: unknown) => [
  `${PresetTagPrefix}${id}`,
  `${PresetParamsTagPrefix}${hashMurmur32o(params ?? {})}`,
];

/** A unique label among `taken` ("Ligand (2)"), for `add`. */
function uniqueLabel(label: string, taken: Set<string>): string {
  let out = label;
  for (let i = 2; taken.has(out); i++) out = `${label} (${i})`;
  taken.add(out);
  return out;
}

/**
 * A pure result written under a structure: its components (empty ones dropped; one kept by keep-mine reused), then
 * their representations, a lazy representation type or theme registered first.
 */
async function writeResult(
  ctx: StructFeatureContext,
  deps: ApplyDeps,
  structure: Ref,
  result: PresetResult,
  tags: readonly string[],
  mode: PresetApplyMode,
  reuse: ReadonlyMap<string, Ref>,
): Promise<Ref[]> {
  const { engine } = ctx;
  const parent = componentParent(engine, structure);
  const taken = new Set(ctx.models.scene.children(structure, 'components').value.map((c) => c.label));
  const b = engine.build();
  const made: { ref: Ref; node: Node; reused: boolean }[] = [];
  for (const node of result.nodes) {
    if (node.kind !== 'component') continue;
    const query = String(node.params?.query ?? '');
    // what it reads attached first (`helix`), as for a component of its own
    await ctx.targets.prepare(query);
    const target = readTarget(query, (t) => ctx.targets.readInput(t));
    const type = compileTarget(engine, target.select, readerCompile(ctx, structure));
    const kept = reuse.get(componentKey(type));
    if (kept) {
      made.push({ ref: kept, node, reused: true });
      continue;
    }
    const label = String(node.params?.label ?? query);
    const params = { type, nullIfEmpty: true, label: mode === 'add' ? uniqueLabel(label, taken) : label };
    const tag = targetTag(target, type);
    const ref = b.to(parent).apply(StructureComponent, params as never, { tags: [...tags, ...(tag ? [tag] : [])] }).ref;
    made.push({ ref, node, reused: false });
  }
  if (made.length === 0) return [];
  await b.commit();

  const state = engine.state.data;
  const themes = engine.representation.structure.themes.colorThemeRegistry;
  const clean = engine.build();
  const reprs = engine.build();
  const out: Ref[] = [];
  let removed = false;
  for (const { ref, node, reused } of made) {
    const own = state.cells.get(ref)?.obj?.data as Structure | undefined;
    // one kept may be empty for now (what it holds hidden): its representations are made over the structure's atoms
    const data = reused && !own?.elementCount ? ctx.models.scene.structureData(structure) : own;
    // nothing to show: the component goes, as the engine's presets drop theirs
    if (!data || data.elementCount === 0) {
      if (!reused) {
        clean.delete(ref);
        removed = true;
      }
      continue;
    }
    if (!reused) out.push(ref);
    for (const r of node.children ?? []) {
      const p = (r.params ?? {}) as { type?: string; color?: string; colorParams?: object; typeParams?: object };
      if (!p.type || !(await deps.registry.representation(p.type))) {
        ctx.report({
          code: 'struct.preset.missing-type',
          severity: 'warning',
          message: `No representation type '${p.type}': skipped`,
        });
        continue;
      }
      let color = p.color;
      if (color && !(await deps.registry.theme(color))) {
        // auto's quality theme, a host's theme: not composed, so the representation's own default
        ctx.report({
          code: 'struct.preset.missing-theme',
          severity: 'warning',
          message: `No color theme '${color}': the representation's default is used`,
        });
        color = undefined;
      }
      const params = createStructureRepresentationParams(engine, data, {
        type: p.type as never,
        typeParams: p.typeParams as never,
        ...(color ? { color: color as never, colorParams: p.colorParams as never } : {}),
      }) as { colorTheme: { name: string; params: Record<string, unknown> } };
      const provider = themes.get(params.colorTheme.name);
      params.colorTheme = {
        ...params.colorTheme,
        params: withPalette(provider.getParams({ structure: data }), params.colorTheme.params, deps.palette()),
      };
      const rref = reprs.to(ref).apply(StructureRepresentation3D, params as never, { tags: [...tags] }).ref;
      out.push(rref);
    }
  }
  if (removed) await clean.commit();
  await reprs.commit();
  return out;
}

/**
 * A wrapped engine preset applied for real, its provider and entry loaded and registered on first use; what it made
 * under the structure is tagged as the preset's.
 */
async function applyWrapped(
  ctx: StructFeatureContext,
  deps: ApplyDeps,
  structure: Ref,
  wrapped: WrappedPreset,
  params: object | undefined,
  tags: readonly string[],
): Promise<Ref[]> {
  const { engine } = ctx;
  const { provider, entry } = await wrapped.load();
  await deps.registry.ensure(`preset:${wrapped.preset.id}`, async () => entry);
  const before = subtree(engine, structure);
  await engine.builders.structure.representation.applyPreset(structure, provider, params);
  const b = engine.build();
  const made: Ref[] = [];
  for (const ref of subtree(engine, structure)) {
    if (before.has(ref)) continue;
    const t = engine.state.data.cells.get(ref)?.transform.transformer.id;
    if (t !== EngineTransformers.component && t !== EngineTransformers.structureRepresentation) continue;
    b.to(ref).tag([...tags]);
    made.push(ref);
  }
  if (made.length) await b.commit();
  return made;
}

/** The structures a call names: its target's, else the current ones. */
export function structuresFor(ctx: StructFeatureContext, target: TargetInput | undefined): readonly Ref[] {
  if (target !== undefined) return structuresOf(ctx.models.scene, targetOf(ctx, target));
  const refs = ctx.models.scene.resolveStructures().refs;
  if (refs.length === 0) throw codedError('struct.target.no-structure', 'No structure to apply it to');
  return refs;
}

function checkPreset(deps: ApplyDeps, structures: readonly Ref[], id: string): StructPreset {
  const preset = deps.presets.get(id);
  if (!preset) throw deps.presets.unknown(id);
  for (const s of structures) {
    const applies = deps.presets.appliesNow(s, id);
    if (applies !== true)
      throw codedError('struct.preset.not-applicable', applies, undefined, undefined, { structure: s });
  }
  return preset;
}

/** A component's target as a preset's query, if it generalizes (a keyword, `all`, a MolScript query). */
function queryOf(target: Target | undefined): string | undefined {
  const s = target?.select;
  if (!s) return undefined;
  if ('all' in s) return 'all';
  if ('keyword' in s) return s.keyword;
  if ('query' in s && (s.language === 'mol-script' || s.language === 'molscript')) return s.query;
  return undefined;
}

export function presetCommands(ctx: StructFeatureContext, deps: ApplyDeps): StructCommand[] {
  const { engine } = ctx;
  const scene = () => ctx.models.scene;

  const applyTo = async (
    scope: StructGroupScope,
    structure: Ref,
    id: string,
    params: object | undefined,
    mode: PresetApplyMode,
  ) => {
    const { preset, result, chosen } = deps.presets.resolve(structure, id, params);
    const effective: PresetApplyMode = preset.adds ? 'add' : mode;
    const gone = replaced(ctx, structure, effective);
    for (const ref of gone.representations) {
      const r = await scope.run('representation.remove', { ref });
      if (!r.ok) throw codedError(r.detail?.code ?? 'struct.preset.failed', r.message);
    }
    for (const ref of gone.components) {
      const r = await scope.run('component.remove', { ref });
      if (!r.ok) throw codedError(r.detail?.code ?? 'struct.preset.failed', r.message);
    }
    const tags = presetTags(id, params);
    let made: Ref[];
    if (result) {
      made = await writeResult(ctx, deps, structure, result, tags, effective, gone.reuse);
      for (const issue of result.issues ?? []) ctx.report(issue);
    } else {
      // a wrapped preset is in the registry only with what loads it
      const wrapped = deps.wrapped.get(preset.id)!;
      made = await applyWrapped(ctx, deps, structure, wrapped, preset.id === id ? params : undefined, tags);
    }
    // what the asked preset does after its nodes (a lazy extension's, applied through its part), in this one step
    const asked = deps.presets.get(id)!;
    if (asked.after) {
      const values = presetValues(asked, deps.presets.facts(structure), params);
      await asked.after(structure, values as never, async (command, args) => {
        const done = await scope.run(command, args as never);
        if (!done.ok) throw codedError(done.detail?.code ?? 'struct.preset.failed', done.message);
        return done;
      });
    }
    // the structure records what was applied: "Apply again" and "Reset to preset" after a reload
    const cell = engine.state.data.cells.get(structure)!;
    const b = engine.build();
    const to = b.to(structure);
    const old = (cell.transform.tags ?? []).filter(isAppliedTag);
    if (old.length) to.untag(old);
    to.tag(appliedTag({ id, params: params ?? {}, ...(chosen ? { chosen } : {}) }));
    await b.commit();
    return made;
  };

  const apply: StructCommand<
    { target?: TargetInput; preset: string; params?: object; mode?: PresetApplyMode },
    { nodes: readonly Ref[] }
  > = {
    id: 'structure.apply-preset',
    group: 'preset',
    needs: ['loaded-structure'],
    title: 'Apply preset',
    category: 'Structure',
    effect: 'commit',
    reshapesScene: true,
    params: () => ({
      target: optional(PD.Value<TargetInput>('')),
      preset: PD.Text('auto'),
      params: optional(PD.Value<object>({})),
      mode: optional(
        PD.Select<PresetApplyMode>('keep-mine', PD.arrayToOptions(['keep-mine', 'replace', 'add'] as const)),
      ),
    }),
    async run(args, _c, signal, options) {
      const structures = structuresFor(ctx, args.target);
      const preset = checkPreset(deps, structures, args.preset);
      const mode = args.mode ?? ctx.config.presets.applyMode;
      // one step: a group joined by this run's signal, composing the commands it needs (plugin › Presets › Apply)
      const r = await ctx.commands.group(
        `Preset: ${preset.title}`,
        async (scope) => {
          const nodes: Ref[] = [];
          for (const s of structures) nodes.push(...(await applyTo(scope, s, args.preset, args.params, mode)));
          return nodes;
        },
        undefined,
        // the lane run's own signal (the manager's), which a group joins; ours is chained with the plugin's stop
        { signal: options.signal ?? signal },
      );
      if (!r.ok) {
        const code = (r as { detail?: { code?: string } }).detail?.code ?? 'struct.preset.failed';
        throw codedError(code, r.message);
      }
      // a targeted apply says what to (plugin › History, Step labels); else the preset's own step
      // the step's words, loaded with the first step that needs them (off the app's start)
      const { nodeWords, StepWords, targetWords } = await import('../../commands/step-words.js');
      const to = args.target === undefined ? undefined : targetWords(args.target, nodeWords(scene()));
      const label = StepWords.preset(preset.title, to);
      return {
        ...Changed(`Preset: ${preset.title}`),
        label,
        ...(to !== undefined ? { target: '' } : {}),
        data: { nodes: r.value ?? [] },
      };
    },
    async dryRun(args) {
      const structures = structuresFor(ctx, args.target);
      checkPreset(deps, structures, args.preset);
      const mode = args.mode ?? ctx.config.presets.applyMode;
      const diff: { added: string[]; removed: string[]; changed: string[] } = { added: [], removed: [], changed: [] };
      for (const s of structures) {
        const { preset, result } = deps.presets.resolve(s, args.preset, args.params);
        if (!result) throw codedError('struct.preset.wrapped', `'${preset.id}' is an engine preset: no dry run`);
        // one form of id: `<structure>/<component label>`, for what goes and what comes
        const gone = replaced(ctx, s, preset.adds ? 'add' : mode).components;
        for (const ref of gone) diff.removed.push(`${s}/${scene().get(ref)?.label ?? ref}`);
        for (const n of result.nodes) if (n.kind === 'component') diff.added.push(`${s}/${String(n.params?.label)}`);
        diff.changed.push(s);
      }
      return diff satisfies SceneDiff;
    },
  };

  const saveCurrent: StructCommand<{ target: TargetInput; title: string }, { id: string }> = {
    id: 'preset.save-current',
    group: 'preset',
    needs: ['loaded-structure'],
    title: 'Save look as preset',
    category: 'Preset',
    // kept in storage, not the document: never undone (plugin › Persistence › Privacy)
    effect: 'view',
    params: () => ({ target: PD.Value<TargetInput>(''), title: PD.Text('') }),
    async run(args) {
      const title = args.title.trim();
      if (!title) throw codedError('struct.preset.no-title', 'A saved preset needs a title');
      const [structure] = structuresFor(ctx, args.target);
      const components: SavedComponent[] = [];
      const skipped: string[] = [];
      for (const c of scene().children(structure, 'components').value) {
        const query = queryOf(componentTarget(engine, c.id));
        if (!query) {
          skipped.push(c.label);
          continue;
        }
        const representations = scene()
          .children(c.id)
          .value.filter((n) => n.kind === 'representation')
          .map((n) => {
            const p = engine.state.data.cells.get(n.id)!.transform.params as {
              type: { name: string };
              colorTheme: { name: string };
            };
            return { type: p.type.name, color: p.colorTheme.name };
          });
        components.push({ query, label: c.label, representations });
      }
      if (skipped.length) {
        ctx.report({
          code: 'struct.preset.not-kept',
          severity: 'info',
          message: `Not kept (no query to write them as): ${skipped.join(', ')}`,
        });
      }
      // the settings feature is always composed: its stores are there
      const stores = deps.stores()!;
      const slug =
        title
          .toLowerCase()
          .replace(/[^a-z0-9]+/g, '-')
          .replace(/^-|-$/g, '') || 'look';
      const index = await stores.items('presets');
      let id = `saved:${slug}`;
      for (let i = 2; id in index || deps.presets.get(id); i++) id = `saved:${slug}-${i}`;
      const data: SavedPresetData = { id, title, components };
      await stores.writeItem('presets', id, data);
      await loadSaved(deps);
      return {
        data: { id },
        message: `Saved '${title}'${stores.keepsStore('presets') ? '' : ' for this visit'}`,
        changed: true,
      };
    },
  };

  const removeSaved: StructCommand<{ id: string }> = {
    id: 'preset.remove-saved',
    group: 'preset',
    title: 'Remove saved preset',
    category: 'Preset',
    effect: 'view',
    params: () => ({ id: PD.Text('') }),
    async run(args) {
      const saved = deps.presets.saved.value.find((p) => p.id === args.id);
      if (!saved || saved.saved !== 'person') {
        throw codedError('struct.preset.not-saved', `No saved preset '${args.id}' of yours`);
      }
      const stores = deps.stores()!;
      await stores.removeItem('presets', args.id);
      await loadSaved(deps);
      return { message: `Removed '${saved.title}'`, changed: true };
    },
  };

  return [apply, saveCurrent, removeSaved];
}

/** The person's saved presets read from the `presets` store into the registry. */
export async function loadSaved(deps: ApplyDeps): Promise<void> {
  const stores = deps.stores();
  if (!stores) return;
  const index = await stores.items('presets');
  const list: SavedPresetData[] = [];
  for (const id of Object.keys(index).sort()) {
    const item = await stores.readItem<SavedPresetData>('presets', id);
    if (item && Array.isArray(item.components)) list.push(item);
  }
  deps.presets.setSaved(list);
}
