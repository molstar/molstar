/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Alexander Rose <alexander.rose@weirdbyte.de>
 */

import type { PluginContext } from '@molstar/plugin/context';
import { getPluginExtensionKind, type PluginExtensionProvider } from '@molstar/plugin/extension-kinds';
import type { PluginRegistryEntry } from '@molstar/plugin/spec';
import type { CanvasEffect } from '@molstar/graphics/canvas3d/effects/effect-list';
import { PassKinds, type PassSet } from '@molstar/graphics/canvas3d/passes/pass-set';

/**
 * Per-kind plumbing of `PluginContext.register`: turns entries into registrations, checks them all for conflicts
 * before changing anything, applies them in the fixed order, and builds the undo.
 *
 * This module must not value-import catalogs; it only drives the registries and managers of the context.
 */
export { registerEntries };

/** One registration with the plugin: a provider and the registry or manager that counts it. */
interface Registration {
  /** What the conflict message calls the provider's registry. */
  readonly label: string;
  /** The registry or manager instance, to scope keys. */
  readonly scope: object;
  /** What the registry compares to tell the same provider from a different one under an existing key. */
  readonly identity: object;
  /** Keys the registry detects conflicts on, empty for identity-only registries. */
  readonly keys: readonly string[];
  findConflict(): string | undefined;
  add(): void;
  remove(): void;
  /** the extension kind of the provider (`PluginRegistryEntry.kinds`), by its id */
  readonly kind?: string;
  /** of a derived entry, in place of the last one's registration of its scope and key: not a conflict with it */
  replacing?: boolean;
  /** puts this provider in the place of `last`'s, in one step, where its registry can (`Target.replace`) */
  readonly replaceFrom?: (last: Registration) => void;
  readonly provider: unknown;
}

interface Target<P> {
  readonly label: string;
  readonly scope: object;
  findConflict(provider: P): string | undefined;
  add(provider: P): void;
  remove(provider: P): void;
  /** `next` in the place of `previous` (of its key) in one step, e.g. a derived effect made again */
  replace?(previous: P, next: P): void;
}

function registration<P>(
  target: Target<P>,
  provider: P,
  identity: object,
  keys: readonly string[] = [],
  kind?: string,
): Registration {
  return {
    label: target.label,
    scope: target.scope,
    identity,
    keys,
    kind,
    provider,
    findConflict: () => target.findConflict(provider),
    add: () => target.add(provider),
    remove: () => target.remove(provider),
    replaceFrom: target.replace && ((last) => target.replace!(last.provider as P, provider)),
  };
}

type ThemeRegistryLike<P> = {
  findConflict(p: P): string | undefined;
  add(p: P): void;
  remove(p: P): void;
};

function registryTarget<P>(label: string, registry: ThemeRegistryLike<P>): Target<P> {
  return {
    label,
    scope: registry,
    findConflict: (p) => registry.findConflict(p),
    add: (p) => registry.add(p),
    remove: (p) => registry.remove(p),
  };
}

function targets(plugin: PluginContext) {
  const { structure, volume, particles } = plugin.representation;
  const { hierarchy, representation } = plugin.builders.structure;
  const { dataFormats, bondProviders } = plugin;
  const { lociLabels, markdownExtensions, dragAndDrop, animation } = plugin.managers;
  const queries = plugin.query.structure.registry;
  const actions = plugin.state.data.actions;
  const { extensionProviders } = plugin;
  /** the targets of the extension kinds, by id: the scope of their keys within a registration */
  const kinds = new Map<string, Target<PluginExtensionProvider>>();

  return {
    extension(id: string): Target<PluginExtensionProvider> {
      let target = kinds.get(id);
      if (target) return target;
      const kind = getPluginExtensionKind(id);
      const label = kind?.label ?? `Extension '${id}' provider`;
      target = {
        label,
        scope: { kind: id },
        findConflict: (p) => {
          if (!kind) return `Extension kind '${id}' is not defined (import its module).`;
          const invalid = kind.validate?.(p);
          if (invalid) return `${label} '${p.id}': ${invalid}.`;
          const listed = extensionProviders.find(id, p.id);
          if (listed && listed !== p) return `${label} '${p.id}' is already listed by a different provider.`;
          return undefined;
        },
        add: (p) => extensionProviders.add(id, p),
        remove: (p) => extensionProviders.remove(id, p),
      };
      kinds.set(id, target);
      return target;
    },
    scopes: {
      structure: {
        colorThemes: registryTarget('Structure color theme', structure.themes.colorThemeRegistry),
        sizeThemes: registryTarget('Structure size theme', structure.themes.sizeThemeRegistry),
        representations: registryTarget('Structure representation', structure.registry),
      },
      volume: {
        colorThemes: registryTarget('Volume color theme', volume.themes.colorThemeRegistry),
        sizeThemes: registryTarget('Volume size theme', volume.themes.sizeThemeRegistry),
        representations: registryTarget('Volume representation', volume.registry),
      },
      particles: {
        colorThemes: registryTarget('Particles color theme', particles.themes.colorThemeRegistry),
        sizeThemes: registryTarget('Particles size theme', particles.themes.sizeThemeRegistry),
        representations: registryTarget('Particles representation', particles.registry),
      },
    },
    formats: registryTarget('Data format', dataFormats),
    bondProviders: registryTarget('Bond provider', bondProviders),
    hierarchyPresets: {
      label: 'Trajectory hierarchy preset',
      scope: hierarchy,
      findConflict: (p) => hierarchy.findConflict(p),
      add: (p) => hierarchy.registerPreset(p),
      remove: (p) => hierarchy.unregisterPreset(p),
    } satisfies Target<any>,
    representationPresets: {
      label: 'Structure representation preset',
      scope: representation,
      findConflict: (p) => representation.findConflict(p),
      add: (p) => representation.registerPreset(p),
      remove: (p) => representation.unregisterPreset(p),
    } satisfies Target<any>,
    selectionQueries: registryTarget('Structure selection query', queries),
    lociLabels: {
      label: 'Loci label provider',
      scope: lociLabels,
      findConflict: (p) => lociLabels.findConflict(p),
      add: (p) => lociLabels.addProvider(p),
      remove: (p) => lociLabels.removeProvider(p),
    } satisfies Target<any>,
    markdownExtensions: {
      label: 'Markdown extension',
      scope: markdownExtensions,
      findConflict: (p) => markdownExtensions.findConflict(p),
      add: (p) => markdownExtensions.registerExtension(p),
      remove: (p) => markdownExtensions.removeExtension(p),
    } satisfies Target<any>,
    dragAndDrop: {
      label: 'Drag and drop handler',
      scope: dragAndDrop,
      findConflict: (p) => dragAndDrop.findConflict(p),
      add: (p) => dragAndDrop.addEntry(p),
      remove: (p) => dragAndDrop.removeEntry(p),
    } satisfies Target<any>,
    actions: {
      label: 'Action',
      scope: actions,
      findConflict: (a) => actions.findConflict(a),
      add: (a) => actions.add(a),
      remove: (a) => actions.remove(a),
    } satisfies Target<any>,
    effects: {
      ...registryTarget<CanvasEffect>('Canvas effect', plugin.canvas3dEffects),
      replace: (_previous, next) => plugin.canvas3dEffects.replace(next),
    } satisfies Target<CanvasEffect>,
    passes: registryTarget<PassSet>('Canvas pass', plugin.canvas3dPasses),
    animations: {
      label: 'Animation',
      scope: animation,
      findConflict: (a) => animation.findConflict(a),
      add: (a) => animation.register(a),
      remove: (a) => animation.unregister(a),
    } satisfies Target<any>,
  };
}

type Targets = ReturnType<typeof targets>;

/** A `PluginSpec.Action` wrapper carries the action; bare actions and transformers are registered as they are. */
function unwrapAction(a: NonNullable<PluginRegistryEntry['actions']>[number]) {
  return 'definition' in a ? a : a.action;
}

/** The registrations of one entry in the fixed order of the registry contract. */
function entryRegistrations(t: Targets, entry: PluginRegistryEntry, out: Registration[]) {
  const scopes = [
    [entry.structure, t.scopes.structure],
    [entry.volume, t.scopes.volume],
    [entry.particles, t.scopes.particles],
  ] as const;
  for (const [scope, target] of scopes) {
    for (const p of scope?.themes?.color ?? []) out.push(registration(target.colorThemes, p, p, [p.name]));
    for (const p of scope?.themes?.size ?? []) out.push(registration(target.sizeThemes, p, p, [p.name]));
    for (const p of scope?.representations ?? []) out.push(registration(target.representations, p as any, p, [p.name]));
  }

  for (const p of entry.formats ?? []) out.push(registration(t.formats, p, p, [p.name]));
  // before the presets, which build structures with them
  for (const p of entry.structure?.bondProviders ?? []) out.push(registration(t.bondProviders, p, p, [p.name]));

  for (const p of entry.structure?.presets?.hierarchy ?? []) {
    out.push(registration(t.hierarchyPresets, p, p, p.alias === undefined ? [p.id] : [p.id, p.alias]));
  }
  for (const p of entry.structure?.presets?.representation ?? []) {
    out.push(registration(t.representationPresets, p, p, p.alias === undefined ? [p.id] : [p.id, p.alias]));
  }
  for (const q of entry.structure?.selectionQueries ?? []) out.push(registration(t.selectionQueries, q, q));

  for (const p of entry.lociLabels ?? []) out.push(registration(t.lociLabels, p, p));
  for (const p of entry.markdownExtensions ?? []) out.push(registration(t.markdownExtensions, p, p, [p.name]));
  // A drag-and-drop provider's identity is its handler function; entries with the same name and handler are the same.
  for (const p of entry.dragAndDrop ?? []) out.push(registration(t.dragAndDrop, p, p.handle, [p.name]));
  for (const a of entry.actions ?? []) {
    const action = unwrapAction(a);
    // Actions are counted by id and never conflict. The action object (not the wrapper) is the identity.
    out.push(registration(t.actions, action, action));
  }
  for (const p of entry.animations ?? []) out.push(registration(t.animations, p, p, [p.name]));
  for (const e of entry.canvas3d?.effects ?? []) out.push(registration(t.effects, e, e, [e.id]));
  // a pass per kind (`PassSet`): its class the identity
  const passes = entry.canvas3d?.passes;
  for (const kind of PassKinds) {
    const pass = passes?.[kind];
    if (pass) out.push(registration(t.passes, { [kind]: pass } as PassSet, pass, [kind]));
  }
  // the extension kinds' providers, last: what a kind derives of them follows (`registerEntries`)
  for (const [kind, providers] of Object.entries(entry.kinds ?? {})) {
    const target = t.extension(kind);
    for (const p of providers) out.push(registration(target, p, p, [p.id], kind));
  }
}

/** Every conflict with existing registrations, and between registrations of the input. */
function findConflicts(registrations: readonly Registration[]) {
  const conflicts: string[] = [];
  const seen = new Map<object, Map<string, Registration>>();
  for (const r of registrations) {
    // a derived entry's registration in place of the last one's is no conflict with it
    const existing = r.replacing ? undefined : r.findConflict();
    if (existing) conflicts.push(existing);

    let keys = seen.get(r.scope);
    if (!keys) seen.set(r.scope, (keys = new Map()));
    for (const key of r.keys) {
      const other = keys.get(key);
      if (other && other.identity !== r.identity) {
        conflicts.push(`${r.label} '${key}' is listed more than once with different providers.`);
      } else if (!other) {
        keys.set(key, r);
      }
    }
  }
  return conflicts;
}

/** The registrations each extension kind's derived entry made, per plugin, by the kind's id (`derive`) */
const Derived = new WeakMap<PluginContext, Map<string, Registration[]>>();

function derivedOf(plugin: PluginContext) {
  let derived = Derived.get(plugin);
  if (!derived) Derived.set(plugin, (derived = new Map()));
  return derived;
}

function sameList(a: readonly unknown[], b: readonly unknown[]) {
  return a.length === b.length && a.every((x, i) => x === b[i]);
}

/** The kinds whose lists `added` and `removed` change, with their lists after */
function changedKinds(plugin: PluginContext, added: readonly Registration[], removed: readonly Registration[]) {
  const providers = (rs: readonly Registration[], kind: string) =>
    rs.filter((r) => r.kind === kind).map((r) => r.identity as PluginExtensionProvider);
  const kinds = new Set<string>();
  for (const r of [...added, ...removed]) if (r.kind !== undefined) kinds.add(r.kind);
  const changed = new Map<string, readonly PluginExtensionProvider[]>();
  for (const kind of kinds) {
    const after = plugin.extensionProviders.listAfter(kind, providers(added, kind), providers(removed, kind));
    if (!sameList(after, plugin.extensionProviders.get(kind))) changed.set(kind, after);
  }
  return changed;
}

/**
 * The registrations of what the changed kinds derive of their lists after (`PluginExtensionKind.derive`), each
 * marked where it takes the place of the last derived entry's (its scope and key): undefined for a kind without
 * `derive`. A `derive` that throws throws, nothing changed yet
 */
function deriveRegistrations(
  plugin: PluginContext,
  t: Targets,
  changed: Map<string, readonly PluginExtensionProvider[]>,
) {
  const next = new Map<string, Registration[]>();
  const held = derivedOf(plugin);
  for (const [kind, after] of changed) {
    const derive = getPluginExtensionKind(kind)?.derive;
    if (!derive) continue;
    const entry = after.length > 0 ? derive(after) : {};
    if (entry.kinds) throw new Error(`Extension kind '${kind}': a derived entry cannot list extension providers.`);
    const registrations: Registration[] = [];
    entryRegistrations(t, entry, registrations);
    const last = held.get(kind) ?? [];
    for (const r of registrations) {
      r.replacing = last.some((l) => l.scope === r.scope && l.keys.some((k) => r.keys.includes(k)));
    }
    next.set(kind, registrations);
  }
  return next;
}

function conflictError(conflicts: readonly string[], what: string) {
  return new Error(
    `PluginContext.register: ${conflicts.length === 1 ? '1 conflict' : `${conflicts.length} conflicts`}, ${what}:\n${conflicts.map((c) => `  - ${c}`).join('\n')}`,
  );
}

/**
 * One change of the plugin's registries, atomic: `removed` removed, `added` added, and in place of what the kinds they
 * change derived before, what they derive now; checked before anything changes, every step undone where one throws
 * (the plugin as it was). Returns what was added
 */
function transact(
  plugin: PluginContext,
  t: Targets,
  added: readonly Registration[],
  removed: readonly Registration[],
  what: string,
) {
  const changed = changedKinds(plugin, added, removed);
  const next = deriveRegistrations(plugin, t, changed);
  const nextAll = [...next.values()].flat();
  const conflicts = findConflicts([...added, ...nextAll]);
  if (conflicts.length > 0) throw conflictError(conflicts, what);

  const held = derivedOf(plugin);
  const last = new Map<string, Registration[]>();
  for (const kind of next.keys()) last.set(kind, held.get(kind) ?? []);
  const undoSteps: (() => void)[] = [];
  try {
    for (const r of [...removed].reverse()) {
      r.remove();
      undoSteps.push(() => r.add());
    }
    // what a derived entry lists again in the last one's place (its scope and key) taken in one step where the
    // registry can (an effect made again: `EffectList.replace`), the rest of the last removed, the rest of it added
    const replaced = new Map<Registration, Registration>();
    for (const [kind, registrations] of next) {
      const previous = last.get(kind)!;
      for (const r of registrations) {
        if (!r.replacing || !r.replaceFrom) continue;
        const l = previous.find(
          (l) => !replaced.has(l) && l.scope === r.scope && l.keys.some((k) => r.keys.includes(k)),
        );
        if (l) replaced.set(l, r);
      }
    }
    const replacing = new Set(replaced.values());
    for (const registrations of last.values()) {
      for (const r of [...registrations].reverse()) {
        if (replaced.has(r)) continue;
        r.remove();
        undoSteps.push(() => r.add());
      }
    }
    for (const r of added) {
      r.add();
      undoSteps.push(() => r.remove());
    }
    for (const [l, r] of replaced) {
      r.replaceFrom!(l);
      undoSteps.push(() => l.replaceFrom!(r));
    }
    for (const r of nextAll) {
      if (replacing.has(r)) continue;
      r.add();
      undoSteps.push(() => r.remove());
    }
  } catch (e) {
    // a registry rejected something the checks did not predict: the plugin as it was
    for (let i = undoSteps.length - 1; i >= 0; i--) undoSteps[i]();
    throw e;
  }
  for (const [kind, registrations] of next) held.set(kind, registrations);
  for (const kind of changed.keys()) plugin.extensionProviders.changed.next(kind);
}

/**
 * Registers `entry` with `plugin` and returns an idempotent undo. Checks every provider for conflicts before changing
 * anything; on a conflict throws one error listing all of them and leaves the plugin unchanged. What an extension
 * kind derives of its providers (`PluginExtensionKind.derive`) is registered with them, in place of what it derived
 * before, in the same check
 */
function registerEntries(plugin: PluginContext, entry: PluginRegistryEntry | readonly PluginRegistryEntry[]) {
  const t = targets(plugin);
  const list: readonly PluginRegistryEntry[] = Array.isArray(entry)
    ? (entry as readonly PluginRegistryEntry[])
    : [entry as PluginRegistryEntry];

  const registrations: Registration[] = [];
  for (const e of list) entryRegistrations(t, e, registrations);
  transact(plugin, t, registrations, [], 'nothing was registered');

  let undone = false;
  return () => {
    if (undone) return;
    // undone once it went through (a derived entry that conflicts leaves it to try again)
    transact(plugin, targets(plugin), [], registrations, 'nothing was undone');
    undone = true;
  };
}
