/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The `structure` and `node` formats (plugin › Commands, The adapter): what is loaded by its name, its number or its ref,
// the value the ref; and the same for lists of structures.
// Apart from the menu's chunk: a host's run reads it before any menu exists (a name resolved to its ref).

import { rankBy } from '@molstar/ui/text/match';
import type { CommandFormat } from '@molstar/ui/commands/types';
import { structuresThatCame } from '../models/scene-current.js';
import type { StructSceneModel } from '../models/scene.js';
import { namedStructures } from '../models/scene-labels.js';
import { codeMessage } from '../reporting/codes.js';
import { codedError } from '../reporting/errors.js';
import { oneLine } from '../security/text.js';
import {
  type NamedStructure,
  ownName,
  sharedName,
  structuresCalled,
  structuresInWords,
  takesAll,
} from '../selection/where.js';
import type { StructCommandContext } from './types.js';

type Ctx = StructCommandContext;

/** At most this many completions: a field's list is a screenful, the rest found by typing. */
const MaxCompletions = 24;

/** The names refs were shown by: a structure removed between the choice and the run is still said by its name. */
const Named = new Map<string, string>();
const MaxNamed = 256;

/** The loaded structures, each with its name as the scene's rows show it ("1CBS", "1CBS (2)"; EC-32). */
export function structuresOf(ctx: Ctx): (NamedStructure & { name: string })[] {
  const { scene } = ctx.models as { scene?: StructSceneModel };
  const all = scene ? namedStructures(scene) : [];
  return all.map((s) => {
    const name = s.name ?? s.ref;
    if (Named.get(s.ref) !== name) {
      if (Named.size >= MaxNamed) Named.delete(Named.keys().next().value as string);
      Named.set(s.ref, name);
    }
    return { ...s, name };
  });
}

/** The one loaded structure's ref, when exactly one is loaded (the menu's start for a `structure` field). */
export function soleStructure(ctx: Ctx): string | undefined {
  const { scene } = ctx.models as { scene?: StructSceneModel };
  const all = scene ? structuresThatCame(scene) : [];
  return all.length === 1 ? all[0] : undefined;
}

/**
 * `structure`: a loaded structure by its name, its number (`#1`) or its ref (`structuresCalled`), its value the ref; the loaded ones its choices, each by its
 * name, and its value reads as the name in the sentence. Empty is the command's own default; a name not loaded is
 * not found, naming the loaded ones (a ref gone since it was picked by its name).
 */
export const StructureFormat: CommandFormat<Ctx> = {
  hint: (ctx) => (structuresOf(ctx).length ? 'A loaded structure, by its name' : 'Nothing is loaded'),
  check(text, ctx) {
    const t = text.trim();
    // none named: the command's own default (the first, the current ones)
    if (!t) return { ok: true, value: '' };
    const all = structuresOf(ctx);
    const refs = structuresCalled(t, all);
    if (refs.length === 1) return { ok: true, value: refs[0] };
    if (refs.length) return { ok: false, code: 'struct.scene.ambiguous', ...sharedName(t, refs, all) };
    return {
      ok: false,
      notFound: true,
      code: 'struct.scene.not-found',
      message: `No structure “${oneLine(Named.get(t) ?? t, 80)}”`,
      hint: all.length ? `Loaded: ${structuresInWords(all)}.` : 'Nothing is loaded.',
    };
  },
  complete(text, ctx) {
    const q = text.trim();
    const rows = structuresOf(ctx).map((s) => ({ value: s.ref, label: s.name, detail: 'structure' }));
    if (!q) return rows.slice(0, MaxCompletions);
    return rankBy(rows, q, (r) => r.label).slice(0, MaxCompletions);
  },
  label: (value, ctx) => structuresOf(ctx).find((s) => s.ref === value)?.name ?? Named.get(value),
};

/**
 * `node`: a thing of the scene by its ref, a structure also by its name or number, what has a label of its own by that;
 * its value the ref. A name that several have is refused with their refs; a text that calls nothing goes on as it is: the
 * command says what it wants.
 */
export const NodeFormat: CommandFormat<Ctx> = {
  check(text, ctx) {
    const { scene } = ctx.models as { scene?: StructSceneModel };
    const t = text.trim();
    if (!t || !scene || scene.get(t)) return { ok: true, value: text };
    if (t.startsWith('@') && scene.get(t.slice(1))) return { ok: true, value: t.slice(1) };
    const all = structuresOf(ctx);
    const structures = structuresCalled(t, all);
    if (structures.length > 1) return { ok: false, code: 'struct.scene.ambiguous', ...sharedName(t, structures, all) };
    const refs = structures.length ? structures : nodesCalled(t, scene);
    if (refs.length < 2) return { ok: true, value: refs[0] ?? text };
    const under = (ref: string) => {
      const parent = all.find((s) => s.ref === scene.get(ref)?.parent);
      return parent ? `${ref} (of ${ownName(parent, all)})` : ref;
    };
    const left = refs.length > MaxCompletions ? ` and ${refs.length - MaxCompletions} more` : '';
    return {
      ok: false,
      code: 'struct.scene.ambiguous',
      message: codeMessage('struct.scene.ambiguous', { count: refs.length, what: 'nodes', name: oneLine(t, 80) }),
      hint: `Write one by its ref: ${refs.slice(0, MaxCompletions).map(under).join(', ')}${left}`,
    };
  },
  complete: () => [],
};

/** The nodes with a label, wherever they are. */
function nodesCalled(name: string, scene: StructSceneModel): string[] {
  const found: string[] = [];
  const visit = (nodes: readonly { id: string; label: string }[]) => {
    for (const n of nodes) {
      // (a map and its isosurface have one name: the map)
      if (n.label.toLowerCase() === name.toLowerCase()) found.push(n.id);
      else visit(scene.children(n.id).value);
    }
  };
  visit(scene.roots.value);
  return found;
}

/** The formats that read a name of the scene, by theirs. */
export const SceneFormats: ReadonlyMap<string, CommandFormat<Ctx>> = new Map([
  ['structure', StructureFormat],
  ['node', NodeFormat],
]);

/** Arguments by structure: one value for each. */
const ByStructure = ['targets', 'atoms'];

/**
 * Structures in a list (`structures`) or by which values are given (`targets`, `atoms`: a record) by their refs
 * (plugin › Commands, The adapter). One that is not there is left as it is: the command refuses it; a name that several
 * have is refused here.
 */
export function readStructures<A extends object>(args: A, ctx: Ctx): A {
  const { structures } = args as { structures?: unknown };
  const given = args as Record<string, unknown>;
  const records = ByStructure.filter((k) => given[k] && typeof given[k] === 'object' && !Array.isArray(given[k]));
  const isList = Array.isArray(structures) && structures.length > 0;
  if (!isList && !records.length) return args;
  const all = structuresOf(ctx);
  const refOf = <S>(s: S) => {
    if (typeof s !== 'string') return s;
    const refs = structuresCalled(s, all);
    if (refs.length < 2) return refs[0] ?? s;
    const { message, hint } = sharedName(s, refs, all);
    throw codedError('struct.scene.ambiguous', `${message}. ${hint}`);
  };
  const read = Object.fromEntries(
    records.map((k) => [k, Object.fromEntries(Object.entries(given[k] as object).map(([s, of]) => [refOf(s), of]))]),
  );
  return { ...args, ...read, ...(isList ? { structures: structures.map(refOf) } : {}) };
}

/** The names in a target that several structures have, which it takes all of: said with what the run did. */
export function saysAll(input: unknown, ctx: Ctx): string | undefined {
  const names = new Set<string>();
  const visit = (where: unknown) => {
    if (typeof where === 'string') names.add(/^([^:]{1,80}):\s/.exec(where)?.[1] ?? '');
    else if (Array.isArray(where)) where.slice(0, MaxCompletions).forEach(visit);
    else if (typeof where === 'object' && where !== null) {
      const { structure, structures, around } = where as Record<string, unknown>;
      for (const s of [structure, ...(Array.isArray(structures) ? structures : [])])
        if (typeof s === 'string') names.add(s);
      if (around !== undefined) visit(around);
    }
  };
  visit(input);
  names.delete('');
  // (the scene is read only for a target that names a structure)
  const all = names.size ? structuresOf(ctx) : [];
  if (all.length < 2) return undefined;
  const said = [...names].flatMap((name) => takesAll(name, all) ?? []);
  return said.length ? said.join('; ') : undefined;
}
