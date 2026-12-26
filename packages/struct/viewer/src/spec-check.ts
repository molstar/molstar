/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A host's spec made whole and checked before anything is made (viewer › Composition, Refused by name): a field left out
// is the default's, a part that cannot draw or a field no part has is refused, the nearest name said.

import type { StructPlugin } from '@molstar/struct-plugin';
import { fieldsOf } from '@molstar/ui/commands/fields';
import { checkArgs } from '@molstar/ui/commands/validate';
import { paramField } from '@molstar/ui/forms/param-fields';
import { plainOverrides, plainPart } from './part-check.js';
import { checkShape, meant, taken } from './shape.js';
import { SpecShape } from './spec-shapes.js';
import { DefaultStructViewerSpec, type PlaceContribution, type StructViewerSpec } from './spec.js';

/**
 * `spec` over the default (one level into its groups: `layout: { mode }` keeps the other widths). The order lists are
 * the default's only with its `places`: a host's own places come in their own order.
 */
export function wholeSpec(spec: StructViewerSpec): StructViewerSpec {
  checkShape("The viewer's spec", SpecShape, spec);
  const base = DefaultStructViewerSpec() as unknown as Record<string, unknown>;
  if (spec.places) for (const list of ['tabs', 'cards', 'toolbar']) delete base[list];
  const out = { ...base };
  const { fields } = SpecShape as unknown as {
    readonly fields: Readonly<Record<string, { readonly fields?: object }>>;
  };
  for (const [k, v] of Object.entries(taken(spec, Object.keys(fields)))) {
    const group = fields[k].fields;
    out[k] = group ? { ...(base[k] as object), ...taken(v as object, Object.keys(group)) } : v;
  }
  for (const list of ['places', 'add']) if (out[list]) out[list] = (out[list] as PlaceContribution[]).map(plainPart);
  if (out.overrides) out.overrides = plainOverrides(out.overrides);
  return out as unknown as StructViewerSpec;
}

/**
 * Says what of the page's own names nothing the plugin or the viewer has, once both are made: a command, its values, a
 * behavior, a view. A warning each: a slim plugin may lack one on purpose.
 */
export function sayUnknown(plugin: StructPlugin, given: StructViewerSpec, parts: readonly PlaceContribution[]) {
  const say = (source: string, code: string, text: string) =>
    plugin.models.log.write({ text, kind: 'warning', code: `struct.viewer.${code}`, source });
  const { commands } = plugin;
  const command = (source: string, id: string, what: string) => {
    if (commands.get(id)) return true;
    const ids = commands.commands.value.map((c) => c.id);
    say(source, 'unknown-command', `${what}: there is no command '${id}'${meant(id, ids)}`);
    return false;
  };
  const own = new Set((given.add ?? []).map((p) => p.id));
  const overrides = (given.overrides ?? {}) as Readonly<Record<string, object | null | undefined>>;
  for (const p of parts) {
    const part = p as { readonly command?: string; readonly needs?: string; readonly values?: object };
    const wrote = (k: keyof typeof part) => part[k] !== undefined && (own.has(p.id) || k in (overrides[p.id] ?? {}));
    if (wrote('needs')) command(p.id, part.needs!, `'${p.id}' is not shown`);
    if (wrote('command') && !command(p.id, part.command!, `'${p.id}' is not shown`)) continue;
    const why = wrote('values') && part.command ? valuesWhy(plugin, part.command, part.values!) : undefined;
    if (why) say(p.id, 'invalid-value', `A press of '${p.id}' fails: ${why}`);
  }
  // the default spec's own, given whole, are not the page's
  const base = DefaultStructViewerSpec();
  const theirs = (ids: readonly string[] | undefined, ours: readonly string[] | undefined) =>
    (ids ?? []).filter((id) => !ours?.includes(id));
  const behaviors = plugin.behaviors.list().map((b) => b.id);
  for (const id of theirs(given.settings?.behaviorsFirst, base.settings?.behaviorsFirst))
    if (!behaviors.includes(id))
      say(id, 'unknown-behavior', `'settings.behaviorsFirst': there is no behavior '${id}'${meant(id, behaviors)}`);
  for (const id of theirs(Object.keys(given.menu?.forms ?? {}), Object.keys(base.menu?.forms ?? {})))
    command(id, id, "'menu.forms' has a form nothing opens");
  for (const [id, { view, section }] of Object.entries(given.menu?.places ?? {}))
    if (command(id, id, "'menu.places' has a place nothing opens") && !commands.offers('view.open', { view, section }))
      say(id, 'unknown-view', `'menu.places' puts '${id}' in '${section ?? view}', which this viewer has not`);
}

/** Why the command would refuse the values; none where it only knows at its press. */
function valuesWhy(plugin: StructPlugin, id: string, values: object): string | undefined {
  const c = plugin.commands.get(id);
  try {
    const params = c?.params?.(plugin.commands.context.value, values as never);
    return params && checkArgs(fieldsOf(params, paramField, c), values)?.message;
  } catch {
    return undefined;
  }
}
