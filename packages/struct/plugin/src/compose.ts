/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Checking a spec (plugin › Composition › Parts): the core first, ids once, dependencies present and before their
// dependents (one later in the list is moved, with a warning; a cycle fails), features overridden by id (`null` takes
// one out, an object patches it); the behaviors composed in the parts' order, each overridden by id (plugin ›
// Behaviors › Composed). What fails is a coded error naming the parts (EC-11, EC-12, EC-221).

import { codeMessage } from './reporting/codes.js';
import { codedError } from './reporting/errors.js';
import { importWords } from './reporting/import-words.js';
import type { StructIssue } from './reporting/log.js';
import type { BehaviorLayer } from './behaviors/registry.js';
import type { StructBehavior } from './behaviors/types.js';
import { isLazy, type LazyStructExtension, type StructFeature, type StructPluginSpec } from './spec.js';

export type Part = StructFeature | LazyStructExtension;

export interface Composition {
  /** In order: the core, then dependencies before their dependents; features before extensions otherwise. */
  readonly parts: readonly Part[];
  /** The ids of the spec's extensions (their models go under `models.ext[id]`). */
  readonly extensions: ReadonlySet<string>;
  /** Command overrides by command id, with the part that owns the command (checked once commands are made). */
  readonly commandOverrides: ReadonlyMap<string, { readonly part: string; readonly patch: null | object }>;
  /** The behaviors to register, in order: each part's, its override applied (removed, replaced, patched). */
  readonly behaviors: readonly ComposedBehavior[];
  readonly issues: readonly StructIssue[];
}

export interface ComposedBehavior {
  readonly behavior: StructBehavior<any>;
  readonly owner: string;
  readonly patch: BehaviorLayer;
}

const CommandPart = /^(.+?)\.command\.(.+)$/;
const BehaviorPart = /^.+?\.behavior\..+$/;

function fail(code: Parameters<typeof codeMessage>[0], values: Record<string, unknown>, data?: unknown): never {
  throw codedError(code, codeMessage(code, values), undefined, undefined, data);
}

/** The features others need, as `@molstar/struct-plugin/default` exports them (their ids' words together). */
const Needed =
  /^(?:canvas|component|data|data-loads|export|focus|look|representation|scene|security|selection|session|shape|snapshots|structure|tools|camera|volume)$/;

/** What to write for dependencies that are not there; nothing for those that are not this package's. */
export function howToCompose(...ids: readonly string[]): string {
  const names = ids
    .filter((id) => Needed.test(id))
    .map((id) => id.replace(/(?:^|-)([a-z])/g, (_, c: string) => c.toUpperCase()));
  if (!names.length) return '';
  const line = importWords(names.join(', '), '@molstar/struct-plugin/default');
  return `: ${line} and add ${names.length > 1 ? 'them' : 'it'} to the spec's features`;
}

export function compose(spec: StructPluginSpec): Composition {
  const overrides = (spec.overrides ?? {}) as Readonly<Record<string, null | object | undefined>>;
  const listed: Part[] = [...spec.features, ...(spec.extensions ?? [])];
  const extensions = new Set((spec.extensions ?? []).map((e) => e.id));

  const limit: unknown = spec.config?.history?.limit;
  if (limit !== undefined && !(Number.isInteger(limit) && (limit as number) >= 0))
    fail('struct.compose.invalid-config', { path: 'history.limit', needed: 'a whole number, 0 (no undo) or more' });

  const seen = new Set<string>();
  for (const p of listed) {
    if (seen.has(p.id)) fail('struct.compose.duplicate-id', { id: p.id }, { id: p.id });
    seen.add(p.id);
  }
  if (spec.features[0]?.id !== 'core' || overrides.core === null) fail('struct.compose.core-missing', {});
  // An extension's command areas: its id and those its stub declares (plugin › Commands › Ids); no two declare one.
  const areas = new Map<string, string>();
  for (const p of spec.extensions ?? [])
    for (const area of [p.id, ...(isLazy(p) ? (p.stub.areas ?? []) : [])]) {
      const other = areas.get(area);
      if (other !== undefined && other !== p.id)
        fail('struct.compose.duplicate-area', { area, a: other, b: p.id }, { area, parts: [other, p.id] });
      areas.set(area, p.id);
    }

  const commandOverrides = new Map<string, { part: string; patch: null | object }>();
  for (const [id, patch] of Object.entries(overrides)) {
    if (seen.has(id) || BehaviorPart.test(id)) continue;
    const m = CommandPart.exec(id);
    if (!m || !seen.has(m[1])) fail('struct.compose.unknown-override', { id }, { id });
    const other = commandOverrides.get(m[2]);
    if (other)
      fail(
        'struct.compose.override-conflict',
        { id: m[2], a: other.part, b: m[1] },
        { id: m[2], parts: [other.part, m[1]] },
      );
    commandOverrides.set(m[2], { part: m[1], patch: patch ?? null });
  }
  // A part's own override: `null` takes it out, an object patches its fields (a title, its dependencies).
  const parts = listed
    .filter((p) => overrides[p.id] !== null)
    .map((p) => {
      const patch = overrides[p.id];
      return patch ? ({ ...p, ...patch } as Part) : p;
    });

  // Dependencies: present, then each part after what it needs (a stable order, the list's otherwise).
  const byId = new Map(parts.map((p) => [p.id, p]));
  const dependsOf = (p: Part) => (isLazy(p) ? [] : (p.depends ?? []));
  // (all that is missing at once: one an error would be a try each)
  const missing = [...new Set(parts.flatMap((p) => dependsOf(p).filter((d) => !byId.has(d))))];
  if (missing.length) {
    const { id } = parts.find((p) => dependsOf(p).includes(missing[0]))!;
    fail(
      'struct.compose.missing-dependency',
      { id, dependency: missing[0], add: howToCompose(...missing) },
      { id, needs: missing[0] },
    );
  }
  const issues: StructIssue[] = [];
  const ordered: Part[] = [];
  const placed = new Set<string>();
  const visiting: string[] = [];
  const place = (p: Part) => {
    if (placed.has(p.id)) return;
    const at = visiting.indexOf(p.id);
    if (at >= 0) {
      const ids = [...visiting.slice(at), p.id].join(' → ');
      fail('struct.compose.cycle', { ids }, { ids: [...visiting.slice(at), p.id] });
    }
    visiting.push(p.id);
    for (const d of dependsOf(p)) {
      const dep = byId.get(d) as Part;
      if (!placed.has(d) && parts.indexOf(dep) > parts.indexOf(p)) {
        const code = 'struct.compose.dependency-order';
        issues.push({
          code,
          severity: 'warning',
          message: codeMessage(code, { id: p.id, dependency: d }),
          source: p.id,
        });
      }
      place(dep);
    }
    visiting.pop();
    placed.add(p.id);
    ordered.push(p);
  };
  for (const p of parts) place(p);

  return { parts: ordered, extensions, commandOverrides, behaviors: composeBehaviors(ordered, overrides), issues };
}

/**
 * Each part's behaviors in the composed order, then overridden by id: `null` removes one, a behavior replaces it in
 * its place, `{ enabled, params }` patches its defaults. An id twice fails `struct.compose.duplicate-id`; an override
 * nobody registers `struct.compose.unknown-override` (EC-221), a lazy part's checked against its stub.
 */
function composeBehaviors(parts: readonly Part[], overrides: Readonly<Record<string, null | object | undefined>>) {
  const owners = new Map<string, string>();
  const out: ComposedBehavior[] = [];
  const own = (id: string, part: string) => {
    const other = owners.get(id);
    if (other !== undefined) fail('struct.compose.duplicate-id', { id }, { id, owners: [other, part] });
    owners.set(id, part);
  };
  for (const p of parts) {
    if (isLazy(p)) {
      for (const b of p.stub.behaviors ?? []) own(b.id, p.id);
      continue;
    }
    for (const b of p.behaviors ?? []) {
      own(b.id, p.id);
      const composed = overriddenBehavior(b, p.id, overrides[b.id]);
      if (composed) out.push(composed);
    }
  }
  for (const id of Object.keys(overrides))
    if (BehaviorPart.test(id) && !owners.has(id)) fail('struct.compose.unknown-override', { id }, { id });
  return out;
}

/**
 * One behavior with its override (plugin › Behaviors › Composed): `null` leaves it out, a behavior replaces it (the same
 * id and params' names), an object patches its defaults. A lazy part's apply when it loads (plugin › Extensions › Lazy).
 */
export function overriddenBehavior(
  b: StructBehavior<any>,
  owner: string,
  o: null | object | undefined,
): ComposedBehavior | undefined {
  if (o === null) return undefined;
  if (o && typeof (o as StructBehavior).register === 'function') {
    // a replacement keeps the id and the params (their names): other params are another behavior
    const r = o as StructBehavior<any>;
    // params from the engine are not known yet: compared by id only (plugin › Behaviors › Composed)
    const resolved = typeof r.params === 'function' || typeof b.params === 'function';
    const names = (x: StructBehavior<any>) => (resolved ? '' : Object.keys(x.params).sort().join(', '));
    const problem =
      r.id !== b.id
        ? `a replacement keeps the id (it has "${r.id}")`
        : names(r) !== names(b)
          ? `a replacement keeps the params (${names(b) || 'none'}; it has ${names(r) || 'none'})`
          : undefined;
    if (problem) fail('struct.compose.invalid-options', { id: b.id, problem }, { id: b.id });
    return { behavior: r, owner, patch: {} };
  }
  return { behavior: b, owner, patch: (o ?? {}) as BehaviorLayer };
}
