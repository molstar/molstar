/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Checking a spec (plugin › Composition › Parts): the core first, ids once, dependencies present and before their
// dependents (one later in the list is moved, with a warning; a cycle fails), features overridden by id (`null` takes
// one out, an object patches it). What fails is a coded error naming the parts (EC-11, EC-12, EC-221).

import { codeMessage } from './reporting/codes.js';
import { codedError } from './reporting/errors.js';
import type { StructIssue } from './reporting/log.js';
import { isLazy, type LazyStructExtension, type StructFeature, type StructPluginSpec } from './spec.js';

export type Part = StructFeature | LazyStructExtension;

export interface Composition {
  /** In order: the core, then dependencies before their dependents; features before extensions otherwise. */
  readonly parts: readonly Part[];
  /** The ids of the spec's extensions (their models go under `models.ext[id]`). */
  readonly extensions: ReadonlySet<string>;
  /** Command overrides by command id, with the part that owns the command (checked once commands are made). */
  readonly commandOverrides: ReadonlyMap<string, { readonly part: string; readonly patch: null | object }>;
  readonly issues: readonly StructIssue[];
}

const CommandPart = /^(.+?)\.command\.(.+)$/;

function fail(code: Parameters<typeof codeMessage>[0], values: Record<string, unknown>, data?: unknown): never {
  throw codedError(code, codeMessage(code, values), undefined, undefined, data);
}

export function compose(spec: StructPluginSpec): Composition {
  const overrides = spec.overrides ?? {};
  const listed: Part[] = [...spec.features, ...(spec.extensions ?? [])];
  const extensions = new Set((spec.extensions ?? []).map((e) => e.id));

  const seen = new Set<string>();
  for (const p of listed) {
    if (seen.has(p.id)) fail('struct.compose.duplicate-id', { id: p.id }, { id: p.id });
    seen.add(p.id);
  }
  if (spec.features[0]?.id !== 'core' || overrides.core === null) fail('struct.compose.core-missing', {});

  const commandOverrides = new Map<string, { part: string; patch: null | object }>();
  for (const [id, patch] of Object.entries(overrides)) {
    if (seen.has(id)) continue;
    const m = CommandPart.exec(id);
    if (!m || !seen.has(m[1])) fail('struct.compose.unknown-override', { id }, { id });
    const other = commandOverrides.get(m[2]);
    if (other)
      fail(
        'struct.compose.override-conflict',
        { id: m[2], a: other.part, b: m[1] },
        { id: m[2], parts: [other.part, m[1]] },
      );
    commandOverrides.set(m[2], { part: m[1], patch });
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
  for (const p of parts) {
    for (const d of dependsOf(p)) {
      if (!byId.has(d)) fail('struct.compose.missing-dependency', { id: p.id, dependency: d }, { id: p.id, needs: d });
    }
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

  return { parts: ordered, extensions, commandOverrides, issues };
}
