/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Whether what was pointed at is in the selection, or is what is focused (viewer › Selection › Menus): what decides
// which menu opens on it.

import type { StructPlugin, Target } from '@molstar/struct-plugin';
import type {} from '@molstar/struct-plugin/default';

/** A target's resolution failing with these is a real "not in it": a pick of no structure, a node gone. */
const NotThere = new Set(['struct.target.no-structure', 'struct.scene.not-found']);

/**
 * Whether a target has atoms in the selection (viewer › Selection › Menus): the selection's menu on the canvas, a
 * scene node's Focus. Any other failure of the check is false too, but said in the log
 * (`struct.viewer.selection-check-failed`, a warning): never hidden.
 */
export function holdsSelection(plugin: StructPlugin, target: Target): boolean {
  const summary = plugin.models.selection?.summary.value;
  if (!summary || summary.empty || summary.count.atoms === 0) return false;
  return shares(plugin, target, { selection: true }, 'selection');
}

/** Whether a target has atoms in what is focused: its menu offers Clear focus in Focus's place. */
export function holdsFocus(plugin: StructPlugin, target: Target): boolean {
  const { focus } = plugin.models;
  const now = focus?.current.value?.target;
  if (!now) return false;
  const { structures } = target;
  if (Array.isArray(structures) && !structures.some((s) => focus.structures.value.includes(s))) return false;
  return shares(plugin, target, now.select, 'focus');
}

/** Whether two selects share an atom; a check that fails says so (see `holdsSelection`). */
function shares(plugin: StructPlugin, target: Target, select: Target['select'], what: string): boolean {
  try {
    const both = plugin.targets.resolve({
      ...(target.structures ? { structures: target.structures } : {}),
      select: { combine: 'intersect', of: [target.select, select] },
    });
    return both.count.atoms > 0;
  } catch (e) {
    const code = (e as { code?: unknown } | undefined)?.code;
    if (typeof code === 'string' && NotThere.has(code)) return false;
    plugin.models.log.write({
      text: `Could not tell whether it is in the ${what}: ${e instanceof Error ? e.message : String(e)}`,
      kind: 'warning',
      code: 'struct.viewer.selection-check-failed',
    });
    return false;
  }
}
