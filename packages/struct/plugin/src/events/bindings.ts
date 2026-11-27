/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// `core.behavior.pointer-bindings` (plugin › Events › Bindings): what a gesture does, as a table: a key
// `<surface>.<gesture>[+<modifiers>][@<mode>]` → a command id, `null` to do nothing; the default is the interaction
// matrix. Every gesture on every surface reaches it before its event; the command runs with the gesture's target. A
// binding to a command the composition lacks is skipped, said once (EC-390). While a tool is on, the canvas is the
// tool's (plugin › Tools › Tool mode).

import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { codeMessage } from '../reporting/codes.js';
import type { BehaviorParams, Bindings, GestureInput, ModifierKeys, StructBehavior } from '../behaviors/types.js';

declare module '../behaviors/types.js' {
  interface StructBehaviorTable {
    /** The gesture table: `<surface>.<gesture>[+<modifiers>][@<mode>]` → a command id, `null` for nothing. */
    'core.behavior.pointer-bindings': { table: Bindings };
  }
}

/**
 * The interaction matrix: Interact keeps a plain click for focus; in Select a click toggles (adds, or removes what is
 * all selected: v5's selection mode); Shift+click extends and Cmd/Ctrl+click toggles on
 * every surface in both modes; a click on nothing resets the camera in Interact and clears the selection in
 * Select (Cmd/Ctrl+click on nothing resets there), as v5's; a double click focuses, on nothing it resets the camera in
 * both modes. Gestures: `click`, `click-link` (a click on a visual that links; a plain `click` when nothing takes it),
 * `dblclick`, `click-empty` and `dblclick-empty` (on nothing), `drag`.
 */
export const DefaultBindings: Bindings = {
  'canvas.click@interact': 'focus.set',
  'canvas.click@select': 'selection.toggle',
  'canvas.click-empty@interact': 'camera.reset',
  'canvas.click-empty@select': 'selection.clear',
  'canvas.click-empty+mod@select': 'camera.reset',
  'canvas.dblclick': 'focus.set',
  'canvas.dblclick-empty': 'camera.reset',
  '*.click+mod': 'selection.toggle',
  '*.click+shift': 'selection.extend',
  'sequence.click': 'selection.set',
  'sequence.dblclick': 'focus.set',
  'scene.dblclick': 'focus.set',
  'pae.click': 'selection.set',
  'pae.drag': 'highlight.mark',
};

/** Modifiers as a key writes them, in one order: `+alt`, `+mod` (Cmd or Ctrl), `+shift`. */
export function modifierSuffix(m: ModifierKeys): string {
  return `${m.alt ? '+alt' : ''}${m.control || m.meta ? '+mod' : ''}${m.shift ? '+shift' : ''}`;
}

/** A key in its canonical form (modifiers sorted, `ctrl`/`cmd`/`meta` as `mod`), or undefined when it is not one. */
export function canonicalBinding(key: string): string | undefined {
  const m = /^([^.+@]+)\.([a-z-]+)((?:\+[a-z]+)*)(?:@([a-z]+))?$/.exec(key);
  if (!m) return undefined;
  const mods = new Set(
    m[3]
      .split('+')
      .filter(Boolean)
      .map((x) => (x === 'ctrl' || x === 'cmd' || x === 'meta' || x === 'control' ? 'mod' : x)),
  );
  const suffix = modifierSuffix({
    alt: mods.has('alt'),
    control: mods.has('mod'),
    meta: false,
    shift: mods.has('shift'),
  });
  return `${m[1]}.${m[2]}${suffix}${m[4] ? `@${m[4]}` : ''}`;
}

/** The table's binding for a gesture: the surface's over `*`, with the mode over without; `undefined`: none. */
export function bindingFor(
  table: ReadonlyMap<string, string | null>,
  g: Pick<GestureInput, 'surface' | 'gesture' | 'modifiers' | 'target'>,
  mode: string,
): string | null | undefined {
  // a click or a double click on nothing is its own gesture: never a command run without its target
  const gesture =
    g.target === undefined && (g.gesture === 'click' || g.gesture === 'dblclick') ? `${g.gesture}-empty` : g.gesture;
  const tail = `${gesture}${modifierSuffix(g.modifiers)}`;
  for (const key of [`${g.surface}.${tail}@${mode}`, `${g.surface}.${tail}`, `*.${tail}@${mode}`, `*.${tail}`]) {
    const v = table.get(key);
    if (v !== undefined) return v;
  }
  return undefined;
}

/** What a binding's command runs with: the gesture's target, an owner for a mark. */
function argsOf(command: string, g: GestureInput): object {
  if (g.target === undefined) return {};
  return command === 'highlight.mark' ? { owner: g.surface, target: g.target } : { target: g.target };
}

export const PointerBindings: StructBehavior<BehaviorParams<'core.behavior.pointer-bindings'>> = {
  id: 'core.behavior.pointer-bindings',
  label: 'Pointer bindings',
  description: 'What a click, a double click or a drag does on each surface',
  params: { table: PD.Value<Bindings>(DefaultBindings) },
  triggers: [{ gesture: '*' }],
  explain: ({ table }) =>
    Object.entries(table)
      .filter((e): e is [string, string] => typeof e[1] === 'string')
      .map(([trigger, label]) => ({ trigger, label })),
  register(ctx, params) {
    let table = new Map<string, string | null>();
    let said = '';
    const read = (bindings: Bindings) => {
      const next = new Map<string, string | null>();
      const skipped: string[] = [];
      for (const [key, command] of Object.entries(bindings)) {
        const k = canonicalBinding(key) ?? key;
        if (command === null || ctx.hasCommand(command)) {
          next.set(k, command);
          continue;
        }
        // kept as nothing, so a less specific key never takes the gesture; a default one is the composition's
        // choice (the minimal spec has no selection), said only when a host or a person named it
        next.set(k, null);
        if (DefaultBindings[key] !== command) skipped.push(`${k} → ${command}`);
      }
      table = next;
      // one issue for the skipped set, said again only when it changes
      const now = skipped.join(', ');
      if (now && now !== said) {
        const code = 'struct.binding.missing-command';
        ctx.report({ code, severity: 'info', message: codeMessage(code, { bindings: now }) });
      }
      said = now;
    };
    read(params.table);
    ctx.gesture('*', (g) => {
      // a tool on takes the canvas's gestures (plugin › Tools › Tool mode): the table yields them
      if (g.surface === 'canvas' && (ctx.models as { tool?: { value: unknown } }).tool?.value) return undefined;
      const selection = (ctx.models as { selection?: { mode: { value: string } } }).selection;
      const command = bindingFor(table, g, selection?.mode.value ?? 'interact');
      // a double click on nothing runs not again what its first click ran (plugin › Events › A double click)
      if (!command || command === g.ran) return undefined;
      void ctx.run(command, argsOf(command, g));
      return command;
    });
    return { update: (p) => read(p.table), unregister: () => {} };
  },
};
