/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Scene's particle rows (viewer › Particles › Rows), headless, a chunk Scene loads at the first list: what a list's, a
// representation's and a cell's row shows (its words, facts, color mark, warning mark) and their "…" items, each
// action a command run as the person's. The inspectors are another chunk's (`particle-inspector.ts`).

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import type { ContextMenuItem } from '@molstar/ui/components/context-menu/context-menu';
import type { Ref } from '@molstar/struct-plugin';
import type { ParticleListInfo } from '@molstar/struct-plugin/default';
import { hexOf } from '../volume/volume-words.js';
import {
  failedText,
  ParticleCellIcon,
  ParticleListIcon,
  ParticleTypeIcons,
  ParticleTypeWords,
  listFactsText,
  particleTypes,
} from './particle-words.js';
import { particlesOf, type SceneParticlesHost } from './scene-particles.js';

/** A list's name less a format's "(frame N)" while the list has frames (its frame row says which shows). */
export function listLabel(label: string, list: ParticleListInfo | undefined): string {
  return (list?.frames?.count ?? 0) > 1 ? label.replace(/\s*\(frame \d+\)$/, '') : label;
}

export class ParticleRows {
  readonly lists: ReadonlyState<readonly ParticleListInfo[]>;

  constructor(private readonly host: SceneParticlesHost) {
    this.lists = particlesOf(host.plugin) ?? new State([]);
  }

  /** The list a list's, a representation's or a cell's row belongs to. */
  list(ref: Ref, kind: string): ReadonlyState<ParticleListInfo | undefined> {
    if (kind === 'particles') return derive(this.lists, (ls) => ls.find((l) => l.ref === ref));
    const parent = this.host.plugin.models.scene.get(ref)?.parent;
    return derive(this.lists, (ls) => ls.find((l) => l.ref === parent || l.representations.includes(ref)));
  }

  #repr(ref: Ref) {
    return derive(this.lists, (ls) => {
      for (const l of ls) for (const r of l.representationInfo) if (r.ref === ref) return r;
      return undefined;
    });
  }

  /**
   * A representation is named by its type, a cell is "Unit cell"; a list keeps its own name, less the frame a format
   * names it by ("Actin (frame 0)") while its frame row under it says which frame shows.
   */
  label(ref: Ref, kind: string): ReadonlyState<string> | undefined {
    if (kind === 'particles-cell') return new State('Unit cell');
    if (kind === 'particles') {
      const node = this.host.plugin.models.scene.node(ref);
      return derive([this.list(ref, kind), node], (l, n) => listLabel(n?.label ?? l?.label ?? '', l));
    }
    if (kind !== 'particles-representation') return undefined;
    const node = this.host.plugin.models.scene.node(ref);
    return derive([this.#repr(ref), node], (r, n) => (r ? (ParticleTypeWords[r.type] ?? r.type) : (n?.label ?? '')));
  }

  /** A list's count and targets; a representation's color theme in words. */
  facts(ref: Ref, kind: string): ReadonlyState<string> | undefined {
    if (kind === 'particles') return derive(this.list(ref, kind), listFactsText);
    if (kind === 'particles-representation') return derive(this.#repr(ref), (r) => r?.colorTheme.label ?? '');
    return undefined;
  }

  /** A representation's uniform color as a mark; none for a theme by value. */
  color(ref: Ref, kind: string): ReadonlyState<string | undefined> | undefined {
    if (kind !== 'particles-representation') return undefined;
    return derive(this.#repr(ref), (r) => (r?.color !== undefined ? hexOf(r.color) : undefined));
  }

  icon(ref: Ref, kind: string): ReadonlyState<string> | undefined {
    if (kind === 'particles') return new State(ParticleListIcon);
    if (kind === 'particles-cell') return new State(ParticleCellIcon);
    return derive(this.#repr(ref), (r) => ParticleTypeIcons[r?.type ?? ''] ?? ParticleTypeIcons.spacefill);
  }

  /** The list's row and its Target representation's carry the mark of a failed target (EC-373). */
  warning(ref: Ref, kind: string): ReadonlyState<string | undefined> | undefined {
    if (kind === 'particles') return derive(this.list(ref, kind), failedText);
    if (kind !== 'particles-representation') return undefined;
    return derive([this.list(ref, kind), this.#repr(ref)], (l, r) =>
      r?.type === 'target' ? failedText(l) : undefined,
    );
  }

  menu(ref: Ref, kind: string): ContextMenuItem[] {
    const has = (id: string) => this.host.plugin.commands.get(id) !== undefined;
    const run = (id: string, args: object) => () => void this.host.run(id, args);
    if (kind === 'particles-representation') {
      return has('particles.remove')
        ? [{ id: 'remove', label: 'Remove', icon: 'trash-2', run: run('particles.remove', { ref }) }]
        : [];
    }
    if (kind !== 'particles') return [];
    const list = this.list(ref, kind).value;
    return [
      ...(has('particles.add-representation')
        ? [
            {
              id: 'add-representation',
              label: 'Add representation',
              icon: 'plus' as const,
              run: () => {},
              items: particleTypes(list).map(
                (t): ContextMenuItem => ({
                  id: `type:${t.value}`,
                  label: t.label,
                  icon: t.icon as ContextMenuItem['icon'],
                  ...(t.disabled ? { disabled: t.disabled } : {}),
                  run: run('particles.add-representation', { list: ref, type: t.value }),
                }),
              ),
            },
          ]
        : []),
      ...(has('particles.focus')
        ? [{ id: 'focus', label: 'Focus', icon: 'focus' as const, run: run('particles.focus', { ref }) }]
        : []),
    ];
  }
}
