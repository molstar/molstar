/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's generated commands (plugin › Commands › Generated): `selection.set.chain.<id>` and
// `selection.set.entity.<id>` for the chains and entities of the current structures, in the Select group (Select › By
// chain, By entity). Each runs `selection.set` with an expression of its chain (author id) or entity, so an id a text
// would misread (`AA`, `1`) selects what it names, its count on its highlighted row (EC-13). Made again only when the
// ids listed change.

import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { CommandGroup } from '@molstar/ui/commands/types';
import { codedError } from '../reporting/errors.js';
import type { StructFeatureContext } from '../spec.js';
import type { Counts, Target } from '../selection/types.js';
import type { GeneratedCommands, GeneratedPrefix } from './menu-generated.js';
import type { StructCommand } from './types.js';

/** The selection feature's declared prefixes: a chain's author id, an entity's number. */
export const SelectionGenerated: readonly GeneratedPrefix[] = [
  { prefix: 'selection.set.chain', key: /^[A-Za-z0-9]{1,4}$/ },
  { prefix: 'selection.set.entity', key: /^[0-9]+$/ },
];

export const SelectionGroups: readonly CommandGroup[] = [
  // the mode, set once for the group: whichever of its commands runs takes it (`@molstar/ui` commands §2.3)
  {
    id: 'select',
    title: 'Select',
    shared: {
      name: 'op',
      title: 'Mode',
      options: [
        ['set', 'Replace'],
        ['add', 'Add'],
        ['remove', 'Subtract'],
        ['intersect', 'Intersect'],
      ],
      default: 'set',
    },
  },
  { id: 'select.by-chain', title: 'By chain', parent: 'select' },
  { id: 'select.by-entity', title: 'By entity', parent: 'select' },
];

/** A count as the target field's completions say it (`menu-formats.ts`): "12 residues · 96 atoms". */
const countText = (c: Counts) =>
  `${c.residues} residue${c.residues === 1 ? '' : 's'} · ${c.atoms} atom${c.atoms === 1 ? '' : 's'}`;

/** An expression of atoms whose `property` equals `value` (compared as text). */
function groupsWhere(test: 'chain-test' | 'entity-test', property: string, value: string): Target {
  const eq = {
    head: { name: 'core.rel.eq' },
    args: [{ head: { name: `structure-query.atom-property.macromolecular.${property}` } }, value],
  };
  return { select: { expression: { head: { name: 'structure-query.generator.atom-groups' }, args: { [test]: eq } } } };
}

/** The chains (author ids) and entities (id → description) of the current structures, in order. */
function contents(ctx: StructFeatureContext) {
  const chains = new Set<string>();
  const entities = new Map<string, string>();
  const scene = ctx.models.scene;
  for (const ref of scene.current.value) {
    const structure = scene.structureData(ref);
    if (!structure) continue;
    for (const unit of structure.units) {
      if (!Unit.isAtomic(unit) || unit.elements.length === 0) continue;
      const { chainAtomSegments, chains: table } = unit.model.atomicHierarchy;
      const c = chainAtomSegments.index[unit.elements[0]];
      chains.add(table.auth_asym_id.value(c));
      const entity = table.label_entity_id.value(c);
      if (entities.has(entity)) continue;
      const { entities: e } = unit.model;
      const i = e.getEntityIndex(entity);
      entities.set(entity, i >= 0 ? e.data.pdbx_description.value(i).join(', ') : '');
    }
  }
  return { chains, entities };
}

/** The selection's generated source; the feature stales it when the engine's data or the current structures change. */
export function selectionGenerated(ctx: StructFeatureContext): GeneratedCommands {
  let made = '';
  const command = (id: string, title: string, group: string, target: Target): StructCommand => ({
    id,
    title,
    category: 'Selection',
    group,
    effect: 'view',
    safe: true,
    // EC-13: what it selects, on its highlighted row (`@molstar/ui` commands §4.5); nothing loaded, none
    count() {
      try {
        const r = ctx.targets.resolve(target);
        return r.count.atoms ? countText(r.count) : 'nothing';
      } catch {
        return undefined;
      }
    },
    async run(args, _ctx, signal) {
      const op = (args as { op?: 'set' | 'add' | 'remove' | 'intersect' }).op;
      const r = await ctx.commands.run('selection.set', { target, ...(op ? { op } : {}) }, { signal });
      if (r.ok) return r.result;
      // its failure as its own: the specific code where `selection.set` gave one
      throw r.detail?.code
        ? codedError(r.detail.code, r.message, r.hint, undefined, r.detail.data)
        : new Error(r.message);
    },
  });
  return {
    groups: SelectionGroups,
    make() {
      const { chains, entities } = contents(ctx);
      // the ids and the entities' descriptions (a title names them)
      const key = `${[...chains].join('\u0000')}\u0001${[...entities].join('\u0000')}`;
      if (key === made) return undefined;
      made = key;
      const out: StructCommand[] = [];
      for (const chain of chains)
        out.push(
          command(
            `selection.set.chain.${chain}`,
            `Select chain ${chain}`,
            'select.by-chain',
            groupsWhere('chain-test', 'auth_asym_id', chain),
          ),
        );
      for (const [entity, description] of entities)
        out.push(
          command(
            `selection.set.entity.${entity}`,
            `Select entity ${entity}${description ? `: ${description}` : ''}`,
            'select.by-entity',
            groupsWhere('entity-test', 'label_entity_id', entity),
          ),
        );
      return out;
    },
  };
}
