/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The selection's generated commands (plugin › Commands › Generated): `selection.set.chain.<id>` and
// `selection.set.entity.<id>` for the chains and entities of the current structures, in the Select group (Select › By
// chain, By entity). Each runs `selection.set` with an expression of its chain (author id) or entity, so an id a text
// would misread (`AA`, `1`) selects what it names, its count on its highlighted row (EC-13). And v5's queries
// (`menu-queries.ts`): the keywords by kind, the amino acids, nucleotides and elements, the parts' keywords. Made again
// only when the ids listed change.

import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { CommandGroup } from '@molstar/ui/commands/types';
import { codedError } from '../reporting/errors.js';
import { oneLine } from '../security/text.js';
import type { StructFeatureContext } from '../spec.js';
import type { Counts, Target } from '../selection/types.js';
import { BuiltInKeywords } from '../selection/keywords.js';
import { noAtomsReason } from '../selection/kind-words.js';
import type { TargetKeyword } from '../selection/types.js';
import type { GeneratedCommands, GeneratedPrefix } from './menu-generated.js';
import {
  elementQueries,
  fixedQueries,
  type KeywordSource,
  missingResidues,
  MoreSource,
  QueryGenerated,
  queryGroups,
} from './menu-queries.js';
import type { StructCommand } from './types.js';

/** The selection feature's declared prefixes: a chain's author id, an entity's number; the queries'. */
export const SelectionGenerated: readonly GeneratedPrefix[] = [
  { prefix: 'selection.set.chain', key: /^[A-Za-z0-9]{1,4}$/ },
  { prefix: 'selection.set.entity', key: /^[0-9]+$/ },
  ...QueryGenerated,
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

/** The current structures' data. */
function currentStructures(ctx: StructFeatureContext): Structure[] {
  const scene = ctx.models.scene;
  const out: Structure[] = [];
  for (const ref of scene.current.value) {
    const s = scene.structureData(ref);
    if (s) out.push(s);
  }
  return out;
}

/**
 * The keywords beyond the built-in set by the part that adds them (its title their heading): the composed parts',
 * the lazy parts' stubs', any other under "More".
 */
export function keywordSources(ctx: StructFeatureContext): KeywordSource[] {
  const builtIn = new Set(BuiltInKeywords.map((k) => k.name));
  const seen = new Set<string>();
  const out: KeywordSource[] = [];
  const add = (id: string, title: string, keywords: readonly TargetKeyword[] | undefined) => {
    const own = (keywords ?? []).filter((k) => !builtIn.has(k.name) && !seen.has(k.name));
    for (const k of own) seen.add(k.name);
    if (own.length) out.push({ id, title, keywords: own });
  };
  for (const f of ctx.parts) add(f.id, f.title, f.targets?.keywords);
  for (const l of ctx.lazy) add(l.id, l.title, l.stub.keywords);
  add(MoreSource.id, MoreSource.title, ctx.targets.keywords);
  return out;
}

/** The chains (author ids) and entities (id → description) of the current structures, in order. */
function contents(ctx: StructFeatureContext) {
  const chains = new Set<string>();
  const entities = new Map<string, string>();
  for (const structure of currentStructures(ctx)) {
    for (const unit of structure.units) {
      if (!Unit.isAtomic(unit) || unit.elements.length === 0) continue;
      const { chainAtomSegments, chains: table } = unit.model.atomicHierarchy;
      const c = chainAtomSegments.index[unit.elements[0]];
      chains.add(table.auth_asym_id.value(c));
      const entity = table.label_entity_id.value(c);
      if (entities.has(entity)) continue;
      const { entities: e } = unit.model;
      const i = e.getEntityIndex(entity);
      entities.set(entity, i >= 0 ? oneLine(e.data.pdbx_description.value(i).join(', ')) : '');
    }
  }
  return { chains, entities };
}

/** The selection's generated source; the feature stales it when the engine's data or the current structures change. */
export function selectionGenerated(ctx: StructFeatureContext): GeneratedCommands {
  let made = '';
  // a keyword whose query key another has: said once, left out (`struct.selection.query-key-taken`)
  const said = new Set<string>();
  const taken = (name: string, key: string) => {
    if (said.has(name)) return;
    said.add(name);
    ctx.models.log.write({
      text: `The keyword "${name}" makes the query key "${key}" another has: it is left out of the menu`,
      kind: 'warning',
      code: 'struct.selection.query-key-taken',
    });
  };
  // the keywords', residues' and parts' queries: made again when the registry's keywords change (one registered later
  // goes under More)
  let sources = keywordSources(ctx);
  let fixed = fixedQueries(sources, taken);
  let keywordsKey = ctx.targets.keywords.map((k) => k.name).join(' ');
  const command = (
    id: string,
    title: string,
    group: string,
    target: Target,
    when?: () => true | string,
  ): StructCommand => ({
    id,
    title,
    category: 'Selection',
    group,
    effect: 'view',
    safe: true,
    // greyed with why (a residue none holds, a query of the selection with nothing selected)
    ...(when ? { when } : {}),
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
  // a query of the selection reads its atoms: none selected (nothing, or a volume's cells only) greyed with why
  const selected = () => {
    const s = ctx.models.selection.summary.value;
    if (s.count.atoms > 0) return true;
    return s.empty ? 'Select something first: it reads the selection' : noAtomsReason(s.others ?? '');
  };
  return {
    groups: [...SelectionGroups, ...queryGroups(sources)],
    make() {
      const { chains, entities } = contents(ctx);
      const structures = currentStructures(ctx);
      const elements = elementQueries(structures);
      const names = ctx.targets.keywords.map((k) => k.name).join(' ');
      if (names !== keywordsKey) {
        keywordsKey = names;
        sources = keywordSources(ctx);
        fixed = fixedQueries(sources, taken);
      }
      // the ids, the entities' descriptions (a title names them), the elements held and the keywords
      const key = `${[...chains].join('\u0000')}\u0001${[...entities].join('\u0000')}\u0001${elements.map((e) => e.id).join(' ')}\u0001${names}`;
      if (key === made) return undefined;
      made = key;
      const out: StructCommand[] = [];
      // the queries with something loaded only (as the chains')
      if (structures.length) {
        for (const q of [...fixed, ...elements]) {
          const when = q.ofSelection
            ? selected
            : q.residues
              ? () => missingResidues(q, currentStructures(ctx)) ?? true
              : undefined;
          out.push(command(q.id, q.title, q.group, q.target, when));
        }
      }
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
