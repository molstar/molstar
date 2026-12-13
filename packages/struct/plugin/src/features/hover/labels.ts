/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The core's label lines (plugin › Interaction › Labels): the atom, the residue (in the person's numbering, the other
// beside it when they differ; several in the selection's words), the chain with its entity, the structure; `html`
// lines whose data is escaped. And the engine's label manager as one provider (`engine.labels`, as text) until its
// providers are ported.

import { OrderedSet } from '@molstar/core/data/int/ordered-set';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { StructureProperties as P } from '@molstar/model/model/structure/structure/properties';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import type { PluginContext } from '@molstar/plugin/context';
import { escapeHtml as e, type LabelContext, type LabelProvider } from '../../models/hover-labels.js';
import { lociWords } from '../../selection/words.js';

/** The target's first atom (a residue's, a chain's): where a line reads its names. */
function first(ctx: LabelContext): StructureElement.Location | undefined {
  const loci = ctx.loci();
  const u = loci?.elements[0];
  if (!loci || !u || OrderedSet.size(u.indices) === 0) return undefined;
  return StructureElement.Location.create(loci.structure, u.unit, u.unit.elements[OrderedSet.getAt(u.indices, 0)]);
}

const plural = (n: number, one: string) => `${n} ${one}${n === 1 ? '' : 's'}`;

export const ElementLabel: LabelProvider = {
  id: 'core.element',
  priority: 40,
  core: true,
  line(t, ctx) {
    if (t.count.atoms !== 1) return undefined;
    const l = first(ctx);
    if (!l || !Unit.isAtomic(l.unit)) return undefined;
    const alt = P.atom.label_alt_id(l);
    return {
      text: `<b>${e(P.atom.label_atom_id(l))}</b>${alt ? ` <small>alt ${e(alt)}</small>` : ''} <small>${e(P.atom.type_symbol(l))}</small>`,
      format: 'html',
    };
  },
};

export const ResidueLabel: LabelProvider = {
  id: 'core.residue',
  priority: 30,
  core: true,
  line(t, ctx) {
    if (t.count.residues !== 1) {
      if (t.count.residues === 0) return undefined;
      // several: where, then how many ("A 23–38 · 16 residues"), the selection's words (`selection/words.ts`)
      const loci = ctx.loci();
      return { text: loci ? lociWords(loci, t.count, ctx.numbering) : plural(t.count.residues, 'residue') };
    }
    const l = first(ctx);
    if (!l) return undefined;
    if (!Unit.isAtomic(l.unit)) {
      const a = P.coarse.seq_id_begin(l);
      const b = P.coarse.seq_id_end(l);
      return { text: `<b>${a === b ? a : `${a}-${b}`}</b>`, format: 'html' };
    }
    const auth = P.residue.auth_seq_id(l);
    const label = P.residue.label_seq_id(l);
    const ins = P.residue.pdbx_PDB_ins_code(l);
    const [shown, other, otherName] = ctx.numbering === 'auth' ? [auth, label, 'label'] : [label, auth, 'auth'];
    const beside = other !== shown && other !== 0 ? ` <small>${otherName} ${other}</small>` : '';
    return { text: `<b>${e(P.atom.label_comp_id(l))} ${shown}${e(ins)}</b>${beside}`, format: 'html' };
  },
};

export const ChainLabel: LabelProvider = {
  id: 'core.chain',
  priority: 20,
  core: true,
  line(t, ctx) {
    if (t.count.chains !== 1) return { text: plural(t.count.chains, 'chain') };
    const l = first(ctx);
    if (!l) return undefined;
    const atomic = Unit.isAtomic(l.unit);
    const auth = atomic ? P.chain.auth_asym_id(l) : P.coarse.asym_id(l);
    const label = atomic ? P.chain.label_asym_id(l) : auth;
    const [shown, other, otherName] = ctx.numbering === 'auth' ? [auth, label, 'label'] : [label, auth, 'auth'];
    const description = P.entity.pdbx_description(l).join(', ');
    return {
      text: `Chain <b>${e(shown)}</b>${other !== shown ? ` <small>${otherName} ${e(other)}</small>` : ''}${description ? ` <small>${e(description)}</small>` : ''}`,
      format: 'html',
    };
  },
};

export const StructureLabel: LabelProvider = {
  id: 'core.structure',
  priority: 10,
  core: true,
  line(_t, ctx) {
    const l = first(ctx);
    if (!l) return undefined;
    const op = l.unit.conformation.operator;
    const instance = op.isIdentity ? '' : ` · ${op.instanceId}`;
    return {
      text: `<small>${e(l.unit.model.entryId)} · Model ${l.unit.model.modelNum}${e(instance)}</small>`,
      format: 'html',
      tone: 'muted',
    };
  },
};

/**
 * The engine's own markup in a label (bold, small with its style, a line break): dropped; anything else, a name the
 * engine put in unescaped, stays as text.
 */
const EngineTags = /<\/?b>|<small(?:\s[^<>]*)?>|<\/small>|<\/?br\s*\/?>/g;

/**
 * The engine's label manager as one provider, below the core's: its providers' labels as one `text` line (the engine
 * puts names in its markup unescaped, so its markup is dropped and the rest shown as text).
 */
export function engineLabels(engine: PluginContext): LabelProvider {
  return {
    id: 'engine.labels',
    priority: 0,
    line(_t, ctx) {
      const providers = engine.managers.lociLabels?.providers;
      const loci = providers?.length ? ctx.loci() : undefined;
      if (!loci) return undefined;
      const parts: string[] = [];
      for (const p of providers) {
        const label = p.label(loci);
        if (label) parts.push(label.replace(EngineTags, ' ').replace(/\s+/g, ' ').trim());
      }
      return parts.length ? { text: parts.join(' · ') } : undefined;
    },
  };
}

export const CoreLabels: readonly LabelProvider[] = [ElementLabel, ResidueLabel, ChainLabel, StructureLabel];
