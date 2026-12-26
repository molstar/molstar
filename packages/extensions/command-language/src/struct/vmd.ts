/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Color } from '@molstar/core/util/color';
import { StructureElement } from '@molstar/model/model/structure';
import type { Ref } from '@molstar/struct-plugin';
import type { Command, Sel, VmdRep } from '../language/ir.js';
import { vmdSelection } from '../language/selection.js';
import { atomCount, lociOf } from './atoms.js';
import { addRepresentation } from './display.js';
import { atomsTarget, HostFailure, type Ops, type TreeComponent, type TreeRepresentation, targetOf } from './ops.js';
import { colorTheme, MolstarReps } from './reps.js';

// VMD's reps on Struct*'s components (_spec §5.3): a molecule's reps are its components' representations in tree
// order, so a structure loaded any way has reps, and Undo keeps them in step with the tree. A rep the console adds is
// a component of its selection with one representation, whose own params carry the rep's coloring and material.

interface RepEntry {
  readonly structure: Ref;
  readonly component: TreeComponent;
  readonly representation: TreeRepresentation;
}

function repsOf(ops: Ops, structure: Ref): RepEntry[] {
  return ops
    .components(structure)
    .flatMap((component) =>
      component.representations.map((representation) => ({ structure, component, representation })),
    );
}

function entry(ops: Ops, object: string, index: number): RepEntry {
  const reps = repsOf(ops, ops.ref(object));
  const e = reps[index];
  if (!e) {
    throw new HostFailure(
      `${object} has no rep ${index}.`,
      reps.length ? `Its reps are 0 to ${reps.length - 1}.` : 'It has no reps: add one with mol addrep.',
    );
  }
  return e;
}

const TransparentAlpha = 0.5;

/** A rep's coloring as a color theme. */
const themeOf = (color: VmdRep['color']) =>
  'rgb' in color ? { name: 'uniform', params: { value: Color(color.rgb) } } : colorTheme(color);

/** A rep's coloring on its representation; what was colored over it goes, there alone. */
async function recolor(ops: Ops, color: VmdRep['color'], e: RepEntry): Promise<void> {
  const value = themeOf(color);
  await ops.ensureNames({ colorThemes: [value.name] });
  await ops.run('representation.update', { ref: e.representation.ref, path: 'colorTheme', value });
  const target = { select: { node: e.component.ref } };
  await ops.run('representation.clear-layers', { target, kind: 'color', types: [e.representation.type] });
}

/** The rep's coloring and material on its representation. */
async function paint(ops: Ops, rep: Pick<VmdRep, 'color' | 'material'>, e: RepEntry): Promise<void> {
  await recolor(ops, rep.color, e);
  if (rep.material === 'transparent') {
    await ops.run('representation.update', {
      ref: e.representation.ref,
      path: 'type.params.alpha',
      value: TransparentAlpha,
    });
  }
}

/** What a rep selects on its molecule: as it was compiled, a rep kept from before from its text. */
function selectionOf(
  rep: Pick<VmdRep, 'selection' | 'molql' | 'live'>,
  cmd: { object: string; at: Command['at'] },
): Sel {
  if (!rep.molql) return vmdSelection(rep.selection, cmd.object, cmd.at);
  const { selection: text, molql, live } = rep;
  return { text, dialect: 'vmd', parts: [{ scope: { object: cmd.object }, molql }], ...(live ? { live } : {}) };
}

export async function addRep(ops: Ops, cmd: Extract<Command, { kind: 'rep.add' }>): Promise<string> {
  const ref = ops.ref(cmd.object);
  const data = ops.structureData(ref);
  if (!data) throw new HostFailure(`${cmd.object} is not built yet.`);
  const sel = selectionOf(cmd.rep, cmd);
  if (!atomCount(lociOf(sel, cmd.object, data))) {
    throw new HostFailure(
      `'${cmd.rep.selection}' selects nothing in ${cmd.object}.`,
      'VMD would add an empty rep; Mol* adds none. Check the selection (mol selection …).',
    );
  }
  const made = await ops.run<{ ref: Ref }>('component.add', {
    target: targetOf(sel, { object: cmd.object, ref }),
    label: `${cmd.rep.style}: ${cmd.rep.selection}`,
    structures: [ref],
  });
  const component = made.value?.ref;
  if (!component) throw new HostFailure(`Could not add the rep to ${cmd.object}.`);
  const before = new Set(repsOf(ops, ref).map((r) => r.representation.ref));
  await addRepresentation(ops, ref, component, cmd.rep.style);
  const node = repsOf(ops, ref).find((r) => !before.has(r.representation.ref) && r.component.ref === component);
  if (!node) throw new HostFailure(`Could not add the rep to ${cmd.object}.`);
  await paint(ops, cmd.rep, node);
  const index = repsOf(ops, ref).findIndex((r) => r.representation.ref === node.representation.ref);
  return `Added rep ${index} to ${cmd.object}: ${cmd.rep.style} of '${cmd.rep.selection}'.`;
}

export async function removeRep(ops: Ops, cmd: Extract<Command, { kind: 'rep.remove' }>): Promise<string> {
  const e = entry(ops, cmd.object, cmd.index);
  if (e.component.representations.length === 1) await ops.run('component.remove', { ref: e.component.ref });
  else await ops.run('representation.remove', { ref: e.representation.ref });
  return `Removed rep ${cmd.index} of ${cmd.object}.`;
}

export async function showRep(ops: Ops, cmd: Extract<Command, { kind: 'rep.visibility' }>): Promise<string> {
  const e = entry(ops, cmd.object, cmd.index);
  await ops.run('representation.set-visibility', { ref: e.representation.ref, visible: cmd.visible });
  return `${cmd.visible ? 'Showed' : 'Hid'} rep ${cmd.index} of ${cmd.object}.`;
}

export async function modifyRep(ops: Ops, cmd: Extract<Command, { kind: 'rep.modify' }>): Promise<string> {
  const e = entry(ops, cmd.object, cmd.index);
  // A rep that shares its component with others (a preset's): its selection is theirs, and a new style would move it
  // to the component's end (the reps after it would change their indices).
  if ((cmd.patch.selection !== undefined || cmd.patch.style !== undefined) && e.component.representations.length > 1) {
    throw new HostFailure(
      `Rep ${cmd.index} of ${cmd.object} shares its selection with other reps: changing it would change them too.`,
      'Add a rep of its own instead: mol addrep, then mol delrep this one.',
    );
  }
  const ref = e.structure;
  const changed: string[] = [];
  if (cmd.patch.selection !== undefined) {
    const data = ops.structureData(ref);
    if (!data) throw new HostFailure(`${cmd.object} is not built yet.`);
    const sel = selectionOf({ ...cmd.patch, selection: cmd.patch.selection }, cmd);
    const want = lociOf(sel, cmd.object, data);
    if (!atomCount(want)) throw new HostFailure(`'${cmd.patch.selection}' selects nothing in ${cmd.object}.`);
    const has = ops.componentAtoms(e.component, data);
    const add = StructureElement.Loci.subtract(want, has);
    const remove = StructureElement.Loci.subtract(has, want);
    if (atomCount(add)) {
      await ops.run('component.modify', { ref: e.component.ref, by: 'union', target: atomsTarget(ref, add) });
    }
    if (atomCount(remove)) {
      await ops.run('component.modify', { ref: e.component.ref, by: 'subtract', target: atomsTarget(ref, remove) });
    }
    changed.push('selection');
  }
  if (cmd.patch.style !== undefined) {
    // A new type: the representation made again with the rep's coloring and material.
    const current = e.representation.params;
    await ops.run('representation.remove', { ref: e.representation.ref });
    await addRepresentation(ops, ref, e.component.ref, cmd.patch.style);
    const rep = MolstarReps[cmd.patch.style];
    const made = ops
      .components(ref)
      .find((c) => c.ref === e.component.ref)
      ?.representations.find((r) => r.type === rep.type);
    if (made) {
      if (current.colorTheme)
        await ops.run('representation.update', { ref: made.ref, path: 'colorTheme', value: current.colorTheme });
      const alpha = current.type?.params?.alpha;
      if (typeof alpha === 'number' && alpha !== 1) {
        await ops.run('representation.update', { ref: made.ref, path: 'type.params.alpha', value: alpha });
      }
    }
    changed.push('style');
    return done(cmd, changed);
  }
  if (cmd.patch.color !== undefined) {
    await recolor(ops, cmd.patch.color, e);
    changed.push('coloring');
  }
  if (cmd.patch.material !== undefined) {
    const alpha = cmd.patch.material === 'transparent' ? TransparentAlpha : 1;
    await ops.run('representation.update', { ref: e.representation.ref, path: 'type.params.alpha', value: alpha });
    changed.push('material');
  }
  return done(cmd, changed);
}

const done = (cmd: Extract<Command, { kind: 'rep.modify' }>, changed: readonly string[]) =>
  `Changed the ${changed.join(' and ')} of rep ${cmd.index} of ${cmd.object}.`;

/**
 * VMD's look on a loaded structure (_spec §5.3): its components replaced by one rep, Lines of everything, colored by
 * Name with VMD's colors (the `command-language-vmd-lines` look; a step of the run, so Undo takes it back with it).
 */
export async function vmdLook(ops: Ops, structure: Ref, object: string): Promise<void> {
  for (const c of ops.components(structure)) await ops.run('component.remove', { ref: c.ref });
  const made = await ops.run<{ ref: Ref }>('component.add', {
    target: { structures: [structure], select: { all: true } },
    label: 'all',
    structures: [structure],
  });
  const component = made.value?.ref;
  if (!component) throw new HostFailure(`Could not give ${object} VMD's look.`);
  await addRepresentation(ops, structure, component, 'lines');
  const node = repsOf(ops, structure).find((r) => r.component.ref === component);
  if (node)
    await paint(ops, { color: { theme: 'element-symbol', params: { palette: 'vmd' } }, material: 'opaque' }, node);
}
