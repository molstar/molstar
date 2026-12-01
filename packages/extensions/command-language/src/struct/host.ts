/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { Mat4, Vec3 } from '@molstar/core/math/linear-algebra';
import { StructureElement, StructureProperties as P, StructureSelection } from '@molstar/model/model/structure';
import { Script } from '@molstar/model/script/script';
import type { Ref, Target } from '@molstar/struct-plugin';
import type { ScriptEnv } from '../language/env.js';
import type { Command, RepType, Sel } from '../language/ir.js';
import type { ExecResult, ScriptHost } from '../language/script.js';
import {
  atomCount,
  atomProperty,
  eachAtom,
  geometryOf,
  labelText,
  positionOf,
  ReadableProperties,
  shapeOf,
} from './atoms.js';
import { cartoon, display } from './display.js';
import { envOf } from './names.js';
import { atomsTarget, count, HostFailure, type Ops, targetOf, type Where } from './ops.js';
import { colorTheme, hex, MolstarReps } from './reps.js';
import type { ScriptFile } from './stub.js';
import { addRep, modifyRep, removeRep, showRep, vmdLook } from './vmd.js';

// The IR on Struct*'s commands (_spec §11.1): each command through the plugin's commands, run in
// `script.run`'s group, so every change joins its one step (Undo takes the submission back; a failure rolls it back).
// Selections are evaluated per structure on the tree as the runs before left it, and handed to commands as targets of
// their own MolQL on that structure, or of exact atoms.

/** Labels made at most per command: more is a selection to narrow. */
const MaxLabels = 100;
/** Distances `distance … cutoff` adds at most (each a measurement in the scene), and the pairs it checks. */
const MaxContacts = 50;
const MaxContactChecks = 1_000_000;
/** Values `$sel get` and reads print at most. */
const MaxValues = 50;

/** The camera as `camera.snapshot` answers it. */
interface Camera {
  readonly position: readonly [number, number, number];
  readonly target: readonly [number, number, number];
  readonly up: readonly [number, number, number];
  readonly fov: number;
  readonly projection: 'perspective' | 'orthographic';
}

export class StructScriptHost implements ScriptHost {
  constructor(
    readonly ops: Ops,
    readonly files: ReadonlyMap<string, ScriptFile>,
    /** The texts of the scripts among the files (what `@file.pml` and `source file.tcl` run). */
    readonly scripts: ReadonlyMap<string, string> = new Map(),
  ) {}

  /** The images asked for, saved once the step commits (_spec §11.1: an output is not undone, so it waits). */
  readonly outputs: {
    readonly id: 'export.image';
    readonly args: object;
    readonly at: Command['at'];
    readonly source: string;
  }[] = [];

  env(): ScriptEnv {
    return { ...envOf(this.ops.scene, this.ops.names.value, [...this.files.keys()]), scripts: this.scripts };
  }

  async execute(cmd: Command): Promise<ExecResult> {
    try {
      const r = await this.#execute(cmd);
      return typeof r === 'string' ? { ok: true, did: r } : r;
    } catch (e) {
      if (e instanceof HostFailure) return { ok: false, message: e.message, ...(e.hint ? { hint: e.hint } : {}) };
      return { ok: false, message: e instanceof Error ? e.message : String(e) };
    }
  }

  async #execute(cmd: Command): Promise<string | ExecResult> {
    const ops = this.ops;
    const names = ops.names;
    switch (cmd.kind) {
      case 'load':
        return this.#load(cmd);
      case 'object.remove': {
        const refs = cmd.objects === 'all' ? ops.objects().map((o) => o.ref) : cmd.objects.map((o) => ops.ref(o));
        for (const ref of refs) await ops.run('structure.remove', { structure: ref });
        const objects = { ...names.value.objects };
        for (const ref of refs) delete objects[ref];
        names.update({ objects, ...(names.value.top && refs.includes(names.value.top) ? { top: undefined } : {}) });
        return `Removed ${refs.length} structure${refs.length === 1 ? '' : 's'}.`;
      }
      case 'object.visibility': {
        const refs = cmd.objects === 'all' ? ops.objects().map((o) => o.ref) : cmd.objects.map((o) => ops.ref(o));
        for (const ref of refs) await ops.run('scene.set-visibility', { node: ref, visible: cmd.visible });
        return `${cmd.visible ? 'Showed' : 'Hid'} ${refs.length} structure${refs.length === 1 ? '' : 's'}.`;
      }
      case 'object.top':
        names.update({ top: ops.ref(cmd.object) });
        return `${cmd.object} is the top molecule.`;
      case 'name.set':
        names.update({ names: { ...names.value.names, [cmd.name]: cmd.sel } });
        return `Named '${cmd.sel.text}' ${cmd.name}.`;
      case 'name.remove': {
        const kept =
          cmd.names === 'all'
            ? {}
            : Object.fromEntries(Object.entries(names.value.names).filter(([k]) => !cmd.names.includes(k)));
        names.update({ names: kept });
        return cmd.names === 'all' ? 'Forgot the named selections.' : `Forgot ${cmd.names.join(', ')}.`;
      }
      case 'select': {
        const where = cmd.mode === 'remove' ? ops.where(cmd.sel) : ops.some(cmd.sel);
        if (cmd.mode === 'set') await ops.run('selection.clear', {});
        for (const w of where) {
          await ops.run('selection.set', {
            target: targetOf(cmd.sel, w),
            op: cmd.mode === 'remove' ? 'remove' : 'add',
          });
        }
        return `Selected ${count(where)} atoms${where.length > 1 ? ` in ${where.length} structures` : ''}.`;
      }
      case 'select.clear':
        await ops.run('selection.clear', {});
        return 'Cleared the selection.';
      case 'display':
        return display(ops, cmd);
      case 'cartoon':
        return cartoon(ops, cmd);
      case 'rep.add':
        return addRep(ops, cmd);
      case 'rep.remove':
        return removeRep(ops, cmd);
      case 'rep.modify':
        return modifyRep(ops, cmd);
      case 'rep.visibility':
        return showRep(ops, cmd);
      case 'rep.defaults':
        names.update({ repDefaults: { ...names.value.repDefaults, ...cmd.patch } });
        // Says which command uses it: the style alone changes nothing on screen (VMD's way), which reads as a failure.
        return `The next rep (\`mol addrep\`) takes ${Object.entries(cmd.patch)
          .map(([k, v]) => `${k} ${typeof v === 'object' ? ('rgb' in v ? hex(v.rgb) : v.theme) : v}`)
          .join(', ')}.`;
      case 'color':
        return this.#color(cmd);
      case 'require':
        ops.some(cmd.sel);
        return { ok: true };
      case 'transparency': {
        const where = ops.some(cmd.sel);
        const types = typesOf(cmd.reps);
        for (const w of where) {
          await ops.run('representation.add-layer', {
            target: targetOf(cmd.sel, w),
            kind: 'transparency',
            // the layer's value is how transparent, as PyMOL's (1: fully)
            value: Math.min(1, Math.max(0, cmd.transparency)),
            ...(types ? { types } : {}),
          });
        }
        return `Made ${count(where)} atoms ${Math.round(cmd.transparency * 100)}% transparent.`;
      }
      case 'size':
        return this.#size(cmd);
      case 'hide-contents':
        return this.#hideContents(cmd.sel);
      case 'hydrogens':
        await ops.run('look.set', { values: { hydrogens: cmd.visible ? 'all' : 'hide-all' } });
        return cmd.visible ? 'Showed hydrogens.' : 'Hid hydrogens.';
      case 'camera':
        return this.#camera(cmd);
      case 'camera.zoom': {
        const factor = Math.min(10, Math.max(0.1, cmd.factor));
        const c = await this.#snapshot();
        const offset = Vec3.sub(Vec3(), Vec3.create(...c.position), Vec3.create(...c.target));
        Vec3.scale(offset, offset, 1 / factor);
        const position = Vec3.add(Vec3(), Vec3.create(...c.target), offset);
        await ops.run('camera.set', { camera: { position: [...position] }, durationMs: 0 });
        return `Zoomed by ${factor}.`;
      }
      case 'camera.turn':
      case 'camera.move':
        return this.#turnOrMove(cmd);
      case 'measure':
        return this.#measure(cmd);
      case 'measure.clear':
        return this.#clearMeasurements(cmd.measure);
      case 'label':
        return this.#label(cmd);
      case 'label.clear':
        return this.#clearMeasurements('label', cmd.sel);
      case 'superpose':
        return this.#superpose(cmd);
      case 'canvas':
        return this.#canvas(cmd);
      case 'trajectory': {
        if (cmd.play === 'stop') {
          await ops.run('trajectory.stop', {});
          return 'Stopped the trajectory.';
        }
        if (cmd.play) {
          await ops.run('trajectory.play', {});
          return 'Playing the trajectory.';
        }
        let frame = cmd.frame ?? 0;
        if (frame === -1) {
          const got = await ops.run<{ frames: number }>('trajectory.get', {});
          frame = Math.max(0, (got.value?.frames ?? 1) - 1);
        }
        await ops.run('trajectory.set-frame', { frame });
        return `Showed frame ${cmd.frame === -1 ? 'last' : cmd.frame}.`;
      }
      case 'export.image': {
        this.outputs.push({
          at: cmd.at,
          source: cmd.source,
          id: 'export.image',
          args: {
            size: cmd.width && cmd.height ? { width: cmd.width, height: cmd.height } : 'viewport',
            ...(cmd.transparent ? { transparent: true } : {}),
          },
        });
        return { ok: true };
      }
      case 'history':
        throw new HostFailure(`${cmd.action} runs alone, not inside a script.`, `Type ${cmd.action} on its own.`);
      case 'read':
        return { ok: true, output: this.#read(cmd.read) };
      case 'print':
        return { ok: true, output: cmd.text };
    }
  }

  async #load(cmd: Extract<Command, { kind: 'load' }>): Promise<string | ExecResult> {
    const ops = this.ops;
    const vmd = cmd.look === 'vmd-lines';
    const common = cmd.copy ? { copy: true } : {};
    let r: { message: string; value: { structures?: readonly Ref[] } | undefined };
    if ('entry' in cmd.from) {
      r = await ops.run('data.load-entry', { source: cmd.from.entry.db, ids: [cmd.from.entry.id], ...common });
    } else if ('url' in cmd.from) {
      r = await ops.run('data.load-url', {
        url: cmd.from.url,
        ...(cmd.format ? { format: cmd.format } : {}),
        ...common,
      });
    } else {
      const name = cmd.from.file;
      const base = name.split(/[\\/]/).pop();
      const file =
        this.files.get(name) ?? [...this.files.entries()].find(([k]) => k.split(/[\\/]/).pop() === base)?.[1];
      if (!file) throw new HostFailure(`There is no file '${name}' with this script.`);
      r = await ops.run('data.load-files', {
        files: [{ name: file.name, bytes: file.bytes }],
        ...(cmd.format ? { format: cmd.format } : {}),
        ...common,
      });
    }
    const made = [...(r.value?.structures ?? [])];
    if (!made.length) return r.message || `Loaded ${cmd.name}.`;
    // The compiler's name, unless another structure has it (`fetch 1cbs` when 1cbs came from a file: the entry is not
    // the same, so it loaded): then a free one, said.
    const names = ops.names;
    const others = ops.objects().filter((o) => !made.includes(o.ref));
    const taken = new Set(others.map((o) => o.name.toLowerCase()));
    const free = (wish: string) => {
      let n = wish;
      for (let k = 2; taken.has(n.toLowerCase()); k++) n = `${wish}_${k}`;
      taken.add(n.toLowerCase());
      return n;
    };
    const objects = { ...names.value.objects };
    const given: string[] = [];
    // Molecule ids are never reused: one another structure has is replaced by the next free id.
    const usedIds = new Set(others.map((o) => o.molecule));
    let nextId = Math.max(names.value.nextMolecule, cmd.molecule, ...[...usedIds].map((m) => m + 1));
    made.forEach((ref, i) => {
      const name = free(i === 0 ? cmd.name : `${cmd.name}_${i + 1}`);
      given.push(name);
      const wanted = cmd.molecule + i;
      const molecule = usedIds.has(wanted) ? nextId++ : wanted;
      usedIds.add(molecule);
      nextId = Math.max(nextId, molecule + 1);
      objects[ref] = { name, molecule };
    });
    names.update({
      objects,
      nextMolecule: Math.max(names.value.nextMolecule, nextId),
      ...(vmd ? { top: made[made.length - 1] } : {}),
    });
    if (vmd) for (let i = 0; i < made.length; i++) await vmdLook(ops, made[i], given[i]);
    const did = `Loaded ${given[0]}${vmd ? ` (molecule ${objects[made[0]].molecule})` : ''}.`;
    if (given[0] === cmd.name) return did;
    return { ok: true, did, warnings: [`Another structure is named ${cmd.name}: this one is ${given[0]}.`] };
  }

  async #color(cmd: Extract<Command, { kind: 'color' }>): Promise<string | ExecResult> {
    const ops = this.ops;
    // One of a group (a color per element): selecting nothing is no failure; the group's `require` said whether the
    // selection selects anything.
    const where = cmd.optional ? ops.where(cmd.sel) : ops.some(cmd.sel);
    if (!where.length) return { ok: true };
    if ('rgb' in cmd.color) {
      for (const w of where)
        await ops.run('representation.color', { target: targetOf(cmd.sel, w), color: hex(cmd.color.rgb) });
      const n = count(where);
      return `Colored ${n} atom${n === 1 ? '' : 's'} ${hex(cmd.color.rgb)}.`;
    }
    // A theme goes on the representations of the components the selection covers, under the colors set per atom (the
    // color layers); on part of a component it still covers the whole component: said.
    const theme = colorTheme(cmd.color);
    await ops.ensureNames({ colorThemes: [theme.name] });
    let nodes = 0;
    let partial = 0;
    for (const w of where) {
      for (const c of ops.components(w.ref)) {
        const own = StructureElement.Loci.intersect(ops.componentAtoms(c, w.data), w.loci);
        if (!atomCount(own) || !c.representations.length) continue;
        if (c.data && atomCount(own) < c.data.elementCount) partial++;
        for (const r of c.representations) {
          await ops.run('representation.update', { ref: r.ref, path: 'colorTheme', value: theme });
          nodes++;
        }
      }
    }
    if (!nodes) throw new HostFailure(`Nothing shows '${cmd.sel.text}'.`, 'Show it first: show cartoon, …');
    const did = `Colored ${nodes} representation${nodes === 1 ? '' : 's'} by ${theme.name}.`;
    if (!partial) return did;
    const holds = partial === 1 ? 'component holds' : 'components hold';
    return {
      ok: true,
      did,
      warnings: [
        `Mol* colors whole components by a theme: ${partial} ${holds} more than '${cmd.sel.text}', and colors set with color stay on top.`,
      ],
    };
  }

  /** The representations of the components the selection covers, sized (a type's `sizeFactor`). */
  async #size(cmd: Extract<Command, { kind: 'size' }>): Promise<ExecResult> {
    const ops = this.ops;
    const factor = Math.min(10, Math.max(0.05, cmd.factor));
    const types = typesOf(cmd.reps);
    let sized = 0;
    for (const w of ops.some(cmd.sel)) {
      for (const c of ops.components(w.ref)) {
        if (!StructureElement.Loci.areIntersecting(ops.componentAtoms(c, w.data), w.loci)) continue;
        for (const r of c.representations) {
          if (types && !types.includes(r.type)) continue;
          if (!r.params.type?.params || !('sizeFactor' in r.params.type.params)) continue;
          await ops.run('representation.update', { ref: r.ref, path: 'type.params.sizeFactor', value: factor });
          sized++;
        }
      }
    }
    const warnings = [
      'Mol* sizes the atoms in every representation of a component, not only the atoms named.',
      ...(factor !== cmd.factor ? [`Sizes go from 0.05 to 10 times the default: ${cmd.factor} became ${factor}.`] : []),
    ];
    return { ok: true, did: `Sized ${sized} representation${sized === 1 ? '' : 's'} ×${factor}.`, warnings };
  }

  /** PyMOL `remove`: whole chains leave every component (`contents.set-visibility`); other atoms are not removed. */
  async #hideContents(sel: Sel): Promise<string> {
    const ops = this.ops;
    let chains = 0;
    for (const w of ops.some(sel)) {
      const whole = StructureElement.Loci.extendToWholeChains(w.loci);
      if (atomCount(whole) !== atomCount(w.loci)) {
        throw new HostFailure(
          `'${sel.text}' is not whole chains: Mol* leaves out whole entities or chains only.`,
          `Hide the atoms instead: hide everything, ${sel.text}`,
        );
      }
      const pairs = new Set<string>();
      StructureElement.Loci.forEachLocation(w.loci, (loc) => {
        pairs.add(`${P.chain.label_entity_id(loc)}\u0000${P.chain.auth_asym_id(loc)}`);
      });
      await ops.run('contents.set-visibility', {
        structure: w.ref,
        target: atomsTarget(w.ref, w.loci),
        visible: false,
      });
      chains += pairs.size;
    }
    return `Left ${chains} chain${chains === 1 ? '' : 's'} out of the scene.`;
  }

  async #snapshot(): Promise<Camera> {
    const r = await this.ops.run<Camera>('camera.snapshot', {});
    if (!r.value) throw new HostFailure('There is no camera.');
    return r.value;
  }

  async #camera(cmd: Extract<Command, { kind: 'camera' }>): Promise<string> {
    const ops = this.ops;
    const durationMs = cmd.animate ? undefined : 0;
    const timing = durationMs === undefined ? {} : { durationMs };
    if (cmd.action === 'reset' || (!cmd.sel && cmd.action !== 'orient')) {
      await ops.run('camera.reset', timing);
      return cmd.action === 'reset' ? 'Reset the camera.' : 'Framed everything.';
    }
    if (!cmd.sel) {
      await ops.run('camera.orient', timing);
      return 'Oriented the view along the principal axes.';
    }
    const where = ops.some(cmd.sel);
    if (cmd.action === 'center') return this.#center(where);
    if (where.length === 1 && cmd.buffer === undefined) {
      const target = targetOf(cmd.sel, where[0]);
      await ops.run(cmd.action === 'orient' ? 'camera.orient' : 'camera.frame', { target, ...timing });
      return `${cmd.action === 'orient' ? 'Oriented the view on' : 'Framed'} ${count(where)} atoms.`;
    }
    // Several structures, or a margin: the atoms' sphere, the buffer around it, framed along the view's direction.
    const c = await this.#snapshot();
    const centers = where.map((w) => shapeOf(w.loci).center);
    const center = Vec3();
    for (const x of centers) Vec3.add(center, center, x);
    Vec3.scale(center, center, 1 / centers.length);
    let radius = 0;
    for (const w of where) {
      StructureElement.Loci.forEachLocation(w.loci, (loc) => {
        radius = Math.max(radius, Vec3.distance(center, Vec3.create(P.atom.x(loc), P.atom.y(loc), P.atom.z(loc))));
      });
    }
    radius += cmd.buffer ?? 0;
    const dir = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), Vec3.create(...c.position), Vec3.create(...c.target)));
    const distance = Math.max(radius, 1) / Math.sin(Math.max(0.1, c.fov) / 2);
    const position = Vec3.add(Vec3(), center, Vec3.scale(Vec3(), dir, distance));
    await ops.run('camera.set', { camera: { position: [...position], target: [...center] }, ...timing });
    return `Framed ${count(where)} atoms.`;
  }

  /** The view moved to look at the atoms' center, at the same distance (PyMOL `center`). */
  async #center(where: readonly Where[]): Promise<string> {
    const c = await this.#snapshot();
    const center = Vec3();
    for (const w of where) Vec3.add(center, center, shapeOf(w.loci).center);
    Vec3.scale(center, center, 1 / where.length);
    const offset = Vec3.sub(Vec3(), Vec3.create(...c.position), Vec3.create(...c.target));
    const position = Vec3.add(Vec3(), center, offset);
    await this.ops.run('camera.set', { camera: { position: [...position], target: [...center] }, durationMs: 0 });
    return 'Centered the view.';
  }

  /** PyMOL `turn`/`move`, VMD `rotate`/`translate`: about or along the screen's axes. */
  async #turnOrMove(cmd: Extract<Command, { kind: 'camera.turn' | 'camera.move' }>): Promise<string> {
    const s = await this.#snapshot();
    const pos = Vec3.create(...s.position);
    const tgt = Vec3.create(...s.target);
    const up0 = Vec3.create(...s.up);
    const forward = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), tgt, pos));
    const up = Vec3.normalize(Vec3(), up0);
    const right = Vec3.normalize(Vec3(), Vec3.cross(Vec3(), forward, up));
    const axis = cmd.axis === 'x' ? right : cmd.axis === 'y' ? up : Vec3.negate(Vec3(), forward);
    let position = pos;
    let target = tgt;
    let newUp = up0;
    if (cmd.kind === 'camera.turn') {
      // Turning the scene by an angle is the camera turning the other way about the target.
      const m = Mat4.fromRotation(Mat4(), (-cmd.angle * Math.PI) / 180, axis);
      position = Vec3.add(Vec3(), tgt, Vec3.transformMat4(Vec3(), Vec3.sub(Vec3(), pos, tgt), m));
      newUp = Vec3.transformMat4(Vec3(), up0, m);
    } else {
      const d = Vec3.scale(Vec3(), axis, -cmd.distance);
      position = Vec3.add(Vec3(), pos, d);
      target = Vec3.add(Vec3(), tgt, d);
    }
    await this.ops.run('camera.set', {
      camera: { position: [...position], target: [...target], up: [...newUp] },
      durationMs: 0,
    });
    return cmd.kind === 'camera.turn'
      ? `Turned the view ${cmd.angle}° about ${cmd.axis}.`
      : `Moved the view ${cmd.distance} Å along ${cmd.axis}.`;
  }

  /** One atom per selection, all in one structure. */
  #atoms(sels: readonly Sel[]): { ref: Ref; atoms: Where[] } {
    const atoms = sels.map((sel) => {
      const where = this.ops.some(sel);
      const n = count(where);
      if (n !== 1 || where.length !== 1) {
        throw new HostFailure(
          `'${sel.text}' selects ${n} atoms${where.length > 1 ? ` in ${where.length} structures` : ''}: a measurement takes one atom each.`,
          'Name one atom: /1cbs//A/45/CA, or chain A and resi 45 and name CA.',
        );
      }
      return where[0];
    });
    const ref = atoms[0].ref;
    if (atoms.some((a) => a.ref !== ref)) {
      throw new HostFailure('The atoms are in different structures: Mol* measures within one.');
    }
    return { ref, atoms };
  }

  async #measure(cmd: Extract<Command, { kind: 'measure' }>): Promise<string> {
    if (cmd.cutoff !== undefined) return this.#contacts(cmd.atoms, cmd.cutoff);
    const { ref, atoms } = this.#atoms(cmd.atoms);
    const keys = ['a', 'b', 'c', 'd'];
    const args: Record<string, Target> = {};
    atoms.forEach((w, i) => {
      args[keys[i]] = atomsTarget(ref, w.loci);
    });
    const r = await this.ops.run(`measurement.add-${cmd.measure}`, args);
    return r.message || `Added a ${cmd.measure}.`;
  }

  /** `distance name, s1, s2, cutoff`: a distance for every pair of the two sets within the cutoff, in one structure. */
  async #contacts(sels: readonly Sel[], cutoff: number): Promise<string> {
    const [one, two] = sels.map((sel) => this.ops.some(sel));
    const pairs: { ref: Ref; a: StructureElement.Loci; b: StructureElement.Loci }[] = [];
    for (const w1 of one) {
      for (const w2 of two) {
        if (w1.ref !== w2.ref) continue;
        if (atomCount(w1.loci) * atomCount(w2.loci) > MaxContactChecks) {
          throw new HostFailure(
            `'${sels[0].text}' and '${sels[1].text}' are too many atoms to pair up.`,
            'Narrow one: the ligand and the residues around it.',
          );
        }
        const xs = eachAtom(w1.loci, Infinity).map((x) => ({ loci: x.loci, at: positionOf(x.loci)! }));
        const ys = eachAtom(w2.loci, Infinity).map((y) => ({ loci: y.loci, at: positionOf(y.loci)! }));
        for (const x of xs) {
          for (const y of ys) {
            const d = Vec3.distance(x.at, y.at);
            if (d > 0 && d <= cutoff) pairs.push({ ref: w1.ref, a: x.loci, b: y.loci });
          }
        }
      }
    }
    if (!pairs.length) return `No atoms of '${sels[0].text}' and '${sels[1].text}' within ${cutoff} Å.`;
    if (pairs.length > MaxContacts) {
      throw new HostFailure(
        `${pairs.length} pairs within ${cutoff} Å: Mol* measures at most ${MaxContacts} at once.`,
        'Narrow a selection, or lower the cutoff.',
      );
    }
    for (const p of pairs) {
      await this.ops.run('measurement.add-distance', { a: atomsTarget(p.ref, p.a), b: atomsTarget(p.ref, p.b) });
    }
    return `Added ${pairs.length} distance${pairs.length === 1 ? '' : 's'} within ${cutoff} Å.`;
  }

  async #label(cmd: Extract<Command, { kind: 'label' }>): Promise<string> {
    const where = this.ops.some(cmd.sel);
    const total = count(where);
    if (total > MaxLabels) {
      throw new HostFailure(
        `'${cmd.sel.text}' has ${total} atoms: Mol* labels at most ${MaxLabels} at once.`,
        'Narrow it: name CA and resi 40-60.',
      );
    }
    for (const w of where) {
      for (const atom of eachAtom(w.loci, MaxLabels)) {
        const made = await this.ops.run<{ ref: Ref }>('measurement.add-label', {
          target: atomsTarget(w.ref, atom.loci),
        });
        const text = labelText(atom.location, cmd.text);
        if (made.value?.ref && text) {
          await this.ops.run('measurement.set-options', { ref: made.value.ref, values: { customText: text } });
        }
      }
    }
    return `Labelled ${total} atom${total === 1 ? '' : 's'}.`;
  }

  async #clearMeasurements(kind: 'distance' | 'angle' | 'dihedral' | 'label', sel?: Sel): Promise<string> {
    const ops = this.ops;
    const list = await ops.run<
      readonly { ref: Ref; kind: string; points: readonly { structure: Ref; target: Target }[] }[]
    >('measurement.list', {});
    let doomed = (list.value ?? []).filter((m) => m.kind === kind);
    if (sel && sel.text !== 'all') {
      // The labels on atoms of the selection: by their points' atoms.
      const where = ops.where(sel);
      doomed = doomed.filter((m) =>
        m.points.some((p) => {
          const w = where.find((x) => x.ref === p.structure);
          const expr = (p.target.select as { expression?: unknown }).expression;
          if (!w || !expr) return false;
          const at = lociOfExpression(expr, w);
          return !!at && StructureElement.Loci.areIntersecting(at, w.loci);
        }),
      );
    }
    for (const m of doomed) await ops.run('measurement.remove', { ref: m.ref });
    const what = kind === 'label' ? 'label' : `${kind} measurement`;
    return `Removed ${doomed.length} ${what}${doomed.length === 1 ? '' : 's'}.`;
  }

  async #superpose(cmd: Extract<Command, { kind: 'superpose' }>): Promise<string> {
    const ops = this.ops;
    const one = (sel: Sel, what: string) => {
      const where = ops.some(sel);
      if (where.length !== 1) {
        throw new HostFailure(
          `The ${what} '${sel.text}' is in ${where.length} structures: give one structure.`,
          `Name it: /1cbs and ${sel.text}.`,
        );
      }
      return where[0];
    };
    const target = one(cmd.target, 'target');
    const mobile = one(cmd.mobile, 'mobile');
    if (target.ref === mobile.ref) throw new HostFailure('The mobile and the target are in the same structure.');
    if (cmd.method === 'atoms') {
      const pairs = cmd.pairs ?? [{ mobile: cmd.mobile, target: cmd.target }];
      const atoms: Record<Ref, Target[]> = { [target.ref]: [], [mobile.ref]: [] };
      for (const p of pairs) {
        atoms[target.ref].push(targetOf(p.target, target));
        atoms[mobile.ref].push(targetOf(p.mobile, mobile));
      }
      const r = await ops.run('superposition.by-atoms', { reference: target.ref, atoms });
      return r.message || 'Superposed the atoms.';
    }
    const targets = {
      [target.ref]: atomsTarget(target.ref, target.loci),
      [mobile.ref]: atomsTarget(mobile.ref, mobile.loci),
    };
    const id = cmd.method === 'sequence' ? 'superposition.by-chains' : 'superposition.by-tm-align';
    const r = await ops.run(id, {
      structures: [target.ref, mobile.ref],
      reference: target.ref,
      targets,
      ...(cmd.method === 'sequence' ? { alignSequences: true } : {}),
    });
    return r.message || 'Superposed.';
  }

  async #canvas(cmd: Extract<Command, { kind: 'canvas' }>): Promise<string> {
    const ops = this.ops;
    const did: string[] = [];
    const look: Record<string, unknown> = {};
    if (cmd.background !== undefined) look.background = { color: cmd.background };
    if (cmd.fog !== undefined) look.fog = { on: cmd.fog };
    if (Object.keys(look).length) {
      await ops.run('canvas.set', { look });
      if (cmd.background !== undefined) did.push(`Set the background to ${hex(cmd.background)}.`);
      if (cmd.fog !== undefined) did.push(cmd.fog ? 'Turned the fog on.' : 'Turned the fog off.');
    }
    if (cmd.projection !== undefined || cmd.fov !== undefined) {
      const c = cmd.projection ? undefined : await this.#snapshot();
      const projection = cmd.projection ?? c?.projection ?? 'perspective';
      const fov = cmd.fov !== undefined ? Math.min(130, Math.max(10, cmd.fov)) : undefined;
      await ops.run('camera.set-projection', { projection, ...(fov !== undefined ? { fov } : {}) });
      did.push(`Set the projection to ${projection}${fov !== undefined ? `, ${fov}°` : ''}.`);
    }
    return did.join(' ');
  }

  #read(read: Extract<Command, { kind: 'read' }>['read']): string {
    const ops = this.ops;
    switch (read.kind) {
      case 'count': {
        const where = ops.where(read.sel);
        const n = count(where);
        const per = where.length > 1 ? ` (${where.map((w) => `${w.object}: ${atomCount(w.loci)}`).join(', ')})` : '';
        return `${n}${per}`;
      }
      case 'names': {
        const objects = ops.objects().map((o) => o.name);
        const names = Object.keys(ops.names.value.names);
        return [...objects, ...names].join(' ') || '(none)';
      }
      case 'objects':
        return (
          ops
            .objects()
            .map((o) => `${o.molecule} ${o.name}`)
            .join('\n') || '(none)'
        );
      case 'view': {
        const s = ops.cameraNow();
        if (!s) return 'There is no camera.';
        const v = (x: readonly number[]) => x.map((n) => n.toFixed(2)).join(', ');
        return `position ${v(s.position)}; target ${v(s.target)}; up ${v(s.up)}; ${s.projection}, fov ${((s.fov * 180) / Math.PI).toFixed(0)}°`;
      }
      case 'values': {
        for (const p of read.properties) {
          if (!ReadableProperties.includes(p)) {
            throw new HostFailure(
              `The property '${p}' is not read here.`,
              `Properties: ${ReadableProperties.join(', ')}.`,
            );
          }
        }
        const lines: string[] = [];
        let total = 0;
        for (const w of ops.where(read.sel)) {
          total += atomCount(w.loci);
          for (const atom of eachAtom(w.loci, MaxValues - lines.length)) {
            const vs = read.properties.map((p) => atomProperty(atom.location, p));
            lines.push(read.properties.length > 1 ? `{${vs.join(' ')}}` : vs[0]);
          }
        }
        return `${lines.join(' ')}${total > lines.length ? ` … (${total - lines.length} more)` : ''}`;
      }
      case 'geometry': {
        if (read.measure === 'center' || read.measure === 'rgyr' || read.measure === 'minmax') {
          const where = ops.some(read.atoms[0]);
          const shape = shapeOf(where[0].loci);
          const v = (x: Vec3) => [...x].map((n) => n.toFixed(3)).join(' ');
          return read.measure === 'center'
            ? v(shape.center)
            : read.measure === 'rgyr'
              ? shape.rgyr.toFixed(3)
              : `{${v(shape.min)}} {${v(shape.max)}}`;
        }
        const { atoms } = this.#atoms(read.atoms);
        const points = atoms.map((w) => positionOf(w.loci)!);
        return geometryOf(read.measure, points).toFixed(3);
      }
    }
  }
}

/** The Mol* types of the IR's representation words, if any are named. */
function typesOf(reps: readonly RepType[] | undefined): string[] | undefined {
  if (!reps?.length) return undefined;
  return [...new Set(reps.map((t) => MolstarReps[t].type))];
}

/** A stored point's atoms (its expression) on a structure. */
function lociOfExpression(expression: unknown, w: Where): StructureElement.Loci | undefined {
  try {
    return evaluate(expression, w);
  } catch {
    return undefined;
  }
}

function evaluate(expression: unknown, w: Where): StructureElement.Loci {
  const selection = Script.getStructureSelection(expression as never, w.data);
  return StructureElement.Loci.remap(StructureSelection.toLociWithSourceUnits(selection), w.data);
}
