/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { hashFnv32a } from '@molstar/core/data/util';
import type { Sphere3D } from '@molstar/core/math/geometry';
import { Vec3 } from '@molstar/core/math/linear-algebra';
import { StructureElement, StructureProperties as P } from '@molstar/model/model/structure';
import type { Ref, StructResult, Target } from '@molstar/struct-plugin';
import {
  frameSphere,
  frameSpheres,
  framedRadius,
  type FramedEngine,
} from '@molstar/struct-plugin/features/camera/headless';
import { baseName, type ScriptEnv } from '../language/env.js';
import { DialectFacts } from '../language/dialect.js';
import { type Command, isSel, type Objects, type RepType, type Sel } from '../language/ir.js';
import { ScriptError } from '../language/diagnostics.js';
import type { ExecResult, ScriptHost } from '../language/script.js';
import {
  atomCount,
  atomProperty,
  eachAtom,
  eachResidue,
  geometryOf,
  labelText,
  positionOf,
  rangeOf,
  ReadableProperties,
  shapeOf,
} from './atoms.js';
import type { Aims } from './aims.js';
import {
  alongAxes,
  centered,
  framed,
  type Lens,
  moved,
  oriented,
  sameView,
  turned,
  type View,
  zoomed,
} from './views.js';
import { cartoon, display, style } from './display.js';
import { envOf, type SelectedAtoms } from './names.js';
import { type AddedPort, callWord } from './words.js';
import { atomsTarget, count, HostFailure, type Ops, targetOf, type Where } from './ops.js';
import { colorTheme, hex, isScaled, MolstarReps } from './reps.js';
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

/** An image a script made. */
export interface ScriptImage {
  readonly name: string;
  /** `image/png`, `image/jpeg`. */
  readonly type: string;
  readonly bytes: Uint8Array;
}

/** Where a text's camera is made, and the view's own (`running.ts`). */
export interface TextCamera {
  readonly aims: Aims;
  /** Whether its loads frame: a page's text, or one that says a view of an empty scene. */
  readonly framesLoads: boolean;
  lens(): Lens;
  /** Where the camera is, or is going. */
  read(): View | undefined;
  /** The camera there, now; `glides`: over a moment. */
  put(view: View, glides?: boolean): Promise<void>;
}

/** What a view is framed on. */
interface Framed {
  readonly sphere: Sphere3D;
  readonly radius: number;
}

const paddingOf = (config: object | undefined) =>
  (config as { camera?: { framePadding?: number } } | undefined)?.camera?.framePadding ?? 0;

const sphereKey = ({ center, radius }: Sphere3D) => [...center, radius].map((x) => x.toFixed(2)).join();

const isSame = (a: SelectedAtoms, b: SelectedAtoms) =>
  a.size === b.size && [...a].every(([ref, atoms]) => b.get(ref) === atoms);

/** Atoms as an aim's key has them: how many, and where. */
const atomsKey = (where: readonly Where[]) =>
  where.map(({ object, loci }) => {
    const { center, min, max } = shapeOf(loci);
    return [object, atomCount(loci), ...[center, min, max].map((v) => v.map((x) => x.toFixed(2)).join())];
  });

/** The middle of the selections' centers. */
function middleOf(where: readonly Where[]): Vec3 {
  const at = Vec3();
  for (const w of where) Vec3.add(at, at, shapeOf(w.loci).center);
  return Vec3.scale(at, at, 1 / where.length);
}

export const isCamera = ({ kind }: Command) => kind === 'camera' || kind.startsWith('camera.');

const NoImage = 'A scene in a page saves no image: run(view, …) gives the page one.';

export class StructScriptHost implements ScriptHost {
  constructor(
    readonly ops: Ops,
    readonly files: ReadonlyMap<string, ScriptFile>,
    /** The texts of the scripts among the files (what `@file.pml` and `source file.tcl` run). */
    readonly scripts: ReadonlyMap<string, string> = new Map(),
    readonly added?: AddedPort,
    /** Whether an image may be made, and its size: a dry run beside the group, so one refused leaves the step. */
    readonly planImage?: (args: object) => Promise<StructResult>,
    /** Where a file that is not given is read (`ScriptEnv.folder`). */
    readonly folder?: string,
  ) {}

  /** A page's text read as a file's: what is refused so, the page may say that it wrote. */
  readsAsFile = false;
  /** Whether a viewer is there, with its Open files and its drop. */
  opensFiles = false;
  /** What the address of a page's script that was not read says, for a reason. */
  unread: ((why: string, hint?: string) => HostFailure) | undefined;
  /** False: a page's script (_spec §12), which makes no image. */
  writesFiles = true;
  /** The text's camera, none where the plugin has none. */
  camera: TextCamera | undefined;
  /** Whether the canvas's camera may be another by the text: a view given, or a function called. */
  hasMoved = false;
  /** Some command says the view: the plugin frames no load after them all. */
  #hasView = false;

  begin(commands: readonly Command[]): void {
    this.#hasView = commands.some(isCamera);
  }

  /** The images made, given out once the step commits (_spec §11.1: a file is not undone, so it waits). */
  readonly images: ScriptImage[] = [];

  env(): ScriptEnv {
    const env = envOf(this.ops.scene, this.ops.names.value, [...this.files.keys()], this.added?.words);
    return { ...env, folder: this.folder, scripts: this.scripts };
  }

  async execute(cmd: Command): Promise<ExecResult> {
    try {
      const r = await this.#execute(cmd);
      const warned = this.ops.warnings.splice(0);
      const done: ExecResult = typeof r === 'string' ? { ok: true, did: r } : r;
      return done.ok && warned.length ? { ...done, warnings: [...(done.warnings ?? []), ...warned] } : done;
    } catch (e) {
      this.ops.warnings.length = 0;
      if (e instanceof HostFailure) return { ok: false, message: e.message, ...(e.hint ? { hint: e.hint } : {}) };
      // a selection read as the command runs (`#1.2` of what this script opened)
      if (e instanceof ScriptError) {
        const { message, hint } = e.diagnostic;
        return { ok: false, message, ...(hint ? { hint } : {}) };
      }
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
        const refs = this.#refs(cmd.objects);
        for (const ref of refs) await ops.run('structure.remove', { structure: ref });
        const objects = { ...names.value.objects };
        for (const ref of refs) delete objects[ref];
        names.update({ objects, ...(names.value.top && refs.includes(names.value.top) ? { top: undefined } : {}) });
        return `Removed ${refs.length} structure${refs.length === 1 ? '' : 's'}.`;
      }
      case 'object.visibility': {
        const refs = this.#refs(cmd.objects);
        for (const ref of refs) await ops.run('scene.set-visibility', { node: ref, visible: cmd.visible });
        return `${cmd.visible ? 'Showed' : 'Hid'} ${refs.length} structure${refs.length === 1 ? '' : 's'}.`;
      }
      case 'assembly': {
        const said: string[] = [];
        for (const ref of this.#refs(cmd.objects))
          said.push((await ops.run('structure.set-assembly', { structure: ref, assembly: cmd.id })).message);
        return `${said.join('; ')}.`;
      }
      case 'object.top':
        names.update({ top: ops.ref(cmd.object) });
        return `${cmd.object} is the top molecule.`;
      case 'name.set': {
        ops.needLoaded(cmd.sel);
        const where = ops.where(cmd.sel);
        const per = Object.fromEntries(where.map((w) => [w.ref, atomsTarget(w.ref, w.loci).select]));
        await ops.run('selection.save-named', {
          name: cmd.name,
          target: { structures: ops.objects().map((o) => o.ref), select: { per } },
          onExisting: 'replace',
        });
        const n = count(where);
        if (cmd.enabled && this.#isEnabled(cmd.name)) {
          await ops.run('selection.clear', {});
          const isOn = cmd.enabled === 'along' && n > 0;
          if (isOn)
            for (const w of where)
              await ops.run('selection.set', { target: targetOf(cmd.sel, w), op: 'add', granularity: 'element' });
          this.#enable(isOn ? cmd.name : undefined);
        }
        const atoms = `${n} atom${n === 1 ? '' : 's'}`;
        if (!n)
          return {
            ok: true,
            changed: true,
            warnings: [`'${cmd.sel.text}' selects nothing: ${cmd.name} is saved with no atoms.`],
          };
        // ChimeraX reads a name anew at each use
        return cmd.sel.dialect === 'chimerax'
          ? `Named '${cmd.sel.text}' ${cmd.name}: saved as ${n === 1 ? 'this' : 'these'} ${atoms}.`
          : `Named '${cmd.sel.text}' ${cmd.name} (${atoms}).`;
      }
      case 'name.remove': {
        for (const name of cmd.names === 'all' ? this.env().names.keys() : cmd.names) {
          if (this.#isEnabled(name)) await ops.run('selection.clear', {});
          await ops.run('selection.remove-named', { name });
        }
        return cmd.names === 'all' ? 'Forgot the named selections.' : `Forgot ${cmd.names.join(', ')}.`;
      }
      case 'select': {
        const where = cmd.mode === 'remove' ? ops.where(cmd.sel) : ops.some(cmd.sel);
        if (cmd.mode === 'set') await ops.run('selection.clear', {});
        // the atoms the text names, whatever a click picks (whole residues, unless the person set another level)
        const granularity = 'element';
        if (cmd.mode === 'intersect') {
          const structures = where.map((w) => w.ref);
          const per = Object.fromEntries(where.map((w) => [w.ref, atomsTarget(w.ref, w.loci).select]));
          const target = where.length === 1 ? targetOf(cmd.sel, where[0]) : { structures, select: { per } };
          const r = await ops.run<{ count?: number }>('selection.set', { target, op: 'intersect', granularity });
          return r.message.endsWith('.') ? r.message : `${r.message}.`;
        }
        for (const w of where) {
          await ops.run('selection.set', {
            // one of what is selected (`#1 & sel`) is what it was before this command began to change it
            target: cmd.sel.live ? { ...atomsTarget(w.ref, w.loci), label: cmd.sel.text } : targetOf(cmd.sel, w),
            op: cmd.mode === 'remove' ? 'remove' : 'add',
            granularity,
          });
        }
        this.#enable(cmd.mode === 'set' ? cmd.name : undefined);
        return `Selected ${count(where)} atoms${where.length > 1 ? ` in ${where.length} structures` : ''}.`;
      }
      case 'select.up': {
        const before = await ops.run<{ count: number }>('selection.expand', { by: 'element' });
        // no step at a helix or a strand: the plugin has no such level yet (its `selection.expand` takes the residue)
        for (const by of ['residue', 'chain', 'structure']) {
          const r = await ops.run<{ count: number }>('selection.expand', { by });
          if (r.value?.count !== before.value?.count) return `${r.message}.`;
        }
        return 'The selection is whole structures already.';
      }
      case 'select.clear':
        if (cmd.name !== undefined && !this.#isEnabled(cmd.name))
          return { ok: true, changed: false, did: `${cmd.name} is not enabled.` };
        await ops.run('selection.clear', {});
        this.#enable(undefined);
        return 'Cleared the selection.';
      case 'display':
        return display(ops, cmd);
      case 'style':
        return style(ops, cmd);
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
        return `The next rep (\`mol addrep\`) takes ${Object.entries({
          ...cmd.patch,
          molql: undefined,
          live: undefined,
        })
          .filter(([, v]) => v !== undefined)
          .map(([k, v]) => `${k} ${typeof v === 'object' ? ('rgb' in v! ? hex(v.rgb) : v!.theme) : v}`)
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
        return this.#hideContents(cmd);
      case 'hydrogens':
        await ops.run('look.set', { values: { hydrogens: cmd.visible ? 'all' : 'hide-all' } });
        return cmd.visible ? 'Showed hydrogens.' : 'Hid hydrogens.';
      case 'camera':
        return this.#camera(cmd);
      case 'camera.zoom': {
        const factor = Math.min(10, Math.max(0.1, cmd.factor));
        this.#aims.turn(['zoom', factor], (view) => zoomed(view, factor));
        return `Zoomed by ${factor}.`;
      }
      case 'camera.turn':
        this.#aims.turn(['turn', cmd.axis, cmd.angle], (view) => turned(view, cmd.axis, cmd.angle));
        return `Turned the view ${cmd.angle}° about ${cmd.axis}.`;
      case 'camera.move':
        this.#aims.turn(['move', cmd.axis, cmd.distance], (view) => moved(view, cmd.axis, cmd.distance));
        return `Moved the view ${cmd.distance} Å along ${cmd.axis}.`;
      case 'measure':
        return this.#measure(cmd);
      case 'measure.clear':
        return this.#clearMeasurements(cmd.measure, cmd.atoms);
      case 'label':
        return this.#label(cmd);
      case 'label.clear':
        return this.#clearMeasurements('label', cmd.sel && [cmd.sel]);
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
      case 'export.image':
        return this.#image(cmd);
      case 'call':
        return this.#call(cmd);
      case 'history':
        throw new HostFailure(`${cmd.action} runs alone, not inside a script.`, `Type ${cmd.action} on its own.`);
      case 'read':
        return { ok: true, output: this.#read(cmd.read) };
      case 'print':
        return { ok: true, output: cmd.text };
    }
  }

  /** An image of the scene as the commands before left it; one not made is said, and the script goes on. */
  async #image(cmd: Extract<Command, { kind: 'export.image' }>): Promise<ExecResult> {
    if (!this.writesFiles) return { ok: true, changed: false, warnings: [NoImage] };
    const format = cmd.format ?? 'png';
    const extension = format === 'jpeg' ? 'jpg' : 'png';
    const stem = cmd.name || 'image';
    const file = `${stem}.${extension}`;
    const plan = async (args: object) => {
      const r = await this.planImage?.(args);
      if (r?.ok) return r.value as { width: number; height: number };
      if (r?.detail?.code === 'struct.export.format-unsupported')
        return `${file} was not saved: only a browser makes a .${extension}. Write ${stem}.png.`;
      return `The image was not saved: ${r?.message ?? 'there is no view'}`;
    };
    const not = (why: string): ExecResult => ({ ok: true, changed: false, warnings: [why] });
    let size: 'viewport' | { width: number; height: number } = 'viewport';
    let { width, height } = cmd;
    if (width || height) {
      if (!width || !height) {
        const view = await plan({ size });
        if (typeof view === 'string') return not(view);
        width ??= Math.max(1, Math.round((height! * view.width) / view.height));
        height ??= Math.max(1, Math.round((width * view.height) / view.width));
      }
      size = { width, height };
    }
    const args = { size, format, ...(cmd.transparent ? { transparent: true } : {}) };
    const made = await plan(args);
    if (typeof made === 'string') return not(made);
    await this.giveView();
    const r = await this.ops.run('export.image', args);
    const image = r.value as Blob | Uint8Array;
    const bytes = image instanceof Uint8Array ? image : new Uint8Array(await image.arrayBuffer());
    this.images.push({ name: file, type: `image/${format}`, bytes });
    return { ok: true, changed: false, did: `Made ${file}, ${made.width} × ${made.height}.` };
  }

  /** The structures meant: by name, all, or those a selection has; a part of one is none. */
  #refs(objects: Objects): Ref[] {
    const { ops } = this;
    if (objects === 'all') return ops.objects().map((o) => o.ref);
    if (!isSel(objects)) return objects.map((o) => ops.ref(o));
    const where = ops.some(objects);
    const part = where.find((w) => atomCount(w.loci) !== w.data.elementCount);
    if (part) {
      const number = ops.scene.numberOf(part.ref);
      throw new HostFailure(`'${objects.text}' is a part of ${part.object}.`, `Name the whole of it: #${number}`);
    }
    return where.map((w) => w.ref);
  }

  /** A load, which frames everything: the text's camera does it, or the plugin where the text says no view. */
  async #load(cmd: Extract<Command, { kind: 'load' }>): Promise<string | ExecResult> {
    const { camera } = this;
    if (!camera?.framesLoads) return this.#loadNow(cmd, this.#hasView || this.folder !== undefined);
    const r = await this.#loadNow(cmd, true);
    const all = this.#everything([]);
    const file = 'file' in cmd.from ? this.#fileOf(cmd.from.file) : undefined;
    const to = [cmd.from, cmd.format, file && hashFnv32a(file.bytes), all && sphereKey(all.sphere)];
    camera.aims.load(to, (view) => (all ? framed(view, all.sphere, all.radius, camera.lens()) : view));
    return r;
  }

  get #selection() {
    const { selection } = (this.added?.models ?? {}) as {
      selection?: { readonly parts: { readonly value: SelectedAtoms }; asTarget(): Target };
    };
    return selection;
  }

  get #selected(): SelectedAtoms {
    return this.#selection?.parts.value ?? new Map();
  }

  #atStart: SelectedAtoms = new Map();
  /** The text's selection as this run began. */
  #selectedBefore: Target | undefined;

  /** What the text's commands before this run left selected, selected again; `isThere`: it is, or a person's is. */
  async beginSelection(target: Target | undefined, isThere: boolean): Promise<void> {
    if (!isThere) {
      const { enabled } = this.ops.names.value;
      await this.ops.run('selection.clear', {});
      if (target) await this.ops.run('selection.set', { target, op: 'set', granularity: 'element' });
      this.#enable(target && enabled?.name);
    }
    this.#selectedBefore = target;
    this.#atStart = this.#selected;
  }

  /** What the text has selected so far: a selection does not go back with the document, as a person's stays. */
  get textSelection(): Target | undefined {
    const now = this.#selected;
    if (isSame(now, this.#atStart)) return this.#selectedBefore;
    return now.size ? this.#selection?.asTarget() : undefined;
  }

  /** Whether what is selected is what was enabled under this name (PyMOL's), and no person's since. */
  #isEnabled(name: string): boolean {
    const { enabled } = this.ops.names.value;
    return enabled?.name.toLowerCase() === name.toLowerCase() && isSame(enabled.atoms, this.#selected);
  }

  #enable(name: string | undefined): void {
    const enabled = name === undefined ? undefined : { name, atoms: this.#selected };
    if (enabled || this.ops.names.value.enabled) this.ops.names.update({ enabled });
  }

  #fileOf(name: string): ScriptFile | undefined {
    const base = baseName(name);
    return this.files.get(name) ?? [...this.files.entries()].find(([k]) => baseName(k) === base)?.[1];
  }

  async #loadNow(cmd: Extract<Command, { kind: 'load' }>, setsCamera: boolean): Promise<string | ExecResult> {
    const ops = this.ops;
    const vmd = cmd.look === 'vmd-lines';
    const common = cmd.copy ? { copy: true } : {};
    const how = setsCamera ? { setsCamera } : {};
    type Loaded = {
      structures?: readonly Ref[];
      issues?: readonly { readonly severity: string; readonly message: string }[];
    };
    let r: { message: string; value: Loaded | undefined };
    if ('entry' in cmd.from) {
      r = await ops.run('data.load-entry', { source: cmd.from.entry.db, ids: [cmd.from.entry.id], ...common }, how);
    } else if ('url' in cmd.from) {
      const { url } = cmd.from;
      try {
        r = await ops.run('data.load-url', { url, ...(cmd.format ? { format: cmd.format } : {}), ...common }, how);
      } catch (e) {
        // (stopped with its group, whose failure says why: `failureOf`)
        if (this.folder !== undefined) this.unread = (why, hint) => this.#unread(url, new HostFailure(why, hint));
        throw e instanceof HostFailure ? (this.unread?.(e.message, e.hint) ?? e) : e;
      }
    } else {
      const name = cmd.from.file;
      const file = this.#fileOf(name);
      if (!file) throw new HostFailure(`There is no file '${name}' with this script.`);
      r = await ops.run(
        'data.load-files',
        {
          files: [{ name: file.name, bytes: file.bytes }],
          ...(cmd.format ? { format: cmd.format } : {}),
          ...common,
        },
        how,
      );
    }
    // the load's own go to the Log; here they are the command's (its `did` names what it made)
    ops.warnings.push(...(r.value?.issues ?? []).filter((i) => i.severity !== 'info').map((i) => i.message));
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
    if (cmd.shown) {
      if (cmd.shown === 'coordinates')
        for (const ref of made) await ops.run('structure.set-assembly', { structure: ref, assembly: 'model' });
      return this.#opened(cmd, made);
    }
    const did = `Loaded ${given[0]}${vmd ? ` (molecule ${objects[made[0]].molecule})` : ''}.`;
    if (given[0] === cmd.name) return did;
    return { ok: true, did, warnings: [`Another structure is named ${cmd.name}: this one is ${given[0]}.`] };
  }

  /** ChimeraX's `open`: the number of each, and whether it is the assembly or the file's coordinates. */
  #opened(cmd: Extract<Command, { kind: 'load' }>, made: readonly Ref[]): string {
    const { ops } = this;
    const typed = 'entry' in cmd.from ? cmd.from.entry.id : 'url' in cmd.from ? cmd.from.url : cmd.from.file;
    return made
      .map((ref) => {
        const number = `Opened ${cmd.name} as #${ops.scene.numberOf(ref)}`;
        const assembled = !!ops.structureData(ref)?.units.some((u) => u.conformation.operator.assembly);
        if (!assembled) return `${number}.`;
        return `${number}, its first assembly; the file’s coordinates: open ${typed.toLowerCase()} coordinates, or ~sym #${ops.scene.numberOf(ref)}.`;
      })
      .join(' ');
  }

  async #color(cmd: Extract<Command, { kind: 'color' }>): Promise<string | ExecResult> {
    const ops = this.ops;
    // One of a group (a color per element): selecting nothing is no failure; the group's `require` said whether the
    // selection selects anything.
    const where = cmd.optional ? ops.where(cmd.sel) : ops.some(cmd.sel);
    if (!where.length) return { ok: true };
    const types = typesOf(cmd.reps);
    const { color } = cmd;
    if ('rgb' in color || 'byStructure' in color) {
      const colorOf = (w: Where) =>
        'rgb' in color
          ? color.rgb
          : color.byStructure[(Number.parseInt(ops.scene.numberOf(w.ref) ?? '1', 10) - 1) % color.byStructure.length];
      for (const w of where)
        await ops.run('representation.color', {
          target: targetOf(cmd.sel, w),
          color: hex(colorOf(w)),
          ...(types ? { types } : {}),
        });
      const n = count(where);
      return `Colored ${n} atom${n === 1 ? '' : 's'} ${'rgb' in color ? hex(color.rgb) : 'by structure'}.`;
    }
    // A theme goes on the representations of the components the selection covers; on part of a component it still
    // covers the whole component: said. The colors set per atom lie over it, so they go from its atoms: the last said wins.
    const range =
      color.params?.domain === 'full' && isScaled(color.theme)
        ? rangeOf(
            where.map((w) => w.loci),
            color.theme,
          )
        : undefined;
    const theme = colorTheme(color, range);
    await ops.ensureNames({ colorThemes: [theme.name] });
    let nodes = 0;
    let partial = 0;
    for (const w of where) {
      for (const c of ops.components(w.ref)) {
        const own = StructureElement.Loci.intersect(ops.componentAtoms(c, w.data), w.loci);
        if (!atomCount(own) || !c.representations.length) continue;
        if (c.data && atomCount(own) < c.data.elementCount) partial++;
        for (const r of c.representations) {
          if (types && !types.includes(r.type)) continue;
          await ops.run('representation.update', { ref: r.ref, path: 'colorTheme', value: theme });
          nodes++;
        }
      }
    }
    if (!nodes) throw new HostFailure(`Nothing shows '${cmd.sel.text}'.`, 'Show it first.');
    for (const w of where)
      await ops.run('representation.clear-layers', {
        target: targetOf(cmd.sel, w),
        kind: 'color',
        ...(types ? { types } : {}),
      });
    const { domain } = theme.params as { domain?: number[] };
    const over = domain ? `, ${domain.map((x) => +x.toFixed(2)).join(' to ')}` : '';
    const did = `Colored ${nodes} representation${nodes === 1 ? '' : 's'} by ${theme.name}${over}.`;
    if (!partial) return did;
    const holds = partial === 1 ? 'component holds' : 'components hold';
    return {
      ok: true,
      did,
      warnings: [`Mol* colors whole components by a theme: ${partial} ${holds} more than '${cmd.sel.text}'.`],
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
  async #hideContents({ sel, closes }: Extract<Command, { kind: 'hide-contents' }>): Promise<string> {
    const ops = this.ops;
    let chains = 0;
    const closed: string[] = [];
    const where = closes ? ops.where(sel) : ops.some(sel);
    if (!where.length) return `'${sel.text}' selects nothing: nothing was deleted.`;
    for (const w of where) {
      if (closes && atomCount(w.loci) === w.data.elementCount) {
        closed.push(`#${ops.scene.numberOf(w.ref)}`);
        await ops.run('structure.remove', { structure: w.ref });
        continue;
      }
      const whole = StructureElement.Loci.extendToWholeChains(w.loci);
      if (atomCount(whole) !== atomCount(w.loci)) {
        throw new HostFailure(
          `'${sel.text}' is not whole chains: Mol* leaves out whole entities or chains only.`,
          closes
            ? `Hide the atoms instead: hide ${sel.text} atoms,cartoons,surfaces`
            : `Hide the atoms instead: hide everything, ${sel.text}`,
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
    const left = chains ? `Left ${chains} chain${chains === 1 ? '' : 's'} out of the scene.` : '';
    return [closed.length ? `Closed ${closed.join(', ')}.` : '', left].filter(Boolean).join(' ');
  }

  /** Why an address of a page's script was not read: the whole of it, and what the page can do. */
  #unread(address: string, { message, hint }: HostFailure): HostFailure {
    if (/^Aborted\.?$/.test(message)) return new HostFailure('Aborted.');
    const { origin, pathname } = new URL(address);
    const at = `${origin}${pathname}`;
    const name = pathname.split('/').pop()!;
    const why = message.replace(/^The load failed: /, '').replace(/ \(allowed by .*\)$/, '');
    const said = why.includes(at) ? why : `${at}: ${why.replace(`${name}: `, '')}`;
    const page = URL.canParse(this.folder!) ? new URL('.', this.folder) : undefined;
    const isHere = page?.origin === origin;
    if (/ is not allowed$|outside|private network/.test(why)) {
      if (!this.readsAsFile) return new HostFailure(said, hint);
      return new HostFailure(
        said,
        `${isHere ? "This one is on the page's server, but outside the page's folder. " : ''}A script reads as a file: what is in the page's own folder, and public https: addresses. If the page wrote it, say so: { readAs: 'host' }`,
      );
    }
    if (!isHere) return new HostFailure(said, hint);
    const orGive = `or give it with the text: { files: [{ name: '${name}', data }] }`;
    const isDisks = /^\/(?:data|media|mnt|private|tmp)\//.test(pathname);
    if (!isDisks) return new HostFailure(said, `Put it there, ${orGive}`);
    if (this.opensFiles)
      return new HostFailure(
        said,
        `Put it there, ${orGive}. A file on your own disk is opened by Open files or a drop`,
      );
    return new HostFailure(said, `A page can't read a file from its reader's disk: put it beside the page, ${orGive}`);
  }

  get #aims(): Aims {
    if (!this.camera) throw new HostFailure('There is no camera.');
    return this.camera.aims;
  }

  /** The canvas given the text's camera: at the text's end, and for an image. In a page at once: it may draw no frame. */
  async giveView(): Promise<void> {
    const { camera } = this;
    const last = camera?.aims.all.at(-1);
    if (!last || camera!.aims.isGiven) return;
    this.hasMoved = true;
    await camera!.put(last.view, last.glides && this.folder === undefined);
  }

  #camera(cmd: Extract<Command, { kind: 'camera' }>): string {
    const { ops } = this;
    const { action, sel, buffer } = cmd;
    const aims = this.#aims;
    const lens = this.camera!.lens();
    const glides = cmd.animate;
    const frame = (view: View, { sphere, radius }: Framed) => framed(view, sphere, radius, lens);
    if (!sel || action === 'reset') {
      if (action === 'orient') {
        const structures = ops.objects().map((o) => ops.structureData(o.ref)!);
        if (!structures.length) throw new HostFailure('Nothing is loaded.');
        aims.turn([action, ops.drawn().map(sphereKey)], (view) => oriented(view, structures), glides);
        return 'Oriented the view along the principal axes.';
      }
      const all = this.#everything(ops.drawn());
      if (!all && action !== 'reset') throw new HostFailure('Nothing is loaded.');
      const go = (view: View) => {
        const from = action === 'axes' ? alongAxes(view) : view;
        return all ? frame(from, all) : from;
      };
      aims.turn([action, all && sphereKey(all.sphere)], go, glides);
      return action === 'reset' ? 'Reset the camera.' : 'Framed everything.';
    }
    const where = ops.some(sel);
    const isWhole = action === 'orient' && where.length === 1 && buffer === undefined;
    const go = (view: View) => {
      if (action === 'center') return centered(view, middleOf(where));
      if (isWhole) return oriented(view, [where[0].data]);
      return frame(action === 'axes' ? alongAxes(view) : view, this.#around(where, buffer));
    };
    aims.turn([action, buffer, atomsKey(where)], go, glides);
    if (action === 'center') return 'Centered the view.';
    return `${isWhole ? 'Oriented the view on' : 'Framed'} ${count(where)} atoms.`;
  }

  /** What is framed for everything: `drawn`, else all there is. */
  #everything(drawn: readonly Sphere3D[]): Framed | undefined {
    const { engine, config } = this.ops;
    const sphere = frameSphere(drawn.length ? drawn : frameSpheres(engine as unknown as FramedEngine, undefined));
    return sphere && { sphere, radius: framedRadius(sphere.radius, paddingOf(config), false) };
  }

  /** What is framed for a selection: as the plugin frames a target, or its atoms with `buffer` around them. */
  #around(where: readonly Where[], buffer: number | undefined): Framed {
    const { engine, config } = this.ops;
    const loci = where.map((w) => w.loci);
    const sphere = frameSphere(frameSpheres(engine as unknown as FramedEngine, loci))!;
    const radius =
      buffer === undefined ? framedRadius(sphere.radius, paddingOf(config), true) : Math.max(sphere.radius + buffer, 1);
    return { sphere, radius };
  }

  /** An added function, which may move the camera itself: from where the text has it, and that is an aim too. */
  async #call(cmd: Extract<Command, { kind: 'call' }>): Promise<ExecResult> {
    const { camera } = this;
    const call = () => callWord(this.ops, this.added!, cmd);
    const was = camera?.read();
    if (!camera || !was) return call();
    const to = [
      'call',
      cmd.name,
      // (what a selection's text means now, as a camera command's)
      [...cmd.args].map(([name, v]) => [
        name,
        v.kind === 'selection' ? [v.sel.text, atomsKey(this.ops.where(v.sel))] : v.value,
      ]),
    ];
    const { isGiven } = camera.aims.next(to);
    const begins = isGiven ? was : camera.aims.view;
    this.hasMoved = true;
    await camera.put(begins);
    const r = await call();
    const now = camera.read()!;
    const isMoved = !sameView(now, begins);
    // (given before, it keeps its aim where the camera is there already)
    if (isMoved || isGiven) camera.aims.turn(to, () => now);
    // the canvas was given that move before, or it is none: what a person turned stays
    if (isGiven || !isMoved) await camera.put(was);
    return r;
  }

  /** One atom per selection, all in one structure. */
  #atoms(sels: readonly Sel[]): { ref: Ref; atoms: Where[] } {
    const atoms = sels.map((sel) => {
      const where = this.ops.some(sel);
      const n = count(where);
      if (n !== 1 || where.length !== 1) {
        throw new HostFailure(
          `'${sel.text}' selects ${n} atoms${where.length > 1 ? ` in ${where.length} structures` : ''}: a measurement takes one atom each.`,
          `Name one atom: ${DialectFacts[sel.dialect].atom}.`,
        );
      }
      return where[0];
    });
    const ref = atoms[0].ref;
    if (atoms.some((a) => a.ref !== ref)) {
      throw new HostFailure(
        'The atoms are in different structures: Mol* measures within one.',
        `Name atoms of one structure: ${DialectFacts[sels[0].dialect].atom}.`,
      );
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
    const residues = cmd.each === 'residue';
    const each = where.map((w) =>
      residues ? eachResidue(w.loci, MaxLabels) : { residues: eachAtom(w.loci, MaxLabels), total: atomCount(w.loci) },
    );
    const total = each.reduce((n, x) => n + x.total, 0);
    const things = `${total} ${residues ? 'residue' : 'atom'}${total === 1 ? '' : 's'}`;
    if (total > MaxLabels) {
      throw new HostFailure(
        `'${cmd.sel.text}' has ${things}: Mol* labels at most ${MaxLabels} at once.`,
        cmd.sel.dialect === 'chimerax' ? 'Narrow it: label /A:40-60' : 'Narrow it: name CA and resi 40-60.',
      );
    }
    for (const [i, w] of where.entries()) {
      for (const atom of each[i].residues) {
        const made = await this.ops.run<{ ref: Ref }>('measurement.add-label', {
          target: atomsTarget(w.ref, atom.loci),
        });
        const text = labelText(atom.location, cmd.text);
        if (made.value?.ref && text) {
          await this.ops.run('measurement.set-options', { ref: made.value.ref, values: { customText: text } });
        }
      }
    }
    return `Labelled ${things}.`;
  }

  async #clearMeasurements(kind: 'distance' | 'angle' | 'dihedral' | 'label', sels?: readonly Sel[]): Promise<string> {
    const ops = this.ops;
    const list = await ops.run<
      readonly { ref: Ref; kind: string; points: readonly { structure: Ref; target: Target }[] }[]
    >('measurement.list', {});
    let doomed = (list.value ?? []).filter((m) => m.kind === kind);
    if (sels && !sels.some((s) => s.text === 'all')) {
      // Those between atoms of the selections: every point's atoms in one of them.
      const where = sels.flatMap((s) => ops.where(s));
      doomed = doomed.filter((m) =>
        m.points.every((p) => {
          const { bundle } = p.target.select as { bundle?: StructureElement.Bundle };
          return !!bundle && where.some((w) => w.ref === p.structure && touches(bundle, w));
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
          sel.dialect === 'chimerax' ? `Name it: #1 & ${sel.text}` : `Name it: /1cbs and ${sel.text}.`,
        );
      }
      return where[0];
    };
    const target = one(cmd.target, 'target');
    if (cmd.method === 'best-chains') return this.#matchChains(target, cmd.mobile);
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

  /** ChimeraX's `matchmaker`: each mobile structure on the reference, by the two chains that align best. */
  async #matchChains(target: Where, sel: Sel): Promise<string> {
    const { ops } = this;
    const said: string[] = [];
    // `matchmaker #1-3 to #1`: the reference stays
    const mobiles = ops.some(sel).filter((w) => w.ref !== target.ref);
    if (!mobiles.length) throw new HostFailure('What moves is what stays: give two structures.', 'matchmaker #2 to #1');
    for (const w of mobiles) {
      const r = await ops.run<{ results: readonly { chains?: { own: string; reference: string } }[] }>(
        'superposition.by-chains',
        {
          structures: [target.ref, w.ref],
          reference: target.ref,
          targets: { [target.ref]: atomsTarget(target.ref, target.loci), [w.ref]: atomsTarget(w.ref, w.loci) },
          alignSequences: true,
          fit: 'pruned',
        },
      );
      const chains = r.value?.results[0].chains;
      const numbered = (x: Where, chain = '') => `#${ops.scene.numberOf(x.ref)}/${chain}`;
      said.push(`${r.message}: ${numbered(w, chains?.own)} to ${numbered(target, chains?.reference)}`);
    }
    return `${said.join('; ')}.`;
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
      const projection = cmd.projection ?? this.camera?.lens().mode ?? 'perspective';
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
        return ops.objects().length ? `${n}${per}` : `${n}: nothing is loaded`;
      }
      case 'names': {
        const objects = read.only ? [] : ops.objects().map((o) => o.name);
        // one with a space is quoted: it is not two
        const names = [...this.env().names.keys()].map((n) => (/\s/.test(n) ? `"${n}"` : n));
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
        if (!this.camera) return 'There is no camera.';
        const s = this.camera.aims.isGiven ? (this.camera.read() ?? this.camera.aims.view) : this.camera.aims.view;
        const { mode, fov } = this.camera.lens();
        const v = (x: readonly number[]) => x.map((n) => n.toFixed(2)).join(', ');
        return `position ${v(s.position)}; target ${v(s.target)}; up ${v(s.up)}; ${mode}, fov ${((fov * 180) / Math.PI).toFixed(0)}°`;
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

/** Whether a measurement's point (its atoms on the structure, as the list has them) is among a selection's. */
const touches = (point: StructureElement.Bundle, w: Where) =>
  StructureElement.Loci.areIntersecting(StructureElement.Bundle.toLoci(point, w.data), w.loci);
