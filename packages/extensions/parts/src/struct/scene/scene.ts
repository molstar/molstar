/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The parts shown (`_spec` §5, §7): new structures first, then all of the picture as one MolViewSpec document; what
// acts (a focus, added words) beside it. A chunk of its own: it comes with the first scene.

import { ModelArchive } from '@molstar/model-archive-extension/struct-plugin';
import type { StructPlugin, Target } from '@molstar/struct-plugin';
import {
  documentNodeOf,
  entryFile,
  entryMissing,
  nameInWords,
  oneLine,
  placeOfStructure,
  structureOfNode,
  type StructTargetReader,
  unrecorded,
} from '@molstar/struct-plugin/extension';
import { ModelSymmetry } from '@molstar/model/formats/structure/property/symmetry';
import { SpacegroupCell } from '@molstar/core/math/geometry';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { Vec3 } from '@molstar/core/math/linear-algebra/3d/vec3';
// (its types alone: the module has every feature and both graphics backends, which a first picture would load)
import type {} from '@molstar/struct-plugin/default';
import { StateTree } from '@molstar/struct-plugin/features/state-tree';
import { Superposition } from '@molstar/struct-plugin/features/superposition';
import {
  MvsFeatures,
  type Scene,
  type SceneHost,
  type ShowWhen,
  type ViewIssue,
  type ViewResult,
} from '@molstar/struct-plugin/mvs';
import { QueryLanguages } from '@molstar/struct-plugin/selection/languages';
import type { AddedWord, Part, PartNode, StructureInfo } from '../parts.js';
import { fitted } from './fit.js';
import { copied, isSame, type Item, type LaidStructure, type Layout, layOut } from './layout.js';
import { lineOf } from './line.js';
import { type OwnPart, OwnParts } from './own.js';
import { infoOf, type NamedStructure, Places } from './places.js';
import { type Fits, placed, type Present } from './placing.js';
import { blobFile } from './source.js';
import { colorOf, isDark, type DocNode, saidOf, type WriteContext, type Written, writeParts } from './write.js';
import { keepWritten } from './to-mvs.js';

/** The name its cells have in the scene, and the owner of its words. */
const Document = 'page';

/** The parts say themselves: a look asks for ions of any structure, and a place not there is told by its part. */
const OwnToSay = ['struct.mvs.document-twins', 'struct.mvs.selects-nothing'];
const NoStructure: ViewIssue = {
  code: 'struct.parts.no-structure',
  message: 'There is no structure among the parts, so they have nothing to act on',
  hint: "Write: structure('1cbs', show('cartoon', 'polymer')). An update is the whole picture again, its structure too",
};
const Overtaken: ViewResult = { ok: true, issues: [], overtaken: true };

/** What a document failed with, in the words of the part. */
interface Sent {
  /** `source`: the cell that failed. */
  readonly issues: readonly (ViewIssue & { readonly source?: string })[];
  /** Nothing of it was shown. */
  readonly failed?: true;
  readonly overtaken?: true;
}

export class PartsScene implements Scene<Part> {
  #turn = 0;
  /** The document last written. */
  #last: readonly DocNode[] = [];
  #hasShown = false;
  /** Whose reads the last ones were (`_spec` §3). */
  #readAs: ShowWhen['readAs'];
  /** The page's last; `target`: what it focused, none where the camera alone went there. */
  #focus: { readonly key: string; readonly target?: string } | undefined;
  /** The structures of the last picture that was shown whole; `isPut`: the page laid one somewhere. */
  #shown: { readonly names: readonly string[]; readonly isPut: boolean } | undefined;
  /** Somebody else said where the camera is (`camera.set`), and `#isMoving`: this scene does. */
  #isPlaced = false;
  #isMoving = false;
  #words: { readonly list: readonly AddedWord[]; readonly remove: () => void } | undefined;
  /** The files found of entries, by the structure's key. */
  readonly #files = new Map<string, { url: string; format: string }>();
  /** How well the pairs fit that were measured (`_spec` §9). */
  readonly #fits: Fits = new Map();
  #own: OwnParts | undefined;
  #stop = new AbortController();
  /** What was said of each structure, by its ref in the scene. */
  #about: ReadonlyMap<string, string> = new Map();
  /** How fast it turns as the page said it last; the end of waiting for the reader's touch. */
  #spin: Spin | undefined;

  constructor(private readonly host: SceneHost) {}

  async show(values: readonly Part[], { retry, readAs, restored }: ShowWhen): Promise<ViewResult> {
    const turn = ++this.#turn;
    this.#stop.abort();
    const { signal } = (this.#stop = new AbortController());
    const layout = layOut(copied(values));
    const plugin = await this.host.plugin({
      features: [...MvsFeatures, QueryLanguages, Superposition, StateTree],
      // (a prediction is colored by its confidence, whoever made the mount)
      extensions: [ModelArchive],
    });
    const issues = new Issues();
    const isOver = () => turn !== this.#turn;
    // by another's reads nothing of the last picture is taken over
    const isOthers = this.#hasShown && readAs !== this.#readAs;
    this.#readAs = readAs;
    // (a file read again may be another)
    if (retry || isOthers) this.#fits.clear();
    if (!this.#own)
      plugin.on('command', ({ id }) => {
        if (id === 'camera.set' && !this.#isMoving) this.#isPlaced = true;
        else if (id === 'camera.reset') this.#isPlaced = false;
      });
    const own = (this.#own ??= new OwnParts(plugin, this.host.origin));

    // the structures, those that are new on the page before anything is said of them
    const roots = new Map<string, DocNode>();
    for (const s of layout.structures) {
      if (s.problem) issues.push(s.problem);
      else {
        try {
          roots.set(s.name, await this.#structureNode(plugin, s));
        } catch (e) {
          const issue = issueOf(e, lineOf(s.part));
          issues.push(/ did not answer for /.test(issue.message) ? { ...issue, hint: GiveData } : issue);
        }
      }
      if (isOver()) return Overtaken;
    }
    const isNew = [...roots].filter(([name]) => retry || isOthers || !structureOfNode(plugin, name));
    const failed = new Set<string>();
    if (isNew.length) {
      const names = new Set(isNew.map(([name]) => name));
      const again = isNew.flatMap(([name]) => structureOfNode(plugin, name) ?? []);
      issues.push(...(await own.forget(new Set(again), signal)));
      // (one that failed before is not told again with these)
      const isKept = (name: string | undefined) => !name || (!names.has(name) && !!structureOfNode(plugin, name));
      const kept = isOthers ? [] : this.#last.filter((n) => isKept(nameIn(n)));
      const r = await this.#send(plugin, [...kept, ...isNew.map(([, node]) => node)], { retry, readAs });
      if (r.overtaken || isOver()) return Overtaken;
      if (r.failed) {
        issues.push(...r.issues);
        return { ok: false, issues: issues.all };
      }
      keepWritten(plugin, { nodes: this.#last });
      for (const s of layout.structures) {
        if (!roots.has(s.name) || structureOfNode(plugin, s.name)) continue;
        failed.add(s.name);
      }
      if (failed.size) issues.push(...r.issues.map((i) => this.#explained(plugin, i, layout, failed)));
    } else for (const [name] of roots) if (!structureOfNode(plugin, name)) failed.add(name);

    // words first: a place may be said with one
    const looked = await this.#look(plugin, layout, roots, issues, isOver);
    if (isOver() || !looked) return Overtaken;
    const { focus, lines } = looked;
    let nodes: readonly DocNode[] = looked.nodes;
    // (no part at all takes the picture away, and is as said)
    const { beside } = layout;
    if (!layout.structures.length && beside.length && (beside.some(isOfStructure) || this.#last.some(nameIn)))
      issues.push(NoStructure);
    let r = await this.#send(plugin, nodes, { readAs });
    if (r.failed && !isOver()) {
      // (one part a document cannot say refuses itself, not the picture)
      const kept = await withoutInvalid(nodes, lines, (i) => issues.push(i));
      if (kept) r = await this.#send(plugin, (nodes = kept), { readAs });
    }
    if (r.overtaken || isOver()) return Overtaken;
    for (const i of r.issues) {
      if (i.code !== NodeFailed) issues.push(i);
      // (a file that failed is said once, above)
      else {
        const line = lineOfFailed(plugin, i.source, nodes, lines);
        if (line) issues.push({ ...i, message: `${line}: ${i.message}` });
        else if (!failed.size) issues.push(i);
      }
    }
    // (refused: the picture there was is the one shown, its focus with it)
    if (r.failed) return { ok: false, issues: issues.all };
    // (an empty page is no first scene to come back to)
    if (layout.structures.length) this.#hasShown = true;
    issues.push(...(await own.show(looked.own, signal, restored)));
    if (isOver()) return Overtaken;
    keepWritten(plugin, {
      nodes,
      own: looked.own,
      ...(focus ? { focus } : {}),
      ...(looked.spin ? { spin: looked.spin } : {}),
      ...(looked.tooltips ? { tooltips: looked.tooltips } : {}),
    });
    this.#about = looked.about;
    this.host.tooltip?.(looked.tooltips?.say);
    const now = { names: [...roots.keys()].filter((n) => structureOfNode(plugin, n)), isPut: looked.isPut };
    const before = this.#shown;
    this.#shown = now;
    // (one that is put somewhere is compared with what was there: seen from one place)
    const isOther =
      !restored &&
      !!before?.names.length &&
      !!now.names.length &&
      !now.names.some((n) => before.names.includes(n)) &&
      !now.isPut &&
      !before.isPut;
    const problem = await this.#focusOn(plugin, focus, isOther);
    if (problem) issues.push(problem);
    if (isOver()) return Overtaken;
    await this.#spinAt(plugin, looked.spin?.speed);
    return { ok: issues.all.every((i) => i.isHint), issues: issues.all };
  }

  about(ref: string): string | undefined {
    return this.#about.get(ref);
  }

  get beside(): readonly string[] {
    return this.#spin ? [`spin: ${this.#spin.speed} turns a second${this.#spin.isStill ? ', stopped' : ''}`] : [];
  }

  // --- The document -----------------------------------------------------------------------------------------------

  async #structureNode(plugin: StructPlugin, s: LaidStructure): Promise<DocNode> {
    const { origin, type, assembly, symmetry, key } = s.read!;
    let file = 'entry' in origin || origin.blob ? this.#files.get(key) : origin;
    if (!file) {
      file = 'entry' in origin ? await entryFile(plugin, origin.entry) : await blobFile(origin as never);
      this.#files.set(key, file);
    }
    const params = type === 'assembly' ? { type, assembly_id: assembly ?? null } : { type, ...symmetry };
    return {
      kind: 'download',
      params: { url: file!.url },
      children: [
        {
          kind: 'parse',
          params: { format: file!.format },
          children: [{ kind: 'structure', ref: s.name, params }],
        },
      ],
    };
  }

  /** The whole of `nodes`, over what was said last. */
  async #send(plugin: StructPlugin, nodes: readonly DocNode[], { retry, readAs }: ShowWhen): Promise<Sent> {
    const { origin } = this.host;
    const data = JSON.stringify({
      kind: 'single',
      root: { kind: 'root', children: nodes },
      metadata: { version: '1', timestamp: '' },
    });
    const args = {
      data,
      document: Document,
      structuresApart: true,
      ...(readAs ? { readAs } : {}),
      ...(retry ? { retry } : {}),
    };
    // no step: the mount says it again after a person's undo and redo
    const r = await plugin.commands.run('data.load-mvs', args, unrecorded({ origin }));
    if (!r.ok) {
      const code = r.detail?.code ?? 'struct.data.load-failed';
      return { failed: true, issues: [{ code, message: r.message, ...(r.hint ? { hint: r.hint } : {}) }] };
    }
    if (r.value?.overtaken) return { overtaken: true, issues: [] };
    this.#last = nodes;
    const issues = (r.value?.issues ?? [])
      .filter((i) => !OwnToSay.includes(i.code))
      .map(({ code, message, hint, source }) => ({
        code,
        message,
        ...(hint ? { hint } : {}),
        ...(source ? { source } : {}),
      }));
    return { issues };
  }

  #fileOf({ read }: LaidStructure): { readonly url: string } | undefined {
    const { origin, key } = read!;
    return this.#files.get(key) ?? ('entry' in origin ? undefined : origin);
  }

  /** A failed file by the entry it is of: what to try instead. */
  #explained(plugin: StructPlugin, issue: ViewIssue, layout: Layout, failed: ReadonlySet<string>): ViewIssue {
    const missing = layout.structures.filter((s) => failed.has(s.name));
    // (what a reader of a file throws at one that is none)
    if (missing.length === 1 && NoFile.test(issue.message)) {
      const [{ part }] = missing;
      return { code: issue.code, message: `${lineOf(part)}: ${Unread.message}`, hint: Unread.hint };
    }
    if (Unreachable.test(issue.message)) {
      const from = missing.map((s) => hostOf(this.#fileOf(s)?.url));
      const which = missing.length === 1 ? `${lineOf(missing[0].part)}: ` : '';
      const message = `${which}the page could not reach ${[...new Set(from)].join(', ')}`;
      return { code: issue.code, message, hint: GiveData };
    }
    if (!/status code 404/.test(issue.message)) return issue;
    const origin = missing.length === 1 ? missing[0].read!.origin : undefined;
    if (!origin || !('entry' in origin) || origin.entry.source !== 'pdb') return issue;
    const { id } = origin.entry;
    return {
      code: issue.code,
      message: entryMissing(plugin, id).split('. ')[0],
      hint: `An integrative structure is at PDB-IHM: structure({ entry: '${id}', source: 'pdb-ihm' })`,
    };
  }

  // --- What is said of what is there -------------------------------------------------------------------------------

  async #look(
    plugin: StructPlugin,
    layout: Layout,
    roots: ReadonlyMap<string, DocNode>,
    issues: Issues,
    isOver: () => boolean,
  ) {
    const said = [...layout.structures.flatMap((s) => s.inside), ...layout.beside];
    const problem = await this.#addWords(plugin, said.flatMap(wordsOf));
    if (problem) issues.push(problem);
    const back = said.filter((i) => typeof i !== 'function' && i.kind === 'background').pop() as
      | Extract<PartNode, { kind: 'background' }>
      | undefined;
    // `transparent` over an earlier one: as if none were said, the element's own shows
    const color = back && back.color.trim().toLowerCase() !== 'transparent' ? colorOf(back.color) : undefined;
    if (color?.problem) issues.push({ code: 'struct.parts.no-color', message: `${lineOf(back!)}: ${color.problem}` });

    const spin = said.filter((i) => typeof i !== 'function' && i.kind === 'spin').pop() as
      | Extract<PartNode, { kind: 'spin' }>
      | undefined;

    const tooltips = said.filter((i) => typeof i !== 'function' && i.kind === 'tooltips').pop() as
      | Extract<PartNode, { kind: 'tooltips' }>
      | undefined;

    const nodes: DocNode[] = color?.color ? [{ kind: 'canvas', params: { background_color: color.color } }] : [];
    const missing = new Map<string, ViewIssue>();
    const there = new Set<string>();
    const lines = new Map<DocNode, string>();
    let focus: Focus | undefined;
    const named: (NamedStructure & { readonly structure: Structure })[] = [];
    const entries = new Map<string, Structure>();
    for (const s of layout.structures) {
      const ref = roots.has(s.name) ? structureOfNode(plugin, s.name) : undefined;
      const structure = ref === undefined ? undefined : plugin.models.scene.structureData(ref);
      if (ref === undefined || !structure) continue;
      const entry = structure.models[0]?.entryId;
      named.push({ ref, structure, ...(s.ref === undefined ? {} : { name: s.ref }), ...(entry ? { entry } : {}) });
      if ('entry' in s.read!.origin) entries.set(s.name, structure);
      const problem = wrongIn(s, structure);
      if (problem) issues.push(problem);
    }
    const present = new Map<string, Present>();
    for (const s of layout.structures) {
      const ref = roots.has(s.name) ? structureOfNode(plugin, s.name) : undefined;
      const structure = ref === undefined ? undefined : plugin.models.scene.structureData(ref);
      if (ref === undefined || !structure) continue;
      const places = new Places(plugin, ref, structure, named);
      const info: StructureInfo = await infoOf(plugin, places);
      const ctx: WriteContext = {
        plugin,
        places,
        info,
        ink: inkOn(color?.color),
        ...(color?.color ? { paper: color.color } : {}),
        issue: (i) => void issues.push(i),
        missing: (key, i) => void (missing.has(key) || missing.set(key, i)),
      };
      present.set(s.name, { laid: s, ref, places, ctx, said: saidOf(s.inside, layout.beside, ctx) });
    }
    const at = await placed({
      plugin,
      origin: this.host.origin,
      all: layout.structures,
      there: [...present.values()],
      fits: this.#fits,
      issue: (i) => void issues.push(i),
      isOver,
    });
    if (isOver()) return undefined;
    const own: (OwnPart & { readonly name: string })[] = [];
    const about = new Map<string, string>();
    for (const s of layout.structures) {
      const root = roots.get(s.name);
      if (!root) continue;
      const is = present.get(s.name);
      if (!is) {
        nodes.push(root);
        continue;
      }
      const { ref, said, ctx } = is;
      const written = await writeParts(said, ctx);
      for (const key of written.there) there.add(key);
      for (const [node, line] of written.lines) lines.set(node, line);
      const place = at.get(s.name);
      const moved = place ? [{ kind: 'transform', params: { matrix: Array.from(place.matrix) } }] : [];
      about.set(ref, `${s.ref === undefined ? '' : ` '${s.ref}'`}${place ? `, ${place.told}` : ''}`);
      nodes.push(withChildren(root, [...moved, ...written.nodes]));
      for (const { item } of [...said.own, ...said.beside])
        if (item.kind === 'own')
          own.push({ name: s.name, of: item.of, value: item.value, structure: ctx.info, places: ctx.places });
      // the last one counts, one beside them after all inside; that one is of the first structure that has it
      if (written.focus && !focus?.isBeside) focus = { ref, name: s.name, ...written.focus };
    }
    for (const [key, issue] of missing) if (!there.has(key)) issues.push(issue);
    // (one that is put somewhere is where the page wants it)
    for (const name of at.keys()) entries.delete(name);
    const over = overlapping(entries);
    if (over) issues.push(over);
    return { nodes, focus, lines, own, about, spin, tooltips, isPut: at.size > 0 };
  }

  async #addWords(plugin: StructPlugin, list: readonly AddedWord[]): Promise<ViewIssue | undefined> {
    if (this.#words && isSame(this.#words.list, list)) return undefined;
    this.#words?.remove();
    this.#words = undefined;
    if (!list.length) return undefined;
    try {
      this.#words = { list, remove: await plugin.targets.addWords(Document, list) };
    } catch (e) {
      return issueOf(e, 'words(…)');
    }
    return undefined;
  }

  // --- The spin ---------------------------------------------------------------------------------------------------

  /** Turns the camera as the page says, until the reader takes hold; one they stopped stays so while the page says it. */
  async #spinAt(plugin: StructPlugin, speed: number | undefined): Promise<void> {
    if (speed === this.#spin?.speed) return;
    this.#spin?.end?.();
    this.#spin = undefined;
    const { device } = plugin.models.settings;
    const set = (to: number | undefined) =>
      plugin.commands.run(
        'settings.set',
        {
          area: 'device',
          values: {
            animate:
              to === undefined
                ? { name: 'off', params: {} }
                : { name: 'spin', params: { speed: to, axis: [0, -1, 0] } },
          },
        },
        { origin: this.host.origin },
      );
    const isStill = (device.value as { reducedMotion?: boolean }).reducedMotion === true;
    await set(isStill ? undefined : speed);
    if (speed === undefined) return;
    const end = isStill
      ? undefined
      : this.host.touched?.(() => {
          now.isStill = true;
          void set(undefined);
        });
    const now: Spin = { speed, isStill, ...(end ? { end } : {}) };
    this.#spin = now;
  }

  // --- The focus --------------------------------------------------------------------------------------------------

  /** The page's focus compared with the page's last, not with what a person looks at since. */
  async #focusOn(plugin: StructPlugin, focus: Focus | undefined, isOther: boolean): Promise<ViewIssue | undefined> {
    const { origin } = this.host;
    const targets = plugin.targets as StructTargetReader;
    const last = this.#focus;
    const target: Target | undefined = focus && { structures: [focus.ref], select: focus.found.address };
    const key = focus && JSON.stringify([target, focus.options]);
    // (other structures lie elsewhere: all of them in view, seen from the same side, unless the page put the camera)
    const isAnew = isOther && !target && !this.#isPlaced;
    if (key === last?.key && !isAnew) return undefined;
    this.#focus = undefined;
    // what a person focused since is theirs
    const now = plugin.models.focus.current.value;
    const isPages = !!now && targets.key(now.target) === last?.target;
    const isCamera = !!target && (focus!.options.radius === 0 || focus!.found.selector === 'all');
    if (isPages && (!target || isCamera)) await plugin.commands.run('focus.clear', {}, { origin });
    if (!target) {
      // (all of it framed: `camera.reset` needs a canvas)
      if (isAnew || (last && !last.target)) await plugin.commands.run('camera.frame', {}, { origin });
      return undefined;
    }
    if (isCamera) {
      // (nothing to say of a page with no canvas: that is the mount's issue)
      const { from } = focus!.options;
      const now = await plugin.commands.run('camera.snapshot', {}, { origin });
      const aspect = this.host.aspect?.() ?? 1;
      const camera =
        now.ok && now.value && fitted(focus!.found.loci, now.value, aspect, from, placeOfStructure(plugin, focus!.ref));
      if (camera) {
        const { durationMs } = plugin.config.camera.transition;
        this.#isMoving = true;
        try {
          await plugin.commands.run('camera.set', { camera, durationMs }, { origin });
        } finally {
          this.#isMoving = false;
        }
      }
      this.#focus = { key: key! };
      return undefined;
    }
    const { radius, interactions, from } = focus!.options;
    const r = await plugin.commands.run(
      'focus.set',
      {
        target,
        ...(radius === undefined ? {} : { radius }),
        ...(interactions === undefined ? {} : { showInteractions: interactions }),
      },
      { origin },
    );
    if (!r.ok) return { code: r.detail?.code ?? 'struct.parts.no-place', message: `focus(…): ${r.message}` };
    this.#focus = { key: key!, target: targets.key(target) };
    return from === undefined
      ? undefined
      : {
          code: 'struct.parts.bad-value',
          message: "focus(…): 'from' is of the camera alone: write radius: 0 beside it",
        };
  }
}

interface Spin {
  readonly speed: number;
  /** The reader stopped it, or wants no motion. */
  isStill: boolean;
  readonly end?: () => void;
}

export interface Focus extends NonNullable<Written['focus']> {
  readonly ref: string;
  /** The structure's name in the document. */
  readonly name: string;
}

/** What is wrong with a scene, each once, however many structures or documents tell it. */
class Issues {
  readonly #told = new Set<string>();
  readonly all: ViewIssue[] = [];
  push(...issues: readonly ViewIssue[]) {
    for (const { source: _, ...issue } of issues as readonly (ViewIssue & { source?: string })[]) {
      // (every one passes here: a file's names in it make no line of their own)
      const { message, hint } = issue;
      const i = { ...issue, message: oneLine(message, 1000), ...(hint ? { hint: oneLine(hint, 1000) } : {}) };
      const key = `${i.code}\n${i.message}`;
      if (this.#told.has(key)) continue;
      this.#told.add(key);
      this.all.push(i);
    }
  }
}

/** What a structure that was read has not of what is asked: its assembly, atoms at all. */
function wrongIn(s: LaidStructure, structure: Structure): ViewIssue | undefined {
  const say = (message: string, hint: string): ViewIssue => ({
    code: 'struct.parts.no-structure',
    message: `${lineOf(s.part)}: ${message}`,
    hint,
  });
  if (!structure.elementCount) return say(Unread.message, Unread.hint);
  const { assembly } = s.read!;
  const [model] = structure.models;
  if (model && s.read!.type.startsWith('symmetry')) {
    const cell = ModelSymmetry.Provider.get(model)?.spacegroup.cell;
    if (!cell || SpacegroupCell.isZero(cell))
      return say(
        `${nameInWords(model.entryId) || 'it'} is of no crystal, so it has no neighbours in one: the file is shown as it is`,
        "Leave the type out: structure('1cbs') is its biological assembly",
      );
  }
  if (assembly === undefined || !model) return undefined;
  const there = ModelSymmetry.Provider.get(model)?.assemblies.map((a) => a.id) ?? [];
  if (there.some((id) => id.toLowerCase() === assembly.toLowerCase())) return undefined;
  return say(
    `there is no assembly '${assembly.slice(0, 40)}' in ${nameInWords(model.entryId) || 'it'}`,
    there.length
      ? `There is ${there.map((id) => `'${id}'`).join(', ')}; the file as it is: type: 'model'`
      : 'It has none: leave `assembly_id` out, the file is shown as it is',
  );
}

/**
 * Two entries with chains the most of which is in one place: each lies as it was deposited, and one says nothing of the
 * other. Of a file nothing is said: a page's own may be placed already.
 */
function overlapping(entries: ReadonlyMap<string, Structure>): ViewIssue | undefined {
  const structures = [...entries.values()].filter((s) => s.polymerUnitCount);
  for (const [i, a] of structures.entries())
    for (const b of structures.slice(i + 1)) {
      if (a.models[0].entryId === b.models[0].entryId) continue;
      const [p, q] = [a.boundary.sphere, b.boundary.sphere];
      const [r, R] = p.radius < q.radius ? [p.radius, q.radius] : [q.radius, p.radius];
      if (Vec3.distance(p.center, q.center) >= R - r / 2) continue;
      return {
        code: 'struct.parts.overlap',
        // (the ids of an archive's entries, never a file's)
        message: `${a.models[0].entryId} and ${b.models[0].entryId} lie over each other: a structure is drawn at its file's coordinates`,
        hint: 'One on the other: superpose() inside the second. Side by side: translate([60, 0, 0]) inside it',
        isHint: true,
      };
    }
  return undefined;
}

const Unread = {
  message: 'nothing in the file reads as atoms',
  hint: 'Look at the file, and whether `format` is its format',
};
const NoFile = /Cannot read propert|is undefined|Unexpected token|undefined is not/;
/** A request that no server answered (offline, a preview's or a page's policy, no CORS), by the reader's own words. */
const Unreachable = /Failed to download data\. Possible reasons|Failed to fetch|Load failed|NetworkError/;
const GiveData =
  "The page is offline, in a preview that asks no server, or that server answers no other site. Give the file's text or bytes itself: structure({ data, format: 'mmcif' })";
const hostOf = (url = '') => /^https?:\/\/([^/]+)/.exec(url)?.[1] ?? url;
const NodeFailed = 'struct.mvs.node-failed';

/** Whether an item is said of a structure: a background and words are the page's. */
const isOfStructure = (i: Item) =>
  typeof i === 'function' || !['background', 'words', 'spin', 'tooltips'].includes(i.kind);
const wordsOf = (i: Item) => (typeof i !== 'function' && i.kind === 'words' ? i.words : []);

/** The line of the part a failed cell is of; none: a file's, or Mol*'s own look's. */
function lineOfFailed(
  plugin: StructPlugin,
  cell: string | undefined,
  nodes: readonly DocNode[],
  lines: ReadonlyMap<DocNode, string>,
): string | undefined {
  const at = cell === undefined ? undefined : documentNodeOf(plugin, cell);
  const node = at && nodesOf(nodes, at.kind)[at.index];
  if (!node) return undefined;
  return lines.get(node) ?? node.children?.map((c) => lines.get(c)).find((l) => l);
}

const nodesOf = (nodes: readonly DocNode[], kind: string): DocNode[] =>
  nodes.flatMap((n) => [...(n.kind === kind ? [n] : []), ...nodesOf(n.children ?? [], kind)]);

/** `nodes` without the parts' that no document may have, each said; undefined: none of them is why it is refused. */
async function withoutInvalid(
  nodes: readonly DocNode[],
  lines: ReadonlyMap<DocNode, string>,
  say: (issue: ViewIssue) => void,
): Promise<readonly DocNode[] | undefined> {
  const { MVSData } = await import('@molstar/mvs-builder');
  const problemOf = (node: DocNode): string | undefined => {
    const metadata = { version: '1', timestamp: '' };
    // (under what each kind stands: a representation in a component)
    const at =
      node.kind === 'representation' ? { kind: 'component', params: { selector: 'all' }, children: [node] } : node;
    const structure = { kind: 'structure', params: { type: 'model' }, children: [at] };
    const parse = { kind: 'parse', params: { format: 'mmcif' }, children: [structure] };
    const root = { kind: 'root', children: [{ kind: 'download', params: { url: 'x' }, children: [parse] }] };
    return MVSData.validationIssues({ kind: 'single', root, metadata } as never)?.join(' ');
  };
  let isFound = false;
  const visit = (n: DocNode): DocNode[] => {
    const line = lines.get(n);
    const problem = line && problemOf(n);
    if (problem) {
      isFound = true;
      say({ code: 'struct.parts.bad-value', message: `${line}: ${problem.replace(/\s+/g, ' ').trim().slice(0, 300)}` });
      return [];
    }
    const children = n.children?.flatMap(visit);
    // (one that stays as it is, is itself: its line is known by it)
    return [
      (children && children.some((c, i) => c !== n.children![i])) || children?.length !== n.children?.length
        ? { ...n, children }
        : n,
    ];
  };
  const kept = nodes.flatMap(visit);
  return isFound ? kept : undefined;
}

const nameIn = (root: DocNode): string | undefined => root.children?.[0]?.children?.[0]?.ref;

function withChildren(root: DocNode, children: readonly DocNode[]): DocNode {
  const parse = root.children![0];
  return { ...root, children: [{ ...parse, children: [{ ...parse.children![0], children }] }] };
}

/** Dark on a light background, light on a dark one; on the page's own a tone that reads on both. */
function inkOn(background: string | undefined): string {
  if (!background) return '#c2600c';
  return isDark(background) ? '#f2f2f2' : '#333333';
}

function issueOf(e: unknown, line: string): ViewIssue {
  const { code = 'struct.parts.failed', message } = e as { code?: string; message: string };
  return { code, message: `${line}: ${message}` };
}
