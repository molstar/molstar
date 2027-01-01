/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence feature's chunk (plugin › Sequence): the headless Seq* viewer (composed here from Seq*'s headless
// entry, never its default spec: no view, no story), the structure adapter and its link, Seq*'s
// history on the plugin's stack, and SeqViewSpec loading. Loaded at the first use of the feature.

import { locationName } from '@molstar/core/util/location-name';
import type { Node } from '@molstar/core/repr/tree';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import type { AssetReader } from '@molstar/core/util/assets-policy';
import { parseJson } from '@molstar/core/repr/codecs/json';
import { shortPdbId } from '@molstar/core/util/pdb-id';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import {
  AddressingProvider,
  type Archive,
  archiveReader,
  checkSeqSpec,
  createSeqSpec,
  createSeqViewer,
  EditingProvider,
  GroupsProvider,
  type EditContext,
  type EditRunOptions,
  type EditStep,
  HoverProvider,
  LettersRegistry,
  linkStructure,
  MotionPart,
  NavigateProvider,
  readArchive,
  type SeqHistory,
  SeqRuntime,
  type SeqViewer,
  SelectProvider,
  SeqCoreConfig,
  shownNumberAt,
  type StructureFacts,
  structureFacts,
  type TrackCell,
  viewerItem,
} from '@molstar/seq-viewer/headless';
import type { RunScope, StructRunOptions } from '../../commands/types.js';
import type { EngineDataChange } from '../../engine/bridge.js';
import type { PendingWork } from '../../engine/settle.js';
import { checkFileSize, fileBytes } from '../../load/pipeline.js';
import { asStep } from '../../load/runs.js';
import type { LoadResult } from '../../load/types.js';
import type { HoverModel } from '../../models/hover.js';
import { Changed } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import { policyReader } from '../../security/assets.js';
import { pickingLevel, pickTarget } from '../../selection/pick.js';
import type { StructIssue } from '../../reporting/log.js';
import type { StructFeatureContext } from '../../spec.js';
import { formatsOf } from '../data-loads/index.js';
import { addressName, readScopeOf, securityPartOf } from '../security/index.js';
import {
  buildLinkTable,
  DescribedComplex,
  describeStructure,
  lociOfTarget,
  TextView,
  type LinkTable,
  rebindLinkTable,
} from './describe.js';
import { defaultBand, type SequenceBand } from './band.js';
import { NumberingWords } from '../../selection/words.js';
import { bandCells, bandWhere, trackCells } from './cells.js';
import { BandBindings, BandSelect } from './clicks.js';
import { drawnWith, isLazySequencePart, type AnySequencePart, partsOf, type SequencePart } from './part.js';
import { SequencePartLoading } from './part-loading.js';
import { structureSide, untellFocus } from './structure-side.js';
import { type Described, editsAfter, sameComplex, sameUnits, unitsOf, withEdits } from './description.js';
import { identityOf } from '../../selection/identity.js';
import { type BandEdits, type EditedStructure, editsFor } from './edits.js';
import { TrackRuntime } from './track-runtime.js';
import { complexesOf, HasScheme, isZip, originOf, sourceLocations } from './runtime-util.js';
import type { LoadSvsArgs, SequenceDocument, SequenceSaved, SequencePick, SequenceState } from './index.js';

const decoder = new TextDecoder();

/** A Seq* edit waiting for its `sequence.edit` run. */
interface WaitingEdit {
  readonly work: (context: EditContext) => unknown;
  readonly options: EditRunOptions<unknown>;
  done: boolean;
  value?: unknown;
}

/** The structure linked now: its table (once per structure, rebound by a frame) and the link's disposer. */
interface Linked {
  readonly ref: Ref;
  readonly complex: string;
  readonly table: LinkTable;
  /** Whether the band shows a selection the plugin has in the structure. */
  readonly selects: () => boolean;
  readonly dispose: () => void;
}

/** A document read as nothing allowed yet: the file's scope, no host granted. */
const NoDocument: SequenceDocument = { scope: { origin: 'file' } };

/** What Seq*'s match of complexes to structures did (a guard: a frame never re-walks them). */
export const RuntimeCounts = { matched: 0 };

export class SequenceRuntime {
  readonly viewer: SeqViewer;
  /** What the tracks say in the band's lens (plugin › Sequence, Lens). */
  readonly cells: Readonly<Record<string, TrackCell>>;
  /** Where the lens is, in the selection's words. */
  readonly where: ReturnType<typeof bandWhere>;
  readonly #ctx: StructFeatureContext;
  readonly #state: SequenceState;
  readonly #bump: () => void;
  /** A whole root set by the plugin (a structure shown, a restore): not a change outside the history. */
  #quiet = 0;
  #contexts = 0;
  readonly #active = new Set<number>();
  readonly #edits = new Map<number, WaitingEdit>();
  #link: Linked | undefined;
  /** Where the document's sources are read; its reader made at the first read. */
  #doc: SequenceDocument = NoDocument;
  #docReader: AssetReader | undefined;
  /** The scene's structures: a relink while unlinked waits for one added or removed, never a frame. */
  readonly #known = new Set<Ref>();
  /** Loads into the viewer in flight: a settle source. */
  #loading = 0;
  /** The description shown, as it was made: what a person's edits are told from (none for a SeqViewSpec). */
  #described: Described | undefined;
  /** The root whose edits the store has (`keep`), and the edits. */
  #kept: Node | undefined;
  #stored: BandEdits | undefined;
  /** The tracks with data: their layers, reads and failures, and how they follow the structure. */
  readonly #tracks: TrackRuntime;
  /** The composition's lazy parts (plugin › Sequence › Parts). */
  readonly #parts: SequencePartLoading;
  /** The names said to be missing, once each. */
  readonly #missed = new Set<string>();
  readonly #offs: (() => void)[] = [];
  #disposed = false;

  readonly #changeEdits: (s: EditedStructure, edits: BandEdits) => void;

  constructor(
    ctx: StructFeatureContext,
    state: SequenceState,
    bump: () => void,
    changeEdits: (s: EditedStructure, edits: BandEdits) => void,
    parts: readonly AnySequencePart[],
  ) {
    this.#changeEdits = changeEdits;
    this.#ctx = ctx;
    this.#state = state;
    this.#bump = bump;
    this.#tracks = new TrackRuntime(ctx, {
      state,
      shown: () => this.#shown,
      show: (ref) => this.show(ref),
      wait: (work) => {
        this.#loading++;
        void work.finally(() => this.#loading--);
      },
    });
    const table = () => this.#link?.table;
    const numbering = () => ctx.config.targets.numbering;
    const ruler = () => state.numbering.value;
    // a SeqViewSpec's rulers count as it says (plugin › Sequence, Numbers)
    const isOwn = () => state.source.value === 'svs';
    const shown = (system: string, position: number) => shownNumberAt(this.viewer, system, position);
    const builtIn = bandCells(table, numbering, ruler, () => (isOwn() ? shown : undefined));
    const tracks = this.#tracks.providers.map((t) => (t.id === 'secondary' ? { ...t, cell: builtIn.secondary } : t));
    this.cells = { ...builtIn, ...trackCells(table, tracks, (t) => this.#tracks.behind(t)) };
    this.where = bandWhere(table, () => (isOwn() ? undefined : ruler()));
    const reader: AssetReader = {
      readBytes: (uri, signal) => this.#read(uri, signal),
      readText: async (uri, signal) => decoder.decode(await this.#read(uri, signal)),
    };
    const history: SeqHistory = {
      run: (step, work, options) => this.#run(step, work, options),
      isActive: (c) => (c ? this.#active.has(c.id) : this.#quiet > 0),
      // a spec change no run made: the plugin's earlier steps are unsafe (plugin › History)
      outside: (reason) => ctx.models.history.invalidate(reason),
      disposeWithViewer: false,
    };
    // the headless composition (plugin › Sequence, Viewer): the seq runtime and the core's layer types, the models'
    // behaviors and the editing commands; no UI, no story; its jumps ease with the camera's; the plugin's stack
    this.viewer = createSeqViewer({
      registry: [{ kind: 'format-runtime', runtime: SeqRuntime }, ...LettersRegistry],
      // the composition's parts past the band's own (plugin › Sequence › Parts); its lazy ones join as a spec asks
      extensions: parts.filter((p): p is SequencePart => !isLazySequencePart(p)),
      behaviors: [
        { provider: HoverProvider },
        { provider: NavigateProvider },
        { provider: SelectProvider, params: BandSelect },
        { provider: AddressingProvider },
        { provider: EditingProvider },
        // (its headers are drawn for any spec with groups: a press on one folds it; its body loads with such a spec)
        { provider: GroupsProvider },
      ],
      ports: { assets: () => ({ reader }) },
      history: () => history,
      motion: MotionPart,
      bindings: BandBindings,
      // no label column unless asked for (`trackNames`): the band is only the sequences (its tracks are named in the
      // Sequence node's inspector); the chains named on the ruler's line, one compact row of names and numbers; the rail, its range brush, shown
      // at the fit as at any zoom; a plain vertical wheel the page's (the band scrolls only past its height); a chain's
      // unobserved residues on the no-data grey (they read as residues, never as a gap)
      config: [
        [
          SeqCoreConfig.render,
          {
            ...(ctx.config.sequence.trackNames ? {} : { labelWidth: 0, labelGap: 0 }),
            blocks: { labels: 'ruler' },
            navigator: { rail: { atFit: 'shown' } },
            letters: { unobserved: 'missing' },
          },
        ],
        [viewerItem('pointer.verticalWheel'), 'page'],
        // a focus moves the camera and the band together (plugin › Sequence, Viewer)
        [viewerItem('view.jumpMs'), ctx.config.camera.transition.durationMs],
        // no hover and no drag paint on an unobserved residue: nothing was modeled there (plugin › Sequence, Link)
        [viewerItem('selection.unobserved'), 'inert'],
        // Escape is the plugin's (`focus.escape`: the focus first, then the selection; plugin › Focus › Escape): Seq*'s
        // own clear took it first. A drag's Escape stays Seq*'s, and a pinned lens's with the focus in it
        [viewerItem('view.keys'), { 'selection.clear': [], 'lens.close': [] }],
      ],
    });
    this.#parts = new SequencePartLoading(parts.filter(isLazySequencePart), (p) => this.viewer.extend(p));
    // what a change of the spec asks for (an edit, an extension's track), drawn when it is there
    this.#offs.push(this.viewer.spec.root.listen((root) => this.#partsFor(root)));
    this.viewer.hostReducedMotion = () =>
      (ctx.settings.device as { reducedMotion?: boolean } | undefined)?.reducedMotion === true;
    // the link follows its structure: a frame rebinds the table, a new structure builds one, a structure gone unlinks
    for (const ref of this.#structures()) this.#known.add(ref);
    this.#offs.push(ctx.engineData.listen((change) => this.#follow(change)));
    this.#offs.push(state.style.listen(() => this.#showStyle()));
    this.#offs.push(...[state.numbering, state.source].map((s) => s.listen(() => this.#showNumbering())));
    this.#showNumbering();
  }

  // ---- the history (plugin › Sequence, History) ----

  /** Seq*'s edit as one step: a `sequence.edit` run of the plugin, or part of the run in progress. */
  async #run<T>(step: EditStep, work: (c: EditContext) => T, options: EditRunOptions<T>): Promise<T> {
    if (options.within && this.#active.has(options.within.id)) return work(options.within);
    const id = ++this.#contexts;
    const waiting: WaitingEdit = { work, options: options as EditRunOptions<unknown>, done: false };
    this.#edits.set(id, waiting);
    try {
      const r = await this.#ctx.commands.run(
        'sequence.edit',
        { label: step.label, edit: id },
        { origin: originOf(step.origin.kind), ...(step.origin.turn ? { gesture: step.origin.turn } : {}) },
      );
      if (waiting.done) return waiting.value as T;
      throw codedError(
        'struct.sequence.edit-refused',
        codeMessage('struct.sequence.edit-refused', { message: r.message }),
      );
    } finally {
      this.#edits.delete(id);
    }
  }

  /** The sections drawn now that do not show all they can. */
  #zoomed(): string[] {
    const { view, frame } = this.viewer;
    return (frame?.layout.sections ?? []).flatMap(({ section: { address } }) =>
      view.isFitted(address) ? [] : [address],
    );
  }

  get zoomed(): boolean {
    return this.#zoomed().length > 0;
  }

  /** Every section whole (Seq*'s `view.fit`); false: they were. */
  fit(): boolean {
    const zoomed = this.#zoomed();
    for (const section of zoomed) this.viewer.runCommand('view.fit', { section });
    return zoomed.length > 0;
  }

  /** What stands at the position under a point of the band, at the picking level (plugin › Sequence, Link). */
  targetAt(x: number, y: number): SequencePick | undefined {
    const hit = this.viewer.hit(x, y);
    const table = this.#link?.table;
    if (!table || hit?.system === undefined || hit.position === undefined) return undefined;
    const { system } = hit;
    const position = Math.floor(hit.position);
    const loci = lociOfTarget(table, { parts: [{ system, ranges: Int32Array.of(position, position + 1) }], rects: [] });
    const level = pickingLevel(this.#ctx.models, this.#ctx.config.interaction.granularity.hover);
    const target = loci && pickTarget(this.#ctx.engine, loci, level);
    const { hover } = this.#ctx.models as unknown as { hover?: HoverModel };
    return target && { target, label: hover?.labelOf(target, 'sequence') ?? '' };
  }

  /** `sequence.edit`'s run: the waiting edit's work, its spec commits the step's; a refused patch fails the step. */
  applyEdit(id: number, label: string) {
    const e = this.#edits.get(id);
    if (!e) {
      const code = 'struct.sequence.edit-refused';
      throw codedError(code, codeMessage(code, { message: 'no such edit' }));
    }
    this.#active.add(id);
    try {
      e.value = e.work({ id });
      e.done = true;
    } finally {
      this.#active.delete(id);
    }
    if (e.options.failed(e.value)) {
      // the runner restores the checkpoint: the spec as it was
      const code = 'struct.sequence.edit-refused';
      throw codedError(code, codeMessage(code, { message: label }));
    }
    if (!e.options.changed(e.value)) return Promise.resolve({ changed: false, message: `${label}: no change` });
    this.keep();
    this.#bump();
    return Promise.resolve({ ...Changed(label), label });
  }

  /** The shown description's edits as they are now, kept by its structure (plugin › Sequence › Tracks, Edits). */
  keep() {
    const d = this.#described;
    const root = this.viewer.spec.root.value;
    if (!d || root === this.#kept) return;
    this.#kept = root;
    this.#changeEdits({ ref: d.structure, of: d.of }, editsAfter(d, root));
    this.#stored = this.#storedNow();
  }

  #storedNow(): BandEdits | undefined {
    const d = this.#described;
    return d && editsFor(this.#state.edits.value, { ref: d.structure, of: d.of });
  }

  /** The edits were set from outside the band (a session opened, a step undone): the structure shown takes them. */
  async editsChanged() {
    this.#kept = this.viewer.spec.root.value;
    const ref = this.#state.structure.value;
    if (this.#described && ref && this.#ctx.models.scene.structureData(ref)) await this.show(ref);
  }

  checkpoint(): SequenceSaved {
    const s = this.#state;
    // nothing shown yet: as before the viewer was made
    if (!this.viewer.spec.loaded.value) return 'none';
    return {
      commit: this.viewer.spec.checkpoint(),
      ...(s.structure.value ? { structure: s.structure.value } : {}),
      ...(s.source.value ? { source: s.source.value } : {}),
      document: this.#doc,
      tracks: this.#tracks.save(),
      ...(this.#described ? { described: this.#described } : {}),
    };
  }

  /** The document's reads now (tests). */
  get document(): SequenceDocument {
    return this.#doc;
  }

  #setDocument(doc: SequenceDocument) {
    this.#doc = doc;
    this.#docReader = undefined;
  }

  /**
   * A checkpoint restored (an undo, a redo, a failed run). A loaded SeqViewSpec and an edited description are the
   * document: their commit comes back. A description is the view's (`sequence.show` is no step): before the viewer
   * showed anything, or when the structure it described is gone, the band shows the structure it showed, else the
   * first loaded, else nothing. `redone`: what the loads being redone show, which they show again.
   */
  async restore(saved: SequenceSaved, redone?: Ref) {
    const loaded = this.#structures();
    const still = (ref: Ref | undefined) => (ref && loaded.includes(ref) ? ref : undefined);
    const shown = this.#state.source.value === 'structure' ? this.#state.structure.value : undefined;
    if (redone && this.#state.source.value !== 'svs' && (saved === 'none' || saved.source !== 'svs')) {
      await this.show(redone);
      return;
    }
    // the document comes back: a SeqViewSpec, or the description of the structure shown now (its edits)
    if (saved !== 'none' && (saved.source === 'svs' || (saved.structure && saved.structure === still(shown)))) {
      ++this.#shown;
      this.#setDocument(saved.document);
      this.#described = saved.described;
      await this.viewer.spec.restore(saved.commit);
      this.#kept = this.viewer.spec.root.value;
      this.#stored = this.#storedNow();
      this.#band = saved.structure ? this.#state.bands.value.get(saved.structure) : undefined;
      this.#state.structure.set(saved.structure);
      this.#state.source.set(saved.source);
      this.#tracks.restore(saved.tracks);
      this.#relink();
      if (saved.structure) this.#tracks.follow(saved.structure);
      return;
    }
    // a description is the view's: the band keeps the structure it shows, else the one saved, else the first loaded
    const ref = still(shown) ?? (saved !== 'none' ? still(saved.structure) : undefined) ?? loaded[0];
    // the one shown: its band and its edits came back with their level, whatever the band showed at the step
    if (ref && ref === shown) {
      if (this.#state.bands.value.get(ref) === this.#band && this.#storedNow() === this.#stored) return this.#relink();
      return this.editsChanged();
    }
    await this.show(ref);
  }

  /** The structure shown and the view of it, zoom and scroll, as they are now: shows them again where it is there. */
  keepView(): () => Promise<void> {
    const ref = this.#state.structure.value;
    const source = this.#state.source.value;
    const view = this.viewer.view.snapshot();
    return async () => {
      if (source === 'structure' && ref !== undefined && this.#state.structure.value !== ref) await this.show(ref);
      if (this.#state.source.value === source && this.#state.structure.value === ref) this.viewer.view.restore(view);
    };
  }

  /** Nothing shown (a restore to before the viewer showed anything). */
  async clear() {
    const shown = ++this.#shown;
    this.#unlink();
    this.#setDocument(NoDocument);
    this.#tracks.clear();
    this.#described = undefined;
    await this.#quietly(() => this.viewer.load(createSeqSpec().build()));
    if (shown !== this.#shown || this.#disposed) return;
    this.#state.structure.set(undefined);
    this.#state.source.set(undefined);
    this.#state.unlinked.set([]);
  }

  /** A whole root the plugin sets: `load` sets it synchronously (quiet), its sources open after (`settle`). */
  async #quietly(work: () => Promise<void>) {
    this.#loading++;
    let opened: Promise<void>;
    this.#quiet++;
    try {
      opened = work();
    } finally {
      this.#quiet--;
    }
    try {
      await opened;
    } finally {
      this.#loading--;
    }
  }

  trackFailed(structure: Ref, track: string): boolean {
    return this.#tracks.failed(structure, track);
  }

  retryTrack(structure: Ref, track: string) {
    this.#tracks.retry(structure, track);
  }

  // ---- what the band shows ----

  /**
   * Counts the roots the band was given (a show, a clear): what one sets after its sources opened is set only while it
   * is still the last given. Why: a show re-run out of band (a track's extension loaded, the secondary structure
   * computed) can end after a later one, and took the band back to its structure.
   */
  #shown = 0;

  /** The band the structure shown is described with (none: its default). */
  #band: SequenceBand | undefined;

  /** `sequence.show`: a structure described to Seq* and linked, or nothing. */
  async show(ref: Ref | undefined) {
    if (!ref) return this.clear();
    const structure = this.#ctx.models.scene.structureData(ref);
    if (!structure) return;
    const name = this.#ctx.models.scene.get(ref)?.label ?? ref;
    const shown = ++this.#shown;
    this.#setDocument(NoDocument);
    this.keep();
    this.#band = this.#state.bands.value.get(ref);
    const band = this.#band ?? defaultBand(this.#ctx, structure);
    const next = describeStructure(structure, name, band, this.#tracks.layers(ref));
    const of = identityOf(structure);
    const units = unitsOf(structure, next);
    const { root, ...edits } = withEdits(next, units, editsFor(this.#state.edits.value, { ref, of }));
    const again = this.#described?.structure === ref && this.#described.of === of;
    let linked = false;
    if (again) {
      // the structure shown, described again: its document changed in place, the view kept; its link too while the
      // chains are the same
      const l = this.#link;
      linked = l?.ref === ref && sameComplex(this.viewer.spec.root.value, root) && rebindLinkTable(l.table, structure);
    }
    if (!linked) this.#unlink();
    this.#described = { structure: ref, of, root: next, units, edited: root, ...edits };
    this.#stored = this.#storedNow();
    // another structure's band, or another set of its chains: a focus's zoom was the last one's, so it goes back before
    // its axis goes; a focus that stays is gone to again as the band is linked (plugin › Sequence, Link)
    if (!again && this.viewer.view.focusCleared(this.viewer.config.focus.cleared)) untellFocus(this.#ctx);
    await this.#quietly(() => {
      const set = again ? this.viewer.update(root) : this.viewer.load(root, this.#viewOptions());
      this.#kept = this.viewer.spec.root.value;
      return set;
    });
    if (shown !== this.#shown || this.#disposed) return;
    this.#state.source.set('structure');
    this.#state.structure.set(ref);
    this.#state.unlinked.set([]);
    if (!linked || this.#link?.ref !== ref) this.#relink();
    // another model came while the viewer took this one
    this.#tracks.follow(ref);
  }

  /**
   * The band's style as the view a described structure shows (`text`, `compact`: the text view; else the first), and
   * the text's density (`compact`: Seq*'s host density, shorter lines).
   */
  #viewOptions(): { view?: string } {
    const style = this.#state.style.value;
    this.viewer.setTextDensity(style === 'compact' ? 'compact' : 'regular');
    return style === 'text' || style === 'compact' ? { view: TextView } : {};
  }

  /** The style changed: a described structure shows its view of it (a view's choice: no change of the spec). */
  #showStyle(): void {
    if (this.#state.source.value === 'structure') this.viewer.view.show(this.#viewOptions().view);
  }

  /** The rulers' numbers as the view says (plugin › Sequence, Numbers); a SeqViewSpec's rulers count as it says. */
  #showNumbering(): void {
    const author = this.#state.numbering.value === 'auth' && this.#state.source.value !== 'svs';
    this.viewer.setRulerNumbering(author ? NumberingWords.auth : undefined);
  }

  // ---- the parts (plugin › Sequence › Parts) ----

  #partsFor(root: Node) {
    // a load of the plugin's own that says what is missing in its result: not twice
    if (this.#loadsSpec) return;
    const missing = this.#missing(root, this.#missed);
    if (missing) this.#ctx.report(missing);
    const ready = this.#parts.ready(root, false);
    if (!ready) return;
    this.#loading++;
    void ready
      .then((failed) => {
        if (!this.#disposed) for (const issue of failed) this.#ctx.report(issue);
      })
      .finally(() => this.#loading--);
  }

  /** While `loadSvs` sets its root. */
  #loadsSpec = false;

  /** What a spec asks for that no part of the composition draws, those in `said` left out (and added). */
  #missing(root: Node, said?: Set<string>): StructIssue | undefined {
    const { types, layouts } = this.viewer.context;
    const asked = drawnWith(root);
    const known = (name: string, params: Record<string, string>) =>
      // one on its way, or that failed to load, is said by its own issue
      partsOf({ kind: 'spec', children: [{ kind: 'layer', params }] }, this.#parts.parts).length > 0 || said?.has(name);
    const names = [
      ...[...asked.layers].filter((type) => !types[type] && !known(type, { type })),
      ...[...asked.layouts].filter((layout) => !layouts[layout] && !known(layout, { type: layout })),
    ];
    if (!names.length) return undefined;
    for (const n of names) said?.add(n);
    const code = 'struct.sequence.part-missing';
    return { code, severity: 'warning', message: codeMessage(code, { names: [...new Set(names)].join(', ') }) };
  }

  // ---- SeqViewSpec (plugin › Sequence, Loading) ----

  async loadSvs(args: LoadSvsArgs, run: { signal: AbortSignal; options: StructRunOptions; assets?: AssetManager }) {
    const ctx = this.#ctx;
    const formats = formatsOf(ctx.config)!;
    const label = (args.url ? addressName(ctx.config, args.url) : args.file?.name) || 'SeqViewSpec';
    const step = await asStep({ ctx, formats }, label, run.signal, run.options, async (scope): Promise<LoadResult> => {
      const bytes = await this.#bytesOf(args, run.assets, run.signal);
      let root: Node;
      let archive: Archive | undefined;
      let issues: LoadResult['issues'] = [];
      let made: LoadResult = { made: [], structures: [], skipped: [], issues: [] };
      if (isZip(bytes)) {
        const read = await readArchive(bytes);
        if (!read.archive) throw invalid(read.issues[0]?.message ?? 'not an archive');
        archive = read.archive;
        root = archive.spec;
        // the structures an archive carries open as files, in the load's step (F-LOAD-8)
        const files = [...archive.files]
          .filter(([name]) => {
            try {
              const f = formats.detectByName(name);
              return !!f && f.category === 'structure';
            } catch {
              return false;
            }
          })
          .map(([name, data]) => ({ name, bytes: data }));
        if (files.length) {
          const r = await scope.run('data.load-files', { files });
          if (!r.ok) throw codedError(r.detail?.code ?? 'struct.data.load-failed', r.message);
          made = r.value as LoadResult;
        }
      } else {
        const parsed = parseJson(decoder.decode(bytes));
        if (!parsed.node || parsed.node.kind !== 'spec') throw invalid('not a SeqViewSpec spec or archive');
        root = parsed.node;
      }
      // its reads are the file's (plugin › Security › Files): an archive's stay in it; a JSON spec's locations asked
      // once for the whole file, before anything changes, then read in the scope that returns
      let reads: RunScope = { origin: 'file' };
      const security = securityPartOf(ctx.config);
      const locations = archive ? [] : [...sourceLocations(root)].filter((l) => HasScheme.test(l));
      if (security && locations.length) {
        reads = await security.fileScope(
          locations.map((location) => ({ location, what: 'SeqViewSpec' })),
          { file: label, signal: run.signal },
        );
      }
      // the parts it is drawn with first: never drawn without them for a moment
      const partIssues = (await this.#parts.ready(root, true)) ?? [];
      // set before the root, whose sources open with it; a failure after restores the checkpoint's (the level's)
      this.#setDocument(archive ? { archive, scope: reads } : { scope: reads });
      // a show in flight sets nothing after this root (`#shown`)
      ++this.#shown;
      this.#tracks.clear();
      this.#described = undefined;
      this.#unlink();
      // in the load's run: the root a commit of this step, never a change outside the history
      await this.#quietly(() => {
        this.#loadsSpec = true;
        try {
          return this.viewer.load(root);
        } finally {
          this.#loadsSpec = false;
        }
      });
      const missing = this.#missing(root);
      if (missing) partIssues.push(missing);
      // the spec's issues are the load's (F-LOAD-8), its sources' that did not open too: a picture without its data
      // says why
      const unread = this.viewer.store.issues.value;
      const own = [...checkSeqSpec(root), ...this.viewer.modelIssues.value, ...unread].map((i) => ({
        code: 'struct.svs.issue' as const,
        severity: i.severity === 'error' ? ('error' as const) : ('warning' as const),
        message: codeMessage('struct.svs.issue', { code: i.code, message: i.message }),
        source: label,
      }));
      issues = [...own, ...partIssues.map((i) => ({ ...i, source: label }))];
      this.#bump();
      this.#state.source.set('svs');
      this.#state.structure.set(undefined);
      this.#relink();
      return { ...made, issues: [...made.issues, ...issues] };
    });
    // a spec loaded is a change of the document even when it made no scene node: one step
    return { ...step, changed: true };
  }

  async #bytesOf(args: LoadSvsArgs, assets: AssetManager | undefined, signal: AbortSignal): Promise<Uint8Array> {
    const max = this.#ctx.config.security.bounds.dataFileBytes;
    if (args.url) {
      const engine = this.#ctx.engine;
      const w = await engine.runTask(
        (assets ?? engine.managers.asset).resolve(Asset.Url(args.url), 'binary', { signal }),
      );
      const bytes = w.data;
      w.dispose();
      checkFileSize(locationName(args.url), bytes.length, max);
      return bytes;
    }
    if (args.file) return (await fileBytes(args.file, max)).bytes;
    const data = args.data!;
    checkFileSize('data', data.length, max);
    return typeof data === 'string' ? new TextEncoder().encode(data) : data;
  }

  /**
   * A source's location (plugin › Sequence, Loading): an archive's reads stay in it (a name that is no entry fails,
   * never read elsewhere); a JSON spec's go through the read policy as its file's (`file`, its open's hosts), never as
   * the person's or another run's.
   */
  async #read(uri: string, signal: AbortSignal): Promise<Uint8Array> {
    const doc = this.#doc;
    if (doc.archive) return archiveReader(doc.archive).readBytes(uri, signal);
    this.#docReader ??= this.#readerFor(doc.scope);
    return this.#docReader.readBytes(uri, signal);
  }

  #readerFor(scope: RunScope): AssetReader {
    const assets = securityPartOf(this.#ctx.config)?.assets;
    if (assets) return policyReader(assets, readScopeOf(scope)!);
    const refuse = async (uri: string): Promise<never> => {
      throw new Error(`No read policy to read ${uri}`);
    };
    return { readBytes: refuse, readText: refuse };
  }

  // ---- the link (plugin › Sequence, Link) ----

  /** The structures loaded now, by ref, in the tree's order. */
  #structures(): Ref[] {
    const scene = this.#ctx.models.scene;
    const out: Ref[] = [];
    for (const ref of this.#ctx.engine.state.data.cells.keys()) if (scene.structureData(ref)) out.push(ref);
    return out;
  }

  /** The model Seq*'s translation reads: the spec's static model with the store's overlay. */
  #model() {
    const model = this.viewer.spec.model.value;
    return { model, overlay: this.viewer.store.currentOverlay(model) };
  }

  /** Links the shown structure, or a loaded SeqViewSpec's first complex a loaded structure matches (EC-59). */
  #relink() {
    this.#unlink();
    const source = this.#state.source.value;
    if (source === 'structure') {
      const ref = this.#state.structure.value;
      const facts = structureFacts(this.#model(), DescribedComplex);
      if (ref && facts) this.#linkTo(ref, DescribedComplex, facts);
      return;
    }
    if (source !== 'svs') return;
    const unlinked: string[] = [];
    for (const c of complexesOf(this.viewer.spec.root.value)) {
      const facts = structureFacts(this.#model(), c.address);
      const ref = facts && !this.#link ? this.#match(c.name, facts) : undefined;
      if (ref && facts) this.#linkTo(ref, c.address, facts);
      else if (!this.#link || this.#link.complex !== c.address) unlinked.push(c.name ?? c.address);
    }
    if (unlinked.join('\n') !== this.#state.unlinked.value.join('\n')) {
      this.#state.unlinked.set(unlinked);
      if (unlinked.length) {
        const code = 'struct.sequence.unlinked';
        this.#ctx.report({
          code,
          severity: 'info',
          message: codeMessage(code, { names: unlinked.join(', ') }),
        });
      }
    }
    this.#state.structure.set(this.#link?.ref);
  }

  /** A loaded structure with every polymer chain the complex names, and its entry id when the complex has a name. */
  #match(name: string | undefined, facts: StructureFacts): Ref | undefined {
    RuntimeCounts.matched++;
    const chains = facts.units.filter((u) => u.kind === 'polymer' && u.chain).map((u) => u.chain!);
    for (const ref of this.#structures()) {
      const s = this.#ctx.models.scene.structureData(ref);
      if (!s || !s.models.length) continue;
      if (name && shortPdbId(s.models[0].entryId).toLowerCase() !== shortPdbId(name).toLowerCase()) continue;
      const has = new Set<string>();
      for (const u of s.units)
        if (Unit.isAtomic(u)) has.add(u.model.atomicHierarchy.chains.label_asym_id.value(u.chainIndex[u.elements[0]]));
      if (chains.length && chains.every((c) => has.has(c))) return ref;
    }
    return undefined;
  }

  #linkTo(ref: Ref, complex: string, facts: StructureFacts) {
    const structure = this.#ctx.models.scene.structureData(ref);
    if (!structure) return;
    const table = buildLinkTable(structure, facts);
    const limits = this.#ctx.config.sequence.syncLimits;
    const gated = table.residues > limits.residues;
    this.#state.wholeChains.set(gated);
    // past the size the band lights whole chains: every message gated
    const whole = { maxRuns: 0, maxLength: 0, over: 'units' as const };
    // the plugin's gate after the copies (`lociOfTarget`): Seq*'s counts the band's positions only; gated, Seq*'s whole
    const after = gated ? undefined : limits;
    const side = structureSide(this.#ctx, ref, table, after, complex === DescribedComplex);
    const dispose = linkStructure(this.viewer, side, {
      complexes: [{ complex }],
      limits: gated ? { hover: whole, select: whole } : { hover: limits.hover, select: limits.select },
    });
    this.#link = { ref, complex, table, selects: side.selects, dispose };
  }

  #unlink() {
    const l = this.#link;
    this.#link = undefined;
    l?.dispose();
    this.#state.wholeChains.set(false);
  }

  /**
   * After an engine update: a frame rebinds the table, another version of the structure links again; a structure gone
   * unlinks (a description of it is cleared, a SeqViewSpec says its complex unlinked); a structure added links an
   * unlinked SeqViewSpec. Only a scene change (a structure added or removed) walks the structures.
   */
  #follow(change: EngineDataChange) {
    if (this.#disposed) return;
    const scene = this.#ctx.models.scene;
    let sceneChanged = false;
    const gone = (ref: Ref) => {
      if (!this.#known.delete(ref)) return;
      sceneChanged = true;
      this.#tracks.forget(ref);
    };
    for (const ref of change.removed) gone(ref);
    for (const ref of change.changed)
      if (!this.#known.has(ref) && scene.structureData(ref)) {
        this.#known.add(ref);
        sceneChanged = true;
      }
    for (const ref of this.#known) if (!scene.structureData(ref)) gone(ref);
    const source = this.#state.source.value;
    const l = this.#link;
    if (l) {
      const now = scene.structureData(l.ref);
      if (now === l.table.structure) return this.#tracks.follow(l.ref);
      // the same elements under other operators (another assembly of as many copies) are other copies
      const same = !!now && sameUnits(l.table.structure, now);
      if (now && (same || source !== 'structure') && rebindLinkTable(l.table, now)) return this.#tracks.follow(l.ref);
      if (!now && source === 'structure') {
        void this.clear();
        return;
      }
      // other chains or copies (another assembly), another entry under the ref: the description is of the ones before
      if (now && source === 'structure' && (!same || this.#described?.of !== identityOf(now))) {
        void this.show(l.ref);
        return;
      }
      const selected = l.selects();
      this.#unlink();
      // its atoms are gone: what the plugin had selected there is selected no more
      if (!now && selected) this.viewer.selection.clear();
      this.#relink();
      this.#tracks.follow(l.ref);
      return;
    }
    if (source === 'svs' && sceneChanged && this.#state.unlinked.value.length) this.#relink();
    else if (source === 'structure' && this.#state.structure.value && !scene.structureData(this.#state.structure.value))
      void this.clear();
  }

  /**
   * What settle waits for: loads into the viewer in flight, and the code the spec shown needs (a group's, a bridge's):
   * until it lands their commands find nothing. A failed one leaves the model with none to wait for.
   */
  collect(out: PendingWork[]) {
    if (this.#loading > 0 || this.#tracks.resting || this.viewer.spec.model.value.loading)
      out.push({ kind: 'derived', label: 'sequence: loading' });
  }

  dispose() {
    this.#disposed = true;
    this.#tracks.dispose();
    // first: a link that ends with its viewer tells nothing
    this.viewer.retire();
    this.#unlink();
    for (const off of this.#offs.splice(0)) off();
  }
}

/** The one name every mark of a tone carries (none when marks differ or one has none). */
/** The marks' channels' names in the band's legend, by tone (when no single name labels the tone). */
const invalid = (message: string) => codedError('struct.svs.invalid', codeMessage('struct.svs.invalid', { message }));

export { MarkChannels } from './structure-side.js';
