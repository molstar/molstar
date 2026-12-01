/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The sequence feature's chunk (plugin › Sequence): the headless Seq* viewer (composed here from Seq*'s headless
// entry, never its default spec: no view, no story, no clock of its own), the structure adapter and its link, Seq*'s
// history on the plugin's stack, and SeqViewSpec loading. Loaded at the first use of the feature.

import type { Node } from '@molstar/core/repr/tree';
import { Asset, type AssetManager, DefaultAssetManager } from '@molstar/core/util/assets';
import { SyncRuntimeContext } from '@molstar/core/task/execution/synchronous';
import type { Structure } from '@molstar/model/model/structure/structure/structure';
import { SecondaryStructureProvider as ComputedSecondaryStructure } from '@molstar/model/props/computed/secondary-structure';
import type { AssetReader } from '@molstar/core/util/assets-policy';
import { parseJson } from '@molstar/core/repr/codecs/json';
import { Color } from '@molstar/core/util/color';
import { StructureElement } from '@molstar/model/model/structure/structure/element';
import { Unit } from '@molstar/model/model/structure/structure/unit';
import {
  AddressingProvider,
  type Archive,
  archiveReader,
  BuiltInRenderRegistry,
  checkSeqSpec,
  createSeqSpec,
  createSeqViewer,
  EditingProvider,
  type EditContext,
  type EditRunOptions,
  type EditStep,
  HoverProvider,
  type Location,
  linkStructure,
  NavigateProvider,
  readArchive,
  type SeqHistory,
  SeqRuntime,
  type SeqViewer,
  SelectProvider,
  SeqCoreConfig,
  type StructureFacts,
  type StructureSide,
  structureFacts,
  viewerItem,
} from '@molstar/seq-viewer/headless';
import type { RunScope, StructRunOptions } from '../../commands/types.js';
import type { EngineDataChange } from '../../engine/bridge.js';
import type { PendingWork } from '../../engine/settle.js';
import { checkFileSize, fileBytes } from '../../load/pipeline.js';
import { asStep } from '../../load/runs.js';
import type { LoadResult } from '../../load/types.js';
import { Changed } from '../../models/scene-edit.js';
import type { Ref } from '../../models/scene-types.js';
import { codeMessage } from '../../reporting/codes.js';
import { codedError } from '../../reporting/errors.js';
import { policyReader } from '../../security/assets.js';
import { bundleTarget } from '../../selection/pick.js';
import type { StructFeatureContext } from '../../spec.js';
import type { HoverModel } from '../../models/hover.js';
import type { StructHighlightModel } from '../../models/highlight.js';
import type { CanvasModel } from '../canvas/model.js';
import { engineLook, markTonesOf } from '../canvas/look.js';
import { formatsOf } from '../data-loads/index.js';
import { readScopeOf, securityPartOf } from '../security/index.js';
import {
  buildLinkTable,
  DescribedComplex,
  describeStructure,
  TextView,
  type LinkTable,
  lociOfTarget,
  rebindLinkTable,
  targetOfLoci,
  type TrackLayers,
} from './describe.js';
import type { SequenceSyncLimits } from './config.js';
import { bandTracks, defaultBand } from './band.js';
import { complexesOf, HasScheme, isZip, originOf, sourceLocations } from './runtime-util.js';
import type { LoadSvsArgs, SequenceDocument, SequenceSaved, SequenceState } from './index.js';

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
  readonly dispose: () => void;
}

/** A document read as nothing allowed yet: the file's scope, no host granted. */
const NoDocument: SequenceDocument = { scope: { origin: 'file' } };

/** What Seq*'s match of complexes to structures did (a guard: a frame never re-walks them). */
export const RuntimeCounts = { matched: 0 };

export class SequenceRuntime {
  readonly viewer: SeqViewer;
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
  readonly #offs: (() => void)[] = [];
  #disposed = false;

  constructor(ctx: StructFeatureContext, state: SequenceState, bump: () => void) {
    this.#ctx = ctx;
    this.#state = state;
    this.#bump = bump;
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
    // behaviors and the editing commands; no UI, no story (a jump is a cut), the plugin's stack
    this.viewer = createSeqViewer({
      registry: [{ kind: 'format-runtime', runtime: SeqRuntime }, ...BuiltInRenderRegistry],
      behaviors: [
        { provider: HoverProvider },
        { provider: NavigateProvider },
        // a click on a residue is the plugin's to decide (`clicks: 'pick'`, told to the side's `pick`): one click model
        // for the canvas and the band (plugin › Events › Bindings); drags and keys stay Seq*'s
        { provider: SelectProvider, params: { clicks: 'pick' } },
        { provider: AddressingProvider },
        { provider: EditingProvider },
      ],
      ports: { assets: () => ({ reader }) },
      history: () => history,
      // a double click on a residue is the plugin's too (its second click a pick, `sequence.dblclick`): Seq*'s own
      // (a jump to it) unbound there, so one double click focuses once
      bindings: {
        overrides: [
          (['cell', 'item', 'row', 'column', 'track'] as const).map((target) => ({
            gesture: 'double-click' as const,
            target,
            action: null,
          })),
        ],
      },
      // no label column: the band is only the sequences (its tracks are named in the Sequence node's inspector); the
      // chains named on the ruler's line, one compact row of names and numbers; the rail, its only zoom control, shown
      // at the fit as at any zoom; a plain vertical wheel the page's (the band scrolls only past its height); a chain's
      // unobserved residues on the no-data grey (they read as residues, never as a gap)
      config: [
        [
          SeqCoreConfig.render,
          {
            labelWidth: 0,
            labelGap: 0,
            blocks: { labels: 'ruler' },
            navigator: { rail: { atFit: 'shown' } },
            letters: { unobserved: 'missing' },
          },
        ],
        [viewerItem('pointer.verticalWheel'), 'page'],
        // no hover and no drag paint on an unobserved residue: nothing was modeled there (plugin › Sequence, Link)
        [viewerItem('selection.unobserved'), 'inert'],
      ],
    });
    // the link follows its structure: a frame rebinds the table, a new structure builds one, a structure gone unlinks
    for (const ref of this.#structures()) this.#known.add(ref);
    this.#offs.push(ctx.engineData.listen((change) => this.#follow(change)));
    this.#offs.push(state.style.listen(() => this.#showStyle()));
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
    this.#bump();
    return Promise.resolve({ ...Changed(label), label });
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
   * first loaded, else nothing.
   */
  async restore(saved: SequenceSaved) {
    const loaded = this.#structures();
    const still = (ref: Ref | undefined) => (ref && loaded.includes(ref) ? ref : undefined);
    const shown = this.#state.source.value === 'structure' ? this.#state.structure.value : undefined;
    // the document comes back: a SeqViewSpec, or the description of the structure shown now (its edits)
    if (saved !== 'none' && (saved.source === 'svs' || (saved.structure && saved.structure === still(shown)))) {
      ++this.#shown;
      this.#setDocument(saved.document);
      await this.viewer.spec.restore(saved.commit);
      this.#state.structure.set(saved.structure);
      this.#state.source.set(saved.source);
      this.#relink();
      return;
    }
    // a description is the view's: the band keeps the structure it shows, else the one saved, else the first loaded
    const ref = still(shown) ?? (saved !== 'none' ? still(saved.structure) : undefined) ?? loaded[0];
    if (ref && ref === shown) return this.#relink();
    await this.show(ref);
  }

  /** Nothing shown (a restore to before the viewer showed anything). */
  async clear() {
    const shown = ++this.#shown;
    this.#unlink();
    this.#setDocument(NoDocument);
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

  // ---- what the band shows ----

  /**
   * The extensions' tracks for a structure (plugin › Sequence › Tracks): a provider that throws, or a track nobody
   * provides, is left out, said once a track (`struct.sequence.track-failed`, a warning; EC-123); the band kept.
   */
  #trackLayers(ref: Ref): TrackLayers {
    const providers = new Map(bandTracks(this.#ctx).flatMap((t) => (t.provider ? [[t.id, t.provider] as const] : [])));
    return {
      layer: (track) => {
        const p = providers.get(track);
        // a lazy extension's track before its part is in (a session's band, a default track): the part loads, then the
        // band is described again; not a failure
        const owner = p?.owner;
        if (owner && p?.loaded && !p.loaded()) {
          this.#loadTrackOwner(owner, ref);
          return undefined;
        }
        try {
          if (!p) throw new Error('no part provides it');
          const layer = { ...p.layer({ structure: ref, data: this.#ctx.models.scene.structureData(ref) }) };
          // drawn: a later failure is said again
          this.#trackFailed.delete(track);
          return layer;
        } catch (e) {
          if (!this.#trackFailed.has(track)) {
            this.#trackFailed.add(track);
            const code = 'struct.sequence.track-failed';
            this.#ctx.report({
              code,
              severity: 'warning',
              message: codeMessage(code, { track, message: e instanceof Error ? e.message : String(e) }),
              source: track,
            });
          }
          return undefined;
        }
      },
    };
  }

  readonly #trackFailed = new Set<string>();
  /** The lazy parts loading for a track, by owner: one load each; the band shown again when it is in. */
  readonly #trackOwners = new Map<string, Promise<void>>();

  #loadTrackOwner(owner: string, ref: Ref) {
    if (this.#trackOwners.has(owner)) return;
    this.#loading++;
    const done = this.#ctx.extensions
      .load(owner)
      .then((r) => {
        if (!r.ok) {
          const code = 'struct.sequence.track-failed';
          this.#ctx.report({
            code,
            severity: 'warning',
            message: codeMessage(code, { track: owner, message: r.message }),
            source: owner,
          });
          return;
        }
        if (!this.#disposed && this.#state.structure.value === ref) return this.show(ref);
      })
      .finally(() => {
        this.#loading--;
        this.#trackOwners.delete(owner);
      });
    this.#trackOwners.set(owner, done);
  }

  /**
   * Counts the roots the band was given (a show, a clear): what one sets after its sources opened is set only while it
   * is still the last given. Why: a show re-run out of band (a track's extension loaded, the secondary structure
   * computed) can end after a later one, and took the band back to its structure.
   */
  #shown = 0;

  /** `sequence.show`: a structure described to Seq* and linked, or nothing. */
  async show(ref: Ref | undefined) {
    if (!ref) return this.clear();
    const structure = this.#ctx.models.scene.structureData(ref);
    if (!structure) return;
    const name = this.#ctx.models.scene.get(ref)?.label ?? ref;
    const shown = ++this.#shown;
    this.#unlink();
    this.#setDocument(NoDocument);
    await this.#quietly(() =>
      this.viewer.load(
        describeStructure(
          structure,
          name,
          this.#state.bands.value.get(ref) ?? defaultBand(this.#ctx, structure),
          this.#trackLayers(ref),
        ),
        this.#viewOptions(),
      ),
    );
    if (shown !== this.#shown || this.#disposed) return;
    this.#state.source.set('structure');
    this.#state.structure.set(ref);
    this.#state.unlinked.set([]);
    this.#relink();
    this.#secondaryLater(ref, structure);
  }

  /**
   * The secondary structure the 3D view draws, when the structure has none computed yet (plugin › Sequence, Band): Mol*'s
   * computed assignment attached (the cartoon's own computation, made once; the file's where it has one, else DSSP),
   * then the band described again with it, if it still shows that structure. A settle waits for it.
   */
  #secondaryLater(ref: Ref, structure: Structure): void {
    const band = this.#state.bands.value.get(ref) ?? defaultBand(this.#ctx, structure);
    const root = structure.root;
    if (!band.tracks.includes('secondary') || ComputedSecondaryStructure.get(root).value) return;
    this.#loading++;
    void ComputedSecondaryStructure.attach(
      { runtime: SyncRuntimeContext, assetManager: new DefaultAssetManager() },
      root,
    )
      .then(
        () => {
          const now = this.#ctx.models.scene.structureData(ref);
          if (this.#disposed || this.#state.structure.value !== ref || now?.root !== root) return;
          if (ComputedSecondaryStructure.get(root).value) return this.show(ref);
        },
        // an assignment that cannot be computed: the model's own stays
        () => undefined,
      )
      .finally(() => this.#loading--);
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

  // ---- SeqViewSpec (plugin › Sequence, Loading) ----

  async loadSvs(args: LoadSvsArgs, run: { signal: AbortSignal; options: StructRunOptions; assets?: AssetManager }) {
    const ctx = this.#ctx;
    const formats = formatsOf(ctx.config)!;
    const label = args.url?.split(/[?#]/)[0].split('/').pop() || args.file?.name || 'SeqViewSpec';
    const step = await asStep({ ctx, formats }, label, run.signal, run.options, async (scope): Promise<LoadResult> => {
      const bytes = await this.#bytesOf(args, run.assets);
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
        const asked = await security.fileScope(
          locations.map((location) => ({ location, what: 'SeqViewSpec' })),
          { file: label, signal: run.signal },
        );
        if ('cancelled' in asked)
          throw codedError('struct.security.host-unconfirmed', 'Nothing opened: its hosts were not allowed');
        reads = asked;
      }
      // set before the root, whose sources open with it; a failure after restores the checkpoint's (the level's)
      this.#setDocument(archive ? { archive, scope: reads } : { scope: reads });
      // a show in flight sets nothing after this root (`#shown`)
      ++this.#shown;
      this.#unlink();
      // in the load's run: the root a commit of this step, never a change outside the history
      await this.#quietly(() => this.viewer.load(root));
      // the spec's issues are the load's (F-LOAD-8)
      issues = [...checkSeqSpec(root), ...this.viewer.modelIssues.value].map((i) => ({
        code: 'struct.svs.issue' as const,
        severity: i.severity === 'error' ? ('error' as const) : ('warning' as const),
        message: codeMessage('struct.svs.issue', { code: i.code, message: i.message }),
        source: label,
      }));
      this.#bump();
      this.#state.source.set('svs');
      this.#state.structure.set(undefined);
      this.#relink();
      return { ...made, issues: [...made.issues, ...issues] };
    });
    // a spec loaded is a change of the document even when it made no scene node: one step
    return { ...step, changed: true };
  }

  async #bytesOf(args: LoadSvsArgs, assets: AssetManager | undefined): Promise<Uint8Array> {
    const max = this.#ctx.config.security.bounds.dataFileBytes;
    if (args.url) {
      const engine = this.#ctx.engine;
      const w = await engine.runTask((assets ?? engine.managers.asset).resolve(Asset.Url(args.url), 'binary'));
      const bytes = w.data;
      w.dispose();
      checkFileSize(args.url, bytes.length, max);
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
      if (name && s.models[0].entryId.toLowerCase() !== name.toLowerCase()) continue;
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
    const dispose = linkStructure(this.viewer, this.#side(ref, table, after), {
      complexes: [{ complex }],
      limits: gated ? { hover: whole, select: whole } : { hover: limits.hover, select: limits.select },
    });
    this.#link = { ref, complex, table, dispose };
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
    for (const ref of change.removed) if (this.#known.delete(ref)) sceneChanged = true;
    for (const ref of change.changed)
      if (!this.#known.has(ref) && scene.structureData(ref)) {
        this.#known.add(ref);
        sceneChanged = true;
      }
    for (const ref of this.#known)
      if (!scene.structureData(ref)) {
        this.#known.delete(ref);
        sceneChanged = true;
      }
    const source = this.#state.source.value;
    const l = this.#link;
    if (l) {
      const now = scene.structureData(l.ref);
      if (now === l.table.structure) return;
      if (now && rebindLinkTable(l.table, now)) return;
      if (!now && source === 'structure') {
        void this.clear();
        return;
      }
      this.#relink();
      return;
    }
    if (source === 'svs' && sceneChanged && this.#state.unlinked.value.length) this.#relink();
    else if (source === 'structure' && this.#state.structure.value && !scene.structureData(this.#state.structure.value))
      void this.clear();
  }

  /**
   * The structure side of the link (plugin › Sequence, Link): Seq*'s hover, selection and focus as the plugin's
   * commands (`hover.set` from the `sequence` surface, `selection.set`, `focus.set`), the plugin's models' changes as
   * Seq*'s targets; what the side itself sent never comes back.
   */
  #side(ref: Ref, table: LinkTable, limits?: { hover: SequenceSyncLimits; select: SequenceSyncLimits }): StructureSide {
    const ctx = this.#ctx;
    const run: typeof ctx.commands.run = (...a) => ctx.commands.run(...a);
    const hasHover = 'hover' in ctx.models;
    const loci = (t: Location, gate?: 'hover' | 'select') => lociOfTarget(table, t, gate && limits?.[gate]);
    const person = { origin: 'person' as const };
    return {
      highlight: (t) => {
        if (!hasHover) return;
        const l = t && loci(t, 'hover');
        if (l) void run('hover.set', { target: bundleTarget(ref, l), surface: 'sequence' }, person);
        else void run('hover.clear', { surface: 'sequence' }, person);
      },
      pick: (t, m, count) => {
        // the band's click (plugin › Sequence, Link): a gesture of the `sequence` surface with its atoms, so the
        // pointer input makes them a target at the selection's level and the bindings decide it as they decide the
        // canvas's (plugin › Events › Bindings: a click toggles, Shift extends, Cmd/Ctrl toggles; a double click's
        // second, its count 2, `sequence.dblclick`)
        const l = loci(t, 'select');
        if (!l) return;
        const modifiers = { shift: m.shift, control: m.mod, meta: false, alt: m.alt };
        ctx.input.gesture({ surface: 'sequence', gesture: 'click', loci: l, modifiers, count });
      },
      select: (t) => {
        // what Seq* selects itself (a drag, a key): the band's part of the selection; a click is `pick`'s
        const l = t && loci(t, 'select');
        if (l) void run('selection.set', { target: bundleTarget(ref, l) }, person);
        // a click on nothing clears the selection of any kind (plugin › Selection › A selection of any kind)
        else if (!ctx.models.selection.isEmpty) void run('selection.clear', {}, person);
      },
      focus: (t) => {
        const l = loci(t);
        if (l) void run('focus.set', { target: bundleTarget(ref, l) }, person);
      },
      onHover: (fn) => {
        if (!hasHover) return () => {};
        const hover = ctx.models.hover as HoverModel;
        const off = hover.current.listen((h) => {
          // the band's own hover is never sent back
          if (h?.surface === 'sequence') return;
          const l = h ? hover.loci() : undefined;
          fn(l && l.structure === table.structure ? targetOfLoci(table, l) : null);
        });
        return off;
      },
      onSelect: (fn) => {
        const off = ctx.models.selection.parts.listen((parts) => {
          const l = (parts as ReadonlyMap<Ref, StructureElement.Loci>).get(ref);
          // what Seq* sent, back from the plugin, is the link's to drop (its echoes by value)
          fn(l ? targetOfLoci(table, l) : null);
        });
        return off;
      },
      // the marks (a PAE box's ranges) lit in their tones, on Seq*'s channels `MarkChannels`; the primary where both
      ...('highlight' in ctx.models
        ? {
            onChannel: (
              fn: (
                channel: string,
                target: ReturnType<typeof targetOfLoci> | null,
                look?: { color?: string; label?: string },
              ) => void,
            ) => {
              const marks = (ctx.models.highlight as StructHighlightModel).marks;
              // the look's tones (the canvas's, plugin › Canvas › Look and device), else the engine's defaults
              const tones = (ctx.models as { canvas?: CanvasModel }).canvas?.markTones();
              const defaults = tones ? undefined : markTonesOf(engineLook());
              const send = () => {
                const map = marks.value;
                const colors = tones?.value ?? defaults!;
                const by: { primary?: StructureElement.Loci; secondary?: StructureElement.Loci } = {};
                // a tone's names: the owners' (a mark's `name`); one name, shared by all its marks, labels it, else the generic
                const names: { primary: Set<string | undefined>; secondary: Set<string | undefined> } = {
                  primary: new Set(),
                  secondary: new Set(),
                };
                for (const list of map.values())
                  for (const m of list) {
                    let l: StructureElement.Loci | undefined;
                    try {
                      l = ctx.targets.resolveLoci(m.target).loci.get(ref);
                    } catch {
                      continue;
                    }
                    if (!l || StructureElement.Loci.isEmpty(l)) continue;
                    names[m.tone].add(m.name);
                    const had = by[m.tone];
                    by[m.tone] = had ? StructureElement.Loci.union(had, l) : l;
                  }
                if (by.primary && by.secondary) by.secondary = StructureElement.Loci.subtract(by.secondary, by.primary);
                for (const tone of ['primary', 'secondary'] as const) {
                  const l = by[tone];
                  const t = l && !StructureElement.Loci.isEmpty(l) ? targetOfLoci(table, l) : null;
                  fn(MarkChannels[tone], t, {
                    color: Color.toHexStyle(Color(colors[tone])),
                    label: soleName(names[tone]) ?? MarkLabels[tone],
                  });
                }
              };
              send();
              const offs = [marks.listen(send), tones?.listen(send)];
              return () => {
                for (const off of offs) off?.();
              };
            },
          }
        : {}),
      onFocus: (fn) => {
        const off = ctx.models.focus.current.listen((f) => {
          if (!f || ctx.models.focus.structure.value !== ref) return;
          try {
            const l = ctx.targets.resolveLoci(f.target).loci.get(ref);
            const t = l && targetOfLoci(table, l);
            if (t) fn(t);
          } catch {
            // a focus that resolves to nothing here: nothing to show
          }
        });
        return off;
      },
    };
  }

  /** What settle waits for: loads into the viewer in flight. */
  collect(out: PendingWork[]) {
    if (this.#loading > 0) out.push({ kind: 'derived', label: 'sequence: loading' });
  }

  dispose() {
    this.#disposed = true;
    this.#unlink();
    for (const off of this.#offs.splice(0)) off();
    this.viewer.retire();
  }
}

/** The one name every mark of a tone carries (none when marks differ or one has none). */
const soleName = (names: ReadonlySet<string | undefined>) => (names.size === 1 ? [...names][0] : undefined);
/** The marks' channels' names in the band's legend, by tone (when no single name labels the tone). */
const MarkLabels = { primary: 'Marked (primary)', secondary: 'Marked (secondary)' } as const;

/** Seq*'s highlight channels the marks are lit on, by tone (in the look's tones, `CanvasModel.markTones`). */
export const MarkChannels = { primary: 'struct-mark-primary', secondary: 'struct-mark-secondary' } as const;

const invalid = (message: string) => codedError('struct.svs.invalid', codeMessage('struct.svs.invalid', { message }));

export const ForTests = { complexesOf };
