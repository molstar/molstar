/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// Model Archive's Struct* plugin part, loaded (the package's `_spec`, Plugin part): the engine hook registers the
// quality property, the confidence and QMEAN themes and the automatic quality preset (plugin › Extensions › Engine
// hook); the PAE model holds each structure's PAE (the model's own, or fetched); the commands fetch it (a read through
// the run's asset manager: the read policy judges it, EC-344), open the pane on it and switch its strips. The
// confidence track's layer is here too (plugin › Sequence › Tracks). Imported only by the stub's `load`.

import { derive, type ReadonlyState, State } from '@molstar/core/reactive';
import { StateTransform } from '@molstar/core/state';
import { Task } from '@molstar/core/task';
import { Asset, type AssetManager } from '@molstar/core/util/assets';
import { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import { unzip } from '@molstar/core/util/zip/zip';
import { CIF } from '@molstar/io/reader/cif';
import { DefaultQueryRuntimeTable } from '@molstar/model/script/runtime/query/compiler';
import { MmcifFormat } from '@molstar/model/formats/structure/mmcif';
import type { Model } from '@molstar/model/model/structure';
import { StructureElement, StructureProperties } from '@molstar/model/model/structure';
import {
  codedError,
  type Ref,
  type StructCommand,
  type StructExtension,
  type StructExtensionContext,
  type StructModels,
  type TargetInput,
} from '@molstar/struct-plugin';
import type { StructEngineContext } from '@molstar/struct-plugin/extensions/types';
import type { PaeMatrix } from '../pae/data.js';
import { type AssociatedPae, associatedPaeOf } from '../pae/associated.js';
import { QualityAutoPreset } from '../quality-assessment/auto-preset.js';
import { PLDDTConfidenceColorThemeProvider } from '../quality-assessment/color/plddt.js';
import { QmeanScoreColorThemeProvider } from '../quality-assessment/color/qmean.js';
import { QualityAssessmentProvider } from '../quality-assessment/prop.js';
import { AfdbError, type AfdbEntry, afdbApiUrl, afdbEntryOf, readAfdbPae } from './afdb.js';
import { carriesPae, cifMatrix, jsonMatrix, ownMatrix } from './matrix.js';
import { QualityLabel, QualityQuerySymbols } from './quality.js';
import { confidenceLayer } from './track.js';
import {
  ConfidenceTrackId,
  type FetchArgs,
  ModelArchiveId,
  PaeCommandIds as Ids,
  type PaeModel,
  PaePlaceIds,
  type PaeRow,
  type PaeService,
  type PaeShown,
  type SetStripsArgs,
  type ShowArgs,
} from './types.js';

type Engine = StructEngineContext['engine'];
type Status = { readonly fetching: number; readonly error?: string };
/** A fetched PAE, kept for the model it was fetched for (a structure replaced meanwhile drops it). */
type Fetched = { readonly model: Model; readonly matrix: PaeMatrix; readonly note?: string };

const message = (e: unknown) => (e instanceof Error ? e.message : String(e));
const sameRow = (a: PaeRow, b: PaeRow) => JSON.stringify(a) === JSON.stringify(b);
const sizeOf = (m: PaeMatrix) => ({ residues: m.size, chains: new Set(m.residues.map((r) => r.chain)).size });

/** A transform's address parameter (a text or an asset's `{ url }`), if any. */
function urlOf(params: unknown): string | undefined {
  const url = (params as { url?: unknown } | undefined)?.url;
  if (typeof url === 'string') return url || undefined;
  const inner = (url as { url?: unknown } | undefined)?.url;
  return typeof inner === 'string' && inner ? inner : undefined;
}

/** The PAE model: each structure's row read from the engine, again at each engine update, fetch and status. */
class Pae implements PaeModel {
  readonly revision = new State(0);
  readonly status = new State<ReadonlyMap<Ref, Status>>(new Map());
  readonly fetched = new Map<Ref, Fetched>();
  readonly #strips = new State(true);
  readonly #shown = new State<PaeShown>({ asked: 0 });
  readonly #rows = new Map<Ref, ReadonlyState<PaeRow>>();
  readonly #applies = new Map<Ref, ReadonlyState<boolean>>();
  /** By model: its own matrix, read once (null: none). */
  readonly #own = new WeakMap<Model, PaeMatrix | null>();
  readonly #carries = new WeakMap<Model, boolean>();
  readonly structures: ReadonlyState<readonly Ref[]>;
  readonly strips = this.#strips.asReadonly;
  readonly shown = this.#shown.asReadonly;
  /** Each structure's fetch in flight (one read however many ask), by the model it was asked for. */
  readonly inflight = new Map<Ref, { readonly model: Model; readonly done: Promise<Fetched> }>();

  constructor(
    readonly engine: Engine,
    readonly models: StructModels,
  ) {
    this.structures = derive([this.revision, models.scene.roots], (_, roots) =>
      roots.filter((n) => n.kind === 'structure' && this.appliesNow(n.id)).map((n) => n.id),
    );
  }

  modelOf(ref: Ref): Model | undefined {
    return this.models.scene.structureData(ref)?.model;
  }

  /** The model's own PAE, read once. */
  own(model: Model): PaeMatrix | undefined {
    let m = this.#own.get(model);
    if (m === undefined) this.#own.set(model, (m = ownMatrix(model) ?? null));
    return m ?? undefined;
  }

  #carriesPae(model: Model): boolean {
    let c = this.#carries.get(model);
    if (c === undefined) this.#carries.set(model, (c = carriesPae(model)));
    return c;
  }

  matrix(ref: Ref): PaeMatrix | undefined {
    const model = this.modelOf(ref);
    if (!model) return undefined;
    if (this.#carriesPae(model)) {
      const own = this.own(model);
      if (own) return own;
    }
    const f = this.fetched.get(ref);
    return f && f.model === model ? f.matrix : undefined;
  }

  /** Has one without reading the matrix: the file lists the metric, or one was fetched for this model. */
  has(ref: Ref, model = this.modelOf(ref)): boolean {
    if (!model) return false;
    const f = this.fetched.get(ref);
    if (f && f.model === model) return true;
    // a ModelCIF whose metric is in an associated file lists it but has no rows: read to tell
    return this.#carriesPae(model) && !!this.own(model);
  }

  /** The cells from the structure to the root: their labels, addresses and file names (what it was loaded from). */
  #ancestry(ref: Ref): { texts: (string | undefined)[]; url?: string } {
    const cells = this.engine.state.data.cells;
    const texts: (string | undefined)[] = [];
    let url: string | undefined;
    for (let c = cells.get(ref); c && c.transform.ref !== StateTransform.RootRef; c = cells.get(c.transform.parent)) {
      const p = c.transform.params as { file?: { name?: string }; label?: string } | undefined;
      const u = urlOf(p);
      url ??= u;
      texts.push(c.obj?.label, u, p?.file?.name, p?.label);
    }
    return { texts, ...(url ? { url } : {}) };
  }

  afdbEntry(ref: Ref, model = this.modelOf(ref)): AfdbEntry | undefined {
    if (!model) return undefined;
    const texts: (string | undefined)[] = [model.entryId, model.label];
    if (MmcifFormat.is(model.sourceData)) {
      const frame = model.sourceData.data.frame;
      texts.push(frame.header, frame.categories.entry?.getField('id')?.str(0));
    }
    return afdbEntryOf([...texts, ...this.#ancestry(ref).texts]);
  }

  associated(ref: Ref, model = this.modelOf(ref)): AssociatedPae | undefined {
    if (!model || !MmcifFormat.is(model.sourceData)) return undefined;
    return associatedPaeOf(model.sourceData.data.frame, this.#ancestry(ref).url);
  }

  /** Where a fetch reads a structure's PAE (Model Archive's associated file first), with the id messages name. */
  source(ref: Ref, model = this.modelOf(ref)) {
    if (!model) return undefined;
    const file = this.associated(ref, model);
    if (file) return { service: 'Model Archive' as const, id: model.entryId || ref, file };
    const entry = this.afdbEntry(ref, model);
    return entry ? { service: 'AlphaFold DB' as const, id: entry.id, entry } : undefined;
  }

  appliesNow(ref: Ref): boolean {
    const model = this.modelOf(ref);
    return !!model && (this.has(ref, model) || !!this.source(ref, model));
  }

  applies(ref: Ref): ReadonlyState<boolean> {
    let s = this.#applies.get(ref);
    if (!s) this.#applies.set(ref, (s = derive([this.revision, this.models.scene.roots], () => this.appliesNow(ref))));
    return s;
  }

  row(ref: Ref): ReadonlyState<PaeRow> {
    let s = this.#rows.get(ref);
    if (!s) {
      s = derive([this.revision, this.status], (_, status) => this.read(ref, status.get(ref)), sameRow);
      this.#rows.set(ref, s);
    }
    return s;
  }

  read(ref: Ref, status: Status | undefined): PaeRow {
    const model = this.modelOf(ref);
    const fetching = (status?.fetching ?? 0) > 0;
    if (!model) return { has: false, fetching: false };
    const has = this.has(ref, model);
    const source = has ? undefined : this.source(ref, model);
    const f = this.fetched.get(ref);
    const m = has ? this.matrix(ref) : undefined;
    const refused =
      source &&
      this.#refused(source.service === 'AlphaFold DB' ? afdbApiUrl(source.entry!.accession) : source.file!.url);
    const error = fetching || has ? undefined : status?.error;
    return {
      has,
      ...(source ? { service: source.service, id: source.id } : {}),
      fetching,
      ...(error ? { error } : {}),
      ...(refused ? { refused } : {}),
      ...(m ? { size: sizeOf(m) } : {}),
      ...(has && f?.note ? { note: f.note } : {}),
    };
  }

  /** The read policy's answer for the person's press (plugin › Security › Policy, `check`): a reason when refused. */
  #refused(url: string): string | undefined {
    const check = this.models.readPolicy?.check(url, 'person');
    return check && !check.allowed ? check.reason : undefined;
  }

  /** A structure's status, written only while it is there: a fetch ending after its removal leaves no entry. */
  setStatus(ref: Ref, f: (s: Status) => Status) {
    if (!this.engine.state.data.cells.has(ref)) return;
    const m = new Map(this.status.value);
    m.set(ref, f(m.get(ref) ?? { fetching: 0 }));
    this.status.set(m);
  }

  setStrips(on: boolean) {
    this.#strips.set(on);
  }

  ask(structure: Ref, target: ShowArgs['target'], residue: number | undefined) {
    this.#shown.set({
      structure,
      ...(target !== undefined ? { target } : {}),
      ...(residue !== undefined ? { residue } : {}),
      asked: this.#shown.value.asked + 1,
    });
  }

  bump() {
    this.revision.set(this.revision.value + 1);
  }

  /** Forgets what is kept for structures gone (an engine update), and fetched PAEs of replaced models. */
  prune() {
    const cells = this.engine.state.data.cells;
    for (const map of [this.#rows, this.#applies] as Map<Ref, unknown>[])
      for (const ref of map.keys()) if (!cells.has(ref)) map.delete(ref);
    for (const [ref, f] of this.fetched) if (this.modelOf(ref) !== f.model) this.fetched.delete(ref);
    if ([...this.status.value.keys()].some((ref) => !cells.has(ref)))
      this.status.set(new Map([...this.status.value].filter(([ref]) => cells.has(ref))));
  }
}

/** Reads a URL through the run's assets (judged by its scope): JSON, or bytes. */
async function readUrl<T extends 'json' | 'binary'>(assets: AssetManager, url: string, type: T, signal: AbortSignal) {
  const task = assets.resolve(Asset.getUrlAsset(assets, url), type);
  const wrapper = await task.run();
  if (signal.aborted) {
    wrapper.dispose();
    throw signal.reason ?? new Error('Aborted');
  }
  const data = wrapper.data;
  wrapper.dispose();
  return data as T extends 'json' ? unknown : Uint8Array;
}

/** What an associated archive may hold before anything is inflated (Model Archive's: a PAE and an MSA). */
const ArchiveLimits = { maxEntries: 256, maxBytes: 1 << 30 };

/** Model Archive's associated file: the CIF (or the zip's entry) parsed, its pairwise metric over the model. */
async function readAssociated(assets: AssetManager, file: AssociatedPae, model: Model, signal: AbortSignal) {
  let bytes = await readUrl(assets, file.url, 'binary', signal);
  if (file.path) {
    const buf = bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength) as ArrayBuffer;
    const path = file.path;
    const entries = await Task.create('Unzip the PAE', (ctx) =>
      unzip(ctx, buf, false, ArchiveLimits, (name) => name === path),
    ).run();
    const entry = entries[path];
    if (!(entry instanceof Uint8Array)) throw new Error(`the archive has no ${path}`);
    bytes = entry;
  }
  const parsed = await CIF.parse(bytes).run();
  if (parsed.isError) throw new Error(parsed.message);
  const frame = parsed.result.blocks[0];
  const m = frame && cifMatrix(model, frame);
  if (!m) throw new Error("it has no PAE over the model's residues");
  return { matrix: m };
}

/** The matrix's index of a target's first residue (author chain, number and insertion code); none outside it. */
function residueIn(m: PaeMatrix | undefined, loci: StructureElement.Loci): number | undefined {
  const l = m && StructureElement.Loci.getFirstLocation(loci);
  if (!l) return undefined;
  const chain = StructureProperties.chain.auth_asym_id(l);
  const seq = StructureProperties.residue.auth_seq_id(l);
  const ins = StructureProperties.residue.pdbx_PDB_ins_code(l) ?? '';
  const k = m!.residues.findIndex((r) => r.chain === chain && r.seq === seq && r.insCode === ins);
  return k < 0 ? undefined : k;
}

const Models = new WeakMap<object, Pae>();
const Engines = new WeakMap<object, Engine>();

function commands(ctx: StructExtensionContext): StructCommand[] {
  const models = ctx.models;
  const pae = () => {
    const m = Models.get(models);
    if (!m) throw codedError('struct.extension.unknown', 'Model Archive is not loaded');
    return m;
  };
  const nameOf = (ref: Ref) => models.scene.node(ref).value?.label ?? ref;
  const structureOf = (ref: Ref) => {
    const m = pae();
    const model = m.modelOf(ref);
    if (!model) throw codedError('struct.scene.not-found', `No structure "${ref}"`, undefined, undefined, { ref });
    return { m, model, name: nameOf(ref) };
  };

  /**
   * The PAE of a structure, fetched once through the run's assets (none: refused, never the engine's manager).
   * Concurrent asks share one read; a result for a structure removed or replaced meanwhile is dropped.
   */
  const fetched = async (ref: Ref, assets: AssetManager | undefined, signal: AbortSignal) => {
    const { m, model, name } = structureOf(ref);
    if (m.has(ref, model)) return { m, name, already: true as const };
    const source = m.source(ref, model);
    if (!source)
      throw codedError(
        'struct.properties.not-applicable',
        `"${name}" names no PAE file and is not an AlphaFold DB entry (an AF-<UniProt>-F<n> id): there is no PAE to fetch`,
      );
    if (!assets)
      throw codedError(
        'struct.properties.failed',
        `No read policy to fetch from ${source.service}: compose the security feature`,
      );
    let f = m.inflight.get(ref);
    if (!f || f.model !== model) {
      m.setStatus(ref, (x) => ({ fetching: x.fetching + 1 }));
      const read = (url: string) => readUrl(assets, url, 'json', signal);
      const done = (async (): Promise<Fetched> => {
        if (source.service === 'AlphaFold DB') {
          const got = await readAfdbPae(source.entry, read, signal);
          const mx = jsonMatrix(model, got.json);
          if (typeof mx === 'string') throw new Error(`the PAE from ${got.url} does not fit "${name}": ${mx}`);
          return { model, matrix: mx, ...(got.note ? { note: got.note } : {}) };
        }
        return { model, ...(await readAssociated(assets, source.file, model, signal)) };
      })();
      const entry = { model, done };
      m.inflight.set(ref, entry);
      done.then(
        (x) => {
          if (m.inflight.get(ref) === entry) m.inflight.delete(ref);
          // a result for a model replaced meanwhile is not the new one's
          if (m.modelOf(ref) === model) m.fetched.set(ref, x);
          m.setStatus(ref, (s) => ({ fetching: s.fetching - 1 }));
          m.bump();
        },
        (e: unknown) => {
          if (m.inflight.get(ref) === entry) m.inflight.delete(ref);
          const why = e instanceof AfdbError ? e.message : message(e);
          const text = `Could not fetch the PAE of ${source.id}: ${why}`;
          const current = m.modelOf(ref) === model;
          m.setStatus(ref, (s) => ({
            fetching: s.fetching - 1,
            ...(current && !signal.aborted ? { error: text } : {}),
          }));
        },
      );
      f = entry;
    }
    try {
      await f.done;
    } catch (e) {
      if (signal.aborted) throw signal.reason ?? new Error('Aborted');
      const why = e instanceof AfdbError ? e.message : message(e);
      const code = String((e as { code?: unknown })?.code ?? '');
      throw codedError(
        code.startsWith('struct.security.') ? (code as 'struct.properties.failed') : 'struct.properties.failed',
        `Could not fetch the PAE of ${source.id}: ${why}`,
        undefined,
        e,
      );
    }
    if (m.modelOf(ref) !== model)
      throw codedError('struct.scene.not-found', `"${name}" changed while its PAE was fetched`, undefined, undefined, {
        ref,
      });
    return { m, name, already: false as const, service: source.service };
  };

  const fetch: StructCommand<FetchArgs> = {
    id: Ids.fetch,
    title: 'Fetch the PAE',
    category: 'Model quality',
    effect: 'read',
    params: () => ({ structure: PD.Text('') }),
    async run(args, c, signal) {
      const r = await fetched(args.structure, c.assets, signal);
      if (r.already) return { changed: false, message: `"${r.name}" has a PAE already` };
      const mx = r.m.matrix(args.structure)!;
      return {
        changed: false,
        message: `Fetched the PAE of "${r.name}" from ${r.service as PaeService}: ${mx.size} × ${mx.size} residues, up to ${mx.max.toFixed(1)} Å`,
      };
    },
  };

  const show: StructCommand<ShowArgs> = {
    id: Ids.show,
    title: 'Open the PAE plot',
    category: 'Model quality',
    effect: 'view',
    params: () => ({ structure: PD.Text(''), target: PD.Optional(PD.Value<TargetInput>('')) as never }),
    async run(args, c, signal) {
      const m = pae();
      const target = args.target || undefined;
      const atoms = target !== undefined ? c.targets.resolveLoci(target).loci : undefined;
      // the atom menu's: the structure its target is in, else the first that has or can fetch one
      const picked = atoms && [...atoms].find(([s, l]) => l.elements.length > 0 && m.appliesNow(s))?.[0];
      const ref = args.structure || picked || m.structures.value[0];
      if (!ref) throw codedError('struct.properties.not-applicable', 'No structure has or can fetch a PAE');
      const r = await fetched(ref, c.assets, signal);
      const loci = atoms?.get(ref);
      m.ask(ref, target, loci && residueIn(m.matrix(ref), loci));
      if (ctx.commands.registered('view.open') !== undefined)
        await ctx.commands.run('view.open', { view: PaePlaceIds.pane }, { quiet: true, signal } as never);
      return { changed: true, message: `The PAE of "${r.name}"` };
    },
  };

  const setStrips: StructCommand<SetStripsArgs> = {
    id: Ids.setStrips,
    title: 'PAE confidence strips',
    category: 'Model quality',
    effect: 'view',
    safe: true,
    params: () => ({ on: PD.Boolean(true) }),
    async run(args) {
      const m = pae();
      if (m.strips.value === args.on)
        return { changed: false, message: `The strips are ${args.on ? 'shown' : 'hidden'} already` };
      m.setStrips(args.on);
      return { changed: true, message: args.on ? 'Confidence strips shown' : 'Confidence strips hidden' };
    },
  };

  return [fetch, show, setStrips] as StructCommand[];
}

/** Model Archive, loaded: what the stub (`ModelArchive`) declares. */
export const ModelArchiveLoaded: StructExtension = {
  id: ModelArchiveId,
  title: 'Model quality',
  engineHook({ engine, registrar, models }) {
    registrar.registryEntry({
      structure: {
        themes: { color: [PLDDTConfidenceColorThemeProvider, QmeanScoreColorThemeProvider] },
        presets: { representation: [QualityAutoPreset] },
      },
    });
    engine.customModelProperties.register(QualityAssessmentProvider, false);
    // the "Confident pLDDT" keyword's symbols (`QualitySymbols`), counted by the table: undone with the extension
    for (const symbol of QualityQuerySymbols) {
      DefaultQueryRuntimeTable.addSymbol(symbol);
      registrar.add(() => DefaultQueryRuntimeTable.removeSymbol(symbol));
    }
    registrar.add(() => engine.customModelProperties.unregister(QualityAssessmentProvider.descriptor.name));
    Engines.set(models, engine);
    const sub = engine.state.data.events.changed.subscribe(() => {
      const m = Models.get(models);
      m?.prune();
      m?.bump();
    });
    registrar.add(() => {
      sub.unsubscribe();
      Engines.delete(models);
      Models.delete(models);
    });
  },
  models(ctx) {
    const engine = Engines.get(ctx.models);
    if (!engine) throw codedError('struct.extension.failed', 'Model Archive has no engine');
    const pae = new Pae(engine, ctx.models);
    Models.set(ctx.models, pae);
    return { pae };
  },
  commands: (ctx) => commands(ctx as StructExtensionContext),
  labels: [QualityLabel],
  sequenceTracks: [
    {
      id: ConfidenceTrackId,
      label: 'Confidence',
      layer: ({ data }) => confidenceLayer(data),
    },
  ],
};
