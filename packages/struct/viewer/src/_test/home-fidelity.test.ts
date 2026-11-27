/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { afterAll, beforeAll, describe, expect, it } from 'vitest';
import type { ParamDefinition as PD } from '@molstar/core/util/param-definition';
import type { StructPlugin } from '@molstar/struct-plugin';
import { DefaultStructPluginSpec } from '@molstar/struct-plugin/default';
import { testStructPlugin, v5LoadActionParams } from '@molstar/struct-plugin/testing';
import { ParamsFormModel } from '@molstar/ui/forms/params-form';
import { BuiltInWells } from '../views/home/home-forms.js';
import { HomeModel } from '../views/home/home-model.js';

// Home's wells against v5's actions (viewer › Home › Fidelity): every v5 field's path and default, field by field, over
// the same engine. A v5 source id the plugin names otherwise is renamed; what is not carried is named, with why.

let plugin: StructPlugin;
let v5: Record<string, PD.Params>;
beforeAll(async () => {
  plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
  v5 = await v5LoadActionParams(plugin);
});
afterAll(async () => {
  for (const h of homes) h.dispose();
  await plugin?.dispose();
});

/** Every field's path (a mapped param's cases as `name:case`) and its default; hidden params left out. */
function fields(params: PD.Params, prefix = '', out = new Map<string, unknown>()): Map<string, unknown> {
  for (const [k, p] of Object.entries(params)) {
    if (p.isHidden) continue;
    const path = prefix + k;
    if (p.type === 'group') fields(p.params, `${path}/`, out);
    else if (p.type === 'mapped') {
      out.set(path, p.defaultValue.name);
      for (const [c] of p.select.options) {
        const inner = p.map(c);
        if (inner.type === 'group') fields(inner.params, `${path}:${c}/`, out);
        else out.set(`${path}:${c}`, inner.defaultValue);
      }
    } else if (p.type === 'url') out.set(path, `url:${(p.defaultValue as { url?: string }).url ?? p.defaultValue}`);
    else out.set(path, JSON.parse(JSON.stringify(p.defaultValue ?? null)));
  }
  return out;
}

/**
 * What a live form holds before anything is typed, by path: its values as they are; each case of a mapped param as the
 * view switches to it (`{ name, params: map(name).defaultValue }`, ui's mapped row), then read back from the form. Why
 * not `fields`: a param's default the form never holds is an empty field.
 */
function held(
  form: ParamsFormModel<any>,
  params = form.params as PD.Params,
  prefix = '',
  out = new Map<string, unknown>(),
) {
  for (const [k, p] of Object.entries(params)) {
    if (p.isHidden) continue;
    const path = prefix + k;
    if (p.type === 'group') held(form, p.params, `${path}/`, out);
    else if (p.type === 'mapped') {
      const current = form.valueOf(path).value as { name?: string } | undefined;
      // not held (an optional choice): nothing the form shows
      if (current === undefined) continue;
      out.set(path, current.name);
      for (const [c] of p.select.options) {
        form.setAt(path, { name: c, params: p.map(c).defaultValue });
        const inner = p.map(c);
        if (inner.type === 'group') held(form, inner.params, `${path}:${c}/`, out);
        else out.set(`${path}:${c}`, form.valueOf(path).value);
      }
    } else {
      const v = form.valueOf(path).value;
      if (v === undefined) continue;
      out.set(
        path,
        p.type === 'url' ? `url:${(v as { url?: string }).url ?? v}` : JSON.parse(JSON.stringify(v ?? null)),
      );
    }
  }
  return out;
}

/** The live form of a well (Home's own, as the view draws it). */
function wellForm(command: string): ParamsFormModel<any> {
  const home = new HomeModel({ plugin, shows: () => false, openScene: () => {} });
  homes.push(home);
  return home.wells.value.find((w) => w.action.command === command)!.form!;
}
const homes: HomeModel[] = [];

/** v5's fields renamed to the plugin's names. */
function renamed(map: Map<string, unknown>, names: Readonly<Record<string, string>>) {
  const out = new Map<string, unknown>();
  for (const [path, v] of map) {
    let p = path;
    for (const [from, to] of Object.entries(names)) p = p.replaceAll(from, to);
    out.set(p, v);
  }
  return out;
}

/** Each v5 field the well has, with its default, except the ones named. */
function compare(command: string, names: Readonly<Record<string, string>>, notCarried: RegExp, live = false) {
  const theirs = renamed(live ? held(new ParamsFormModel(v5[command])) : fields(v5[command]), names);
  const ours = live ? held(wellForm(command)) : fields(BuiltInWells[command].params(plugin));
  const missing: string[] = [];
  const differ: string[] = [];
  for (const [path, v] of theirs) {
    if (notCarried.test(path)) continue;
    if (!ours.has(path)) missing.push(path);
    else if (JSON.stringify(ours.get(path)) !== JSON.stringify(v))
      differ.push(`${path}: ${JSON.stringify(ours.get(path))} ≠ ${JSON.stringify(v)}`);
  }
  return { missing, differ, count: theirs.size };
}

/** The well's fields v5's action lacks, by path (`compare`'s other side): what a well adds beside v5's. */
function extras(command: string, names: Readonly<Record<string, string>>, notCarried: RegExp) {
  const theirs = renamed(fields(v5[command]), names);
  const ours = fields(BuiltInWells[command].params(plugin));
  return [...ours.keys()].filter((path) => !theirs.has(path) && !notCarried.test(path));
}

describe("Home's wells are v5's actions, field by field", () => {
  it("Download structure: DownloadStructure's sources, ids, servers, variants, encodings and options", () => {
    // v5's ids of two sources (the plugin's from before v5's fidelity); its URL source is the Download file well's;
    // the bonds are v5's (the engine's providers)
    const r = compare(
      'data.load-entry',
      { 'source:alphafolddb': 'source:afdb', 'source:modelarchive': 'source:model-archive' },
      /^source:url/,
    );
    expect(r.count).toBeGreaterThan(40);
    expect(r.missing).toEqual([]);
    // the representation's default is the plugin's `config.presets.defaultRepresentation`, v5's the engine's config
    // (unset under the plugin: its first registered preset)
    expect(r.differ.filter((d) => !/\/options\/representation: "auto" ≠ /.test(d))).toEqual([]);
  });

  it("Download density: DownloadDensity's sources, ids, servers, map type and detail", () => {
    // v5's ids and default (PDBe's maps); a URL is the Download file well's
    const r = compare('data.load-volume', {}, /^source:url/);
    expect(r.missing).toEqual([]);
    expect(r.differ).toEqual([]);
  });

  it("Download file: DownloadFile's url, format (its first the default, Zip and Gzip), isBinary and visuals", () => {
    const r = compare('data.load-url', {}, /^$/);
    expect(r.missing).toEqual([]);
    expect(r.differ).toEqual([]);
    const form = BuiltInWells['data.load-url'].params(plugin);
    expect(Object.keys(form)).toEqual(['url', 'format', 'isBinary', 'visuals', 'options']);
    const ours = (form.format as PD.Select<string>).options.map((o) => o[0]);
    const theirs = (v5['data.load-url'].format as PD.Select<string>).options.map((o) => o[0]);
    expect(ours).toEqual(expect.arrayContaining(theirs));
  });

  it("Download: the root's Download transformer (url, label, isBinary, asResponse, decompress); pasted data its own", () => {
    // v5's and Prism's Download well is the `Download` transformer, not pasted data
    const r = compare('data.download', {}, /^$/);
    expect(r.count).toBe(5);
    expect(r.missing).toEqual([]);
    expect(r.differ).toEqual([]);
    const ours = BuiltInWells['data.download'].params(plugin);
    const theirs = v5['data.download'];
    expect(Object.keys(ours)).toEqual(Object.keys(theirs));
    for (const k of Object.keys(theirs)) expect(ours[k].description, k).toBe(theirs[k].description);
    // isBinary shows only while asResponse is off, as v5's
    for (const asResponse of [true, false, undefined])
      expect(ours.isBinary.hideIf?.({ asResponse }), String(asResponse)).toBe(theirs.isBinary.hideIf?.({ asResponse }));
    const titles = plugin.models.loadActions.value.map((a) => [a.command, a.title]);
    expect(titles.filter(([, t]) => t === 'Download')).toEqual([['data.download', 'Download']]);
    expect(titles).toContainEqual(['data.load-data', 'Paste data']);
    // v5's names kept; the descriptions say how the two downloads differ (one opens what it reads, one keeps the bytes)
    const about = (c: string) => plugin.models.loadActions.value.find((a) => a.command === c)!.description;
    expect(about('data.load-url')).toMatch(/^Open a structure/);
    expect(about('data.download')).toMatch(/^Raw text or bytes .* data node/);
  });

  it("Open files: OpenFiles' files, format and visuals", () => {
    const form = fields(BuiltInWells['data.load-files'].params(plugin));
    expect([...form.keys()]).toEqual(expect.arrayContaining(['files', 'options/format', 'options/visuals']));
    expect(form.get('options/format')).toBe('auto');
    expect(form.get('options/visuals')).toBe(true);
    expect(Object.keys(v5['data.load-files'])).toEqual(['files', 'format', 'visuals']);
  });

  it("Load trajectory: LoadTrajectory's source (files by default, or URLs), each part's URL, format and binary", () => {
    // every field, its default too: files first (v5's), each format v5's first of its kind (`auto` an added option)
    const r = compare('data.load-trajectory', {}, /^$/);
    expect(r.missing).toEqual([]);
    expect(r.differ).toEqual([]);
    const form = BuiltInWells['data.load-trajectory'].params(plugin);
    const url = (form.source as PD.Mapped<any>).map('url') as PD.Group<any>;
    const format = url.params.model.params.format as PD.Select<string>;
    expect(format.options.map((o) => o[0])).toContain('auto');
    expect(format.defaultValue).not.toBe('auto');
  });

  it("each well holds v5's defaults and example ids before anything is typed (what the form shows)", () => {
    // the live form's values, not the params' defaults: an optional param's default is never held (the density's empty Id)
    // each with the fields v5's own live form holds at least (an optional param of v5's is not held: Download's url only)
    const cases: [string, Readonly<Record<string, string>>, RegExp, number][] = [
      [
        'data.load-entry',
        { 'source:alphafolddb': 'source:afdb', 'source:modelarchive': 'source:model-archive' },
        /^source:url/,
        4,
      ],
      ['data.load-volume', {}, /^source:url/, 4],
      ['data.load-url', {}, /^$/, 4],
      ['data.load-trajectory', {}, /^$/, 4],
      ['data.download', {}, /^$/, 1],
    ];
    for (const [command, names, notCarried, least] of cases) {
      const r = compare(command, names, notCarried, true);
      expect(r.count, command).toBeGreaterThanOrEqual(least);
      expect(r.missing, command).toEqual([]);
      expect(
        r.differ.filter((d) => !/\/options\/representation: "auto" ≠ /.test(d)),
        command,
      ).toEqual([]);
    }
    // the ids a person sees, v5's examples
    const volume = held(wellForm('data.load-volume'));
    expect(volume.get('source:pdb-xray/provider/id')).toBe('1tqn');
    expect(volume.get('source:pdb-xray-ds/provider/id')).toBe('1tqn');
    expect(volume.get('source:pdb-emd-ds/provider/id')).toBe('emd-8004');
  });
});

describe("each well's params per source, as v5's (a field that makes no sense for the source is not there)", () => {
  // what each well adds beside v5's, by v5's definitions: only the plugin's own options, folded, never a field of
  // another source (Load trajectory's periodic box was a URL under every source, file included)
  const cases: [string, Readonly<Record<string, string>>, RegExp, RegExp | undefined][] = [
    // the structure options the plugin adds (label, hierarchy, assembly, models, visuals) in each source's Options;
    // never the server's choice again (a variant or an encoding is the provider's)
    [
      'data.load-entry',
      { 'source:alphafolddb': 'source:afdb', 'source:modelarchive': 'source:model-archive' },
      /^source:url/,
      /^source:[a-z-]+\/options\/(label|hierarchy|assembly|models|visuals)$/,
    ],
    // the map's read mode in the source's Options; EMDB's files a source of the plugin's (v5 has none)
    ['data.load-volume', {}, /^source:url/, /^source:([a-z-]+\/options\/mode$|emdb\/)/],
    // the structure options of a structure's load (v5's DownloadFile has visuals only)
    ['data.load-url', {}, /^$/, /^options\/(label|type(:|$)|representation|hierarchy|assembly|models)/],
    ['data.load-trajectory', {}, /^$/, undefined],
    ['data.download', {}, /^$/, undefined],
  ];

  it.each(cases)('%s', (command, names, notCarried, own) => {
    const added = extras(command, names, notCarried);
    expect(added.filter((path) => !own?.test(path))).toEqual([]);
  });

  it("Load trajectory's file source takes files of each part's kind (v5's accept), its URL source URLs", () => {
    const form = BuiltInWells['data.load-trajectory'].params(plugin);
    const ours = (form.source as PD.Mapped<any>).map('file') as PD.Group<any>;
    const theirs = (v5['data.load-trajectory'].source as PD.Mapped<any>).map('file') as PD.Group<any>;
    const accept = (p: PD.Any) => new Set(((p as PD.FileParam).accept ?? '').split(',').filter(Boolean));
    for (const part of ['model', 'coordinates']) {
      expect(ours.params[part].type, part).toBe('file');
      expect(
        [...accept(theirs.params[part])].filter((e) => !accept(ours.params[part]).has(e)),
        part,
      ).toEqual([]);
      expect(accept(ours.params[part]).size, part).toBeGreaterThan(0);
    }
    const url = (form.source as PD.Mapped<any>).map('url') as PD.Group<any>;
    for (const part of ['model', 'coordinates']) expect(url.params[part].params.url.type, part).toBe('url');
    // no field beside the source (v5's has none): the periodic box is Open files' (an .xsc opened after the trajectory)
    expect(Object.keys(form)).toEqual(['source']);
  });
});
