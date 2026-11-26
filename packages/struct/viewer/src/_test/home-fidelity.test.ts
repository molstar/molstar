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
import { BuiltInWells } from '../views/home/home-forms.js';

// Home's wells against v5's actions (viewer › Home › Fidelity): every v5 field's path and default, field by field, over
// the same engine. A v5 source id the plugin names otherwise is renamed; what is not carried is named, with why.

let plugin: StructPlugin;
let v5: Record<string, PD.Params>;
beforeAll(async () => {
  plugin = await testStructPlugin({ features: DefaultStructPluginSpec().features, replace: true });
  v5 = await v5LoadActionParams(plugin);
});
afterAll(async () => {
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
function compare(command: string, names: Readonly<Record<string, string>>, notCarried: RegExp) {
  const theirs = renamed(fields(v5[command]), names);
  const ours = fields(BuiltInWells[command].params(plugin));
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
});
