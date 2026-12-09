/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { readdirSync, readFileSync, statSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { describe, expect, it } from 'vitest';
import { CborCodec, CborIssues } from '../../codecs/cbor/index.js';
import { fromJson, JsonCodec, parseJson, printJson } from '../../codecs/json/index.js';
import { MsgPackIssues } from '../../codecs/msgpack/index.js';
import { parseSexpr, printSexpr } from '../../codecs/sexpr/index.js';
import { DefIssues } from '../../def/index.js';
import { PatchIssues } from '../../patch.js';
import { dataFormsOf, LanguageIssues, normalize, SchemaIssues } from '../../schema/index.js';
import { hashNode, type Node, TreeIssues } from '../../tree/index.js';
import { type Codec, CodecIssues, ConformanceLanguage, checkCodec, conformanceTrees } from '../index.js';

describe('repr/codec: the conformance suite', () => {
  it('finds a codec that loses data, or does not decode what it encodes', () => {
    const dropsCustom: Codec<string> = {
      ...JsonCodec,
      encode: (node) => printJson(strip(node)),
    };
    expect(checkCodec(dropsCustom)).toEqual([
      'ids, custom data and extension kinds: the decoded tree is not the tree',
      'dotted namespaces: kinds, extension keys and remark types: the decoded tree is not the tree',
      'operator forms, read with no language: the decoded tree is not the tree',
      'columns outside declared params: custom data, an any param, a NaN with a payload and a sign bit: the decoded tree is not the tree',
      'the atom objects at every value position: the decoded tree is not the tree',
      'remarks at every anchor and place: the decoded tree is not the tree',
      'one object at a declared and an untyped place: the decoded tree is not the tree',
    ]);
    // one that drops remarks: held to them by default, not when said to skip them
    const dropsRemarks: Codec<string> = {
      ...JsonCodec,
      decode: (text) => fromJson(JSON.parse(text, (k, v) => (k === 'remarks' ? undefined : v))),
    };
    expect(checkCodec(dropsRemarks)).toEqual([
      'dotted namespaces: kinds, extension keys and remark types: the decoded tree is not the tree',
      'dotted namespaces: kinds, extension keys and remark types: encoding is not deterministic',
      'remarks at every anchor and place: the decoded tree is not the tree',
      'remarks at every anchor and place: encoding is not deterministic',
    ]);
    expect(checkCodec(dropsRemarks, { remarks: false })).toEqual([]);
    const refuses: Codec<string> = { ...JsonCodec, decode: () => parseJson('{') };
    expect(checkCodec(refuses)).toHaveLength(conformanceTrees().length);
    const throws: Codec<string> = {
      ...JsonCodec,
      encode: () => {
        throw new Error('no');
      },
    };
    expect(checkCodec(throws)[0]).toMatch(/encode threw/);
  });

  it('finds a binary codec whose columns are copies, not views of its input, when held to views', () => {
    const copies: Codec<Uint8Array> = { ...CborCodec, decode: (data, o) => CborCodec.decode(data.slice(), o) };
    expect(checkCodec(copies)).toEqual([]);
    const failures = checkCodec(copies, { views: true });
    const odd = failures.filter((f) => f.startsWith('a column of every element type'));
    // every column of the case but the category, whose codes the tree owns
    expect(odd.map((f) => f.slice(f.indexOf(' at ') + 4))).toEqual(
      [1, 3, 5, 7, 9, 11, 13, 15].map((i) => `/params/any/${i} is a copy, not a view of the input`),
    );
    // a float column holding a NaN is never asked to be a view
    expect(failures.some((f) => f.includes('/params/f32'))).toBe(false);
  });

  it('JSON and the printing carry the same tree', () => {
    for (const { node } of conformanceTrees()) {
      const json = parseJson(printJson(node)).node!;
      // the language's data forms (a definition's hole among them) tell the printing's reader its forms
      const sexpr = parseSexpr(printSexpr(node), { dataForms: dataFormsOf([ConformanceLanguage]) }).node!;
      expect(hashNode(normalize(ConformanceLanguage, json))).toBe(hashNode(normalize(ConformanceLanguage, sexpr)));
    }
  });
});

function strip(node: Node): Node {
  const { custom: _, ...rest } = node;
  return rest.children ? { ...rest, children: rest.children.map(strip) } : rest;
}

describe('repr: issue codes', () => {
  it('every code a source uses is cataloged, with its severity', () => {
    const catalogs = [
      TreeIssues,
      SchemaIssues,
      LanguageIssues,
      CodecIssues,
      PatchIssues,
      DefIssues,
      MsgPackIssues,
      CborIssues,
    ];
    const known = new Set(catalogs.flatMap((c) => Object.keys(c.codes)));
    for (const c of catalogs)
      for (const info of Object.values(c.codes)) expect(info.severity).toMatch(/^(error|warning|info)$/);
    const root = fileURLToPath(new URL('../../', import.meta.url));
    const used = new Set<string>();
    const walk = (dir: string) => {
      for (const name of readdirSync(dir)) {
        const path = join(dir, name);
        if (statSync(path).isDirectory()) {
          if (name !== '_test' && name !== '_spec') walk(path);
        } else if (name.endsWith('.ts')) {
          for (const m of readFileSync(path, 'utf8').matchAll(/'(repr\.[a-z_.]*[a-z_])'/g)) used.add(m[1]);
        }
      }
    };
    walk(root);
    const namespaces = new Set(catalogs.map((c) => c.namespace));
    const missing = [...used].filter((code) => !known.has(code) && !namespaces.has(code));
    expect(missing).toEqual([]);
    expect(used.size).toBeGreaterThan(40);
  });
});
