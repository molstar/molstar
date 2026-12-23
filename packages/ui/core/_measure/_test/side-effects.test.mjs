/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// The modules a bundler must keep though nothing imports a name of theirs (styles §9): what `sideEffects` of the
// package's `package.json` says, against what the sources do. Then a page as a bundler builds it.

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import ts from '@typescript/typescript6';
import { build } from 'esbuild';
import { describe, expect, it } from 'vitest';

const root = path.join(path.dirname(fileURLToPath(import.meta.url)), '../..');
const { sideEffects } = JSON.parse(fs.readFileSync(path.join(root, 'package.json'), 'utf8'));

/** Not in the published package, nor a page's. */
const Apart = /(?:^|\/)(?:_test|_stories|testing)\//;

/** What a module does as it loads that only its own exports need: with none of them used, a page loses nothing. */
const OwnUse = {
  'components/icon/icon.ts': "reserves the set's names, for the `Icon` beside it",
  'dom/announce.ts': 'a test setup drops its words',
  'dom/watch.ts': 'the frame lane runs what its watches mark',
};

/** What a module does as it loads: its statements that run, and, for one that exports nothing, its bare imports. */
function effectsOf(file, text) {
  const kind = file.endsWith('x') ? ts.ScriptKind.TSX : ts.ScriptKind.TS;
  const source = ts.createSourceFile(file, text, ts.ScriptTarget.Latest, true, kind);
  const exported = source.statements.some(
    (s) =>
      ts.isExportDeclaration(s) ||
      ts.isExportAssignment(s) ||
      (ts.canHaveModifiers(s) && ts.getModifiers(s)?.some((m) => m.kind === ts.SyntaxKind.ExportKeyword)),
  );
  const registers = (node) => {
    if (ts.isFunctionLike(node)) return false;
    if (ts.isCallExpression(node) && /(?:^|\.)define[A-Z]?\w*$/.test(node.expression.getText(source))) return true;
    return !!ts.forEachChild(node, registers);
  };
  const runs = (s) => {
    if (ts.isImportDeclaration(s)) return !s.importClause && !exported;
    if (ts.isImportEqualsDeclaration(s) || ts.isExportDeclaration(s) || ts.isExportAssignment(s)) return false;
    if (ts.isFunctionDeclaration(s) || ts.isInterfaceDeclaration(s) || ts.isTypeAliasDeclaration(s)) return false;
    if (ts.isVariableStatement(s) || ts.isClassDeclaration(s) || ts.isEnumDeclaration(s)) return registers(s);
    return !ts.isModuleDeclaration(s) && !ts.isEmptyStatement(s);
  };
  return source.statements.filter(runs).map((s) => s.getText(source).slice(0, 60));
}

const sources = fs
  .readdirSync(path.join(root, 'src'), { recursive: true })
  .map((f) => f.split(path.sep).join('/'))
  .filter((f) => /\.tsx?$/.test(f) && !Apart.test(f));
const loading = sources.filter((f) => effectsOf(f, fs.readFileSync(path.join(root, 'src', f), 'utf8')).length);

const names = (file) => sideEffects.some((p) => path.matchesGlob(file, p.replace(/^\.\//, '')));

describe('`sideEffects` (styles §9)', () => {
  it('names every module that registers something as it loads, as a source and as it is built', () => {
    expect(loading.filter((f) => f.includes('/_generated/')).length).toBeGreaterThan(50);
    const missing = loading
      .filter((f) => !(f in OwnUse))
      .flatMap((f) => [`src/${f}`, `lib/${f.replace(/\.tsx?$/, '.js')}`])
      .filter((f) => !names(f));
    expect(missing).toEqual([]);
  });

  it('names no module that registers nothing, and no exception that is over', () => {
    expect(sources.filter((f) => names(`src/${f}`) && !loading.includes(f))).toEqual([]);
    expect(Object.keys(OwnUse).filter((f) => !loading.includes(f))).toEqual([]);
  });

  it('reads what registers in every way it is written', () => {
    const reads = (text) => effectsOf('x.ts', text).length > 0;
    expect(reads("import { defineStyles } from './registry.js';\ndefineStyles('a', 'b');")).toBe(true);
    expect(reads("import './x.css.js';")).toBe(true);
    expect(reads("if (!customElements.get('a')) customElements.define('a', class {});")).toBe(true);
    expect(reads("export const A = defineElement('a', {});")).toBe(true);
    expect(reads('export class A { static { customElements.define("a", A); } }')).toBe(true);
    expect(reads('export function a() { defineElements([]); }\nexport const b = () => defineStyles("a", "b");')).toBe(
      false,
    );
  });
});

/** A page of `code`, bundled: its text and the sources of the package in it. */
async function page(code) {
  const r = await build({
    stdin: { contents: code, resolveDir: root, loader: 'ts' },
    bundle: true,
    minify: true,
    format: 'esm',
    platform: 'browser',
    conditions: ['molstar-src'],
    write: false,
    metafile: true,
    logLevel: 'error',
    absWorkingDir: root,
  });
  const [out] = Object.values(r.metafile.outputs);
  return {
    text: r.outputFiles[0].text,
    modules: Object.entries(out.inputs)
      .filter(([, v]) => v.bytesInOutput > 0)
      .map(([f]) => f),
  };
}

describe('a page a bundler builds', () => {
  it('has the styles of what it uses, the base ones with an element of the UI', async () => {
    const { text, modules } = await page(`
      import { UiElement } from '@molstar/ui/elements/ui-element';
      import { Caption } from '@molstar/ui/components/caption/caption';
      console.log(UiElement, Caption);`);
    expect(modules).toEqual(
      expect.arrayContaining([
        'src/styles/_generated/reset.css.ts',
        'src/styles/_generated/foundations.css.ts',
        'src/components/caption/_generated/caption.module.css.ts',
      ]),
    );
    expect(text).toContain('--msui-icon');
  });

  it('holds nothing of an import it does not use', async () => {
    const { text } = await page(`
      import { Tree } from '@molstar/ui/components/tree/tree';
      import { Icon } from '@molstar/ui/components/icon/icon';
      import { CommandManager } from '@molstar/ui/commands/manager';
      import { UiElement } from '@molstar/ui/elements/ui-element';
      console.log(1);`);
    expect(text.trim()).toBe('console.log(1);');
  });

  it('with one icon has that one, not the set', async () => {
    const { modules } = await page(`
      import { Glyph } from '@molstar/ui/components/icon/glyph';
      import { lucideEye } from '@molstar/ui/components/icon/lucide/eye';
      console.log(Glyph({ glyph: lucideEye }));`);
    expect(modules).toContain('src/components/icon/_generated/lucide/eye.ts');
    expect(modules.filter((f) => /\/lucide(?:\.ts|\/)/.test(f))).toHaveLength(1);
  });

  it('with commands loads neither the params library nor the look', async () => {
    const { modules } = await page(`
      import { CommandManager } from '@molstar/ui/commands/manager';
      console.log(CommandManager);`);
    expect(
      modules.filter((f) => /param-definition|linear-algebra|util\/(?:assets|zip|color)|\.css\.ts/.test(f)),
    ).toEqual([]);
  });
});
