/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

// A docs page as plain Markdown (`/docs/<page>.md`, for who reads with no browser: `llms.txt` lists them): the code an
// `.mdx` page quotes from elsewhere is put in, as `ExampleCode` and `ReadmeCode` show it.

/** An example's file as a page shows it: without its header comments. */
export const exampleText = (source: string) =>
  source.replace(/^(\s*\/\*\*[\s\S]*?(@author|@jsxImportSource)[\s\S]*?\*\/)+\s*/, '');

/** The readmes a page quotes, by package, from the repository's root: each one's code is checked by its package's tests. */
const Readmes: Readonly<Record<string, string>> = {
  molstar: 'distributions/molstar/README.md',
  '@molstar/mvs-stories': 'packages/struct/mvs/stories/README.md',
};

export function readmeFile(name: string): string {
  const file = Object.hasOwn(Readmes, name) ? Readmes[name] : undefined;
  if (!file) throw new Error(`No readme of "${name}" to quote: one of ${Object.keys(Readmes).join(', ')}`);
  return file;
}

/** The block of a readme's code in `language` that has `has` in it. */
export function readmeBlock(readme: string, language: string, has: string): string {
  const all = [...readme.matchAll(new RegExp(`\`\`\`${language}\\n([^]*?)\`\`\``, 'g'))].map((m) => m[1]);
  const found = all.find((code) => code.includes(has));
  if (!found) throw new Error(`The readme has no ${language} block with "${has}"`);
  return found;
}

const fenced = (language: string, code: string) => `\`\`\`${language}\n${code.trimEnd()}\n\`\`\``;

/** @param read an example's file, by what it is imported as; @param readme a package's, by its name. */
export function pageText(body: string, read: (file: string) => string, readme: (of: string) => string): string {
  const values = new Map<string, string>();
  // (code blocks are left as they are: they have imports of their own)
  const parts = body.split(/(^```[^]*?^```$)/m);
  const prose = (text: string) =>
    text
      .replace(/^import (\w+) from '([^']+)\?raw';\n/gm, (_, name, file) => {
        values.set(name, read(file));
        return '';
      })
      .replace(/^import \w+ from '[^']+';\n/gm, '')
      // a piece of a file: from a text in it to another
      .replace(
        /^export const (\w+) = (\w+)\.slice\(\2\.indexOf\('(.+?)'\), \2\.indexOf\('(.+?)'\)\);\n/gm,
        (_, name, of, from, to) => {
          const file = values.get(of) ?? '';
          const [start, end] = [file.indexOf(from), file.indexOf(to)];
          if (start < 0 || end < start) throw new Error(`No "${from}" and then "${to}" in ${of}`);
          values.set(name, file.slice(start, end));
          return '';
        },
      )
      .replace(/^<ExampleCode source=\{(\w+)\} name="([^"]+)" \/>$/gm, (_, source, name) => {
        const code = values.get(source);
        if (code === undefined) throw new Error(`No imported file ${source}`);
        return `\`${name}\`:\n\n${fenced(name.split('.').pop()!, exampleText(code))}`;
      })
      .replace(/^<ReadmeCode of="([^"]+)" language="(\w+)" has="([^"]+)" \/>$/gm, (_, of, language, has) =>
        fenced(language, readmeBlock(readme(of), language, has)),
      )
      .replace(/^:::(\w+)(?:\[(.+)\])?$/gm, (_, kind, title) => `**${title ?? kind}**:`)
      .replace(/^:::$|^<!-- prettier-ignore-\w+ -->$/gm, '');
  const text = parts.map((part, i) => (i % 2 ? part : prose(part))).join('');
  const left = /^(?:<[A-Z]\w+.*|(?:import|export) .+)$/m.exec(text.replace(/^```[^]*?^```$/gm, ''));
  if (left) throw new Error(`Not plain Markdown: ${left[0]}`);
  return `${text.replace(/\n{3,}/g, '\n\n').trim()}\n`;
}
