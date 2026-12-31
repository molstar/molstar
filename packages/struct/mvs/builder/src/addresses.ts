/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { mapCustomUrls } from '@molstar/mvs-builder/custom-urls';
import type { MVSData } from '@molstar/mvs-builder/mvs-data';

/** A file that a document reads. */
export interface DocumentAddress {
  /** As the document has it. */
  readonly address: string;
  /** What names it: a node of the scene (a structure, a map), a picture of a text, a sound. */
  readonly by: 'node' | 'picture' | 'sound';
  /** The key of the first snapshot that does, else its number from 1; none in a document of one state. */
  readonly step?: string | number;
}

interface AnyNode {
  readonly params?: Readonly<Record<string, unknown>> | null;
  readonly custom?: Readonly<Record<string, unknown>> | null;
  readonly children?: readonly AnyNode[] | null;
}

/**
 * Every file a document reads, each address once: of its nodes, the pictures and sounds of its texts, the commands a
 * snapshot runs as it loads and a shape runs when pressed. Nothing is read. Not here: what is in the document itself
 * (`data:`), the pages its texts link to, and what a file that it reads names in turn.
 */
export function documentAddresses(data: MVSData): DocumentAddress[] {
  const found = new Map<string, DocumentAddress>();
  let step: DocumentAddress['step'];
  const add = (by: DocumentAddress['by'], value: unknown) => {
    const address = typeof value === 'string' ? value.trim() : '';
    if (address && !/^data:/i.test(address) && !found.has(address))
      found.set(address, { address, by, ...(step === undefined ? {} : { step }) });
  };
  const visit = ({ params, custom, children }: AnyNode) => {
    add('node', params?.url);
    add('node', params?.uri);
    mapCustomUrls(custom ?? undefined, (url) => {
      add('node', url);
      return url;
    });
    for (const key of ['molstar_on_load_markdown_commands', 'molstar_markdown_commands']) {
      const commands = custom?.[key];
      if (commands && typeof commands === 'object')
        for (const sound of soundsOf(new Map(Object.entries(commands)))) add('sound', sound);
    }
    for (const child of children ?? []) visit(child);
  };
  const told = (metadata: { description?: string; description_format?: string } | undefined) => {
    if (typeof metadata?.description !== 'string' || metadata.description_format === 'plaintext') return;
    for (const { address, by } of textAddresses(metadata.description)) add(by, address);
  };
  told(data.metadata);
  if (data.kind === 'multiple')
    data.snapshots.forEach((s, i) => {
      step = s.metadata?.key ?? i + 1;
      told(s.metadata);
      visit(s.root as AnyNode);
      if (s.animation) visit(s.animation as AnyNode);
    });
  else visit(data.root as AnyNode);
  return [...found.values()];
}

/** What the commands of a link, or of a scene as it loads, play: `play-audio=…`, `toggle-audio=…`, `cmd=audio.play&src=…`. */
export function soundsOf(args: ReadonlyMap<string, unknown>): unknown[] {
  const isCommand = String(args.get('cmd') ?? '').startsWith('audio.');
  return [args.get('play-audio'), args.get('toggle-audio'), isCommand ? args.get('src') : undefined];
}

/** The pictures (`![alt](address)`) and sounds (`[words](!play-audio=address)`) of a Markdown text, in one pass. */
export function textAddresses(text: string): { address: string; by: 'picture' | 'sound' }[] {
  const out: { address: string; by: 'picture' | 'sound' }[] = [];
  let isPicture = false;
  // (what is written as code is only shown)
  for (const { 0: mark, index } of text.matchAll(/`[^`]*`|!\[|\]\(|\]/g)) {
    if (mark === '![') isPicture = true;
    else if (mark[0] === ']') {
      const target = mark === '](' ? destination(text, index + 2) : undefined;
      // (a picture that starts with `!` is one of the viewer's own)
      if (target?.startsWith('!')) {
        if (!isPicture)
          for (const s of soundsOf(argsOf(target.slice(1)))) if (s) out.push({ address: String(s), by: 'sound' });
      } else if (target && isPicture) out.push({ address: target, by: 'picture' });
      isPicture = false;
    }
  }
  return out;
}

/** Up to the `)` that ends a link's target: no spaces in it, its own parentheses in pairs. */
function destination(text: string, from: number): string | undefined {
  let depth = 0;
  // (`]((((…`, many times over, is looked through once each)
  for (let i = from; i < text.length && depth <= 4; i++) {
    const c = text[i];
    if (c === '(') depth++;
    else if (c === ')' && !depth--) return text.slice(from, i);
    else if (/\s/.test(c)) return undefined;
  }
  return undefined;
}

/** `a=1&b=2`, decoded; a part encoded whole (`play-audio%3Dhttps%3A…`) too, as the viewer reads it. */
function argsOf(text: string): Map<string, string> {
  const args = new Map<string, string>();
  for (const part of text.split('&')) {
    try {
      const whole = part.includes('=') ? part : decodeURIComponent(part);
      const at = whole.indexOf('=');
      const [name, value] = at < 0 ? [whole, ''] : [whole.slice(0, at), whole.slice(at + 1)];
      args.set(name, whole === part ? decodeURIComponent(value) : value);
    } catch {
      // (a malformed escape: the viewer runs none of it)
    }
  }
  return args;
}
