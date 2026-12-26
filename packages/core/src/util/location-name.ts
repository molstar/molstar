/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 */

import { oneLine } from './line-of-words.js';

const decoded = (text: string) => {
  try {
    // (`%0A` is no part of a name in words)
    return decodeURIComponent(text).replace(/[\p{Cc}\u2028\u2029]+/gu, ' ');
  } catch {
    return text;
  }
};

/** Decoded to its end: an address in another's query is encoded once more, and `%253F` hides a query from one pass. */
function whole(text: string): string {
  for (let i = 0; i < 8; i++) {
    const next = decoded(text);
    if (next === text) break;
    text = next;
  }
  return text;
}

/**
 * The parameters that name a file or an entry, those of the servers a viewer asks (RCSB, PDBe, AlphaFold DB, PubChem, the
 * model and the volume server). Any other may be anybody's secret (`code`, `ticket`, a server's own word).
 */
const Naming =
  /^(?:ids?|(?:pdb|emdb|entry|structure|model|assembly|chain|comp|ligand)(?:[-_]?(?:ids?|name))?|(?:cid|ccd|uniprot|acc|accession)s?|file(?:[-_]?name)?|name|format|encoding|detail|record_type|data_source|db)$/i;

/** Whether the last part of a path names no file (`get`, `v2`, `download.php`): its query says which one it is. */
const saysNothing = (part: string) => /^v?\d{0,2}$|\.(?:php\d?|aspx?|jsp|cgi)$/i.test(part) || !/[.\d]/.test(part);

/**
 * An address's query in words where the path does not name the file (`/get?id=1cbs`): what of it does, by the parameters
 * known to (`Naming`), short plain values, at most 3; the rest as "…". None of a query, or where the path does: nothing.
 */
export function queryInWords(path: string, search: string): string {
  const all = search
    .replace(/^\?|#.*$/g, '')
    .split('&')
    .filter(Boolean);
  if (!all.length || !saysNothing(whole(path.split('/').pop() ?? ''))) return '';
  const said = all
    .filter((p) => {
      const at = p.indexOf('=');
      return Naming.test(p.slice(0, Math.max(at, 0))) && /^[\w.-]{1,20}$/.test(p.slice(at + 1));
    })
    .slice(0, 3);
  return [...said, ...(said.length < all.length ? ['…'] : [])].join('&');
}

/** The longest name given: a label's, never a page of text. */
const MaxName = 120;

/**
 * An address in words, for a label or a message: its file's name, else its host, else "File"; "pasted data" for a
 * `data:` one. With what of its query says which file, where the path does not (`get?id=1cbs`; `queryInWords`). Never its
 * credentials, the rest of its query or its fragment, nor those of an address inside it (a proxy's), however often
 * encoded, nor a parameter in its path (`x.cif;jsessionid=…`, `x.cif&token=…`, `x.cif/token=…`). One line of at most 120
 * characters, nothing unseen in it (a mark that turns the letters after it).
 */
export function locationName(location: string): string {
  return oneLine(nameOf(location), MaxName) || 'File';
}

function nameOf(location: string): string {
  // cleaned as the URL parser reads it
  const s = location.replace(/[\t\n\r]/g, '').trim();
  if (/^data:/i.test(s)) return 'pasted data';
  if (/^blob:/i.test(s)) return 'File';
  let path: string;
  let host = '';
  let search = '';
  if (/^[a-z][a-z0-9+.-]*:/i.test(s) || /^[\\/]{2}/.test(s)) {
    try {
      const url = new URL(s, 'https://base.invalid/');
      path = url.pathname;
      host = url.host;
      search = url.search;
    } catch {
      return 'File';
    }
  } else {
    path = s.replace(/[?#].*$/, '');
    search = s.slice(path.length);
  }
  const parts = path.split('/').filter(Boolean);
  let last = '';
  while (!last && parts.length) {
    const part = whole(parts.pop()!);
    if (/[/?#]/.test(part)) {
      const inner = nameOf(part);
      return inner === 'File' ? host || inner : inner;
    }
    // (`token=…` alone is no name: what is before it is)
    last = part.replace(/(?:^|[;&])[\w.-]+=.*$/, '');
  }
  // (`user:password@host`, whatever part of the address it was read as)
  if (last.includes('@') && (last.includes(':') || !host)) return host || 'File';
  // (`a.test/?…` without its scheme, said once already: a host reads as a folder)
  const query = queryInWords(host || !path.endsWith('/') ? last : '', search);
  if (last) return query ? `${last}${path.endsWith('/') ? '/' : ''}?${query}` : last;
  return host ? (query ? `${host}/?${query}` : host) : 'File';
}
