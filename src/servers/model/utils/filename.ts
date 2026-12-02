/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sebastian Bittrich <sebastian.m.bittrich@gmail.com>
 */

/** A USTAR header holds a name of at most 100 bytes (and a prefix the names here never need: they have no `/`). */
const MaxTarEntryNameLength = 100;

/**
 * A name for a file in a tar archive, from a client's or a data block's name: only `A-Z a-z 0-9 . _ -` (no
 * directories, nothing a file system or the USTAR header rejects), no leading dot, at most 100 characters with the
 * extension kept, and ending in `.<extension>`.
 */
export function tarEntryName(name: string, extension: string) {
    let base = name.replace(/[^A-Za-z0-9._-]/g, '_');
    const ext = '.' + extension.toLowerCase();
    if (base.toLowerCase().endsWith(ext)) base = base.slice(0, -ext.length);
    base = base.replace(/^\.+/, '') || 'result';
    return truncateBase(base, ext, MaxTarEntryNameLength);
}

function truncateBase(base: string, ext: string, maxLength: number) {
    return base.slice(0, Math.max(1, maxLength - ext.length)) + ext;
}

/**
 * `name` if `used` has no name equal to it but for case (archives get extracted on case-insensitive file systems),
 * else `name` with `_2`, `_3`... before its extension; adds the result to `used`.
 */
export function uniqueName(name: string, used: Set<string>) {
    let ret = name;
    if (used.has(ret.toLowerCase())) {
        const dot = name.lastIndexOf('.');
        const base = dot > 0 ? name.slice(0, dot) : name;
        const ext = dot > 0 ? name.slice(dot) : '';
        for (let i = 2; used.has(ret.toLowerCase()); i++) {
            const suffix = `_${i}`;
            ret = base.slice(0, Math.max(1, MaxTarEntryNameLength - ext.length - suffix.length)) + suffix + ext;
        }
    }
    used.add(ret.toLowerCase());
    return ret;
}

/**
 * The file name in a `Content-Disposition` header: printable ASCII without `"` and `\`. Anything else would end the
 * quoted string, or make Node refuse the header (and the response) altogether.
 */
export function contentDispositionFilename(name: string) {
    return name.replace(/[^\x20-\x7e]|["\\]/g, '_');
}
