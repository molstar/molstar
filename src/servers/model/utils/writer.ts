/**
 * Copyright (c) 2020-2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author David Sehnal <david.sehnal@gmail.com>
 * @author Sebastian Bittrich <sebastian.m.bittrich@gmail.com>
 */

import * as express from 'express';
import * as fs from 'fs';
import * as path from 'path';
import { makeDir } from '../../../mol-util/make-dir';
import { encodeTarHeader, END_OF_TAR } from './tar';
import { contentDispositionFilename } from './filename';
import * as zlib from 'zlib';

export interface ResultWriter {
    /** Starts a file of `size` bytes in an archive (tarball writers only). */
    beginEntry(name: string, size: number): void,
    endEntry(): void,
    writeBinary(data: Uint8Array): boolean,
    writeString(data: string): boolean,
    end(): void,
    /** True when nobody receives the result anymore (the client disconnected): the job is skipped or stopped. */
    isCancelled?(): boolean
}

/** Tracks whether the client left before the response was complete. */
function trackCancellation(res: express.Response) {
    let closed = false;
    res.on('close', () => {
        if (!res.writableFinished) closed = true;
    });
    return {
        get cancelled() {
            if (closed) return true;
            // the client's hang-up is read (`readableEnded`) in the I/O phase, a turn or more before `close` is emitted
            const socket = res.socket;
            return !!socket && (socket.destroyed || socket.readableEnded);
        },
    };
}

export interface WebResutlWriter extends ResultWriter {
    doError(code?: number, message?: string): void
}

/** A tar entry's header; throws for a name the header cannot hold (non-ASCII, or over 100 bytes without a `/`). */
function tarEntryHeader(name: string, size: number) {
    const header = encodeTarHeader({ name, size });
    if (!header) throw new Error(`'${name}' cannot be the name of a tar entry.`);
    return header;
}

/** The zeros that fill an entry's data up to a 512-byte block (`%`, not `& 511`: sizes may exceed 32 bits). */
function tarEntryPadding(size: number) {
    const rest = size % 512;
    return rest ? END_OF_TAR.subarray(0, 512 - rest) : undefined;
}

export class SimpleResponseResultWriter implements WebResutlWriter {
    private ended = false;
    private headerWritten = false;
    private connection = trackCancellation(this.res);

    isCancelled() {
        return this.connection.cancelled;
    }

    beginEntry(name: string) {
        throw new Error('Not supported');
    }

    endEntry() {
        throw new Error('Not supported');
    }

    doError(code = 404, message = 'Not Found.') {
        if (!this.headerWritten) {
            this.headerWritten = true;
            this.res.status(code).send(message);
        }
        this.end();
    }

    private writeHeader() {
        if (this.headerWritten) return;
        this.headerWritten = true;

        this.res.writeHead(200, {
            // TODO there seems to be a bug in swagger-ui - front-end will freeze for cif delivered as text/plain (forcing binary is a hack to circumvent this)
            'Content-Type': this.isBinary ? 'application/octet-stream' : 'text/plain; charset=utf-8',
            'Access-Control-Allow-Origin': '*',
            'Access-Control-Allow-Headers': 'X-Requested-With',
            'Content-Disposition': `${this.isDownload ? 'attachment' : 'inline'}; filename="${contentDispositionFilename(this.fn)}"`
        });
    }

    // Written right away: what the client has not taken yet waits in the response's (or the compression's) buffers,
    // as array buffers. Holding the encoder's string chunks until the client takes them was measured (35 entries, 8
    // concurrent clients): array buffers -460 MB at the peak, but the heap +170 MB, and slow clients would add their
    // whole responses to the heap, the memory `--max-old-space-size` limits.
    writeBinary(data: Uint8Array) {
        this.writeHeader();
        return this.res.write(Buffer.from(data.buffer, data.byteOffset, data.byteLength));
    }

    writeString(data: string) {
        this.writeHeader();
        return this.res.write(data);
    }

    end() {
        if (this.ended) return;
        this.res.end();
        this.ended = true;
    }

    constructor(private fn: string, private res: express.Response, private isBinary: boolean, private isDownload: boolean) {

    }
}

/**
 * A tar.gz archive, one entry per query. The 200 goes out with the first entry: an error before it is answered with its
 * status, an error after it aborts the response, so that the client sees a failed download and not an archive that
 * merely lacks the rest (errors of a single query are its entry's error data block, not errors of the writer).
 */
export class TarballResponseResultWriter implements WebResutlWriter {
    /** `idle`: nothing sent; `streaming`: the 200 sent and entries going out; `done`: ended, answered or aborted. */
    private state: 'idle' | 'streaming' | 'done' = 'idle';
    private stream: zlib.Gzip | undefined = void 0;
    private entrySize = 0;
    private inEntry = false;
    private connection = trackCancellation(this.res);

    isCancelled() {
        return this.connection.cancelled;
    }


    beginEntry(name: string, size: number) {
        const header = tarEntryHeader(name, size);
        this.start();
        if (this.state !== 'streaming') return;
        this.entrySize = size;
        this.inEntry = true;
        this.stream!.write(header);
    }

    endEntry() {
        if (this.state !== 'streaming') return;
        const padding = tarEntryPadding(this.entrySize);
        if (padding) this.stream!.write(padding);
        this.inEntry = false;
    }

    doError(code = 404, message = 'Not Found.') {
        if (this.state === 'idle') {
            this.state = 'done';
            this.res.status(code).send(message);
            return;
        }
        if (this.state === 'streaming') {
            this.state = 'done';
            // the archive cannot say so: without its end the client sees a failed download
            this.stream!.destroy();
            this.res.destroy();
        }
    }

    private start() {
        if (this.state !== 'idle') return;
        this.state = 'streaming';

        // created here: an error answer or a skipped job needs no gzip stream (and its native memory)
        const stream = zlib.createGzip({ level: 6, memLevel: 9, chunkSize: 16 * 16384 });
        this.stream = stream;
        this.res.writeHead(200, {
            'Content-Type': 'application/tar+gzip',
            'Access-Control-Allow-Origin': '*',
            'Access-Control-Allow-Headers': 'X-Requested-With',
            'Content-Disposition': `attachment; filename="${contentDispositionFilename(this.fn)}"`,
        });
        stream.pipe(this.res, { end: true });
        // gone clients leave the gzip stream unpiped and unfinished: free its native memory now, not at GC
        this.res.on('close', () => {
            if (!this.res.writableFinished) stream.destroy();
        });
    }

    // Written right away, as `SimpleResponseResultWriter` does (see there): waiting for a slow client between entries
    // would hold one of the few job slots for as long as the client takes.
    writeBinary(data: Uint8Array) {
        if (this.state !== 'streaming') return false;
        return !!this.stream!.write(Buffer.from(data.buffer, data.byteOffset, data.byteLength));
    }

    writeString(data: string) {
        if (this.state !== 'streaming') return false;
        return !!this.stream!.write(data);
    }

    end() {
        if (this.state === 'done') return;
        if (this.state === 'idle' && this.connection.cancelled) {
            this.state = 'done';
            this.res.end();
            return;
        }
        if (this.inEntry) {
            // ended inside an entry: its size is in the header already, the archive would be corrupt
            this.doError(500);
            return;
        }
        // no entries yet (all of them skipped): still an archive, an empty one
        this.start();
        this.state = 'done';
        this.stream!.write(END_OF_TAR);
        this.stream!.end();
    }

    constructor(private fn: string, private res: express.Response) {
    }
}

export class FileResultWriter implements ResultWriter {
    private file: fs.WriteStream | undefined = void 0;
    private ended = false;
    private opened = false;

    beginEntry(name: string) {
        throw new Error('Not supported');
    }

    endEntry() {
        throw new Error('Not supported');
    }

    open() {
        if (this.opened) return;
        makeDir(path.dirname(this.fn));
        this.file = fs.createWriteStream(this.fn);
        this.opened = true;
    }

    writeBinary(data: Uint8Array) {
        this.open();
        this.file?.write(Buffer.from(data.buffer, data.byteOffset, data.byteLength));
        return true;
    }

    writeString(data: string) {
        this.open();
        this.file?.write(data);
        return true;
    }

    end() {
        if (!this.opened || this.ended) return;
        this.file?.end();
        this.ended = true;
    }

    constructor(private fn: string) {

    }
}

export class TarballFileResultWriter implements ResultWriter {
    private file: fs.WriteStream | undefined = void 0;
    private ended = false;
    private opened = false;
    private stream = zlib.createGzip({ level: this.gzipLevel, memLevel: 9, chunkSize: 16 * 16384 });
    private entrySize = 0;

    beginEntry(name: string, size: number) {
        const header = tarEntryHeader(name, size);
        this.open();
        this.entrySize = size;
        this.stream.write(header);
    }

    endEntry() {
        const padding = tarEntryPadding(this.entrySize);
        if (padding) this.stream.write(padding);
    }

    open() {
        if (this.opened) return;
        makeDir(path.dirname(this.fn));
        this.file = fs.createWriteStream(this.fn);
        this.stream.pipe(this.file, { end: true });

        this.opened = true;
    }

    writeBinary(data: Uint8Array) {
        this.open();
        this.stream.write(Buffer.from(data.buffer, data.byteOffset, data.byteLength));
        return true;
    }

    writeString(data: string) {
        this.open();
        this.stream.write(data);
        return true;
    }

    end() {
        if (!this.opened || this.ended) return;
        this.stream.write(END_OF_TAR);
        this.stream.end();
        this.ended = true;
    }

    constructor(private fn: string, private gzipLevel: number = 6) {

    }
}