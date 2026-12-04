/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Sebastian Bittrich <sebastian.m.bittrich@gmail.com>
 */

import { Writable } from 'stream';
import * as zlib from 'zlib';
import type * as express from 'express';
import { SimpleResponseResultWriter, TarballResponseResultWriter } from '../writer';

/** The parts of an express response the writers use; the body is collected. */
class FakeResponse extends Writable {
    statusCode = 0;
    headers: Record<string, string> = {};
    sent: string | undefined = void 0;
    chunks: Buffer[] = [];
    socket: { destroyed: boolean; readableEnded: boolean } | undefined = void 0;

    writeHead(code: number, headers: Record<string, string>) {
        this.statusCode = code;
        this.headers = headers;
        return this;
    }

    status(code: number) {
        this.statusCode = code;
        return this;
    }

    send(message: string) {
        this.sent = message;
        this.end();
        return this;
    }

    override _write(chunk: Buffer, _: BufferEncoding, callback: () => void) {
        this.chunks.push(chunk);
        callback();
    }

    get body() {
        return Buffer.concat(this.chunks);
    }

    finished() {
        return new Promise<void>((resolve) => {
            if (this.writableFinished || this.destroyed) resolve();
            this.on('finish', () => resolve());
            this.on('close', () => resolve());
        });
    }
}

function writer(fn = 'result.tar.gz') {
    const res = new FakeResponse();
    return { res, writer: new TarballResponseResultWriter(fn, res as unknown as express.Response) };
}

/** The entries of a USTAR archive (regular files only), checking the structure on the way. */
function readTar(data: Buffer) {
    expect(data.length % 512).toBe(0);
    const entries: { name: string; data: Buffer }[] = [];
    let offset = 0;
    while (offset + 512 <= data.length) {
        const header = data.subarray(offset, offset + 512);
        if (header.every((b) => b === 0)) {
            // the end: two zero blocks, then nothing but zeros
            expect(data.subarray(offset).every((b) => b === 0)).toBe(true);
            expect(data.length - offset).toBeGreaterThanOrEqual(1024);
            return entries;
        }
        expect(header.subarray(257, 262).toString('latin1')).toBe('ustar');
        const name = header.subarray(0, 100).toString('latin1').replace(/\0.*$/s, '');
        const size = parseInt(header.subarray(124, 136).toString('latin1'), 8);
        offset += 512;
        entries.push({ name, data: data.subarray(offset, offset + size) });
        offset += Math.ceil(size / 512) * 512;
    }
    throw new Error('No end of archive.');
}

const text = 'data_1CBS\n_struct.title "Müller — façade"\n';

describe('model server tarball response writer', () => {
    it('writes entries of the sizes in bytes their headers give', async () => {
        const { res, writer: w } = writer('4hhb_ligands.tar.gz');
        const binary = new Uint8Array([1, 2, 3, 4, 5]);
        w.beginEntry('1_1cbs.cif', Buffer.byteLength(text));
        w.writeString(text);
        w.endEntry();
        w.beginEntry('2_1cbs.bcif', binary.length);
        w.writeBinary(binary);
        w.endEntry();
        w.end();
        await res.finished();

        expect(res.statusCode).toBe(200);
        expect(res.headers['Content-Type']).toBe('application/tar+gzip');
        expect(res.headers['Content-Disposition']).toBe('attachment; filename="4hhb_ligands.tar.gz"');
        const entries = readTar(zlib.gunzipSync(res.body));
        expect(entries.map((e) => e.name)).toEqual(['1_1cbs.cif', '2_1cbs.bcif']);
        expect(entries[0].data.toString('utf8')).toBe(text);
        expect(new Uint8Array(entries[1].data)).toEqual(binary);
    });

    it('answers an archive of no entries with an empty archive', async () => {
        const { res, writer: w } = writer();
        w.end();
        await res.finished();
        expect(res.statusCode).toBe(200);
        expect(readTar(zlib.gunzipSync(res.body))).toEqual([]);
    });

    it('ends the response without an archive when the client is gone', async () => {
        const { res, writer: w } = writer();
        res.socket = { destroyed: true, readableEnded: true };
        expect(w.isCancelled()).toBe(true);
        w.end();
        await res.finished();
        expect(res.statusCode).toBe(0);
        expect(res.body.length).toBe(0);
    });

    it('answers an error before the first entry with its status', async () => {
        const { res, writer: w } = writer();
        w.doError(400, 'Bad spec.');
        w.end();
        await res.finished();
        expect(res.statusCode).toBe(400);
        expect(res.sent).toBe('Bad spec.');
    });

    it('aborts the response on an error after the first entry', async () => {
        const { res, writer: w } = writer();
        w.beginEntry('1_1cbs.cif', Buffer.byteLength(text));
        w.writeString(text);
        w.endEntry();
        w.doError(500, 'Failed.');
        w.end();
        await res.finished();
        expect(res.destroyed).toBe(true);
        expect(res.writableFinished).toBe(false);
    });

    it('refuses an entry name the tar header cannot hold before sending anything', async () => {
        const { res, writer: w } = writer();
        expect(() => w.beginEntry('ü.cif', 1)).toThrow();
        expect(() => w.beginEntry('a'.repeat(101), 1)).toThrow();
        w.doError(500, 'Failed.');
        await res.finished();
        expect(res.statusCode).toBe(500);
    });

    it('makes the file name of the header safe', async () => {
        const res = new FakeResponse();
        const w = new SimpleResponseResultWriter('a"b\r\n.cif', res as unknown as express.Response, false, true);
        w.writeString(text);
        w.end();
        await res.finished();
        expect(res.headers['Content-Disposition']).toBe('attachment; filename="a_b__.cif"');

        const tarball = writer('a"b.tar.gz');
        tarball.writer.end();
        await tarball.res.finished();
        expect(tarball.res.headers['Content-Disposition']).toBe('attachment; filename="a_b.tar.gz"');
    });
});
