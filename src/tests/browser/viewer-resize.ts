/**
 * Copyright (c) 2026 mol* contributors, licensed under MIT, See LICENSE file for more info.
 *
 * @author Ivan Niukanen <57656076+niukanen1@users.noreply.github.com>
 */

import './index.html';
import { PluginContext } from '../../mol-plugin/context';

async function run() {
    const host = document.getElementById('app')!;
    Object.assign(host.style, { position: 'relative', width: '480px', height: '320px' });
    const plugin = new PluginContext({ behaviors: [] });
    try {
        await plugin.init();
        if (!await plugin.mountAsync(host)) throw new Error('Could not mount the viewer');
        const canvas = host.querySelector('canvas')!;
        const ctx = document.createElement('canvas').getContext('2d')!;
        function checkFrame() {
            ctx.clearRect(0, 0, 1, 1);
            ctx.drawImage(canvas, 0, 0);
            if (ctx.getImageData(0, 0, 1, 1).data[3] !== 255) throw new Error('Blank frame');
        }

        await plugin.animationLoop.tick(performance.now(), { isSynchronous: true });
        checkFrame();
        const width = canvas.width;
        host.style.width = '320px';
        plugin.handleResize();
        if (canvas.width >= width) throw new Error('Expected a smaller drawing buffer');
        checkFrame();
    } finally {
        plugin.dispose();
    }
}

run().then(() => document.getElementById('app')!.textContent = 'Resize passed');
