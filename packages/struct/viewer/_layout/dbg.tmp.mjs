import { chromium } from 'playwright';
import http from 'node:http';
import fs from 'node:fs';
import path from 'node:path';
const dir = process.argv[2],
  id = process.argv[3],
  width = Number(process.argv[4] ?? 1280),
  js = process.argv[5];
const server = http.createServer(async (req, res) => {
  try {
    const p = path.join(dir, decodeURIComponent(new URL(req.url, 'http://x').pathname));
    const f = fs.statSync(p).isDirectory() ? path.join(p, 'index.html') : p;
    res
      .writeHead(200, {
        'content-type': f.endsWith('.js')
          ? 'text/javascript'
          : f.endsWith('.html')
            ? 'text/html'
            : f.endsWith('.css')
              ? 'text/css'
              : 'application/octet-stream',
      })
      .end(fs.readFileSync(f));
  } catch {
    res.writeHead(404).end();
  }
});
await new Promise((r) => server.listen(0, '127.0.0.1', r));
const b = await chromium.launch({ channel: 'chrome' });
const page = await (await b.newContext()).newPage();
await page.setViewportSize({ width, height: 900 });
await page.goto(`http://127.0.0.1:${server.address().port}/iframe.html?id=${id}&viewMode=story`);
await page.waitForTimeout(6000);
console.log(JSON.stringify(await page.evaluate(js), null, 1));
if (process.argv[6]) await page.screenshot({ path: process.argv[6] });
await b.close();
server.close();
