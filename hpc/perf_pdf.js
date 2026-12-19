// Render hpc/PERFORMANCE.md (tables and mermaid charts) to hpc/PERFORMANCE.pdf with headless Chromium.
//
//   npm install marked@12 mermaid@11 playwright     (in any folder; set NODE_MODULES to its node_modules)
//   NODE_MODULES=/path/to/node_modules node hpc/perf_pdf.js hpc/PERFORMANCE.md hpc/PERFORMANCE.pdf
//
const fs = require('fs'), path = require('path');
const [,, inp, out] = process.argv;
const md = fs.readFileSync(inp, 'utf8');
const nm = process.env.NODE_MODULES || path.join(process.cwd(), 'node_modules');
const { chromium } = (() => { try { return require(path.join(nm, 'playwright')); } catch (e) { return require('playwright'); } })();
const html = `<!DOCTYPE html><html><head><meta charset="utf-8">
<style>
 @page { size: Letter; margin: 16mm 14mm; }
 body { font-family: "DejaVu Sans", Helvetica, Arial, sans-serif; font-size: 9.6pt; line-height: 1.4; color: #1a1a1a; }
 h1 { font-size: 18pt; border-bottom: 2px solid #333; padding-bottom: 4px; margin-top: 0; }
 h2 { font-size: 13.5pt; border-bottom: 1px solid #bbb; padding-bottom: 2px; margin-top: 18px; break-after: avoid; }
 h3 { font-size: 11pt; margin-top: 14px; break-after: avoid; }
 table { border-collapse: collapse; margin: 6px 0 10px; font-size: 8.6pt; break-inside: avoid; }
 th, td { border: 1px solid #c8c8c8; padding: 3px 6px; vertical-align: top; }
 th { background: #f0f0f0; text-align: left; }
 code { font-family: "DejaVu Sans Mono", monospace; font-size: 8.4pt; background: #f4f4f4; padding: 0 2px; }
 pre { background: #f4f4f4; padding: 6px 8px; white-space: pre-wrap; word-break: break-all; font-size: 8pt; break-inside: avoid; }
 pre code { background: none; }
 .mermaid { text-align: center; margin: 6px 0; break-inside: avoid; }
 .mermaid svg { max-width: 92%; height: auto; }
 a { color: #1a4f9c; text-decoration: none; }
</style>
<script src="file://${nm}/marked/marked.min.js"></script>
<script src="file://${nm}/mermaid/dist/mermaid.min.js"></script>
</head><body><div id="c"></div>
<script>
 const md = ${JSON.stringify(md)};
 const r = new marked.Renderer();
 const code0 = r.code.bind(r);
 r.code = (code, lang) => lang === 'mermaid' ? '<div class="mermaid">' + code + '</div>' : code0(code, lang);
 document.getElementById('c').innerHTML = marked.parse(md, { renderer: r });
 mermaid.initialize({ startOnLoad: false, theme: 'base', themeVariables: { xyChart: { plotColorPalette: '#2f6db5, #d9822b' } }, xyChart: { width: 760, height: 330 } });
 mermaid.run({ querySelector: '.mermaid' }).then(() => { window.__done = true; }).catch(e => { window.__err = String(e); window.__done = true; });
</script></body></html>`;
(async () => {
  const tmp = path.join(require('os').tmpdir(), 'emsphinx-perf-page.html');
  fs.writeFileSync(tmp, html);
  const b = await chromium.launch();
  const p = await b.newPage();
  await p.goto('file://' + tmp);
  await p.waitForFunction(() => window.__done === true, null, { timeout: 60000 });
  const err = await p.evaluate(() => window.__err);
  if (err) { console.error('mermaid error: ' + err); process.exit(1); }
  const n = await p.evaluate(() => document.querySelectorAll('.mermaid svg').length);
  console.log('charts rendered:', n);
  await p.pdf({ path: out, format: 'Letter', printBackground: true,
    displayHeaderFooter: true, headerTemplate: '<span></span>',
    footerTemplate: '<div style="font-size:7pt;width:100%;text-align:center;color:#777">EMSphInx GPU performance report · page <span class="pageNumber"></span> of <span class="totalPages"></span></div>',
    margin: { top: '14mm', bottom: '16mm', left: '14mm', right: '14mm' } });
  await b.close();
})();
