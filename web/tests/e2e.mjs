// End-to-end test of LiE Notebooks in headless Chrome.
//   tools/build_web.sh && tools/serve_web.sh 8765 &
//   cd web/tests && npm install && node e2e.mjs [url] [screenshot-dir]
// CHROME=/path/to/chrome overrides the browser (default /usr/bin/google-chrome).
import puppeteer from 'puppeteer-core';
const url = process.argv[2] || 'http://127.0.0.1:8765/';
const out = process.argv[3] || '.';
const browser = await puppeteer.launch({ executablePath: process.env.CHROME || '/usr/bin/google-chrome', headless: true, args: ['--no-sandbox'] });
const page = await browser.newPage();
const errors = [];
page.on('pageerror', (e) => errors.push('pageerror: ' + e.message));
page.on('console', (m) => { if (m.type() === 'error') errors.push('console: ' + m.text()); });
await page.setViewport({ width: 1400, height: 1000 });
await page.goto(url);
await page.waitForFunction(() => document.documentElement.dataset.lie === 'ready' && document.querySelectorAll('.cell .pending').length === 0, { timeout: 30000 });
const lastOut = () => page.evaluate(() => { const c = [...document.querySelectorAll('.cell')].pop(); return c.querySelector('.cell-out').innerText; });
async function run(src) {
  const n = await page.evaluate(() => document.querySelectorAll('.cell').length);
  await page.click('#code');
  await page.evaluate(() => { document.getElementById('code').value = ''; });
  await page.type('#code', src);
  await page.keyboard.press('Enter');
  await page.waitForFunction((n) => document.querySelectorAll('.cell').length === n + 1 && document.querySelectorAll('.cell .pending').length === 0, { timeout: 60000 }, n);
  return lastOut();
}
const checks = [];
const check = (name, cond, detail) => checks.push(`${cond ? 'PASS' : 'FAIL'} ${name}${cond ? '' : ' :: ' + detail}`);
let o = await run('let g = E6; dim([1,0,0,0,0,0], g)');
check('let + dim', o.includes('27'), o);
const labels = await page.evaluate(() => { const c = [...document.querySelectorAll('.cell')].pop(); return [...c.querySelectorAll('.prompt')].map((e) => e.textContent).filter(Boolean); });
check('In/Out labels', labels.join(' ') === 'In[1]:= Out[1]=', labels.join(' '));
o = await run('dim([0,1,0,0,0,0], g)');
check('variables persist', o.includes('78'), o);
o = await run('setdefault(B3)');
check('setdefault', !o.includes('rror'), o);
o = await run('dom_char([1,0,1])');
check('default group used', o.includes('polynomial'), o);
o = await run('dim([1,0], A2');
check('syntax error shown', (await page.evaluate(() => !![...document.querySelectorAll('.cell')].pop().querySelector('.error'))), o);
o = await run('tensor("x", A2)');
check('type error shown', o.includes('Valid argument types'), o);
// Dynkin diagrams are drawn, not printed as text
o = await run('diagram(D5B2T1)');
const dk = await page.evaluate(() => { const c = [...document.querySelectorAll('.cell')].pop(); return [c.querySelectorAll('.dynkin svg').length, c.querySelectorAll('.dk-node').length, c.querySelectorAll('.dk-arrow').length]; });
check('diagram drawn', dk[0] === 2 && dk[1] === 7 && dk[2] === 1 && o.includes('central torus'), JSON.stringify(dk) + ' ' + o);
o = await run('F4');
const mini = await page.evaluate(() => [...document.querySelectorAll('.cell')].pop().querySelectorAll('.group-chip .dk-node').length);
check('group shows diagram', mini === 4 && o.includes('dim 52'), mini + ' ' + o);
o = await run('dim([1,0,0])');
check('default group B3 used', o.includes('7'), o);
// history: ArrowUp recalls last input
await page.click('#code');
await page.keyboard.press('ArrowUp');
const recalled = await page.$eval('#code', (e) => e.value);
check('history', recalled === 'dim([1,0,0])', recalled);
await page.evaluate(() => { document.getElementById('code').value = ''; });
// Examples: a card opens to show the whole code; Edit puts it in the input, Run runs it.
await page.click('#tab-examples');
const exampleCard = async (title) => {
  const cards = await page.$$('.example');
  for (const c of cards) if ((await c.$eval('.ex-head .t', (e) => e.textContent)) === title) return c;
  throw new Error('no example ' + title);
};
const card = await exampleCard('Maximal subgroups');
await (await card.$('.ex-head')).click();
const opened = await card.evaluate((c) => ({ open: c.classList.contains('open'), code: c.querySelector('.ex-code')?.textContent || '', expanded: c.querySelector('.ex-head').getAttribute('aria-expanded'), others: document.querySelectorAll('.example.open').length }));
check('example card opens', opened.open && opened.expanded === 'true' && opened.code.includes('branch(') && opened.others === 1, JSON.stringify(opened));
await card.evaluate((c) => c.querySelector('.ex-actions .btn:not(.btn-run)').click());
const edited = await page.$eval('#code', (e) => e.value);
check('example edit in input', edited.startsWith('print(max_sub(E8));') && edited.includes('branch('), edited);
await page.evaluate(() => { document.getElementById('code').value = ''; });
const nBefore = await page.evaluate(() => document.querySelectorAll('.cell').length);
await card.evaluate((c) => c.querySelector('.btn-run').click());
await page.waitForFunction((n) => document.querySelectorAll('.cell').length === n + 1 && document.querySelectorAll('.cell .pending').length === 0, { timeout: 60000 }, nBefore);
o = await lastOut();
check('example run (maximal subgroups)', o.includes('G2F4') && o.includes('polynomial'), o);
const second = await exampleCard('Plethysm');
await second.evaluate((c) => c.querySelector('.ex-head').click());
const openNow = await page.$$eval('.example.open .ex-head .t', (e) => e.map((x) => x.textContent));
check('one example open at a time', openNow.length === 1 && openNow[0] === 'Plethysm', JSON.stringify(openNow));
// function search + insert
await page.click('#tab-functions');
await page.type('#fn-search', 'plethysm');
const fnCount = await page.$$eval('#fn-list .fn', (b) => b.length);
check('function search', fnCount >= 1, fnCount);
await page.click('#fn-list .fn');
const inserted = await page.$eval('#code', (e) => e.value);
check('insert call', inserted === 'plethysm(', inserted);
await page.evaluate(() => { document.getElementById('code').value = ''; });
// LiE text toggle
await page.evaluate(() => [...document.querySelectorAll('.cell')].pop().querySelector('.cell-meta .icon-btn').click());
const lt = await page.evaluate(() => [...document.querySelectorAll('.cell')].pop().querySelector('.lie-text')?.innerText);
check('LiE text', !!lt && lt.includes('X['), lt);
await page.screenshot({ path: out + '/desk-light.png', fullPage: false });
// Help tab: links to LiE and Rhai
await page.click('#tab-help');
const links = await page.$$eval('#panel-help a', (a) => a.map((x) => x.href).join(' '));
check('help links', links.includes('maavl/LiE') && links.includes('rhai.rs'), links);
await page.click('#tab-functions');
// The reference panel can be hidden and shown again; the footer links to GitHub.
await page.click('#toggle-rail');
const hidden = await page.evaluate(() => getComputedStyle(document.getElementById('sidebar')).display === 'none' && document.getElementById('toggle-rail').getAttribute('aria-pressed') === 'false');
await page.click('#toggle-rail');
const shown = await page.evaluate(() => getComputedStyle(document.getElementById('sidebar')).display !== 'none');
check('reference panel toggle', hidden && shown, JSON.stringify({ hidden, shown }));
const gh = await page.$eval('#footer', (f) => [...f.querySelectorAll('a')].some((a) => a.href === 'https://github.com/nhatcher/Elie'));
check('GitHub link in the footer', gh, 'missing');

// Representation matrices: the card, switching generators, views, export.
await browser.defaultBrowserContext().overridePermissions(new URL(url).origin, ['clipboard-read', 'clipboard-write', 'clipboard-sanitized-write']);
const rep = '.cell:last-child .rep';
// Click through the DOM: the sticky prompt may cover the card on screen.
const domClick = (sel) => page.evaluate((s) => document.querySelector(s).dispatchEvent(new MouseEvent('click', { bubbles: true })), sel);
const repReady = () => page.waitForFunction(() => !document.querySelector('.rep-body .pending'), { timeout: 30000 });
const repInfo = () => page.evaluate((sel) => {
  const c = document.querySelector(sel);
  return {
    ok: !!c.querySelector('.rep-badge.ok'),
    chips: c.querySelectorAll('.chip').length,
    cells: c.querySelectorAll('.rep-matrix td').length,
    nonzero: [...c.querySelectorAll('.rep-matrix td.nz')].map((td) => [+td.dataset.r, +td.dataset.c]),
    gen: c.querySelector('.chip[aria-selected="true"]')?.dataset.gen,
  };
}, rep);
o = await run('rep_matrices([1,1], A2)');
await repReady();
let info = await repInfo();
check('representation card', info.ok && info.chips === 6 && info.cells === 64 && info.gen === 'e1' && o.includes('dimension 8'), JSON.stringify(info));
await domClick(rep + ' .rep-dynkin circle[data-node="2"]');
await repReady();
await domClick(rep + ' .rep-dynkin circle[data-node="2"]');
await repReady();
info = await repInfo();
check('Dynkin node cycles e, f, h', info.gen === 'f2', info.gen);
await domClick(rep + ' .chip[data-gen="h1"]');
await repReady();
info = await repInfo();
check('h1 is diagonal', info.nonzero.length === 6 && info.nonzero.every(([r, c]) => r === c), JSON.stringify(info.nonzero));
await domClick(rep + ' .chip[data-gen="e1"]');
await repReady();
const views = {};
for (const v of ['action', 'pattern', 'basis']) {
  await page.select(rep + ' .rep-view select', v);
  await repReady();
  views[v] = await page.evaluate((sel) => {
    const c = document.querySelector(sel);
    return { lines: c.querySelectorAll('.rep-action > div').length, canvas: !!c.querySelector('canvas.rep-pattern'), rows: c.querySelectorAll('.rep-basis tr').length };
  }, rep);
}
check('views', views.action.lines >= 4 && views.pattern.canvas && views.basis.rows === 9, JSON.stringify(views));
await domClick(rep + ' .rep-foot .icon-btn');
await page.waitForFunction((sel) => document.querySelector(sel + ' .rep-foot .icon-btn').textContent === 'copied', { timeout: 10000 }, rep);
const exported = await page.evaluate(() => navigator.clipboard.readText());
let parsed = null;
try { parsed = JSON.parse(exported); } catch (e) { /* reported below */ }
check('export as JSON', parsed && parsed.dim === 8 && Object.keys(parsed.generators).length === 6 && parsed.weights.length === 8, exported.slice(0, 200));
o = await run('let V = rep_matrices([1,0], G2); V.e(1) * V.f(1) - V.f(1) * V.e(1) == V.h(1)');
check('relations in a script', o.includes('true'), o);
o = await run('cg_su2_table(1, 2)');
check('Clebsch-Gordan table (SU(2))', o.includes('|3/2, 1/2⟩ = √(2/3) |1/2, 1/2⟩|1, 0⟩ + √(1/3) |1/2, -1/2⟩|1, 1⟩'), o);
o = await run('n_cols(clebsch_gordan(rep_matrices([1,0], A2), rep_matrices([0,1], A2), [1,1]))');
check('Clebsch-Gordan embedding (SU(3))', o.includes('8'), o);
await page.screenshot({ path: out + '/representation.png' });

// Superalgebras: chip and diagram with a crossed node, and the card.
o = await run('osp(3,2)');
const sup = await page.evaluate(() => { const c = [...document.querySelectorAll('.cell')].pop(); return [c.querySelectorAll('.group-chip .dk-node').length, c.querySelectorAll('.group-chip .dk-cross').length]; });
check('superalgebra chip', sup[0] === 2 && sup[1] === 1 && o.includes('6|6') && o.includes('A1A1'), JSON.stringify(sup) + ' ' + o);
o = await run('q(3)');
check('q(n) chip', o.includes('q(3)') && o.includes('9|9') && o.includes('A2T1'), o);
o = await run('W(3)');
check('Cartan type chip', o.includes('W(3)') && o.includes('12|12') && o.includes('degree 0: A2T1'), o);
o = await run('diagram(osp(4,4))');
const supDiagram = await page.evaluate(() => { const c = [...document.querySelectorAll('.cell')].pop(); return [c.querySelectorAll('.dynkin .dk-node').length, c.querySelectorAll('.dk-bond').length, c.querySelectorAll('.dk-cross').length]; });
check('superalgebra diagram drawn', supDiagram.join() === '4,3,1' && o.includes('osp(4|4)'), JSON.stringify(supDiagram) + ' ' + o);
o = await run('rep_matrices([1,1], sl(2,1))');
await repReady();
info = await repInfo();
check('superalgebra card', info.ok && info.chips === 6 && info.cells === 9 && o.includes('dimension 3 = 2|1'), JSON.stringify(info) + ' ' + o);
await domClick(rep + ' .rep-dynkin circle[data-node="2"]');
await repReady();
info = await repInfo();
check('superalgebra odd generator', info.gen === 'e2' && info.nonzero.length === 1, JSON.stringify(info));
await page.select(rep + ' .rep-view select', 'basis');
await repReady();
const parity = await page.evaluate((sel) => document.querySelector(sel + ' .rep-basis').textContent, rep);
check('superalgebra basis parities', parity.includes('parity') && parity.includes('odd') && parity.includes('even'), parity);
await page.screenshot({ path: out + '/superalgebra.png' });

// Plots: drawn as SVG, with labels, a legend and a hover tooltip.
o = await run('let p = plot("test plot"); p.points([[0,0],[2,1]], #{ labels: ["a", "b"], name: "dots" }); p.segments([[0,0,2,1]], #{ color: 2 }); p.arrow(0,0,0,1); p');
const plotInfo = await page.evaluate(() => {
  const c = [...document.querySelectorAll('.cell')].pop();
  return {
    svg: !!c.querySelector('svg.plot-svg'),
    title: c.querySelector('.plot-title')?.textContent,
    labels: [...c.querySelectorAll('.plot-label')].map((t) => t.textContent).join(','),
    legend: c.querySelector('.plot-legend')?.textContent,
  };
});
check('plot drawn', plotInfo.svg && plotInfo.title === 'test plot' && plotInfo.labels === 'a,b' && plotInfo.legend === 'dots' && o.includes('plot'), JSON.stringify(plotInfo));
const dotAt = await page.evaluate(() => {
  const c = [...document.querySelectorAll('.cell')].pop();
  const s = c.querySelector('.plot-svg');
  s.scrollIntoView({ block: 'center' });
  const m = s.querySelector('path.plot-dot').getAttribute('d').match(/M([\d.]+) ([\d.]+)/);
  const r = s.getBoundingClientRect(), k = r.width / s.viewBox.baseVal.width;
  return { x: r.left + m[1] * k, y: r.top + m[2] * k };
});
await page.mouse.move(dotAt.x, dotAt.y);
const tipText = await page.evaluate(() => { const t = [...document.querySelectorAll('.cell')].pop().querySelector('.plot-tip'); return t.hidden ? '' : t.textContent; });
check('plot hover', tipText.startsWith('a') && tipText.includes('(0, 0)'), tipText);
await page.mouse.move(0, 0);
// The flagship example: E8 in its Coxeter plane (240 roots, 6720 edges).
const nE8 = await page.evaluate(() => document.querySelectorAll('.cell').length);
await page.evaluate(() => {
  const c = [...document.querySelectorAll('.example')].find((x) => x.querySelector('.t').textContent === 'E8 in its Coxeter plane');
  c.querySelector('.btn-run').click();
});
await page.waitForFunction((n) => document.querySelectorAll('.cell').length === n + 1 && !document.querySelector('.cell .pending'), { timeout: 60000 }, nE8);
const e8 = await page.evaluate(() => {
  const c = [...document.querySelectorAll('.cell')].pop();
  const dots = [...c.querySelectorAll('path.plot-dot')].map((p) => (p.getAttribute('d').match(/M/g) || []).length);
  return { title: c.querySelector('.plot-title')?.textContent || c.innerText.slice(0, 200), rings: dots.length, sizes: [...new Set(dots)] };
});
const nEight = await page.evaluate(() => document.querySelectorAll('.cell').length);
await page.evaluate(() => {
  const c = [...document.querySelectorAll('.example')].find((x) => x.querySelector('.t').textContent === 'The Eightfold Way');
  c.querySelector('.btn-run').click();
});
await page.waitForFunction((n) => document.querySelectorAll('.cell').length === n + 1 && !document.querySelector('.cell .pending'), { timeout: 60000 }, nEight);
const eight = await page.evaluate(() => {
  const c = [...document.querySelectorAll('.cell')].pop();
  return { labels: [...c.querySelectorAll('.plot-label')].map((t) => t.textContent), legend: c.querySelectorAll('.plot-key').length };
});
check('The Eightfold Way', eight.labels.length === 17 && eight.labels.includes('Ω⁻') && eight.labels.includes('Σ⁰ Λ') && eight.legend === 3, JSON.stringify(eight));
check('E8 in its Coxeter plane', e8.title.includes('240 roots, 6720 edges') && e8.rings === 8 && e8.sizes.length === 1 && e8.sizes[0] === 30, JSON.stringify(e8));

// Stop a long computation
await page.click('#code');
await page.type('#code', 'tensor([2,2,2,2,2,2,2,2],[3,3,3,3,3,3,3,3],E8)');
await page.keyboard.press('Enter');
await page.waitForSelector('#stop:not([hidden])', { timeout: 5000 });
await new Promise((r) => setTimeout(r, 1500));
await page.click('#stop');
await page.waitForFunction(() => document.documentElement.dataset.lie === 'ready' && document.querySelectorAll('.cell .pending').length === 0, { timeout: 30000 });
o = await lastOut();
check('stop', o.includes('Stopped'), o);
o = await run('dim([1,1], A2)');
check('works after stop', o.includes('8'), o);
o = await run('g');
check('session reset after stop', o.toLowerCase().includes('not found') || o.toLowerCase().includes('variable'), o);
// dark mode and phone
await page.emulateMediaFeatures([{ name: 'prefers-color-scheme', value: 'dark' }]);
await page.screenshot({ path: out + '/desk-dark.png' });
await page.setViewport({ width: 400, height: 860, isMobile: true });
await new Promise((r) => setTimeout(r, 300));
const hscroll = await page.evaluate(() => document.documentElement.scrollWidth > window.innerWidth + 1);
check('no horizontal scroll on phone', !hscroll, 'scrollWidth=' + (await page.evaluate(() => document.documentElement.scrollWidth)));
await page.screenshot({ path: out + '/phone-dark.png' });
console.log(checks.join('\n'));
console.log(errors.length ? 'ERRORS:\n' + errors.join('\n') : 'no console errors');
await browser.close();
if (errors.length || checks.some((c) => c.startsWith('FAIL'))) process.exit(1);
