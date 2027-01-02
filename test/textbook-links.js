// Static regression check: offline navigation, asset paths, and documentation links.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const root = path.resolve(__dirname, '..');
function files(dir) {
  return fs.readdirSync(dir, {withFileTypes:true}).flatMap(entry => {
    const p = path.join(dir, entry.name);
    if (entry.name.startsWith('.')) return [];
    return entry.isDirectory() ? files(p) : [p];
  });
}
const entry = path.join(root, 'index.HTML');
assert.ok(fs.existsSync(entry), 'Root index.HTML is missing');
assert.match(fs.readFileSync(entry,'utf8'), /http-equiv="refresh" content="0; url=textbook\/index\.html"/);
const errors=[]; let checked=0;
function check(from, url) {
  if (!url || /^(?:[a-z][a-z0-9+.-]*:|\/\/)/i.test(url)) return;
  const [clean, hash] = url.split('#',2);
  const filename=clean.split('?')[0];
  const target=filename ? path.resolve(path.dirname(from),decodeURIComponent(filename)) : from;
  checked++;
  if (!fs.existsSync(target)) {errors.push(`${path.relative(root,from)} → ${url}`); return;}
  if (hash && /\.html$/i.test(target)) {
    const text=fs.readFileSync(target,'utf8');
    const anchor=decodeURIComponent(hash);
    if (![...text.matchAll(/\b(?:id|name)\s*=\s*["']([^"']+)["']/gi)].some(m=>m[1]===anchor))
      errors.push(`${path.relative(root,from)} → ${url} (missing fragment)`);
  }
}
for (const file of files(root)) {
  if (/\.html$/i.test(file)) {
    const source=fs.readFileSync(file,'utf8');
    for (const match of source.matchAll(/\b(?:href|src)\s*=\s*["']([^"']+)["']/gi)) check(file,match[1]);
  } else if (/\.md$/i.test(file)) {
    for (const match of fs.readFileSync(file,'utf8').matchAll(/\]\(([^)]+)\)/g)) check(file,match[1]);
  }
}
assert.deepEqual(errors, [], `Broken paths:\n${errors.join('\n')}`);
console.log(`Checked ${checked} local textbook links and asset paths.`);
