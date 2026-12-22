// Copies data/species.json into the page's embedded data block and rewrites
// docs/photo-credits.csv from it. Run after editing species.json:
//   node scripts/embed-data.js
const fs = require('fs');
const path = require('path');

const root = path.join(__dirname, '..');
const pagePath = path.join(root, 'docs/index.html');
const species = JSON.parse(fs.readFileSync(path.join(root, 'data/species.json'), 'utf8'));

const block = /(<script id="data" type="application\/json">)[\s\S]*?(<\/script>)/;
const page = fs.readFileSync(pagePath, 'utf8');
if (!block.test(page)) throw new Error('No data block found in docs/index.html');
const json = JSON.stringify(species).replace(/</g, '\\u003c');
fs.writeFileSync(pagePath, page.replace(block, (_, open, close) => open + json + close));

const cell = (v) => (/[",\n]/.test(v) ? `"${v.replace(/"/g, '""')}"` : v);
const rows = [['file', 'species', 'stage', 'observer', 'licence', 'changes', 'date', 'observation', 'photo']];
for (const s of species) {
  for (const [stage, photos] of [['adult', s.ap], ['larva', s.lp]]) {
    for (const p of photos) {
      const file = `img/${p.f}.jpg`;
      if (!fs.existsSync(path.join(root, 'docs', file))) throw new Error(`Missing ${file} (${s.n})`);
      rows.push([file, s.n, stage, p.w, p.c, p.x ? `resized, ${p.x}` : 'resized', p.d,
        `https://www.inaturalist.org/observations/${p.o}`, `https://www.inaturalist.org/photos/${p.i}`]);
    }
  }
}
fs.writeFileSync(path.join(root, 'docs/photo-credits.csv'), rows.map((r) => r.map(cell).join(',')).join('\n') + '\n');
console.log(`${species.length} species and ${rows.length - 1} photos written.`);
