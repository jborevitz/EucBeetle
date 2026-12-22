// Renders docs/index.html to the A4 PDF. Needs Playwright with Chromium: node scripts/make-pdf.js
const { chromium } = require('playwright');
const path = require('path');
const { pathToFileURL } = require('url');

const root = path.join(__dirname, '..');

(async () => {
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1200, height: 1000 } });
  await page.goto(pathToFileURL(path.join(root, 'docs/index.html')).href);
  await page.evaluate(async () => {
    document.querySelectorAll('img').forEach((img) => { img.loading = 'eager'; });
    await Promise.all([...document.images].map((img) => img.decode().catch(() => {})));
  });
  await page.emulateMedia({ colorScheme: 'light' });
  await page.pdf({
    path: path.join(root, 'docs/Paropsisterna-image-key.pdf'),
    format: 'A4', printBackground: true, preferCSSPageSize: true,
  });
  await browser.close();
})();
