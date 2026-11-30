"""Headless-browser check: 'with legend' in Download data menu must put the legend into the SVG and PNG.
Usage: python3 frontend/e2e/download_legend.py <outdir> [dataset-substring]
Needs frontend (4200) + backend (3000) running. Exits 1 if the legend is missing.
"""
import os, sys, glob, pathlib
from playwright.sync_api import sync_playwright

out = pathlib.Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
chrome = glob.glob(os.path.expanduser('~/.cache/ms-playwright/chromium-*/chrome-linux64/chrome'))[0]
logs = []
fail = False

def download(page, label, ext):
    page.click('.header-btn:has-text("Download data")')
    page.wait_for_selector('.hl-option')
    cb = page.locator('.hl-option:has-text("with legend") input')
    if not cb.is_checked(): cb.check()
    with page.expect_download(timeout=60000) as d:
        page.click(f'.dropdown-content button:text-is("{ext.upper()}")')
    path = out / f'{label}.{ext}'
    d.value.save_as(path)
    return path

with sync_playwright() as p:
    b = p.chromium.launch(executable_path=chrome, args=['--no-sandbox', '--headless=new', '--disable-gpu'])
    page = b.new_context(viewport={'width': 1600, 'height': 1000}, accept_downloads=True).new_page()
    page.on('console', lambda m: logs.append((m.type, m.text)))
    page.on('pageerror', lambda e: logs.append(('pageerror', str(e))))
    page.goto('http://localhost:4200'); page.wait_for_selector('#hexbin svg path', timeout=120000)
    page.wait_for_timeout(8000)
    page.screenshot(path=str(out / 'loaded.png'))
    print('legend overlay count:', page.locator('.map-legend-overlay').count())
    print('legend title:', page.locator('#main-map-container .legend-title').all_text_contents())
    def check(label):
        global fail
        svgf = download(page, label, 'svg'); pngf = download(page, label, 'png')
        txt = svgf.read_text(); title = page.locator('#main-map-container .legend-title').first.text_content().strip()
        import re, struct
        vb = [float(x) for x in re.search(r'viewBox="([^"]+)"', txt).group(1).replace(',', ' ').split()]
        w, h = struct.unpack('>II', pngf.read_bytes()[16:24])
        ok = vb[3] > vb[2] and title in txt and w != h
        print(label, 'title=', title, 'svg viewBox=', vb, 'svg has title text:', title in txt, 'png size=', (w, h), 'OK' if ok else 'FAIL')
        fail = fail or not ok
    check('categorical')
    # continuous: pick another colour-by property (first numeric-looking option)
    page.click('#color-by-property'); page.wait_for_timeout(500)
    opts = page.locator('mat-option').all_text_contents(); print('options:', opts[:15])
    page.locator('mat-option').nth(int(os.environ.get('OPT', 3))).click(); page.wait_for_timeout(6000)
    page.screenshot(path=str(out / 'continuous_screen.png'))
    print('gradient bar present:', page.locator('#main-map-container .gradient-bar').count())
    check('continuous')
    page.screenshot(path=str(out / 'after.png'))
    b.close()
print('console errors:', [l for l in logs if l[0] in ('error', 'pageerror')][:10])
sys.exit(1 if fail else 0)
