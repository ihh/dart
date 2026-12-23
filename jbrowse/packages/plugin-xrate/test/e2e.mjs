// End-to-end test: serves JBrowse Web with the built plugins (pnpm build in
// jbrowse/, which also builds the RNA plugins: arcs, dot plot and structure) and
// a demo genome, then drives it in headless Chromium with Playwright.
//
//   node test/e2e.mjs [screenshot-directory]
//
// scripts/jbrowse-web.mjs fetches JBrowse Web into the workspace's .jbrowse/ on
// first use (set JBROWSE_WEB to use another copy). `node test/e2e.mjs --serve`
// just serves the demo, at the printed URL, for trying the plugin by hand.

import fs from 'node:fs'
import http from 'node:http'
import path from 'node:path'
import { createRequire } from 'node:module'
import { fileURLToPath } from 'node:url'

import { jbrowseWeb } from '../../../scripts/jbrowse-web.mjs'

const plugin = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..')
const workspace = path.resolve(plugin, '../..')
const repo = path.resolve(workspace, '..')
const serveOnly = process.argv[2] === '--serve'
const screenshots = serveOnly ? undefined : process.argv[2]

// The demo genome: chrT holds the human sequence of tests/data/tree.stk at
// positions 1001-1046, and X83878.1 the purine riboswitch of the first row
// of data/xrate/Purine.stock (X83878.1/168-267) at positions 168-267, both
// between stretches of pseudo-random sequence.
let seed = 7
const random = (n) =>
  Array.from({ length: n }, () => 'acgt'[(seed = (seed * 1103515245 + 12345) % 2147483648) % 4]).join('')
const ungapped = (stockholm, row) => new RegExp(`^${row.replace(/[.]/g, '\\.')}\\s+(\\S+)`, 'm').exec(stockholm)[1].replace(/[-._]/g, '')

function demoGenome() {
  return {
    chrT: random(1000) + ungapped(read('tests/data/tree.stk'), 'human') + random(1000),
    'X83878.1': random(167) + ungapped(read('data/xrate/Purine.stock'), 'X83878.1/168-267') + random(200),
  }
}

function read(file) {
  return fs.readFileSync(path.join(repo, file), 'utf8')
}

function config(base) {
  const sequences = demoGenome()
  const xrateTrack = (trackId, name, type, annotation) => ({
    type,
    trackId,
    name,
    category: ['xrate'],
    assemblyNames: ['demo'],
    adapter: {
      type: 'XrateAdapter',
      alignmentLocation: { uri: `${base}/data/mammals.stk`, locationType: 'UriLocation' },
      grammarLocation: { uri: `${base}/data/conservation_phylohmm.eg`, locationType: 'UriLocation' },
      annotation,
      referenceRow: 'human',
      refName: 'chrT',
      start: 1001,
    },
  })
  return {
    configuration: { disableAnalytics: true },
    // with the RNA plugins, as the analyses' base-pair tracks use them
    plugins: [
      { name: 'Xrate', esmUrl: `${base}/plugin/jbrowse-plugin-xrate.js` },
      { name: 'RnaArcs', esmUrl: `${base}/rna-arcs/jbrowse-plugin-rna-arcs.js` },
      { name: 'RnaDotplot', esmUrl: `${base}/rna-dotplot/jbrowse-plugin-rna-dotplot.js` },
      { name: 'RnaStructure', esmUrl: `${base}/rna-structure/jbrowse-plugin-rna-structure.js` },
    ],
    assemblies: [
      {
        name: 'demo',
        sequence: {
          type: 'ReferenceSequenceTrack',
          trackId: 'demo-sequence',
          adapter: {
            type: 'FromConfigSequenceAdapter',
            features: Object.entries(sequences).map(([refName, seq]) => ({ refName, uniqueId: refName, start: 0, end: seq.length, seq })),
          },
        },
      },
    ],
    tracks: [
      xrateTrack('xrate-conservation', 'Conservation (xrate wiggle)', 'QuantitativeTrack', 'wiggle'),
      xrateTrack('xrate-classes', 'Conservation classes (xrate #=GC)', 'FeatureTrack', 'gc:CONSERVATION'),
    ],
    defaultSession: {
      name: 'xrate demo',
      views: [
        {
          id: 'demo-view',
          type: 'LinearGenomeView',
          init: { assembly: 'demo', loc: 'chrT:981-1066', tracks: ['xrate-conservation', 'xrate-classes'] },
        },
      ],
    },
  }
}

const TYPES = {
  '.html': 'text/html', '.js': 'text/javascript', '.mjs': 'text/javascript', '.css': 'text/css',
  '.json': 'application/json', '.wasm': 'application/wasm', '.map': 'application/json',
}

function serve(roots) {
  const server = http.createServer((request, response) => {
    const url = new URL(request.url, 'http://localhost')
    if (url.pathname === '/config.json') {
      response.writeHead(200, { 'Content-Type': 'application/json' })
      response.end(JSON.stringify(config(`http://${request.headers.host}`)))
      return
    }
    for (const [prefix, root] of roots) {
      if (!url.pathname.startsWith(prefix)) continue
      let file = path.join(root, decodeURIComponent(url.pathname.slice(prefix.length)))
      if (fs.existsSync(file) && fs.statSync(file).isDirectory()) file = path.join(file, 'index.html')
      if (file.startsWith(root) && fs.existsSync(file)) {
        response.writeHead(200, { 'Content-Type': TYPES[path.extname(file)] || 'application/octet-stream' })
        response.end(fs.readFileSync(file))
        return
      }
    }
    response.writeHead(404)
    response.end()
  })
  return new Promise((resolve) => server.listen(0, '127.0.0.1', () => resolve(server)))
}

const dataDir = path.join(workspace, '.jbrowse', 'data-xrate')
fs.mkdirSync(dataDir, { recursive: true })
fs.copyFileSync(path.join(repo, 'tests/data/tree.stk'), path.join(dataDir, 'mammals.stk'))
fs.copyFileSync(path.join(repo, 'grammars/conservation_phylohmm.eg'), path.join(dataDir, 'conservation_phylohmm.eg'))

const server = await serve([
  ['/plugin/', path.join(plugin, 'dist')],
  ['/rna-arcs/', path.join(workspace, 'packages/plugin-rna-arcs/dist')],
  ['/rna-dotplot/', path.join(workspace, 'packages/plugin-rna-dotplot/dist')],
  ['/rna-structure/', path.join(workspace, 'packages/plugin-rna-structure/dist')],
  ['/data/', dataDir],
  ['/', await jbrowseWeb()],
])
const url = `http://127.0.0.1:${server.address().port}/?config=config.json`
if (serveOnly) {
  console.log(`Serving the demo at ${url}`)
} else {
  await test()
}

async function test() {
  let chromium
  try {
    ;({ chromium } = createRequire(import.meta.url)('playwright'))
  } catch {
    console.log('# skipped: Playwright is not installed')
    server.close()
    return
  }
  let failures = 0
  let count = 0
  const check = (name, ok, detail = '') => {
    count++
    if (!ok) failures++
    console.log(`${ok ? 'ok' : 'not ok'} - ${name}${!ok && detail ? `: ${detail}` : ''}`)
  }
  const browser = await chromium.launch()
  try {
    // tall, since JBrowse mounts only the views that are on screen
    const page = await browser.newPage({ viewport: { width: 1400, height: 9000 }, deviceScaleFactor: screenshots ? 2 : 1 })
    const errors = []
    page.on('pageerror', (err) => errors.push(err.message))
    await page.goto(url)

    // Configured tracks: the adapter runs xrate in JBrowse's RPC worker
    await page.getByText('Conservation (xrate wiggle)').first().waitFor({ timeout: 60000 })
    const trackError = page.getByText(/xrate failed|Error:/)
    await page.waitForFunction(
      () => document.querySelectorAll('[data-testid="Blockset-pileup"], canvas, svg [data-testid]').length > 0,
      null,
      { timeout: 60000 },
    )
    await page.waitForTimeout(5000)
    check('configured xrate tracks draw without errors', (await trackError.count()) === 0,
          (await trackError.allTextContents()).join(' | '))
    const featureLabels = await page.locator('svg text').allTextContents()
    check('#=GC features are drawn, labelled with the class', featureLabels.some((label) => label.trim() === '8'),
          JSON.stringify(featureLabels.slice(0, 10)))
    if (screenshots) await page.screenshot({ path: path.join(screenshots, 'jbrowse-tracks.png') })

    // The interactive view, from the Add menu
    await page.getByRole('button', { name: 'Add', exact: true }).click()
    await page.getByText('xrate analyses').click()
    await page.getByText('Any grammar (xrate phylo-grammar analysis)').click()
    const alignmentBox = page.locator('textarea[placeholder^="# STOCKHOLM"]')
    await alignmentBox.waitFor({ timeout: 30000 })
    check('the xrate view opens from the Add menu', true)
    await alignmentBox.fill(read('tests/data/tree.stk'))
    await page.getByLabel('Use my own grammar').check()
    await page.locator('textarea[placeholder="An xrate grammar"]').fill(read('grammars/conservation_phylohmm.eg'))
    await page.getByRole('button', { name: 'Run xrate' }).click()
    await page.getByText('Show an annotation on the genome').waitFor({ timeout: 60000 })
    const output = await page.locator('pre').filter({ hasText: '# STOCKHOLM' }).first().textContent()
    check('the view runs xrate and shows the annotated alignment', /#=GC CONSERVATION/.test(output))

    // Add a track from the view's results
    await page.getByLabel('Reference sequence').fill('chrT')
    await page.getByLabel('Start (1-based)').fill('1001')
    await page.getByRole('button', { name: 'Add track' }).click()
    await page.getByText('xrate gc:CONSERVATION (grammar)').first().waitFor({ timeout: 30000 })
    check('"Add track" adds the annotation to the genome view', true)
    await page.waitForTimeout(4000)
    check('no errors after adding the track', (await trackError.count()) === 0,
          (await trackError.allTextContents()).join(' | '))
    if (screenshots) await page.screenshot({ path: path.join(screenshots, 'jbrowse-view.png'), fullPage: true })

    // A built-in analysis: RNA structure with Pfold, on the riboswitch
    await page.getByRole('button', { name: 'Add', exact: true }).click()
    await page.getByText('xrate analyses').click()
    await page.getByText('RNA secondary structure (Pfold)').click()
    const analysisBox = page.locator('textarea[placeholder^="# STOCKHOLM 1.0 … (with"]')
    await analysisBox.waitFor({ timeout: 30000 })
    check('an analysis view opens from the Add menu', true)
    await analysisBox.fill(read('data/xrate/Purine.stock'))
    await page.getByRole('button', { name: 'Run', exact: true }).click()
    await page.getByText('Reproduce with the xrate program').waitFor({ timeout: 120000 })
    const summaryRow = page.locator('tr', { hasText: 'Predicted base pairs' }).first()
    const summaryRowText = await summaryRow.textContent({ timeout: 30000 }).catch((e) => String(e))
    if (screenshots) await page.screenshot({ path: path.join(screenshots, 'jbrowse-analysis-summary.png') })
    check('the analysis runs and shows its summary', /Predicted base pairs\s*\d+/.test(summaryRowText), summaryRowText)
    const location = page.locator('input[placeholder="Search for location"]').first()
    await location.fill('X83878.1:150-290')
    await location.press('Enter')
    await page.waitForTimeout(6000)
    const displayShown = (analysisId, trackId, display) =>
      page.evaluate(
        ([analysisId, trackId, display]) =>
          window.JBrowseSession.views[0].tracks.some(
            (track) =>
              new RegExp(`^xrate-${analysisId}-\\d+-${trackId}$`).test(track.configuration.trackId) &&
              track.displays[0].type === display,
          ),
        [analysisId, trackId, display],
      )
    for (const [id, display] of [['structures', 'LinearBasicDisplay'], ['paired', 'LinearWiggleDisplay']]) {
      check(`the analysis shows its "${id}" track in the genome view (${display})`, await displayShown('rna-structure', id, display))
    }
    // the base-pair tracks of the RNA plugins: one arc (an SVG path) per
    // predicted pair, and a painted Hi-C triangle
    const analysisTrack = (id) => page.locator(`[data-testid^="trackRenderingContainer-demo-view-xrate-rna-structure-"][data-testid$="-${id}"]`)
    // how many links the display of a base-pair track has loaded
    const arcsOf = (testId) =>
      page.evaluate((testId) => {
        const track = window.JBrowseSession.views[0].tracks.find((t) => testId.endsWith(`-${t.configuration.trackId}`))
        return Math.max(-1, ...[...(track?.displays[0].featurePayloads?.values() ?? [])].map(({ layers }) => layers[0].count))
      }, testId)
    const arcCount = await arcsOf(await analysisTrack('pairs').getAttribute('data-testid'))
    check('the analysis draws its base pairs as arcs (plugin-rna-arcs)', arcCount === 20, `${arcCount} arcs`)
    const painted = await analysisTrack('pair-probabilities')
      .locator('canvas')
      .evaluateAll((canvases) =>
        canvases.reduce((n, canvas) => {
          const { data } = canvas.getContext('2d').getImageData(0, 0, canvas.width, canvas.height)
          for (let k = 3; k < data.length; k += 4) if (data[k]) n++
          return n
        }, 0),
      )
    check('the analysis shows base-pair probabilities as a Hi-C triangle (plugin-rna-dotplot)', painted > 100, `${painted} pixels painted`)
    check('no errors in the analysis tracks', (await trackError.count()) === 0, (await trackError.allTextContents()).join(' | '))

    // a click on the structured region opens its details, where
    // plugin-rna-structure draws the structure from its attributes
    const regionTrack = analysisTrack('structures')
    await regionTrack.scrollIntoViewIfNeeded()
    if (screenshots) await page.screenshot({ path: path.join(screenshots, 'jbrowse-analysis-before-click.png') })
    // the middle of what the track has painted, in page coordinates
    const paintedPoint = await regionTrack.locator('canvas').evaluateAll((canvases) => {
      for (const canvas of canvases) {
        const { data } = canvas.getContext('2d').getImageData(0, 0, canvas.width, canvas.height)
        const box = canvas.getBoundingClientRect()
        const scale = canvas.width / box.width
        for (let y = 0; y < canvas.height; y++) {
          const row = []
          for (let x = 0; x < canvas.width; x++) if (data[4 * (y * canvas.width + x) + 3] > 200) row.push(x)
          if (row.length > 50) return { x: box.left + row[row.length >> 1] / scale, y: box.top + y / scale + 3 }
        }
      }
      return { x: 0, y: 0 }
    })

    // both ways of starting an analysis from the genome: a right click on a
    // feature, and a stretch dragged out on the ruler
    const offered = page.getByText('Run an xrate analysis here')
    await page.mouse.click(paintedPoint.x, paintedPoint.y, { button: 'right' })
    await offered.waitFor({ timeout: 10000 }).catch(() => {})
    check("a feature's context menu offers an analysis of its extent", await offered.isVisible())
    await page.keyboard.press('Escape')
    const ruler = await page.getByTestId('rubberband_controls').first().boundingBox()
    await page.mouse.move(ruler.x + 300, ruler.y + ruler.height / 2)
    await page.mouse.down()
    await page.mouse.move(ruler.x + 600, ruler.y + ruler.height / 2, { steps: 5 })
    await page.mouse.up()
    await page.getByText('Launch', { exact: true }).hover({ timeout: 10000 }).catch(() => {})
    await offered.waitFor({ timeout: 10000 }).catch(() => {})
    check('the rubber-band menu offers an analysis of the selection', await offered.isVisible())
    if (screenshots) await page.screenshot({ path: path.join(screenshots, 'jbrowse-rubberband.png'), clip: { x: 0, y: 0, width: 1400, height: 1000 } })
    await page.keyboard.press('Escape')
    await page.keyboard.press('Escape')
    await page.waitForTimeout(500)

    await page.mouse.click(paintedPoint.x, paintedPoint.y)
    const structurePanel = page.locator('[data-testid="rna-structure-panel"]')
    const drawn = await structurePanel
      .locator('svg[data-testid="rna-structure-diagram"]')
      .getAttribute('data-pairs', { timeout: 30000 })
      .catch((e) => String(e).split('\n')[0])
    const warnings = await structurePanel.locator('[data-testid="rna-structure-warning"]').allTextContents()
    check('the structured region opens as a drawn structure (plugin-rna-structure)', drawn === '20' && !warnings.length, `${drawn} pairs; ${warnings.join(' | ')}`)
    if (screenshots) await page.screenshot({ path: path.join(screenshots, 'jbrowse-analysis-structure.png') })
    await page.evaluate(() => window.JBrowseSession?.hideAllWidgets?.())
    if (screenshots) {
      await page.locator('[data-testid="view-container-demo-view"]').screenshot({ path: path.join(screenshots, 'jbrowse-analysis-tracks.png') })
      await page.screenshot({ path: path.join(screenshots, 'jbrowse-analysis.png') })
    }

    // In windows: tracks appear as windows finish and are updated in place
    // as more do; the final tracks hold the whole result.
    // the overlap follows from the tolerance: twice the longest base pair at
    // 0.1, so the window is raised to hold both overlaps and a core (the
    // riboswitch alignment is 104 columns, so 20 and 60 give three windows)
    await page.getByLabel('Longest base pair (columns)').fill('20')
    await page.getByLabel('Window (columns)').fill('60')
    // the newest run's tracks (track ids end in the run's time and the track)
    const newest = async (id) => {
      const ids = await page
        .locator(`[data-testid^="trackRenderingContainer-demo-view-xrate-rna-structure-"][data-testid$="-${id}"]`)
        .evaluateAll((elements) => elements.map((e) => e.getAttribute('data-testid')))
      const run = (testId) => Number(testId.match(/-(\d+)-[\w-]+$/)?.[1] ?? 0)
      return ids.sort((a, b) => run(a) - run(b)).at(-1)
    }
    const runAgain = async () => {
      await page.getByRole('button', { name: 'Run', exact: true }).click()
      await page.getByRole('button', { name: 'Run', exact: true }).waitFor({ timeout: 120000 })
      await page.getByText('Reproduce with the xrate program').waitFor({ timeout: 120000 })
      await page.waitForTimeout(4000)
      const row = await page.locator('tr', { hasText: 'Predicted base pairs' }).first().textContent()
      const windowsRow = await page.locator('tr', { hasText: 'Windows' }).first().textContent()
      const toleranceRow = await page.locator('tr', { hasText: 'Window tolerance' }).first().textContent().catch(() => '')
      const pairsTrack = await newest('pairs')
      const arcs = pairsTrack ? await arcsOf(pairsTrack) : -1
      return { predicted: Number(row.match(/(\d+)\s*$/)?.[1]), windows: Number(windowsRow.match(/Windows\s*(\d+)/)?.[1]), arcs, pairsTrack, toleranceRow }
    }
    const windowed = await runAgain()
    check('a windowed analysis draws every predicted pair once all windows are done', windowed.windows > 1 && windowed.arcs === windowed.predicted, JSON.stringify(windowed))
    check('the summary says how safe the windowing is, and where the figure comes from',
          /Window tolerance/.test(windowed.toleranceRow) && /0\.1/.test(windowed.toleranceRow) && /longest base pair/.test(windowed.toleranceRow),
          windowed.toleranceRow)
    const savedText = await page.getByText(/\d+ saved \(/).textContent().catch(() => '')
    check('the view says how many results are saved', /\d+ saved/.test(savedText), savedText)

    // the same analysis again: every run is answered from the saved results
    const again = await runAgain()
    const reused = await page.getByText(/xrate runs reused saved results/).textContent().catch(() => '')
    check('an identical analysis reuses saved results', /^All \d+ xrate runs reused/.test(reused), reused)
    check('saved results give the same tracks', again.arcs === windowed.arcs && again.pairsTrack !== windowed.pairsTrack, JSON.stringify(again))
    check('no errors in the windowed analysis tracks', (await trackError.count()) === 0, (await trackError.allTextContents()).join(' | '))
    if (screenshots) await page.screenshot({ path: path.join(screenshots, 'jbrowse-analysis-windowed.png') })

    // The phylo-HMM analyses, on the little mammal alignment at chrT:1001.
    // Each opens from the Add menu, runs its stages, and puts its tracks in
    // the genome view.
    const goTo = async (loc) => {
      const box = page.locator('input[placeholder="Search for location"]').first()
      await box.fill(loc)
      await box.press('Enter')
      await page.waitForTimeout(6000)
    }
    // JBrowse mounts the views on screen and no others, so an analysis view
    // under a page of finished ones never draws its summary: close them, as
    // a reader would, keeping the tracks they left in the genome view. Waiting
    // for them to go keeps a step from filling the last one's alignment box
    // before the new view has mounted.
    const closeAnalyses = async () => {
      await page.evaluate(() => {
        const session = window.JBrowseSession
        for (const view of [...session.views]) {
          if (view.type === 'XrateAnalysisView' && !view.running) {
            session.removeView(view)
          }
        }
      })
      await page.locator('textarea[placeholder^="# STOCKHOLM 1.0 \u2026 (with"]').first().waitFor({ state: 'detached', timeout: 30000 })
    }
    const runAnalysis = async (menuItem, alignmentFile, fields = {}) => {
      await closeAnalyses()
      await page.getByRole('button', { name: 'Add', exact: true }).click()
      await page.getByText('xrate analyses').click()
      await page.getByText(menuItem).click()
      const box = page.locator('textarea[placeholder^="# STOCKHOLM 1.0 \u2026 (with"]').last()
      await box.waitFor({ timeout: 30000 })
      await box.fill(read(alignmentFile))
      for (const [label, value] of Object.entries(fields)) await page.getByLabel(label).last().fill(value)
      await page.getByRole('button', { name: 'Run', exact: true }).last().click()
      await page.getByText('Reproduce with the xrate program').last().waitFor({ timeout: 180000 })
    }
    // the summary row whose first cell is exactly this label (several rows
    // mention "codons" or "window" in their detail text)
    const summaryValue = async (label) =>
      (await page
        .locator('tr')
        .filter({ has: page.getByRole('cell', { name: label, exact: true }) })
        .last()
        .textContent({ timeout: 30000 })
        .catch((e) => String(e))) ?? ''

    // the mammal alignment's rows are not named NAME/start-end, so the view
    // needs to be told where it is in the genome, as for the XrateView above
    await runAnalysis('Conserved and accelerated regions', 'tests/data/tree.stk', {
      'Reference sequence': 'chrT',
      'Start (1-based)': '1001',
    })
    check('the conservation analysis trains a neutral model and reports it', /HKY85/.test(await summaryValue('Neutral model')),
          await summaryValue('Neutral model'))
    check('the conservation analysis says its single window is exact', /exact/.test(await summaryValue('Windows')),
          await summaryValue('Windows'))
    await goTo('chrT:981-1066')
    for (const [trackId, display] of [['rate', 'LinearBasicDisplay'], ['conserved', 'LinearWiggleDisplay'], ['mean-rate', 'LinearWiggleDisplay']]) {
      check(`the conservation analysis shows its "${trackId}" track (${display})`, await displayShown('conservation', trackId, display))
    }
    check('no errors in the conservation tracks', (await trackError.count()) === 0, (await trackError.allTextContents()).join(' | '))
    if (screenshots) await page.screenshot({ path: path.join(screenshots, 'jbrowse-conservation.png'), fullPage: true })

    await runAnalysis('Lineage-specific acceleration', 'tests/data/tree.stk', {
      'Reference sequence': 'chrT',
      'Start (1-based)': '1001',
    })
    const branches = await summaryValue('Accelerated branches')
    check('the lineage analysis says which branches it called, by name', /Accelerated branches/.test(branches), branches)
    check('the lineage analysis fits three rates in order', /conserved [\d.]+, neutral [\d.]+, accelerated [\d.]+/.test(await summaryValue('Rates')),
          await summaryValue('Rates'))
    await goTo('chrT:981-1066')
    for (const [trackId, display] of [['branch', 'LinearBasicDisplay'], ['class', 'LinearBasicDisplay'], ['accelerated', 'LinearWiggleDisplay']]) {
      check(`the lineage analysis shows its "${trackId}" track (${display})`, await displayShown('lineage', trackId, display))
    }
    // the per-branch wiggles: at most one for each branch it called, not one
    // for every branch of the tree
    const branchWiggles = await page.evaluate(() =>
      window.JBrowseSession.views[0].tracks.filter((t) => /^xrate-lineage-\d+-acc-/.test(t.configuration.trackId)).length,
    )
    check('the lineage analysis shows a wiggle only for the branches it called', branchWiggles < 6, `${branchWiggles} per-branch tracks`)
    check('no errors in the lineage tracks', (await trackError.count()) === 0, (await trackError.allTextContents()).join(' | '))
    if (screenshots) await page.screenshot({ path: path.join(screenshots, 'jbrowse-lineage.png'), fullPage: true })

    // dN/dS: a codon analysis, so the 46-column alignment is trimmed to 15
    // codons and the two stop codons in mouse and rat become gaps
    await runAnalysis('dN/dS (selection on a coding sequence)', 'tests/data/tree.stk', {
      'Reference sequence': 'chrT',
      'Start (1-based)': '1001',
    })
    const codons = await summaryValue('Codons')
    check('the dN/dS analysis trims to whole codons and gaps the stop codons', /15.*stop codons replaced with gaps/s.test(codons), codons)
    const omega = await summaryValue('\u03c9 (dN/dS)')
    check('the dN/dS analysis reports omega and the likelihood-ratio test', /[\d.]/.test(omega), omega)
    check('the dN/dS analysis tests omega against 1', /p = /.test(await summaryValue('Likelihood-ratio test')),
          await summaryValue('Likelihood-ratio test'))
    await goTo('chrT:981-1066')
    for (const [trackId, display] of [['omega', 'LinearBasicDisplay'], ['mean-omega', 'LinearWiggleDisplay'], ['positive', 'LinearWiggleDisplay']]) {
      check(`the dN/dS analysis shows its "${trackId}" track (${display})`, await displayShown('dnds', trackId, display))
    }
    check('no errors in the dN/dS tracks', (await trackError.count()) === 0, (await trackError.allTextContents()).join(' | '))
    if (screenshots) await page.screenshot({ path: path.join(screenshots, 'jbrowse-dnds.png'), fullPage: true })

    // Aligning in the browser: the view takes unaligned FASTA and runs the
    // registered AlignmentSource over it, which loads the aligner's wasm. The
    // query here is the reference with substitutions and a three-base
    // deletion, so the result must be as long as the reference and hold one
    // gap of three.
    const reference = read('data/viral/hiv-1-hxb2.fa')
      .split('\n')
      .slice(1)
      .join('')
      .slice(0, 900)
    const query = [...reference.slice(0, 300), ...reference.slice(303)]
      .map((base, i) => (i % 97 === 50 ? { A: 'C', C: 'A', G: 'T', T: 'G' }[base] ?? base : base))
      .join('')
    await closeAnalyses()
    await page.getByRole('button', { name: 'Add', exact: true }).click()
    await page.getByText('xrate analyses').click()
    await page.getByTestId('cascading-menuitem-conserved_and_accelerated_regions').click()
    const alignBox = page.locator('textarea[placeholder^="# STOCKHOLM 1.0 … (with"]').last()
    await alignBox.waitFor({ timeout: 30000 })
    await alignBox.fill(`>reference\n${reference}\n>query\n${query}\n`)
    const alignButton = page.getByRole('button', { name: 'Align these sequences' }).last()
    await alignButton.waitFor({ timeout: 30000 })
    check('the view offers to align unaligned sequences', await alignButton.isVisible())
    await alignButton.click()
    await page.getByText(/Nextclade aligner/).last().waitFor({ timeout: 120000 })
    const aligned = await alignBox.inputValue()
    const alignedRows = aligned
      .split('\n')
      .filter((line) => line && !line.startsWith('#') && !line.startsWith('//'))
      .map((line) => line.split(/\s+/)[1])
    check('aligning in the browser returns Stockholm with both rows in reference coordinates',
          alignedRows.length === 2 && alignedRows.every((row) => row.length === reference.length),
          `${alignedRows.length} rows of ${alignedRows.map((r) => r?.length).join(', ')}, reference ${reference.length}`)
    check('the query keeps its three-base deletion as a gap of three',
          /^[^-]+---[^-]+$/.test(alignedRows[1] ?? ''),
          (alignedRows[1] ?? '').replace(/[ACGTN]+/g, (m) => `(${m.length})`))
    const provenance = await page.getByText(/Nextclade aligner/).last().textContent()
    check('the alignment says where it came from', /min seed cover/.test(provenance), provenance)

    // Training a grammar: the view fetches the grammar library, trains the
    // grammar it is given by EM, and shows what each round did. Restricting
    // the run to a region is checked on the same view.
    await closeAnalyses()
    await page.getByRole('button', { name: 'Add', exact: true }).click()
    await page.getByText('xrate analyses').click()
    await page.getByTestId('cascading-menuitem-train_a_grammar').click()
    const trainBox = page.locator('textarea[placeholder^="# STOCKHOLM 1.0 … (with"]').last()
    await trainBox.waitFor({ timeout: 30000 })
    const libraryField = page.getByLabel('Grammar from the library').last()
    await libraryField.waitFor({ timeout: 30000 })
    // the library index is fetched from dist/grammars/, not bundled
    const libraryCount = await page
      .locator('p', { hasText: /^\d+ grammars$/ })
      .last()
      .textContent({ timeout: 60000 })
      .catch((e) => String(e))
    check('the view lists the grammar library it fetched', /^[1-9]\d* grammars$/.test(libraryCount ?? ''), libraryCount)
    // the grammar text area describes whatever grammar is in it
    const grammarNote = await page.getByText(/emitting state/).last().textContent().catch((e) => String(e))
    check('the view describes the grammar it holds', /emitting state/.test(grammarNote ?? ''), grammarNote)
    check('the run covers the whole alignment to begin with',
          await page.getByText('Running on the whole alignment.').last().isVisible())
    await trainBox.fill(read('tests/data/tree.stk'))
    // tree.stk's rows carry no coordinates, so the reference sequence has to
    // be named before the run can start
    await page.getByLabel('Reference sequence').last().fill('chrT')
    await page.getByLabel('Most rounds').last().fill('3')
    await page.getByRole('button', { name: 'Run', exact: true }).last().click()
    await page.getByText('EM rounds').last().waitFor({ timeout: 300000 })
    const roundsTable = page.locator('table', { hasText: 'Log-likelihood (bits)' }).last()
    // count() does not wait, so wait for the first row to be there
    await roundsTable.locator('tbody tr').first().waitFor({ timeout: 60000 })
    const roundRows = await roundsTable.locator('tbody tr').count()
    check('training reports one row per EM round', roundRows >= 1 && roundRows <= 3, `${roundRows} rows`)
    const firstRound = await roundsTable.locator('tbody tr').first().textContent()
    check('each round carries a log-likelihood in bits', /-?\d+(\.\d+)?/.test(firstRound ?? ''), firstRound)
    // by the row's own label, since the dN/dS view's likelihood-ratio row
    // mentions log-likelihoods too
    const trainedSummary = await summaryValue('Log-likelihood')
    check('the summary gives the best log-likelihood in bits',
          /Log-likelihood\s*-\d+(\.\d+)?\s*bits/.test(trainedSummary ?? ''), trainedSummary)
    const parametersTable = page.locator('table', { hasText: 'Trained' }).last()
    await parametersTable.locator('tbody tr').first().waitFor({ timeout: 60000 })
    const firstParameter = await parametersTable.locator('tbody tr').first().textContent()
    check('training reports the parameters it moved, with start and trained values',
          /^[A-Za-z_][\w]*-?\d/.test((firstParameter ?? '').replace(/\s+/g, '')), firstParameter)
    const trainedFile = page.getByRole('button', { name: 'trained.eg' }).last()
    check('the trained grammar is offered for download', await trainedFile.isVisible())

    // Restricting the run: the button takes the region the genome view shows,
    // and the view says how many columns of the alignment that covers.
    await page.getByRole('button', { name: 'Restrict to the visible region' }).last().click()
    const restricted = await page.getByText(/^Running on /).last().textContent({ timeout: 30000 }).catch((e) => String(e))
    check('the view runs on the region it is given, at whole-base coordinates',
          /^Running on \S+:[\d,]+-[\d,]+ —/.test(restricted ?? ''), restricted)
    // put the alignment inside that region, so the restriction covers it all:
    // tree.stk is 46 columns with no gaps in its first row
    const from = Number((/:([\d,]+)-/.exec(restricted ?? '')?.[1] ?? '0').replace(/,/g, ''))
    await page.getByLabel('Start (1-based)').last().fill(String(from))
    const covering = page.getByText(/of the alignment's \d+ columns/).last()
    await covering.waitFor({ timeout: 30000 })
    const coveringText = await covering.textContent()
    check('the view counts the alignment columns the region covers',
          /46 of the alignment's 46 columns/.test(coveringText ?? ''), coveringText)
    await page.getByRole('button', { name: 'Use the whole alignment' }).last().click()
    check('the restriction can be lifted again',
          await page.getByText('Running on the whole alignment.').last().isVisible())
    if (screenshots) await page.screenshot({ path: path.join(screenshots, 'jbrowse-training.png'), fullPage: true })

    check('no uncaught errors in the page', errors.length === 0, errors.join(' | '))
  } catch (err) {
    check('end-to-end test ran', false, err.message.split('\n').slice(0, 12).join(' / '))
  } finally {
    await browser.close()
    server.close()
  }
  console.log(`# ${count} checks, ${failures} failed`)
  process.exitCode = failures ? 1 : 0
}
