// End-to-end test: serves JBrowse Web with the built plugin (pnpm build) and
// a purine riboswitch on a small FASTA genome (test/purine.mjs), then drives
// it in headless Chromium with Playwright.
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

import { FLANK, demo } from './purine.mjs'

const plugin = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..')
const workspace = path.resolve(plugin, '../..')
const serveOnly = process.argv[2] === '--serve'
const screenshots = serveOnly ? undefined : process.argv[2]

const { name, sequence, pairs } = demo()
// the riboswitch, with a few bases either side (1-based, as JBrowse shows)
const RIBOSWITCH = `chrT:${FLANK - 9}-${FLANK + 110}`

function config(base) {
  const track = (trackId, trackName, adapter) => ({
    type: 'HicTrack',
    trackId,
    name: trackName,
    category: ['RNA structure'],
    assemblyNames: ['purine'],
    adapter: { type: 'BasePairProbabilityAdapter', refName: 'chrT', ...adapter },
    // tall enough for the riboswitch's outer helix at full zoom
    displays: [{ type: 'LinearHicDisplay', height: 420 }],
  })
  return {
    configuration: { disableAnalytics: true },
    plugins: [{ name: 'RnaDotplot', esmUrl: `${base}/plugin/jbrowse-plugin-rna-dotplot.js` }],
    assemblies: [
      {
        name: 'purine',
        sequence: {
          type: 'ReferenceSequenceTrack',
          trackId: 'purine-sequence',
          adapter: { type: 'UnindexedFastaAdapter', fastaLocation: { uri: `${base}/data/purine.fa`, locationType: 'UriLocation' } },
        },
      },
    ],
    tracks: [
      track('bpp-inline', 'Base-pair probabilities (inline pairs)', { pairs }),
      track('bpp-bedpe', 'Base-pair probabilities (BEDPE)', {
        pairsLocation: { uri: `${base}/data/purine.bedpe`, locationType: 'UriLocation' },
      }),
    ],
    defaultSession: {
      name: 'RNA dot plot demo',
      views: [
        {
          id: 'demo-view',
          type: 'LinearGenomeView',
          init: { assembly: 'purine', loc: RIBOSWITCH, tracks: ['bpp-inline', 'bpp-bedpe'] },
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

const dataDir = path.join(workspace, '.jbrowse', 'data-rna-dotplot')
fs.mkdirSync(dataDir, { recursive: true })
fs.writeFileSync(path.join(dataDir, 'purine.fa'), `>chrT ${name} at ${FLANK + 1}-${FLANK + 100}\n${sequence.match(/.{1,60}/g).join('\n')}\n`)
fs.writeFileSync(
  path.join(dataDir, 'purine.bedpe'),
  pairs.map(([i, j, p], k) => ['chrT', i, i + 1, 'chrT', j, j + 1, `pair${k + 1}`, p].join('\t')).join('\n') + '\n',
)

const server = await serve([
  ['/plugin/', path.join(plugin, 'dist')],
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
  const check = (checkName, ok, detail = '') => {
    count++
    if (!ok) failures++
    console.log(`${ok ? 'ok' : 'not ok'} - ${checkName}${!ok && detail ? `: ${detail}` : ''}`)
  }
  if (screenshots) fs.mkdirSync(screenshots, { recursive: true })
  const browser = await chromium.launch()
  try {
    const page = await browser.newPage({ viewport: { width: 1400, height: 1200 }, deviceScaleFactor: screenshots ? 2 : 1 })
    const errors = []
    page.on('pageerror', (err) => errors.push(err.message))
    page.on('console', (message) => {
      if (message.type() === 'error') errors.push(message.text())
    })
    const shot = async (file) => {
      if (screenshots) await page.screenshot({ path: path.join(screenshots, file) })
    }
    await page.goto(url)

    // The display of a track, and what it has drawn
    const display = (trackId) =>
      `window.JBrowseSession?.views[0]?.tracks.find((t) => t.configuration.trackId === ${JSON.stringify(trackId)})?.displays[0]`
    // Waits for the display to load what the view shows (again, if there is a
    // `change`), then reads the bins it drew and the most opaque pixel of its
    // canvas.
    const drawn = async (trackId, change) => {
      await page.evaluate(`window.__before = ${change ? `${display(trackId)}?.rpcData` : 'null'}`)
      await change?.()
      await page.waitForFunction(
        `(() => { const d = ${display(trackId)}; return d && (d.error || (d.rpcData && d.rpcData !== window.__before)) })()`,
        null,
        { timeout: 60000 },
      )
      // let the canvas follow the data
      await page.waitForTimeout(1000)
      const canvases = page.getByTestId(`trackRenderingContainer-demo-view-${trackId}`).locator('canvas')
      const { painted, strongest } = await canvases.evaluateAll((all) => {
        const best = { painted: 0, strongest: { alpha: 0, x: 0, y: 0 } }
        for (const canvas of all) {
          const { data } = canvas.getContext('2d').getImageData(0, 0, canvas.width, canvas.height)
          const box = canvas.getBoundingClientRect()
          for (let k = 3; k < data.length; k += 4) {
            if (data[k]) best.painted++
            if (data[k] > best.strongest.alpha) {
              const pixel = (k - 3) / 4
              const scale = canvas.width / box.width
              best.strongest = { alpha: data[k], x: box.left + (pixel % canvas.width) / scale, y: box.top + Math.floor(pixel / canvas.width) / scale }
            }
          }
        }
        return best
      })
      const { error, bins, binSize, maxScore } = await page.evaluate(`(() => {
        const d = ${display(trackId)}
        return { error: d.error && String(d.error), bins: d.rpcData?.numContacts, binSize: d.rpcData?.binSize, maxScore: d.rpcData?.maxScore }
      })()`)
      return { error, bins, binSize, maxScore: Math.round(maxScore * 1000) / 1000, painted, strongest }
    }
    const navTo = (loc) => () => page.evaluate(`window.JBrowseSession.views[0].navToLocString(${JSON.stringify(loc)})`)

    // Full zoom: one diamond per pair
    await page.getByText('Base-pair probabilities (inline pairs)').first().waitFor({ timeout: 60000 })
    const full = await drawn('bpp-inline')
    check('the inline-pairs track draws at full zoom', !full.error && full.painted > 1000, JSON.stringify(full))
    check('at full zoom, with 1 bp bins, every pair is drawn', full.binSize === 1 && full.bins === pairs.length, JSON.stringify(full))
    check('the key says what the color is', (await page.getByText('Pairing probability').count()) > 0)
    const bedpe = await drawn('bpp-bedpe')
    check('the BEDPE track draws the same pairs', !bedpe.error && bedpe.bins === pairs.length && bedpe.painted > 1000, JSON.stringify(bedpe))
    await shot('dotplot-full-zoom.png')

    // Hovering over a strong diamond (from its top corner, a few pixels down)
    // shows its probability
    await page.mouse.move(full.strongest.x, full.strongest.y + 1)
    await page.mouse.move(full.strongest.x, full.strongest.y + 4, { steps: 3 })
    const tooltip = page.getByText(/0\.\d+/).filter({ hasText: /score|count|probability|contact/i })
    await tooltip.first().waitFor({ timeout: 10000 }).catch(() => {})
    const shown = (await tooltip.allTextContents()).join(' | ')
    check('hovering over a pair shows its probability', /0\.9\d*/.test(shown), shown || 'no tooltip')
    await shot('dotplot-tooltip.png')
    await page.mouse.move(0, 0)

    // Zoomed out: coarser bins, each with the maximum probability in it
    const out = await drawn('bpp-inline', navTo(`chrT:1-${sequence.length}`))
    check('the whole chromosome draws, with coarser bins', !out.error && out.painted > 10 && out.binSize === 5 && out.bins < pairs.length, JSON.stringify(out))
    check('a bin holds the maximum probability of its pairs, not the sum', out.maxScore === 0.97, JSON.stringify(out))
    await shot('dotplot-whole-chromosome.png')
    await drawn('bpp-inline', navTo(RIBOSWITCH))

    // A track added at run time, as an xrate analysis would add one; its
    // config has no display: the plugin supplies it. Its one pair is weak, and
    // must look weak: the Hi-C display's own scale would saturate it.
    const add = (trackId, trackPairs, minProbability) => () =>
      page.evaluate(
        ([trackId, pairs, minProbability]) => {
          const session = window.JBrowseSession
          for (const track of [...session.views[0].tracks]) session.views[0].hideTrack(track.configuration.trackId)
          session.addSessionTrackConf({
            type: 'HicTrack',
            trackId,
            name: `${trackId} (added at run time)`,
            assemblyNames: ['purine'],
            adapter: { type: 'BasePairProbabilityAdapter', refName: 'chrT', pairs, minProbability },
          })
          session.views[0].showTrack(trackId)
        },
        [trackId, trackPairs, minProbability],
      )
    // the shortest pair, which is in view at any track height
    const [i, j] = pairs.reduce((a, b) => (b[1] - b[0] < a[1] - a[0] ? b : a))
    const weak = await drawn('weak-pair', add('weak-pair', [[i, j, 0.2]], 0))
    check('colors are probabilities, not relative to the strongest pair', weak.painted > 0 && weak.strongest.alpha > 25 && weak.strongest.alpha < 90, JSON.stringify(weak))
    const strong = pairs.filter(([, , p]) => p >= 0.5).length
    const runtime = await drawn('strong-pairs', add('strong-pairs', pairs, 0.5))
    check('minProbability leaves out the weak pairs', runtime.bins === strong, `${runtime.bins} bins, ${strong} pairs with p >= 0.5`)
    await shot('dotplot-runtime-track.png')
    check('no uncaught errors or console errors in the page', errors.length === 0, errors.join(' | '))
  } catch (err) {
    check('end-to-end test ran', false, err.message.split('\n')[0])
  } finally {
    await browser.close()
    server.close()
  }
  console.log(`# ${count} checks, ${failures} failed`)
  process.exitCode = failures ? 1 : 0
}
