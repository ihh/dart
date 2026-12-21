// End-to-end test: serves JBrowse Web with the built plugin (pnpm build) and
// a purine riboswitch on a small FASTA genome (test/purine.mjs), then drives
// it in headless Chromium with Playwright.
//
//   node test/e2e.mjs [screenshot-directory]
//
// JBrowse Web is downloaded from its GitHub release into .jbrowse/ on first
// use (set JBROWSE_WEB to use another copy). `node test/e2e.mjs --serve`
// just serves the demo, at the printed URL, for trying the plugin by hand.

import { execFileSync } from 'node:child_process'
import fs from 'node:fs'
import http from 'node:http'
import path from 'node:path'
import { createRequire } from 'node:module'
import { fileURLToPath } from 'node:url'

import { FLANK, demo } from './purine.mjs'

const JBROWSE_VERSION = '4.3.0'
const plugin = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..')
const workspace = path.resolve(plugin, '../..')
const serveOnly = process.argv[2] === '--serve'
const screenshots = serveOnly ? undefined : process.argv[2]

async function jbrowseWeb() {
  if (process.env.JBROWSE_WEB) return path.resolve(process.env.JBROWSE_WEB)
  const dir = path.join(workspace, '.jbrowse', `jbrowse-web-${JBROWSE_VERSION}`)
  if (!fs.existsSync(path.join(dir, 'index.html'))) {
    const url = `https://github.com/GMOD/jbrowse-components/releases/download/v${JBROWSE_VERSION}/jbrowse-web-v${JBROWSE_VERSION}.zip`
    console.log(`# downloading ${url}`)
    const response = await fetch(url)
    if (!response.ok) throw new Error(`could not download JBrowse Web: ${response.status}`)
    fs.mkdirSync(dir, { recursive: true })
    const zip = path.join(dir, '..', 'jbrowse-web.zip')
    fs.writeFileSync(zip, Buffer.from(await response.arrayBuffer()))
    execFileSync('unzip', ['-q', '-o', zip, '-d', dir])
    fs.rmSync(zip)
  }
  return dir
}

const { name, sequence, pairs } = demo()
// the riboswitch, with a few bases either side (1-based, as JBrowse shows)
const RIBOSWITCH = `chrT:${FLANK - 9}-${FLANK + 110}`
const AROUND = `chrT:${FLANK - 700}-${FLANK + 800}`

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
    // Waits for the display to draw (again, if there is a `change`), then
    // reads its canvas: how many pixels are painted, the most opaque, and how
    // many are more than 40% opaque; and the bins it drew.
    const firstBase = Math.min(...pairs.map(([i]) => i))
    const drawn = async (trackId, change) => {
      await page.evaluate(`window.__before = ${change ? `${display(trackId)}?.renderingImageData` : 'null'}`)
      await change?.()
      await page.waitForFunction(
        `(() => { const d = ${display(trackId)}; return d && (d.error || (d.renderingImageData && d.renderingImageData !== window.__before && d.fullyDrawn)) })()`,
        null,
        { timeout: 60000 },
      )
      const result = await page.evaluate(`(() => {
        const d = ${display(trackId)}
        if (d.error) return { error: String(d.error) }
        const canvas = d.ref
        const { data } = canvas.getContext('2d').getImageData(0, 0, canvas.width, canvas.height)
        let painted = 0, maxAlpha = 0, opaque = 0
        for (let k = 3; k < data.length; k += 4) {
          if (data[k]) painted++
          if (data[k] > maxAlpha) maxAlpha = data[k]
          if (data[k] > 102) opaque++
        }
        return { painted, maxAlpha, opaque, items: d.flatbushItems.length, maxScore: d.maxScore,
                 firstBin: Math.min(...d.flatbushItems.map((item) => item.bin1)),
                 color: d.rendererConfig.color, bpPerPx: window.JBrowseSession.views[0].bpPerPx }
      })()`)
      // the bin size, from the bin of the riboswitch's first paired base
      result.binSize = [1, 2, 5, 10, 20, 50].find((size) => Math.floor(firstBase / size) === result.firstBin)
      return result
    }
    const trackErrors = page.getByText(/Error:|failed/i)
    const navTo = (loc) => () => page.evaluate(`window.JBrowseSession.views[0].navToLocString(${JSON.stringify(loc)})`)

    // Full zoom: one diamond per pair
    await page.getByText('Base-pair probabilities (inline pairs)').first().waitFor({ timeout: 60000 })
    const full = await drawn('bpp-inline')
    check('the inline-pairs track draws at full zoom', !full.error && full.painted > 1000, JSON.stringify(full))
    check('at full zoom, with 1 bp bins, every pair is drawn', full.binSize === 1 && full.items === pairs.length, JSON.stringify(full))
    // the Hi-C default would saturate every pair above 1/20 of the maximum
    check('colors are probabilities, not normalized to the strongest pair',
          full.maxAlpha >= 240 && full.maxAlpha <= 249 && full.maxScore === 0.97, JSON.stringify(full))
    check('the plugin gave the track its probability color', /useLogScale/.test(full.color ?? ''), full.color)
    const bedpe = await drawn('bpp-bedpe')
    check('the BEDPE track draws the same pairs', !bedpe.error && bedpe.items === pairs.length && bedpe.painted > 1000, JSON.stringify(bedpe))
    check('no track errors at full zoom', (await trackErrors.count()) === 0, (await trackErrors.allTextContents()).join(' | '))
    await shot('dotplot-full-zoom.png')

    // Zoomed out: coarser bins, each with the maximum probability in it
    const out = await drawn('bpp-inline', navTo(AROUND))
    check('zoomed out, the track still draws', !out.error && out.painted > 50, JSON.stringify(out))
    check('zoomed out, pairs are binned (2 bp bins, fewer than pairs)', out.binSize === 2 && out.items > 0 && out.items < pairs.length, JSON.stringify(out))
    check('a bin holds the maximum probability of its pairs, not the sum', out.maxScore === 0.97, JSON.stringify(out))
    await shot('dotplot-zoomed-out.png')
    const whole = await drawn('bpp-inline', navTo(`chrT:1-${sequence.length}`))
    check('the whole chromosome draws, with 5 bp bins', !whole.error && whole.painted > 10 && whole.binSize === 5 && whole.items < out.items, JSON.stringify(whole))
    await shot('dotplot-whole-chromosome.png')

    // Back to full zoom, for the tooltip, the run-time track and the log scale
    const linear = await drawn('bpp-inline', navTo(RIBOSWITCH))

    // Hovering over the most opaque diamond (from its top corner, a few
    // pixels down) shows its probability
    const strongest = await page.evaluate(`(() => {
      const canvas = ${display('bpp-inline')}.ref
      const { data } = canvas.getContext('2d').getImageData(0, 0, canvas.width, canvas.height)
      let best = 0
      for (let k = 3; k < data.length; k += 4) if (data[k] > data[best]) best = k
      const box = canvas.getBoundingClientRect()
      const scale = canvas.width / box.width
      const pixel = (best - 3) / 4
      return { x: box.left + (pixel % canvas.width) / scale, y: box.top + Math.floor(pixel / canvas.width) / scale + 4 }
    })()`)
    await page.mouse.move(strongest.x, strongest.y)
    const tooltip = page.getByText(/^Score: /)
    await tooltip.first().waitFor({ timeout: 10000 }).catch(() => {})
    const score = (await tooltip.allTextContents()).join(' | ')
    check('hovering over a pair shows its probability', score === 'Score: 0.97', score || 'no tooltip')
    await page.mouse.move(0, 0)

    // A track added at run time, as an xrate analysis would add one; its
    // config has no display: the plugin supplies it
    const runtime = await drawn('xrate-bpp', async () => {
      await page.evaluate(`(() => {
        const session = window.JBrowseSession
        session.views[0].hideTrack('bpp-bedpe')
        session.addTrackConf({
          type: 'HicTrack',
          trackId: 'xrate-bpp',
          name: 'xrate base-pair probabilities (added at run time)',
          assemblyNames: ['purine'],
          adapter: { type: 'BasePairProbabilityAdapter', refName: 'chrT', pairs: ${JSON.stringify(pairs)}, minProbability: 0.5 },
        })
        session.views[0].showTrack('xrate-bpp', {}, { mode: 'adjust' })
      })()`)
    })
    const strong = pairs.filter(([, , p]) => p >= 0.5).length
    check('a track added with session.addTrackConf and view.showTrack draws', !runtime.error && runtime.painted > 1000, JSON.stringify(runtime))
    check('minProbability leaves out the weak pairs', runtime.items === strong, `${runtime.items} items, ${strong} pairs with p >= 0.5`)
    check('the run-time track got the probability color', /useLogScale/.test(runtime.color ?? ''), runtime.color)
    await shot('dotplot-runtime-track.png')

    // The track menu's log scale makes weak pairs visible
    const log = await drawn('bpp-inline', () => page.evaluate(`${display('bpp-inline')}.setUseLogScale(true)`))
    check('"Use log scale" makes the weak pairs stronger', !log.error && log.opaque > linear.opaque * 1.2, `${linear.opaque} -> ${log.opaque} pixels over 40%`)
    await shot('dotplot-log-scale.png')

    check('no track errors', (await trackErrors.count()) === 0, (await trackErrors.allTextContents()).join(' | '))
    check('no errors in the page or the console', errors.length === 0, errors.join(' | '))
  } catch (err) {
    check('end-to-end test ran', false, err.message.split('\n')[0])
  } finally {
    await browser.close()
    server.close()
  }
  console.log(`# ${count} checks, ${failures} failed`)
  process.exitCode = failures ? 1 : 0
}
