// End-to-end test: serves JBrowse Web with the built plugin (pnpm build) and
// a demo genome holding two purine riboswitches, then drives it in headless
// Chromium with Playwright.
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

const JBROWSE_VERSION = '4.3.0'
const plugin = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..')
const workspace = path.resolve(plugin, '../..')
// the test data (test/data)
const here = path.join(plugin, 'test')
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

// Two rows of Rfam's purine riboswitch alignment, ungapped, each with the
// consensus structure (SS_cons) restricted to the pairs both of whose bases
// it has: X83878.1 is the xpt-pbuX guanine riboswitch of B. subtilis.
function riboswitch(name) {
  const stockholm = fs.readFileSync(path.join(here, 'data/purine.stock'), 'utf8')
  const ss = /^#=GC SS_cons\s+(\S+)/m.exec(stockholm)[1]
  const row = stockholm
    .split('\n')
    .filter((line) => line.startsWith(`${name} `))
    .map((line) => line.split(/\s+/)[1])
    .join('')
  const partner = new Map()
  const open = []
  ;[...ss].forEach((c, k) => {
    if (c === '<') open.push(k)
    if (c === '>') {
      const o = open.pop()
      partner.set(o, k).set(k, o)
    }
  })
  const gap = (c) => c === '-' || c === '.'
  let sequence = ''
  let structure = ''
  ;[...row].forEach((c, k) => {
    if (gap(c)) return
    sequence += c.toUpperCase().replace('U', 'T')
    const m = partner.get(k)
    structure += m === undefined || gap(row[m]) ? '.' : ss[k]
  })
  return { name: name.split('/')[0], sequence, structure }
}

// [k, l] index pairs of a '<>' structure string
function stringPairs(structure) {
  const open = []
  const pairs = []
  ;[...structure].forEach((c, k) => {
    if (c === '<') open.push(k)
    if (c === '>') pairs.push([open.pop(), k])
  })
  return pairs.sort((a, b) => a[0] - b[0])
}

const reverseComplement = (s) => [...s].reverse().map((c) => ({ A: 'T', C: 'G', G: 'C', T: 'A' })[c]).join('')

// The demo genome: chrT holds riboswitch R1 at 301-400 on the plus strand and
// R2 at 701-800 on the minus strand, between stretches of pseudo-random
// sequence.
const R1 = { ...riboswitch('X83878.1/168-267'), start: 300, strand: 1 }
const R2 = { ...riboswitch('Z99107.2/86084-86183'), start: 700, strand: -1 }
function demoGenome() {
  let seed = 11
  const random = (n) =>
    Array.from({ length: n }, () => 'ACGT'[(seed = (seed * 1103515245 + 12345) % 2147483648) % 4]).join('')
  return random(300) + R1.sequence + random(300) + reverseComplement(R2.sequence) + random(300)
}

// genome pairs [i, j] (0-based, i < j) of a riboswitch's structure
function genomePairs(r) {
  const end = r.start + r.sequence.length
  const position = (k) => (r.strand === -1 ? end - 1 - k : r.start + k)
  return stringPairs(r.structure)
    .map(([k, l]) => [position(k), position(l)].sort((a, b) => a - b))
    .sort((a, b) => a[0] - b[0])
}

// Inline pairs for R1, with made-up probabilities, as a structure predictor
// might give: high in the middle of each helix, lower at its ends, plus
// improbable alternatives (each helix slipped by one base).
function inlinePairs() {
  const pairs = genomePairs(R1)
  const helices = []
  for (const [i, j] of pairs) {
    const last = helices.at(-1)?.at(-1)
    if (last && last[0] === i - 1 && last[1] === j + 1) helices.at(-1).push([i, j])
    else helices.push([[i, j]])
  }
  const result = []
  for (const helix of helices) {
    helix.forEach(([i, j], h) => {
      const p = 0.55 + 0.44 * Math.sin((Math.PI * (h + 0.5)) / helix.length)
      result.push([i, j, Math.round(p * 1000) / 1000])
      if (h % 2 === 0 && j - 1 - i > 3) result.push([i, j - 1, Math.round((0.05 + 0.1 * (h % 3)) * 1000) / 1000])
    })
  }
  return result
}

// R2's pairs as a BEDPE file: P1 with probabilities, the other helices without
function bedpe() {
  const lines = ['#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore']
  const pairs = genomePairs(R2)
  pairs.forEach(([i, j], n) => {
    const helix = n < 8 ? 'P1' : 'helix'
    const score = n < 8 ? (0.9 - 0.05 * n).toFixed(2) : '.'
    lines.push(['chrT', i, i + 1, 'chrT', j, j + 1, helix, score].join('\t'))
  })
  return `${lines.join('\n')}\n`
}

// R1 in dot-bracket, R2 in WUSS (Rfam's '<>' pairs, ':' unpaired)
function structureFeatures() {
  return [
    {
      uniqueId: 'R1',
      refName: 'chrT',
      start: R1.start,
      end: R1.start + R1.sequence.length,
      strand: 1,
      type: 'riboswitch',
      name: `${R1.name} guanine riboswitch`,
      structure: R1.structure.replace(/</g, '(').replace(/>/g, ')'),
    },
    {
      uniqueId: 'R2',
      refName: 'chrT',
      start: R2.start,
      end: R2.start + R2.sequence.length,
      strand: -1,
      type: 'riboswitch',
      name: `${R2.name} purine riboswitch`,
      SS_cons: R2.structure.replace(/\./g, ':'),
    },
  ]
}

// The track configuration for base pairs: a FeatureTrack shown with the
// plugin's display (whose default color shades arcs by probability).
const basePairTrack = (trackId, name, adapter) => ({
  type: 'FeatureTrack',
  trackId,
  name,
  category: ['RNA base pairs'],
  assemblyNames: ['demo'],
  adapter: { type: 'BasePairAdapter', ...adapter },
  displays: [{ type: 'LinearBasePairArcDisplay', displayId: `${trackId}-LinearBasePairArcDisplay`, height: 150 }],
})

function config(base) {
  const sequence = demoGenome()
  return {
    configuration: { disableAnalytics: true },
    plugins: [{ name: 'RnaArcs', esmUrl: `${base}/plugin/jbrowse-plugin-rna-arcs.js` }],
    assemblies: [
      {
        name: 'demo',
        sequence: {
          type: 'ReferenceSequenceTrack',
          trackId: 'demo-sequence',
          adapter: {
            type: 'FromConfigSequenceAdapter',
            features: [{ refName: 'chrT', uniqueId: 'chrT', start: 0, end: sequence.length, seq: sequence }],
          },
        },
      },
    ],
    tracks: [
      {
        type: 'FeatureTrack',
        trackId: 'riboswitches',
        name: 'Riboswitches (features with structures)',
        assemblyNames: ['demo'],
        adapter: { type: 'FromConfigAdapter', features: structureFeatures() },
      },
      basePairTrack('pairs-inline', 'Base pairs: inline, with made-up probabilities', {
        refName: 'chrT',
        pairs: inlinePairs(),
      }),
      basePairTrack('pairs-bedpe', 'Base pairs: BEDPE', {
        pairsLocation: { uri: `${base}/data/riboswitch.bedpe`, locationType: 'UriLocation' },
      }),
      basePairTrack('pairs-structures', 'Base pairs: from feature structures', {
        subadapter: { type: 'FromConfigAdapter', features: structureFeatures() },
      }),
    ],
    defaultSession: {
      name: 'RNA arcs demo',
      views: [
        {
          id: 'demo-view',
          type: 'LinearGenomeView',
          init: {
            assembly: 'demo',
            loc: 'chrT:291-410',
            tracks: ['demo-sequence', 'riboswitches', 'pairs-inline', 'pairs-bedpe', 'pairs-structures'],
          },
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
    if (url.pathname === '/data/riboswitch.bedpe') {
      response.writeHead(200, { 'Content-Type': 'text/plain' })
      response.end(bedpe())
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

const server = await serve([
  ['/plugin/', path.join(plugin, 'dist')],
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
  if (screenshots) fs.mkdirSync(screenshots, { recursive: true })
  let failures = 0
  let count = 0
  const check = (name, ok, detail = '') => {
    count++
    if (!ok) failures++
    console.log(`${ok ? 'ok' : 'not ok'} - ${name}${!ok && detail ? `: ${detail}` : ''}`)
  }
  const browser = await chromium.launch()
  try {
    const page = await browser.newPage({ viewport: { width: 1400, height: 1200 }, deviceScaleFactor: screenshots ? 2 : 1 })
    const errors = []
    page.on('pageerror', (err) => errors.push(err.message))
    page.on('console', (message) => {
      if (message.type() === 'error') errors.push(message.text())
    })
    const shot = async (name) => {
      if (screenshots) await page.screenshot({ path: path.join(screenshots, name) })
    }
    await page.goto(url)

    // the arcs of a track: the path elements of its display's SVG
    const track = (id) => page.getByTestId(`trackRenderingContainer-demo-view-${id}`)
    const arcs = (id) =>
      track(id)
        .locator('svg path')
        .evaluateAll((paths) => paths.map((p) => ({ d: p.getAttribute('d'), stroke: p.getAttribute('stroke') })))
    // waits for a track to draw n arcs (the check that follows reports it if
    // it does not)
    const waitForArcs = async (id, n, atLeast = false) => {
      await page
        .waitForFunction(
          ([selector, n, atLeast]) => {
            const found = document.querySelectorAll(`${selector} svg path`).length
            return atLeast ? found >= n : found === n
          },
          [`[data-testid="trackRenderingContainer-demo-view-${id}"]`, n, atLeast],
          { timeout: 30000 },
        )
        .catch(() => {})
      // the displays fetch features after a delay; let them settle
      await page.waitForTimeout(1500)
    }
    const countArcs = async (id, n) => {
      const found = (await arcs(id)).length
      return [found === n, `${found} arcs, expected ${n}`]
    }
    const trackErrors = async () => (await page.locator('[data-testid^="trackRenderingContainer"]').getByText(/error/i).allTextContents()).join(' | ')
    const goTo = async (loc) => {
      const box = page.locator('input[placeholder="Search for location"]')
      await box.fill(loc)
      await box.press('Enter')
      await page.waitForTimeout(500)
    }
    // the middle of a track's first arc, in page coordinates
    const apexOf = (id) =>
      track(id)
        .locator('svg path')
        .first()
        .evaluate((p) => {
          const point = p.getPointAtLength(p.getTotalLength() / 2)
          const m = p.getScreenCTM()
          return { x: m.a * point.x + m.c * point.y + m.e, y: m.b * point.x + m.d * point.y + m.f }
        })
    const sameArcs = (a, b) => JSON.stringify(a.map((x) => x.d).sort()) === JSON.stringify(b.map((x) => x.d).sort())

    // R1, plus strand: inline pairs and dot-bracket structure
    const inline = inlinePairs()
    const r1 = genomePairs(R1)
    await waitForArcs('pairs-inline', inline.length)
    await waitForArcs('pairs-structures', r1.length)
    check('inline pairs: one arc per pair', ...(await countArcs('pairs-inline', inline.length)))
    check('structures: one arc per pair of the plus-strand (dot-bracket) structure', ...(await countArcs('pairs-structures', r1.length)))
    const inlineArcs = await arcs('pairs-inline')
    const structureArcs = await arcs('pairs-structures')
    check('the dot-bracket structure gives the same arcs as the same pairs inline',
          structureArcs.every((a) => inlineArcs.some((b) => b.d === a.d)))
    const inlineColors = new Set(inlineArcs.map((a) => a.stroke))
    check('inline arcs are shaded by probability', inlineColors.size >= 5, [...inlineColors].join(' '))
    check('arcs without probabilities have the default color',
          new Set(structureArcs.map((a) => a.stroke)).size === 1 && structureArcs[0].stroke === '#1b64be',
          structureArcs[0]?.stroke)
    check('no errors in the tracks', !(await trackErrors()), await trackErrors())
    await shot('r1-plus-strand.png')

    // hovering over an arc shows its positions and probability; clicking it
    // shows its details
    const apex = await apexOf('pairs-inline')
    // the tooltip (loaded on first use) is placed at the pointer when the
    // pointer moves, so keep moving it over the arc until the tooltip shows
    const tooltip = page.getByText(/base pair \d+–\d+, p = [\d.]+/).first()
    await page.mouse.move(apex.x - 20, apex.y - 20)
    for (let k = 0; k < 10 && !(await tooltip.isVisible()); k++) {
      await page.mouse.move(apex.x + (k % 2), apex.y, { steps: 2 })
      await page.waitForTimeout(300)
    }
    await page.mouse.move(apex.x, apex.y, { steps: 2 })
    await page.waitForTimeout(300)
    check('hovering over an arc shows its positions and probability', await tooltip.isVisible())
    await shot('r1-tooltip.png')
    await page.mouse.move(5, 5)

    // R2, minus strand: BEDPE and WUSS structure
    const r2 = genomePairs(R2)
    await goTo('chrT:691-810')
    await waitForArcs('pairs-bedpe', r2.length)
    await waitForArcs('pairs-structures', r2.length)
    const bedpeArcs = await arcs('pairs-bedpe')
    check('BEDPE: one arc per line', ...(await countArcs('pairs-bedpe', r2.length)))
    check('the minus-strand WUSS structure gives the same arcs as the BEDPE file',
          sameArcs(bedpeArcs, await arcs('pairs-structures')))
    check('BEDPE arcs with a score are shaded, the others have the default color',
          new Set(bedpeArcs.map((a) => a.stroke)).size > 2 && bedpeArcs.some((a) => a.stroke === '#1b64be'))
    check('no errors in the tracks after moving', !(await trackErrors()), await trackErrors())
    await shot('r2-minus-strand.png')

    // zoomed in, arcs whose ends are off screen are still drawn
    await goTo('chrT:331-370')
    const crossing = r1.filter(([i, j]) => i < 370 && j >= 330).length
    await waitForArcs('pairs-structures', crossing)
    check('zoomed in, arcs crossing the view are drawn', ...(await countArcs('pairs-structures', crossing)))
    await shot('zoomed-in.png')

    // at base level, each arc joins the centres of its two bases, whichever
    // way the view runs; the centres are worked out here from the view's
    // state, not with JBrowse's own conversion
    const arcEndsOnScreen = (list) =>
      list.map(({ d }) => {
        const numbers = d.match(/-?[\d.]+(e-?\d+)?/g).map(Number)
        return [numbers[0], numbers.at(-2)]
      })
    const baseCentres = async (pairs) => {
      const v = await page.evaluate(() => {
        const view = window.JBrowseSession.views[0]
        const region = view.displayedRegions[0]
        return { offsetPx: view.offsetPx, bpPerPx: view.bpPerPx, start: region.start, end: region.end, reversed: Boolean(region.reversed) }
      })
      const x = (p) => ((v.reversed ? v.end - (p + 0.5) : p + 0.5 - v.start) / v.bpPerPx) - v.offsetPx
      return { pairs: pairs.map(([i, j]) => [x(i), x(j)]), bpPerPx: v.bpPerPx, reversed: v.reversed }
    }
    const key = ([a, b]) => [Math.min(a, b), Math.max(a, b)].map((n) => n.toFixed(1)).join(',')
    // the display draws every pair it fetched, which can reach beyond the
    // view: each arc drawn must join the centres of some pair's bases, and
    // every pair crossing the view must be drawn
    const centred = (drawn, all, near) => {
      const d = new Set(drawn.map(key))
      const a = new Set(all.map(key))
      return [...d].every((k) => a.has(k)) && near.every((p) => d.has(key(p)))
    }
    const difference = (drawn, all, near) => {
      const d = drawn.map(key)
      const a = new Set(all.map(key))
      return JSON.stringify({ drawn: d.length, crossing: near.length, notCentred: d.filter((k) => !a.has(k)).slice(0, 4), missing: near.map(key).filter((k) => !d.includes(k)).slice(0, 4) })
    }
    await goTo('chrT:331-350')
    const near = inline.filter(([i, j]) => i < 350 && j >= 330)
    await waitForArcs('pairs-inline', near.length, true)
    const atBaseLevel = async () => {
      const all = await baseCentres(inline)
      const crossing = await baseCentres(near)
      const drawn = arcEndsOnScreen(await arcs('pairs-inline'))
      return { ...all, ok: centred(drawn, all.pairs, crossing.pairs), details: difference(drawn, all.pairs, crossing.pairs) }
    }
    let base = await atBaseLevel()
    check(`at base level (${(1 / base.bpPerPx).toFixed(0)} px per base), arcs join the centres of their bases`, base.ok, base.details)
    await page.evaluate(() => window.JBrowseSession.views[0].horizontallyFlip())
    await page.waitForTimeout(1500)
    await waitForArcs('pairs-inline', near.length, true)
    base = await atBaseLevel()
    check('in a flipped view too', base.reversed && base.ok, base.details)
    await shot('base-level-flipped.png')
    await page.evaluate(() => window.JBrowseSession.views[0].horizontallyFlip())
    await page.waitForTimeout(1000)

    // zoomed out to the whole sequence
    await goTo('chrT:1-1100')
    await waitForArcs('pairs-structures', r1.length + r2.length)
    check('zoomed out, every arc is drawn (structures)', ...(await countArcs('pairs-structures', r1.length + r2.length)))
    check('zoomed out, every arc is drawn (inline)', ...(await countArcs('pairs-inline', inline.length)))
    check('zoomed out, every arc is drawn (BEDPE)', ...(await countArcs('pairs-bedpe', r2.length)))
    await shot('whole-sequence.png')

    // clicking an arc shows the pair's details
    await goTo('chrT:291-410')
    await waitForArcs('pairs-inline', inline.length)
    const point = await apexOf('pairs-inline')
    await page.mouse.click(point.x, point.y)
    await page.getByText('right_base').first().waitFor({ timeout: 10000 })
    check('clicking an arc opens its details', (await page.getByText('left_base').count()) > 0)
    await shot('r1-feature-details.png')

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
