// End-to-end test: serves JBrowse Web with the built plugin (pnpm build), a
// demo genome with structured RNA features, and stand-ins for the R2DT and
// RNAcentral services, then drives it in headless Chromium with Playwright.
//
//   node test/e2e.mjs [screenshot-directory]
//
// JBrowse Web is downloaded from its GitHub release into the workspace's
// .jbrowse/ on first use (set JBROWSE_WEB to use another copy).
// `node test/e2e.mjs --serve` just serves the demo, at the printed URL, for
// trying the plugin by hand.

import { execFileSync } from 'node:child_process'
import fs from 'node:fs'
import http from 'node:http'
import path from 'node:path'
import { createRequire } from 'node:module'
import { fileURLToPath } from 'node:url'

const JBROWSE_VERSION = '4.3.0'
const plugin = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..')
const workspace = path.resolve(plugin, '../..')
const serveOnly = process.argv[2] === '--serve'
const screenshots = serveOnly ? undefined : process.argv[2]
const fixtures = JSON.parse(fs.readFileSync(path.join(plugin, 'test', 'fixtures.json'), 'utf8'))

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

const COMPLEMENT = { A: 'T', C: 'G', G: 'C', T: 'A' }
const dna = (rna) => rna.replace(/U/g, 'T')
const revcom = (seq) => [...seq].reverse().map((c) => COMPLEMENT[c]).join('')

// An RNA from the fixtures: where it goes in the genome, and the feature
// that describes it. Structures are written in several notations, under
// several attribute names; some features carry their sequence and some
// take it from the genome.
const URS = 'URS0000000001'
const FEATURES = [
  {
    start: 1000, strand: 1, inGenome: dna(fixtures.TRNA.sequence),
    feature: { name: 'tRNA-Phe', type: 'tRNA', SS_cons: fixtures.TRNA.wuss, Dbxref: `RNAcentral:${URS}_4932` },
    expect: { bases: 76, sequence: fixtures.TRNA.sequence },
  },
  {
    start: 1200, strand: -1, inGenome: revcom(dna(fixtures.HAIRPIN.sequence)),
    feature: {
      name: 'hairpin', type: 'ncRNA', dot_bracket: fixtures.HAIRPIN.dotBracket,
      pair_probabilities: [...fixtures.HAIRPIN.dotBracket].map((c, k) => (c === '.' ? 0.1 : 0.6 + k / 50).toFixed(2)).join(','),
    },
    expect: { bases: 14, sequence: fixtures.HAIRPIN.sequence },
  },
  {
    start: 1400, strand: 1, inGenome: dna(fixtures.MULTILOOP.sequence),
    feature: {
      name: 'xrate-structure', type: 'structured_region',
      // as xrate's annotation rows write it: < > pairs, - unpaired inside, , outside
      ss: fixtures.MULTILOOP.dotBracket.replace(/\(/g, '<').replace(/\)/g, '>').replace(/\./g, '-').replace(/-+$/, (m) => ','.repeat(m.length)),
    },
    expect: { bases: 56, sequence: fixtures.MULTILOOP.sequence },
  },
  {
    // the genome holds other sequence here: the feature's own sequence is used
    start: 1600, strand: 1, inGenome: undefined, length: fixtures.RRNA_5S.sequence.length,
    feature: { name: '5S-rRNA', type: 'rRNA', structure: fixtures.RRNA_5S.dotBracket, sequence: fixtures.RRNA_5S.sequence },
    expect: { bases: 115, sequence: fixtures.RRNA_5S.sequence },
  },
  {
    start: 1800, strand: 1, inGenome: dna(fixtures.PSEUDOKNOT.sequence),
    feature: { name: 'pseudoknot', type: 'ncRNA', structure: fixtures.PSEUDOKNOT.dotBracket },
    expect: { bases: 31, sequence: fixtures.PSEUDOKNOT.sequence },
  },
  {
    // a structure one position longer than the feature
    start: 2000, strand: 1, inGenome: undefined, length: 10,
    feature: { name: 'mismatch', type: 'ncRNA', structure: '((((...))))' },
    expect: { bases: 11, warning: 'The structure has 11 positions but the sequence has 10 bases' },
  },
  {
    // an attribute name added in the plugin's configuration
    start: 2200, strand: 1, inGenome: undefined, length: 14,
    feature: { name: 'custom-attribute', type: 'ncRNA', fold: fixtures.HAIRPIN.dotBracket, seq: dna(fixtures.HAIRPIN.sequence) },
    expect: { bases: 14, sequence: fixtures.HAIRPIN.sequence },
  },
]

function demoGenome() {
  let seed = 11
  const random = (n) =>
    Array.from({ length: n }, () => 'ACGT'[(seed = (seed * 1103515245 + 12345) % 2147483648) % 4]).join('')
  let genome = random(3000)
  for (const { start, inGenome } of FEATURES) {
    if (inGenome) genome = genome.slice(0, start) + inGenome + genome.slice(start + inGenome.length)
  }
  return genome
}

function demoFeatures() {
  return FEATURES.map(({ start, strand, inGenome, length, feature }) => ({
    uniqueId: feature.name,
    refName: 'chrR',
    start,
    end: start + (inGenome?.length ?? length),
    strand,
    ...feature,
  }))
}

// Two of the features again, in a GFF3 file read by JBrowse's GFF3 adapter,
// which splits attribute values at commas (dropping empty values). Commas in
// a WUSS structure are written %2C, as GFF3 asks; a list of probabilities is
// several values. A third copy of the tRNA leaves the commas unescaped.
const GFF3_CASES = [
  { name: 'gff3-tRNA-Phe', from: 'tRNA-Phe', escape: true },
  { name: 'gff3-hairpin', from: 'hairpin', escape: true },
  { name: 'gff3-tRNA-raw-commas', from: 'tRNA-Phe', escape: false, warning: '%2C' },
]
function demoGff3() {
  const lines = GFF3_CASES.map(({ name, from, escape }) => {
    const { uniqueId, refName, start, end, strand, name: _, type, Dbxref, pair_probabilities, ...rest } = demoFeatures().find(
      (f) => f.name === from,
    )
    const attributes = [
      `ID=${name}`,
      `Name=${name}`,
      ...Object.entries(rest).map(([k, v]) => `${k}=${escape ? String(v).replace(/,/g, '%2C') : v}`),
      ...(pair_probabilities ? [`pair_probabilities=${pair_probabilities}`] : []),
    ]
    return [refName, 'demo', type, start + 1, end, '.', strand === -1 ? '-' : '+', '.', attributes.join(';')].join('\t')
  })
  return `##gff-version 3\n${lines.join('\n')}\n`
}

function config(base) {
  const sequence = demoGenome()
  const features = demoFeatures()
  return {
    configuration: {
      disableAnalytics: true,
      RnaStructurePlugin: {
        structureAttributes: ['structure', 'secondary_structure', 'dot_bracket', 'ss', 'SS_cons', 'fold'],
        // stand-ins for EBI and RNAcentral, served below
        r2dtUrl: `${base}/mock/r2dt`,
        rnacentralUrl: `${base}/mock/rnacentral`,
      },
    },
    plugins: [{ name: 'RnaStructure', esmUrl: `${base}/plugin/jbrowse-plugin-rna-structure.js` }],
    // the same genome twice: inline (whose adapter has no getSequence in
    // JBrowse 4.3) and as an indexed FASTA file (which has)
    assemblies: [
      {
        name: 'demo',
        sequence: {
          type: 'ReferenceSequenceTrack',
          trackId: 'demo-sequence',
          adapter: {
            type: 'FromConfigSequenceAdapter',
            features: [{ refName: 'chrR', uniqueId: 'chrR', start: 0, end: sequence.length, seq: sequence }],
          },
        },
      },
      {
        name: 'demofasta',
        sequence: {
          type: 'ReferenceSequenceTrack',
          trackId: 'demofasta-sequence',
          adapter: {
            type: 'IndexedFastaAdapter',
            fastaLocation: { uri: `${base}/data/demo.fa`, locationType: 'UriLocation' },
            faiLocation: { uri: `${base}/data/demo.fa.fai`, locationType: 'UriLocation' },
          },
        },
      },
    ],
    tracks: [
      {
        type: 'FeatureTrack',
        trackId: 'rnas',
        name: 'Structured RNAs',
        assemblyNames: ['demo', 'demofasta'],
        adapter: { type: 'FromConfigAdapter', features },
      },
      {
        type: 'FeatureTrack',
        trackId: 'rnas-gff3',
        name: 'Structured RNAs (GFF3)',
        assemblyNames: ['demo'],
        adapter: { type: 'Gff3Adapter', gffLocation: { uri: `${base}/data/demo.gff3`, locationType: 'UriLocation' } },
      },
    ],
    defaultSession: {
      name: 'RNA structure demo',
      views: [
        {
          id: 'demo-view',
          type: 'LinearGenomeView',
          init: { assembly: 'demo', loc: 'chrR:950-2300', tracks: ['rnas'] },
        },
      ],
    },
  }
}

// R2DT and RNAcentral as the plugin sees them, answering from fixtures, and
// recording what they were sent
const mockRequests = []
const MOCK_SVG = (label) =>
  `<svg xmlns="http://www.w3.org/2000/svg" width="400" height="200" viewBox="0 0 400 200">` +
  `<rect width="400" height="200" fill="#f4f8fc" stroke="#336"/>` +
  `<text x="200" y="105" text-anchor="middle" font-size="24" font-family="sans-serif">${label}</text></svg>`

function mock(request, url, body, response) {
  mockRequests.push({ method: request.method, path: url.pathname, body })
  const reply = (status, type, text) => {
    response.writeHead(status, { 'Content-Type': type, 'Access-Control-Allow-Origin': '*' })
    response.end(text)
  }
  const r2dt = /^\/mock\/r2dt\/(run|status\/([^/]+)|result\/([^/]+)\/(\w+))$/.exec(url.pathname)
  if (r2dt?.[1] === 'run') return reply(200, 'text/plain', 'r2dt-mock-job-1')
  if (r2dt?.[2]) return reply(200, 'text/plain', mockRequests.filter((r) => r.path.includes('/status/')).length > 1 ? 'FINISHED' : 'RUNNING')
  if (r2dt?.[4] === 'svg') return reply(200, 'image/svg+xml', MOCK_SVG('R2DT diagram (mock)'))
  if (r2dt?.[4] === 'fasta') return reply(200, 'text/plain', '>tRNA-Phe\nGCGG\n((..\n')
  if (r2dt?.[4] === 'tsv') return reply(200, 'text/plain', 'tRNA-Phe\tRF00005\tRfam\n')
  const urs = /^\/mock\/rnacentral\/rna\/(URS[0-9A-F]{10})\/2d\/$/.exec(url.pathname)
  if (urs) {
    return reply(200, 'application/json', JSON.stringify({ data: { layout: MOCK_SVG(`RNAcentral ${urs[1]} (mock)`), secondary_structure: '((..))' } }))
  }
  return reply(404, 'text/plain', 'not found')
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
    if (url.pathname === '/data/demo.fa' || url.pathname === '/data/demo.fa.fai') {
      const sequence = demoGenome()
      const width = 60
      const lines = sequence.match(new RegExp(`.{1,${width}}`, 'g'))
      const fasta = `>chrR\n${lines.join('\n')}\n`
      const body = url.pathname.endsWith('.fai') ? `chrR\t${sequence.length}\t6\t${width}\t${width + 1}\n` : fasta
      const range = /bytes=(\d+)-(\d+)?/.exec(request.headers.range ?? '')
      if (range) {
        const from = Number(range[1])
        const to = range[2] === undefined ? body.length - 1 : Math.min(Number(range[2]), body.length - 1)
        response.writeHead(206, {
          'Content-Type': 'text/plain',
          'Content-Range': `bytes ${from}-${to}/${body.length}`,
          'Content-Length': to - from + 1,
        })
        response.end(body.slice(from, to + 1))
      } else {
        response.writeHead(200, { 'Content-Type': 'text/plain' })
        response.end(body)
      }
      return
    }
    if (url.pathname === '/data/demo.gff3') {
      response.writeHead(200, { 'Content-Type': 'text/plain' })
      response.end(demoGff3())
      return
    }
    if (url.pathname.startsWith('/mock/')) {
      let body = ''
      request.on('data', (chunk) => (body += chunk))
      request.on('end', () => mock(request, url, body, response))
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
  let failures = 0
  let count = 0
  const check = (name, ok, detail = '') => {
    count++
    if (!ok) failures++
    console.log(`${ok ? 'ok' : 'not ok'} - ${name}${!ok && detail ? `: ${detail}` : ''}`)
  }
  const shot = async (page, name, locator) => {
    if (!screenshots) return
    fs.mkdirSync(screenshots, { recursive: true })
    await (locator ?? page).screenshot({ path: path.join(screenshots, name) })
  }
  const browser = await chromium.launch()
  try {
    const context = await browser.newContext({ viewport: { width: 1400, height: 1000 }, deviceScaleFactor: 1 })
    await context.grantPermissions(['clipboard-read', 'clipboard-write'])
    const page = await context.newPage()
    const errors = []
    page.on('pageerror', (err) => errors.push(err.message))
    await page.goto(url)
    await page.getByText('Structured RNAs').first().waitFor({ timeout: 60000 })

    // the sequence a diagram shows, in order: each base's tooltip starts with
    // its letter (drawn as a letter, or as a dot when the diagram is crowded)
    const letters = (diagram) =>
      diagram.evaluate((svg) =>
        [...svg.querySelectorAll('[data-kind="bases"] > g > title')].map((t) => /^([A-Za-z]) /.exec(t.textContent)?.[1] ?? '').join(''),
      )
    // wait until the diagram called `name` in the feature panel shows n letters
    const waitForLetters = (name, n) =>
      page
        .waitForFunction(
          ({ name, n }) =>
            [...document.querySelectorAll(`[data-testid="rna-structure-panel"] svg[aria-label="${name}"] [data-kind="bases"] > g > title`)].filter(
              (t) => /^[A-Za-z] /.test(t.textContent),
            ).length === n,
          { name, n },
          { timeout: 30000 },
        )
        .then(
          () => true,
          () => false,
        )
    const openFeature = async (name, viewIndex = 0) => {
      // JBrowse draws features on a canvas: open the details through the session, as a click would
      await page.evaluate(
        ({ feature, viewIndex }) => {
          const session = window.JBrowseSession
          const view = session.views[viewIndex]
          const track = view.tracks[0]
          const widget = session.addWidget('BaseFeatureWidget', 'baseFeature', { featureData: feature, view, track })
          session.showWidget(widget)
        },
        { feature: demoFeatures().find((f) => f.name === name), viewIndex },
      )
      const panel = page.locator('[data-testid="rna-structure-panel"]')
      await panel.waitFor({ timeout: 30000 })
      return panel
    }

    for (const { feature, expect } of FEATURES) {
      const panel = await openFeature(feature.name)
      // this feature's diagram, with its letters once the sequence is known
      const diagram = panel.locator(`svg[data-testid="rna-structure-diagram"][aria-label="${feature.name}"]`)
      await diagram.waitFor({ timeout: 30000 })
      if (expect.sequence) {
        await waitForLetters(feature.name, expect.bases)
      }
      const bases = Number(await diagram.getAttribute('data-bases'))
      check(`${feature.name}: the "Secondary structure" section draws ${expect.bases} bases`, bases === expect.bases, `got ${bases}`)
      if (expect.sequence) {
        const drawn = await letters(diagram)
        check(`${feature.name}: bases are labelled with the RNA sequence`, drawn === expect.sequence, drawn)
      }
      if (expect.warning) {
        const warning = await panel.locator('[data-testid="rna-structure-warning"]').allTextContents()
        check(`${feature.name}: warns about the length mismatch`, warning.some((w) => w.includes(expect.warning)), warning.join(' | '))
      }
      await shot(page, `panel-${feature.name}.png`, page.locator('[data-testid="rna-structure-panel"]'))
    }
    // the same features on the genome read from a FASTA file
    await page.evaluate(() =>
      window.JBrowseSession.addView('LinearGenomeView', {
        init: { assembly: 'demofasta', loc: 'chrR:950-2300', tracks: ['rnas'] },
      }),
    )
    await page.waitForFunction(() => window.JBrowseSession.views[1]?.initialized, null, { timeout: 30000 })
    for (const name of ['tRNA-Phe', 'hairpin']) {
      const { expect } = FEATURES.find((f) => f.feature.name === name)
      const panel = await openFeature(name, 1)
      const ok = await waitForLetters(name, expect.bases)
      const drawn = ok ? await letters(panel.locator('svg[data-testid="rna-structure-diagram"]')) : ''
      check(`${name}: bases are labelled from an indexed FASTA genome too`, drawn === expect.sequence, drawn)
    }

    // features read by JBrowse's GFF3 adapter, as a click on them would give them
    for (const { name, from, warning } of GFF3_CASES) {
      const { expect } = FEATURES.find((f) => f.feature.name === from)
      await page.evaluate(async (name) => {
        const session = window.JBrowseSession
        const view = session.views[0]
        const track = view.tracks[0]
        const adapterConfig = session.jbrowse.tracks.find((t) => t.trackId === 'rnas-gff3').adapter
        const features = await session.rpcManager.call('gff3', 'CoreGetFeatures', {
          adapterConfig: JSON.parse(JSON.stringify(adapterConfig)),
          sessionId: 'gff3',
          regions: [{ refName: 'chrR', start: 0, end: 3000, assemblyName: 'demo' }],
        })
        const feature = features.find((f) => f.get('name') === name)
        const widget = session.addWidget('BaseFeatureWidget', 'baseFeature', { featureData: feature.toJSON(), view, track })
        session.showWidget(widget)
      }, name)
      const panel = page.locator('[data-testid="rna-structure-panel"]')
      await panel.locator(`svg[aria-label="${name}"]`).waitFor({ timeout: 30000 })
      if (warning) {
        const shown = panel.locator('[data-testid="rna-structure-warning"]', { hasText: warning })
        const ok = await shown.waitFor({ timeout: 30000 }).then(
          () => true,
          () => false,
        )
        check(`${from}: a GFF3 structure with unescaped commas gets a hint`, ok)
        await shot(page, `panel-${name}.png`, panel)
      } else {
        const ok = await waitForLetters(name, expect.bases)
        const drawn = ok ? await letters(panel.locator('svg[data-testid="rna-structure-diagram"]')) : ''
        const warnings = await panel.locator('[data-testid="rna-structure-warning"]').allTextContents()
        check(`${from}: read from a GFF3 file`, drawn === expect.sequence && warnings.length === 0, `${drawn} ${warnings.join(' | ')}`)
      }
    }

    const legend = await (await openFeature('hairpin')).getByText(/^Pair probability/).count()
    check('pair probabilities are shown as colors, with a legend', legend === 1)
    await shot(page, 'jbrowse-with-panel.png')

    // the view, from the panel's button
    await openFeature('tRNA-Phe')
    await page.getByRole('button', { name: 'Open in RNA structure view' }).click()
    const view = page.locator('[data-testid="rna-structure-view"]')
    await view.waitFor({ timeout: 30000 })
    const viewDiagram = view.locator('svg[data-testid="rna-structure-diagram"]')
    await viewDiagram.waitFor({ timeout: 30000 })
    check('the RNA structure view opens from the panel', (await viewDiagram.getAttribute('data-bases')) === '76')
    await view.scrollIntoViewIfNeeded()
    await shot(page, 'view-trna.png', view)
    await view.getByText('Flip').click()
    await page.waitForTimeout(300)
    await shot(page, 'view-trna-flipped.png', view)

    // numbering in genome coordinates
    await view.getByLabel('Numbering').click()
    await page.getByRole('option', { name: 'Genome coordinates' }).click()
    const numbers = await viewDiagram.locator('[data-label="number"] text').allTextContents()
    check('bases can be numbered in genome coordinates', numbers.includes('1,010') && numbers.includes('1,070'), numbers.join(' '))

    // the arc diagram
    await view.getByLabel('Drawing').click()
    await page.getByRole('option', { name: 'Arc diagram' }).click()
    const arcs = await page
      .waitForFunction(() => document.querySelector('[data-testid="rna-structure-view"] svg[data-layout="arc"]'), null, { timeout: 10000 })
      .then(
        () => viewDiagram.locator('[data-kind="pairs"] [data-pair]').count(),
        () => 0,
      )
    check('the view draws an arc diagram', arcs === fixtures.TRNA.dotBracket.split('(').length - 1, `got ${arcs} arcs`)
    await shot(page, 'view-trna-arcs.png', view)

    // R2DT (a stand-in): asks for an email, sends the sequence and structure, shows the SVG
    await view.getByLabel('Drawing').click()
    await page.getByRole('option', { name: /R2DT/ }).click()
    const send = view.getByRole('button', { name: 'Send to EBI and draw' })
    check('R2DT is not contacted without an email address', (await send.isDisabled()) && mockRequests.length === 0)
    await view.getByLabel('Your email address (for EBI)').fill('tester@example.org')
    await send.click()
    await view.locator('[data-testid="rna-structure-remote-diagram"]').waitFor({ timeout: 30000 })
    const run = mockRequests.find((r) => r.path === '/mock/r2dt/run')
    const form = new URLSearchParams(run?.body ?? '')
    check(
      'R2DT gets the email, and FASTA with the sequence and structure',
      form.get('email') === 'tester@example.org' &&
        form.get('sequence') === `>tRNA-Phe\n${fixtures.TRNA.sequence}\n${fixtures.TRNA.dotBracket}\n`,
      run?.body,
    )
    check('R2DT is polled until the job is finished', mockRequests.filter((r) => r.path.includes('/status/')).length >= 2)
    check('the email is remembered in this browser', (await page.evaluate(() => localStorage.getItem('jbrowse-plugin-rna-structure:r2dt-email'))) === 'tester@example.org')
    await shot(page, 'view-r2dt.png', view)

    // RNAcentral (a stand-in), for the URS in the feature's Dbxref
    await view.getByLabel('Drawing').click()
    await page.getByRole('option', { name: 'RNAcentral diagram' }).click()
    await view.locator('[data-testid="rna-structure-remote-diagram"]').waitFor({ timeout: 30000 })
    check('RNAcentral is asked for the URS only', mockRequests.some((r) => r.path === `/mock/rnacentral/rna/${URS}/2d/` && r.method === 'GET'))
    await shot(page, 'view-rnacentral.png', view)

    // the view from the Add menu, with a pasted record
    await page.getByRole('button', { name: 'Add' }).click()
    await page.getByText('RNA secondary structure').click()
    const form2 = page.locator('[data-testid="rna-structure-form"]').last()
    await form2.waitFor({ timeout: 30000 })
    await form2.getByLabel('Sequence').fill(`>5S rRNA\n${fixtures.RRNA_5S.sequence}\n${fixtures.RRNA_5S.dotBracket} (-40.10)`)
    await form2.getByRole('button', { name: 'Draw' }).click()
    const pasted = page.locator('[data-testid="rna-structure-view"]').last().locator('svg[data-testid="rna-structure-diagram"]')
    await pasted.waitFor({ timeout: 30000 })
    check('the view draws a pasted sequence and structure', (await pasted.getAttribute('data-bases')) === '115')
    check('the pasted letters are the sequence', (await letters(pasted)) === fixtures.RRNA_5S.sequence)
    await pasted.scrollIntoViewIfNeeded()
    await shot(page, 'view-pasted-5S.png', page.locator('[data-testid="rna-structure-view"]').last())

    // a structure that cannot be read
    await page.getByRole('button', { name: 'Add' }).click()
    await page.getByText('RNA secondary structure').click()
    const form3 = page.locator('[data-testid="rna-structure-form"]').last()
    await form3.getByLabel('Structure').fill('((..)')
    check('the form explains unbalanced brackets', (await form3.getByText("'(' at position 1 has no matching ')'").count()) === 1)
    check('no uncaught errors in the page', errors.length === 0, errors.join(' | '))
  } catch (err) {
    check('end-to-end test ran', false, err.message.split('\n')[0])
  } finally {
    await browser.close()
    server.close()
  }
  console.log(`# ${count} checks, ${failures} failed`)
  process.exitCode = failures ? 1 : 0
}
