// The JBrowse Web that the end-to-end tests drive: a copy of the build hosted
// from JBrowse's main branch, fetched into .jbrowse/ on first use. JBROWSE_WEB
// names another copy (an unzipped release, say). Delete
// .jbrowse/jbrowse-web-main to fetch a newer build.
//
// The arcs need link marks with `interpolate: "nested"` and `bandPosition`,
// which are on JBrowse's main branch and not in 5.0.0-rc.2. Once a release has
// them, this can download that release's zip instead.
import fs from 'node:fs'
import path from 'node:path'
import { fileURLToPath } from 'node:url'

const HOSTED = 'https://jbrowse.org/code/jb2/main/'
const workspace = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..')

// the build's files that a file names: whole paths, and the chunks listed in
// the bundler's map from chunk id to content hash
function* filesNamedIn(text) {
  for (const [file] of text.matchAll(/static\/(?:js|css|media)\/[\w.~-]+\.(?:js|css|wasm|woff2?)/g)) yield file
  for (const [, kind, map, suffix] of text.matchAll(
    /"static\/(js|css)\/"\s*\+[^;]*?\{((?:"?\w+"?:"\w+",?)+)\}\[\w+\]\s*\+\s*"(\.[\w.]+)"/g,
  )) {
    for (const [, id, hash] of map.matchAll(/"?(\w+)"?:"(\w+)"/g)) yield `static/${kind}/${id}.${hash}${suffix}`
  }
}

async function copyHosted(dir) {
  console.log(`# copying ${HOSTED}`)
  const seen = new Set(['index.html', 'build-info.json'])
  const queue = [...seen]
  while (queue.length) {
    const texts = await Promise.all(
      queue.splice(0, 24).map(async (file) => {
        const response = await fetch(HOSTED + file)
        // the scan can name a file that is not there, from an example in a comment
        if (response.status === 404 && file.startsWith('static/')) return ''
        if (!response.ok) throw new Error(`could not fetch ${HOSTED}${file}: ${response.status}`)
        const body = Buffer.from(await response.arrayBuffer())
        fs.mkdirSync(path.dirname(path.join(dir, file)), { recursive: true })
        fs.writeFileSync(path.join(dir, file), body)
        return /\.(js|css|html)$/.test(file) ? body.toString() : ''
      }),
    )
    for (const file of texts.flatMap((text) => [...filesNamedIn(text)])) {
      if (!seen.has(file)) {
        seen.add(file)
        queue.push(file)
      }
    }
  }
}

export async function jbrowseWeb() {
  if (process.env.JBROWSE_WEB) return path.resolve(process.env.JBROWSE_WEB)
  const dir = path.join(workspace, '.jbrowse/jbrowse-web-main')
  if (!fs.existsSync(dir)) {
    const partial = `${dir}.partial`
    fs.rmSync(partial, { recursive: true, force: true })
    await copyHosted(partial)
    fs.renameSync(partial, dir)
  }
  return dir
}
