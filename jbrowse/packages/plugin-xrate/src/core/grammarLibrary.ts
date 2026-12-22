// The grammars the plugin offers for training.
//
// They are served beside the plugin and fetched one at a time rather than
// bundled: the library is 1.6 MB, and a session uses one grammar of it. Which
// grammars are in it is decided by tests/tools/grammar-library.py, which runs
// xrate over grammars/ and keeps those it loads and that declare a grammar
// block; grammars/library.json records the result.

import { grammarsBaseUrl } from '../grammarsBase'

export interface LibraryGrammar {
  // the file's path under grammars/, e.g. "analyses/dnds-m0.eg"
  path: string
  bytes: number
  // the grammar blocks it declares, by name
  grammars: string[]
  // the alphabets they use
  alphabets: string[]
}

export interface GrammarLibrary {
  grammars: LibraryGrammar[]
}

// How a grammar is listed: its file name, and the grammars it declares where
// they say more than the file name does.
export function grammarLabel(grammar: LibraryGrammar) {
  const stem = grammar.path.replace(/\.eg$/, '')
  const names = grammar.grammars.filter((name) => name && name !== stem.split('/').pop())
  return names.length ? `${stem} (${names.join(', ')})` : stem
}

let library: Promise<GrammarLibrary> | undefined

// The library index. Fetched once; a failure is not cached, so a transient
// network error can be retried.
export function grammarLibrary(): Promise<GrammarLibrary> {
  library ??= fetch(`${grammarsBaseUrl()}index.json`)
    .then((response) => {
      if (!response.ok) throw new Error(`The grammar library is not served here (${response.status})`)
      return response.json() as Promise<GrammarLibrary>
    })
    .catch((error: unknown) => {
      library = undefined
      throw error
    })
  return library
}

const texts = new Map<string, Promise<string>>()

// One grammar's text, by its path in the library.
export function libraryGrammar(path: string): Promise<string> {
  let text = texts.get(path)
  if (!text) {
    text = fetch(`${grammarsBaseUrl()}${path}`)
      .then((response) => {
        if (!response.ok) throw new Error(`Cannot read ${path} from the grammar library (${response.status})`)
        return response.text()
      })
      .catch((error: unknown) => {
        texts.delete(path)
        throw error
      })
    texts.set(path, text)
  }
  return text
}
