// Splits a string of command-line options into words, as a shell would for
// simple quoting ("..." and '...').
export function splitArgs(text: string): string[] {
  const words: string[] = []
  for (const match of text.matchAll(/"((?:[^"\\]|\\.)*)"|'([^']*)'|(\S+)/g)) {
    if (match[1] !== undefined) words.push(match[1].replace(/\\(.)/g, '$1'))
    else if (match[2] !== undefined) words.push(match[2])
    else words.push(match[3]!)
  }
  return words
}
