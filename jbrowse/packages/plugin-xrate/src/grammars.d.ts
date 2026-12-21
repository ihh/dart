// Grammars imported as text from the repository's grammars/ directory: see
// grammarText() in rollup.config.mjs.
declare module '@grammars/*' {
  const text: string
  export default text
}
