// Reading a pasted record: FASTA (a header line and the sequence), possibly
// followed by a structure line, as ViennaRNA's RNAfold writes it (with the
// free energy in parentheses at the end).

/** Split a pasted FASTA or Vienna record (header, sequence, structure with an energy) into its parts. */
export function splitRecord(text: string): { name?: string; sequence: string; structure?: string } {
  const lines = text.split(/\r?\n/).map((l) => l.trim()).filter(Boolean)
  const name = lines[0]?.startsWith('>') ? lines.shift()!.slice(1).trim() : undefined
  // brackets, or only unpaired symbols; a free energy may follow
  const isStructure = (l: string) => {
    const s = l.replace(/\s+\(\s*-?[\d.]+\s*\)$/, '')
    return /^[-.,:_~()[\]{}<>A-Za-z]+$/.test(s) && (/[()[\]{}<>]/.test(s) || /^[-.,:_~]+$/.test(s))
  }
  const structureLines = lines.filter(isStructure)
  const sequenceLines = lines.filter((l) => !isStructure(l))
  return {
    name,
    sequence: sequenceLines.join(''),
    structure: structureLines.length ? structureLines.map((l) => l.replace(/\s+\(.*\)$/, '')).join('') : undefined,
  }
}
