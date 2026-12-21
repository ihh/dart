import { ConfigurationSchema } from '@jbrowse/core/configuration'

/**
 * #config XrateAdapter
 * Runs xrate on a multiple alignment and shows one of its annotations on the
 * reference genome, through one row of the alignment (the reference row).
 */
const XrateAdapter = ConfigurationSchema(
  'XrateAdapter',
  {
    alignmentLocation: {
      type: 'fileLocation',
      defaultValue: { uri: '', locationType: 'UriLocation' },
      description: 'the alignment, in Stockholm format',
    },
    alignment: {
      type: 'text',
      defaultValue: '',
      description: 'the alignment itself (Stockholm format), if alignmentLocation is not set',
    },
    grammarLocation: {
      type: 'fileLocation',
      defaultValue: { uri: '', locationType: 'UriLocation' },
      description: 'the grammar (xrate format); if neither this nor grammar is set, preset is used',
    },
    grammar: {
      type: 'text',
      defaultValue: '',
      description: 'the grammar itself, if grammarLocation is not set',
    },
    preset: {
      type: 'string',
      defaultValue: 'rev',
      description: "one of xrate's built-in models (rev, irrev, dinuc, codon, aa, aa2, aa3, aa4, pfold), used if no grammar is given",
    },
    arguments: {
      type: 'stringArray',
      defaultValue: [],
      description: 'other xrate command-line arguments, e.g. ["-nj"] to estimate a missing tree',
    },
    annotation: {
      type: 'string',
      defaultValue: 'wiggle',
      description:
        'what to show: "wiggle" (the first wiggle track the grammar defines) or "wiggle:NAME"; "gc:TAG" (the #=GC TAG annotation, e.g. gc:SS_cons); or "gff" / "gff:TYPE" (GFF features)',
    },
    referenceRow: {
      type: 'string',
      defaultValue: '',
      description: 'the name of the alignment row that is the reference genome (default: the first row)',
    },
    refName: {
      type: 'string',
      defaultValue: '',
      description: 'the reference sequence (chromosome) the reference row is from (default: from a NAME/START-END row name)',
    },
    start: {
      type: 'integer',
      defaultValue: 0,
      description: "1-based position of the reference row's first residue (default: from a NAME/START-END row name)",
    },
    reverse: {
      type: 'boolean',
      defaultValue: false,
      description: 'the reference row is the reverse complement of the genome',
    },
  },
  { explicitlyTyped: true },
)

export default XrateAdapter
