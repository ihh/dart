import { ConfigurationSchema } from '@jbrowse/core/configuration'

export const STRUCTURE_ATTRIBUTES = ['structure', 'secondary_structure', 'dot_bracket', 'ss', 'SS_cons']

/**
 * #config BasePairAdapter
 * One feature per RNA base pair, from inline pairs, a BEDPE file, or the
 * secondary structures of another adapter's features (any or all of them).
 */
const BasePairAdapter = ConfigurationSchema(
  'BasePairAdapter',
  {
    pairs: {
      type: 'frozen',
      defaultValue: [],
      description:
        'base pairs on refName: an array of [i, j] or [i, j, p], i < j the 0-based positions of the paired bases and p their probability (0..1)',
    },
    refName: {
      type: 'string',
      defaultValue: '',
      description: 'the reference sequence that the positions in pairs are on',
    },
    pairsLocation: {
      type: 'fileLocation',
      defaultValue: { uri: '', locationType: 'UriLocation' },
      description:
        'a BEDPE file (plain or gzipped), one base pair per line, each end one base; the score column, if any, is the probability',
    },
    subadapter: {
      type: 'frozen',
      defaultValue: null,
      description:
        'a feature adapter whose features carry secondary structures (dot-bracket, WUSS or xrate notation) covering each feature from start to end, 5\' to 3\' on its strand',
    },
    structureAttributes: {
      type: 'stringArray',
      defaultValue: STRUCTURE_ATTRIBUTES,
      description: "the subadapter's feature attributes that may hold a structure (matched ignoring case; the first present is used)",
    },
    minProbability: {
      type: 'number',
      defaultValue: 0,
      description: 'leave out pairs whose probability is below this (pairs without a probability are kept)',
    },
  },
  { explicitlyTyped: true },
)

export default BasePairAdapter
