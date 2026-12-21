import { ConfigurationSchema } from '@jbrowse/core/configuration'

/**
 * #config BasePairProbabilityAdapter
 * RNA base pairs and their probabilities, for JBrowse's Hi-C track (HicTrack
 * with LinearHicDisplay), which draws them as a triangle: a rotated RNA dot
 * plot. The pairs come from any of pairs, pairsLocation and dotPlotLocation.
 */
const BasePairProbabilityAdapter = ConfigurationSchema(
  'BasePairProbabilityAdapter',
  {
    refName: {
      type: 'string',
      defaultValue: '',
      description: 'the reference sequence (chromosome) that pairs and dotPlotLocation are on; if set, pairs on other sequences in pairsLocation are ignored',
    },
    pairs: {
      type: 'frozen',
      defaultValue: [],
      description: 'base pairs on refName: an array of [i, j] or [i, j, p], with i < j the 0-based genome positions of the two paired bases and p, if present, the probability of the pair (0..1; a pair without p counts as 1)',
    },
    pairsLocation: {
      type: 'fileLocation',
      defaultValue: { uri: '', locationType: 'UriLocation' },
      description: 'base pairs in BEDPE format (chrom1 start1 end1 chrom2 start2 end2 [name [score]]), the score being the probability',
    },
    dotPlotLocation: {
      type: 'fileLocation',
      defaultValue: { uri: '', locationType: 'UriLocation' },
      description: 'a ViennaRNA dot plot (dot.ps, from RNAfold -p or RNAplfold) of a sequence on refName that starts at start',
    },
    start: {
      type: 'integer',
      defaultValue: 1,
      description: "1-based genome position of the first base of the dot plot's sequence (dotPlotLocation only)",
    },
    minProbability: {
      type: 'number',
      defaultValue: 0,
      description: 'pairs less probable than this are not shown',
    },
    resolutionMultiplier: {
      type: 'number',
      defaultValue: 1,
      description: 'larger values make the bins coarser at every zoom level (as for HicAdapter)',
    },
  },
  { explicitlyTyped: true },
)

export default BasePairProbabilityAdapter
