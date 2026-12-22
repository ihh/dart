#ifndef XRATE_SCHEME_KEYWORDS_INCLUDED
#define XRATE_SCHEME_KEYWORDS_INCLUDED

// Names of the variables and procedures that xrate defines in its embedded
// Scheme interpreter. See doc/XrateScheme.md for documentation.

// Loading code
#define SCHEME_LOAD_PATH                 "%load-path"
#define SCHEME_LOAD_FROM_PATH_PRIMITIVE  "%xrate-load-from-path"
#define SCHEME_USE_LIBRARY_PRIMITIVE     "%xrate-use-library"

// Logging. dart-log is the old name, kept as an alias; see scheme.cc.
#define SCHEME_LOG_DIRECTIVE             "xrate-log"
#define SCHEME_LOG_DIRECTIVE_OLD         "dart-log"

// Gamma distribution
#define SCHEME_DISCRETE_GAMMA_MEDIANS    "discrete-gamma-medians"
#define SCHEME_DISCRETE_GAMMA_MEANS      "discrete-gamma-means"
#define SCHEME_LOG_GAMMA                 "ln-gamma"
#define SCHEME_GAMMA_DENSITY             "gamma-density"
#define SCHEME_INCOMPLETE_GAMMA          "incomplete-gamma"
#define SCHEME_INCOMPLETE_GAMMA_INVERSE  "incomplete-gamma-inverse"

// Stockholm alignments
#define SCHEME_STOCKHOLM_TYPE            "stockholm"
#define SCHEME_STOCKHOLM_FROM_STRING     "stockholm-from-string"
#define SCHEME_STOCKHOLM_FROM_FILE       "stockholm-from-file"
#define SCHEME_STOCKHOLM_TO_FILE         "stockholm-to-file"
#define SCHEME_STOCKHOLM_TO_STRING       "stockholm->string"
#define SCHEME_STOCKHOLM_COLUMN_COUNT    "stockholm-column-count"
#define SCHEME_STOCKHOLM_UNPACK          "stockholm-unpack"
#define SCHEME_STOCKHOLM_P               "stockholm?"

// Newick trees
#define SCHEME_NEWICK_TYPE               "newick"
#define SCHEME_NEWICK_FROM_STRING        "newick-from-string"
#define SCHEME_NEWICK_FROM_FILE          "newick-from-file"
#define SCHEME_NEWICK_FROM_STOCKHOLM     "newick-from-stockholm"
#define SCHEME_NEWICK_TO_FILE            "newick-to-file"
#define SCHEME_NEWICK_TO_STRING          "newick->string"
#define SCHEME_NEWICK_ANCESTOR_LIST      "newick-ancestor-list"
#define SCHEME_NEWICK_LEAF_LIST          "newick-leaf-list"
#define SCHEME_NEWICK_BRANCH_LIST        "newick-branch-list"
#define SCHEME_NEWICK_UNPACK             "newick-unpack"
#define SCHEME_NEWICK_P                  "newick?"

// xrate
#define SCHEME_ALIGNMENT                             "alignment"
#define SCHEME_XRATE_VALIDATE_GRAMMAR                "xrate-validate-grammar"
#define SCHEME_XRATE_VALIDATE_GRAMMAR_WITH_ALIGNMENT "xrate-validate-grammar-with-alignment"
#define SCHEME_XRATE_ESTIMATE_TREE                   "xrate-estimate-tree"
#define SCHEME_XRATE_ANNOTATE_ALIGNMENT              "xrate-annotate-alignment"
#define SCHEME_XRATE_TRAIN_GRAMMAR                   "xrate-train-grammar"

#endif /* XRATE_SCHEME_KEYWORDS_INCLUDED */
