/* Hand-written replacement for chibi-scheme's generated install.h.
 *
 * xrate embeds chibi-scheme as a library: it never loads Scheme modules or
 * shared objects from disk, so there is no install prefix or module path.
 * The platform and architecture names only feed the cond-expand feature list.
 */
#define sexp_so_extension ".so"
#define sexp_default_module_path ""
#define sexp_version "0.12"
#define sexp_release_name "xrate-embedded"

#if defined(__EMSCRIPTEN__)
#define sexp_platform "emscripten"
#elif defined(__APPLE__)
#define sexp_platform "macosx"
#elif defined(__linux__)
#define sexp_platform "linux"
#elif defined(_WIN32)
#define sexp_platform "windows"
#elif defined(__unix__)
#define sexp_platform "unix"
#endif

#if defined(__wasm32__)
#define sexp_architecture "wasm32"
#elif defined(__x86_64__)
#define sexp_architecture "x86_64"
#elif defined(__aarch64__)
#define sexp_architecture "aarch64"
#elif defined(__i386__)
#define sexp_architecture "i386"
#endif
