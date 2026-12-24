#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>

#include <sys/stat.h>

#include "util/scheme.h"
#include "util/scheme-keywords.h"
#include "util/discrete_gamma.h"
#include "util/logfile.h"
#include "util/unixenv.h"

// Name of the subdirectory of $XRATEDIR that is on the default %load-path.
#define DART_SCHEME_SUBDIR "scheme"

// Embedded files loaded when an interpreter is created.
#define SCHEME_INIT_FILE    "init-7.scm"
#define SCHEME_PRELUDE_FILE "xrate-prelude.scm"
#define SCHEME_R7RS_FILE    "xrate-r7rs.scm"

// ---------------------------------------------------------------------------
// Scheme_root

Scheme_root::Scheme_root (sexp ctx, sexp initial)
  : value (initial), ctx (ctx)
{
  node.var = &value;
  node.next = sexp_context_saves (ctx);
  sexp_context_saves (ctx) = &node;
}

Scheme_root::~Scheme_root()
{
  sexp_context_saves (ctx) = node.next;
}

// ---------------------------------------------------------------------------
// Helpers for primitives

namespace {

// Raises a Scheme_error unless the condition holds.
void require (bool condition, const char* message, sexp irritant)
{
  if (!condition)
    throw Scheme_error (message, irritant);
}

sexp make_flonum (sexp ctx, double x)
{
  return sexp_make_flonum (ctx, x);
}

// (xrate-log DIRECTIVE): adds a logging directive, as for the -log option.
sexp prim_xrate_log (sexp ctx, sexp self, sexp_sint_t, sexp directive)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      const bool ok = clog_stream.clog_directive (Scheme_interpreter::string_arg (directive));
      return sexp_make_boolean (ok);
    });
}

// (dart-log DIRECTIVE): the old name of xrate-log, from when xrate was
// distributed as part of DART. It still works, and says once that it is
// deprecated; the grammars in this repository all call xrate-log.
sexp prim_dart_log (sexp ctx, sexp self, sexp_sint_t n, sexp directive)
{
  static bool warned = false;
  if (!warned)
    {
      warned = true;
      CLOGERR << "Warning: (" << SCHEME_LOG_DIRECTIVE_OLD << " ...) is deprecated; use ("
	      << SCHEME_LOG_DIRECTIVE << " ...) instead\n";
    }
  return prim_xrate_log (ctx, self, n, directive);
}

sexp discrete_gamma (sexp ctx, sexp self, sexp alpha_arg, sexp beta_arg, sexp k_arg, bool medians)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      const double alpha = Scheme_interpreter::real_arg (ctx, alpha_arg);
      const double beta = Scheme_interpreter::real_arg (ctx, beta_arg);
      const long k = Scheme_interpreter::integer_arg (k_arg);
      require (alpha > 0, "shape parameter (alpha) must be positive", alpha_arg);
      require (beta > 0, "rate parameter (beta) must be positive", beta_arg);
      require (k > 0, "number of rate classes must be positive", k_arg);
      const Discrete_gamma dg (alpha, beta, (int) k, medians);
      return Scheme_interpreter::from_context (ctx).make_list (dg);
    });
}

// (discrete-gamma-medians ALPHA BETA K) and (discrete-gamma-means ALPHA BETA K):
// the K rates of a discretized gamma distribution.
sexp prim_discrete_gamma_medians (sexp ctx, sexp self, sexp_sint_t, sexp alpha, sexp beta, sexp k)
{
  return discrete_gamma (ctx, self, alpha, beta, k, true);
}

sexp prim_discrete_gamma_means (sexp ctx, sexp self, sexp_sint_t, sexp alpha, sexp beta, sexp k)
{
  return discrete_gamma (ctx, self, alpha, beta, k, false);
}

// (incomplete-gamma-inverse P ALPHA BETA): the P-quantile of the gamma distribution
sexp prim_incomplete_gamma_inverse (sexp ctx, sexp self, sexp_sint_t, sexp prob_arg, sexp alpha_arg, sexp beta_arg)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      const double prob = Scheme_interpreter::real_arg (ctx, prob_arg);
      const double alpha = Scheme_interpreter::real_arg (ctx, alpha_arg);
      const double beta = Scheme_interpreter::real_arg (ctx, beta_arg);
      require (alpha > 0, "shape parameter (alpha) must be positive", alpha_arg);
      require (beta > 0, "rate parameter (beta) must be positive", beta_arg);
      require (prob >= 0 && prob <= 1, "probability must be between 0 and 1", prob_arg);
      return make_flonum (ctx, POINTGAMMA (prob, alpha, beta));
    });
}

// (incomplete-gamma X ALPHA BETA): the cumulative gamma distribution function
sexp prim_incomplete_gamma (sexp ctx, sexp self, sexp_sint_t, sexp x_arg, sexp alpha_arg, sexp beta_arg)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      const double x = Scheme_interpreter::real_arg (ctx, x_arg);
      const double alpha = Scheme_interpreter::real_arg (ctx, alpha_arg);
      const double beta = Scheme_interpreter::real_arg (ctx, beta_arg);
      require (alpha > 0, "shape parameter (alpha) must be positive", alpha_arg);
      require (beta > 0, "rate parameter (beta) must be positive", beta_arg);
      require (x >= 0, "x must be non-negative", x_arg);
      return make_flonum (ctx, IncompleteGamma (x * beta, alpha, LnGamma (alpha)));
    });
}

// (ln-gamma ALPHA): the log of the gamma function
sexp prim_ln_gamma (sexp ctx, sexp self, sexp_sint_t, sexp alpha_arg)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      const double alpha = Scheme_interpreter::real_arg (ctx, alpha_arg);
      require (alpha > 0, "argument must be positive", alpha_arg);
      return make_flonum (ctx, LnGamma (alpha));
    });
}

// (gamma-density X ALPHA BETA): the gamma probability density function
sexp prim_gamma_density (sexp ctx, sexp self, sexp_sint_t, sexp x_arg, sexp alpha_arg, sexp beta_arg)
{
  return Scheme_interpreter::guard (ctx, self, [&] {
      const double x = Scheme_interpreter::real_arg (ctx, x_arg);
      const double alpha = Scheme_interpreter::real_arg (ctx, alpha_arg);
      const double beta = Scheme_interpreter::real_arg (ctx, beta_arg);
      require (alpha > 0, "shape parameter (alpha) must be positive", alpha_arg);
      require (beta > 0, "rate parameter (beta) must be positive", beta_arg);
      require (x >= 0, "x must be non-negative", x_arg);
      return make_flonum (ctx, GammaDensity (x, alpha, beta));
    });
}

// (set-current-environment! ENV): used by chibi's 'load' (in init-7.scm), but
// only defined by chibi along with its module system, which xrate leaves out.
sexp prim_set_current_environment (sexp ctx, sexp self, sexp_sint_t, sexp env)
{
  if (!sexp_envp (env))
    return sexp_type_exception (ctx, self, SEXP_ENV, env);
  const sexp previous = sexp_context_env (ctx);
  sexp_context_env (ctx) = env;
  return previous;
}

// R7RS (scheme base) procedures that chibi implements in C libraries
// ((chibi ast), (srfi 39), (chibi io)), which xrate does not build.

// (error-object? OBJ)
sexp prim_error_object_p (sexp, sexp, sexp_sint_t, sexp obj)
{
  return sexp_make_boolean (sexp_exceptionp (obj));
}

// (error-object-message EXN)
sexp prim_error_object_message (sexp ctx, sexp self, sexp_sint_t, sexp exn)
{
  if (!sexp_exceptionp (exn))
    return sexp_type_exception (ctx, self, SEXP_EXCEPTION, exn);
  const sexp message = sexp_exception_message (exn);
  return sexp_stringp (message) ? message : sexp_c_string (ctx, "", 0);
}

// (error-object-irritants EXN)
sexp prim_error_object_irritants (sexp ctx, sexp self, sexp_sint_t, sexp exn)
{
  if (!sexp_exceptionp (exn))
    return sexp_type_exception (ctx, self, SEXP_EXCEPTION, exn);
  return sexp_exception_irritants (exn);
}

// (%make-parameter VALUE CONVERTER): from chibi's lib/srfi/39/param.c
sexp prim_make_parameter (sexp ctx, sexp self, sexp_sint_t, sexp init, sexp conv)
{
  Scheme_root cell (ctx);
  cell = sexp_cons (ctx, SEXP_FALSE, init);
  return sexp_make_opcode (ctx, self, SEXP_FALSE, sexp_make_fixnum (SEXP_OPC_PARAMETER),
			   sexp_make_fixnum (SEXP_OP_PARAMETER_REF), SEXP_ZERO, SEXP_ONE,
			   sexp_make_fixnum (SEXP_OBJECT), sexp_make_fixnum (SEXP_OBJECT), SEXP_ZERO,
			   cell, conv, NULL);
}

// (parameter-converter PARAM)
sexp prim_parameter_converter (sexp ctx, sexp self, sexp_sint_t, sexp param)
{
  if (!sexp_opcodep (param))
    return sexp_type_exception (ctx, self, SEXP_OPCODE, param);
  const sexp conv = sexp_opcode_data2 (param);
  return conv ? conv : SEXP_FALSE;
}

// (%string->utf8 STRING) and (%utf8->string BYTEVECTOR), for string->utf8 and
// utf8->string in xrate-r7rs.scm. chibi stores strings as UTF-8, so both copy bytes.
sexp prim_string_to_utf8 (sexp ctx, sexp self, sexp_sint_t, sexp str)
{
  if (!sexp_stringp (str))
    return sexp_type_exception (ctx, self, SEXP_STRING, str);
  const sexp_uint_t size = sexp_string_size (str);
  const sexp bytes = sexp_make_bytes (ctx, sexp_make_fixnum (size), SEXP_ZERO);  // does not move str
  if (!sexp_exceptionp (bytes))
    std::memcpy (sexp_bytes_data (bytes), sexp_string_data (str), size);
  return bytes;
}

sexp prim_utf8_to_string (sexp ctx, sexp self, sexp_sint_t, sexp bytes)
{
  if (!sexp_bytesp (bytes))
    return sexp_type_exception (ctx, self, SEXP_BYTES, bytes);
  return sexp_c_string (ctx, sexp_bytes_data (bytes), sexp_bytes_length (bytes));
}

// (scheme file), (scheme process-context) and (scheme time) procedures that
// chibi defines in C libraries

// (file-exists? PATH)
sexp prim_file_exists_p (sexp ctx, sexp self, sexp_sint_t, sexp path)
{
  if (!sexp_stringp (path))
    return sexp_type_exception (ctx, self, SEXP_STRING, path);
  struct stat info;
  return sexp_make_boolean (stat (sexp_string_data (path), &info) == 0);
}

// (delete-file PATH)
sexp prim_delete_file (sexp ctx, sexp self, sexp_sint_t, sexp path)
{
  if (!sexp_stringp (path))
    return sexp_type_exception (ctx, self, SEXP_STRING, path);
  if (std::remove (sexp_string_data (path)) != 0)
    return sexp_file_exception (ctx, self, "could not delete file", path);
  return SEXP_VOID;
}

// (get-environment-variable NAME)
sexp prim_get_environment_variable (sexp ctx, sexp self, sexp_sint_t, sexp name)
{
  if (!sexp_stringp (name))
    return sexp_type_exception (ctx, self, SEXP_STRING, name);
  const char* value = std::getenv (sexp_string_data (name));
  return value ? sexp_c_string (ctx, value, -1) : SEXP_FALSE;
}

// (current-second): seconds since the epoch, as a real number
sexp prim_current_second (sexp ctx, sexp, sexp_sint_t)
{
  const auto now = std::chrono::system_clock::now().time_since_epoch();
  return sexp_make_flonum (ctx, std::chrono::duration<double> (now).count());
}

// (current-jiffy): microseconds since an arbitrary epoch
sexp prim_current_jiffy (sexp ctx, sexp, sexp_sint_t)
{
  const auto now = std::chrono::steady_clock::now().time_since_epoch();
  return sexp_make_integer (ctx, std::chrono::duration_cast<std::chrono::microseconds> (now).count());
}

// (gc): run the garbage collector (as in chibi's (chibi ast) library);
// returns the number of bytes freed
sexp prim_gc (sexp ctx, sexp, sexp_sint_t)
{
  size_t freed = 0;
  sexp_gc (ctx, &freed);
  return sexp_make_integer (ctx, (sexp_sint_t) freed);
}

// (jiffies-per-second)
sexp prim_jiffies_per_second (sexp, sexp, sexp_sint_t)
{
  return sexp_make_fixnum (1000000);
}

bool read_file (const std::string& path, std::string& text)
{
  std::ifstream in (path.c_str(), std::ios::in | std::ios::binary);
  if (!in)
    return false;
  std::ostringstream contents;
  contents << in.rdbuf();
  text = contents.str();
  return true;
}

std::string directory_of (const std::string& path)
{
  const size_t slash = path.rfind ('/');
  return slash == std::string::npos ? std::string() : path.substr (0, slash + 1);
}

}  // namespace

// ---------------------------------------------------------------------------
// Scheme_interpreter: construction

std::map<sexp, Scheme_interpreter*>& Scheme_interpreter::registry()
{
  static std::map<sexp, Scheme_interpreter*> interpreters;
  return interpreters;
}

Scheme_interpreter& Scheme_interpreter::shared()
{
  static Scheme_interpreter interpreter;
  return interpreter;
}

Scheme_interpreter& Scheme_interpreter::from_context (sexp context)
{
  // All contexts created from an interpreter's root context share its globals.
  const auto i = registry().find (sexp_context_globals (context));
  if (i == registry().end())
    THROWEXPR ("Scheme context does not belong to any interpreter");
  return *i->second;
}

Scheme_interpreter::Scheme_interpreter()
{
  static bool chibi_initialized = false;
  if (!chibi_initialized)
    {
      sexp_scheme_init();
      chibi_initialized = true;
    }
  ctx = sexp_make_eval_context (NULL, NULL, NULL, 0, 0);
  if (!ctx || sexp_exceptionp (ctx))
    THROWEXPR ("Could not create Scheme interpreter (out of memory?)");
  registry()[sexp_context_globals (ctx)] = this;
  try
    {
      load_standard_environment();
      register_builtin_primitives();
      load_embedded (SCHEME_PRELUDE_FILE);
    }
  catch (...)
    {
      registry().erase (sexp_context_globals (ctx));
      sexp_destroy_context (ctx);
      throw;
    }
}

Scheme_interpreter::~Scheme_interpreter()
{
  registry().erase (sexp_context_globals (ctx));
  sexp_destroy_context (ctx);  // also runs the finalizers of foreign objects
}

// This follows sexp_load_standard_env() in chibi's eval.c, except that the
// R7RS core environment (init-7.scm) is compiled into the binary rather than
// read from chibi's module path, and the module system is not loaded.
void Scheme_interpreter::load_standard_environment()
{
  const sexp env = environment();
  Scheme_root sym (ctx), tmp (ctx);

  sexp_load_standard_ports (ctx, env, stdin, stdout, stderr, 1);

  sym = sexp_intern (ctx, "*shared-object-extension*", -1);
  tmp = sexp_c_string (ctx, sexp_so_extension, -1);
  sexp_env_define (ctx, env, sym, tmp);
  sym = sexp_intern (ctx, "*features*", -1);
  sexp_env_define (ctx, env, sym, sexp_global (ctx, SEXP_G_FEATURES));

  sexp_global (ctx, SEXP_G_OPTIMIZATIONS) = SEXP_NULL;
#if SEXP_USE_SIMPLIFY
  tmp = sexp_make_foreign (ctx, "sexp_simplify", 1, 0, NULL, (sexp_proc1) sexp_simplify, SEXP_VOID);
  tmp = sexp_cons (ctx, sexp_make_fixnum (500), tmp);
  sexp_push (ctx, sexp_global (ctx, SEXP_G_OPTIMIZATIONS), tmp);
#endif
  sym = sexp_intern (ctx, "current-exception-handler", -1);
  sexp_global (ctx, SEXP_G_ERR_HANDLER) = sexp_env_ref (ctx, env, sym, SEXP_FALSE);

  load_embedded (SCHEME_INIT_FILE);

  // The rest of R7RS (scheme base): chibi provides it as libraries, which
  // need its module system, so xrate loads their source files directly.
  define_primitive ("error-object?", 1, (Primitive) &prim_error_object_p);
  define_primitive ("error-object-message", 1, (Primitive) &prim_error_object_message);
  define_primitive ("error-object-irritants", 1, (Primitive) &prim_error_object_irritants);
  define_primitive ("%make-parameter", 2, (Primitive) &prim_make_parameter);
  define_primitive ("parameter-converter", 1, (Primitive) &prim_parameter_converter);
  define_primitive ("%string->utf8", 1, (Primitive) &prim_string_to_utf8);
  define_primitive ("%utf8->string", 1, (Primitive) &prim_utf8_to_string);
  define_primitive ("file-exists?", 1, (Primitive) &prim_file_exists_p);
  define_primitive ("delete-file", 1, (Primitive) &prim_delete_file);
  define_primitive ("get-environment-variable", 1, (Primitive) &prim_get_environment_variable);
  define_primitive ("current-second", 0, (Primitive) &prim_current_second);
  define_primitive ("current-jiffy", 0, (Primitive) &prim_current_jiffy);
  define_primitive ("jiffies-per-second", 0, (Primitive) &prim_jiffies_per_second);
  define_primitive ("gc", 0, (Primitive) &prim_gc);
  for (const char* file : { "scheme/define-values.scm", "scheme/extras.scm", "srfi/9.scm",
			    "srfi/39/syntax-no-threads.scm", SCHEME_R7RS_FILE })
    load_embedded (file);

  sexp_set_parameter (ctx, env, sexp_global (ctx, SEXP_G_INTERACTION_ENV_SYMBOL), env);
}

void Scheme_interpreter::register_builtin_primitives()
{
  // %load-path: directories searched by load-from-path, before the embedded files
  {
    Scheme_root path (ctx);
    if (Dart_Unix::using_old_env_var())
      CLOGERR << "Warning: the " << XRATEDIR_OLD_ENV_VAR << " environment variable is deprecated; use "
	      << XRATEDIR_ENV_VAR << " instead\n";
    path = make_string (sstring (Dart_Unix::get_XRATEDIR()) + "/" DART_SCHEME_SUBDIR);
    path = sexp_list1 (ctx, path);
    define (SCHEME_LOAD_PATH, path);
  }

  define_primitive (SCHEME_LOAD_FROM_PATH_PRIMITIVE, 1, (Primitive) &prim_load_from_path);
  define_primitive (SCHEME_USE_LIBRARY_PRIMITIVE, 1, (Primitive) &prim_use_library);

  define_primitive ("set-current-environment!", 1, (Primitive) &prim_set_current_environment);

  define_primitive (SCHEME_LOG_DIRECTIVE, 1, (Primitive) &prim_xrate_log);
  define_primitive (SCHEME_LOG_DIRECTIVE_OLD, 1, (Primitive) &prim_dart_log);
  define_primitive (SCHEME_DISCRETE_GAMMA_MEDIANS, 3, (Primitive) &prim_discrete_gamma_medians);
  define_primitive (SCHEME_DISCRETE_GAMMA_MEANS, 3, (Primitive) &prim_discrete_gamma_means);
  define_primitive (SCHEME_LOG_GAMMA, 1, (Primitive) &prim_ln_gamma);
  define_primitive (SCHEME_GAMMA_DENSITY, 3, (Primitive) &prim_gamma_density);
  define_primitive (SCHEME_INCOMPLETE_GAMMA, 3, (Primitive) &prim_incomplete_gamma);
  define_primitive (SCHEME_INCOMPLETE_GAMMA_INVERSE, 3, (Primitive) &prim_incomplete_gamma_inverse);
}

sexp Scheme_interpreter::environment() const
{
  return sexp_context_env (ctx);
}

// ---------------------------------------------------------------------------
// Evaluation

std::string Scheme_interpreter::describe_exception (sexp exn)
{
  Scheme_root e (ctx, exn), out (ctx), str (ctx);
  out = sexp_open_output_string (ctx);
  sexp_print_exception (ctx, e, out);
  str = sexp_get_output_string (ctx, out);
  std::string description = sexp_stringp (str.value)
    ? std::string (sexp_string_data (str.value), sexp_string_size (str.value))
    : std::string ("unknown Scheme error");
  while (!description.empty() && description.back() == '\n')
    description.pop_back();
  // chibi starts with "ERROR: " or "ERROR on line N of file F: "; callers add their own prefix
  if (description.compare (0, 7, "ERROR: ") == 0)
    description.erase (0, 7);
  else if (description.compare (0, 6, "ERROR ") == 0)
    description.erase (0, 6);
  return description;
}

sexp Scheme_interpreter::check (sexp result, const std::string& what)
{
  if (sexp_exceptionp (result))
    THROWEXPR ("Scheme error while " << what << ":\n" << describe_exception (result));
  return result;
}

sexp Scheme_interpreter::eval (sexp expr)
{
  Scheme_root e (ctx, expr);
  const sexp result = sexp_eval (ctx, e, environment());
  if (sexp_exceptionp (result))
    check (result, "evaluating " + write_string (e));
  return result;
}

sexp Scheme_interpreter::eval (const SExpr& expr)
{
  const sstring text = expr.to_parenthesized_string();
  CTAG(3,SCHEME) << "Evaluating Scheme expression: " << text << '\n';
  Scheme_root datum (ctx, read (text));
  const sexp result = sexp_eval (ctx, datum, environment());
  if (sexp_exceptionp (result))
    check (result, "evaluating " + std::string (text));
  return result;
}

sexp Scheme_interpreter::eval_string (const std::string& code)
{
  return load_source (code, "<string>");
}

sexp Scheme_interpreter::load_source (const std::string& text, const std::string& source_name, sexp env)
{
  Scheme_root e (ctx, env ? env : environment()), in (ctx), x (ctx), result (ctx, SEXP_VOID);
  x = sexp_c_string (ctx, text.data(), (sexp_sint_t) text.size());
  in = sexp_open_input_string (ctx, x);
  check (in, "opening " + source_name);
  x = sexp_c_string (ctx, source_name.c_str(), -1);
  sexp_port_name (in.value) = x;
  sexp_port_sourcep (in.value) = 1;  // record line numbers for error messages
  while ((x = sexp_read (ctx, in)) != SEXP_EOF)
    {
      if (sexp_exceptionp (x.value))
	check (x, "reading " + source_name);
      result = sexp_eval (ctx, x, e);
      if (sexp_exceptionp (result.value))
	check (result, "loading " + source_name);
    }
  return result;
}

const char* Scheme_interpreter::embedded_file (const std::string& name)
{
  for (const Scheme_embedded_file* f = scheme_embedded_files; f->name; ++f)
    if (name == f->name)
      return f->text;
  return nullptr;
}

void Scheme_interpreter::load_embedded (const std::string& name)
{
  const char* text = embedded_file (name);
  if (!text)
    THROWEXPR ("Missing embedded Scheme file " << name);
  load_source (text, name);
}

sexp Scheme_interpreter::load_from_path (const std::string& name)
{
  std::string text;
  if (!name.empty() && name[0] == '/')
    {
      if (read_file (name, text))
	return load_source (text, name);
    }
  else
    {
      const sexp path = sexp_env_ref (ctx, environment(), sexp_intern (ctx, SCHEME_LOAD_PATH, -1), SEXP_NULL);
      for (sexp p = path; sexp_pairp (p); p = sexp_cdr (p))
	if (sexp_stringp (sexp_car (p)))
	  {
	    std::string dir (sexp_string_data (sexp_car (p)), sexp_string_size (sexp_car (p)));
	    if (!dir.empty() && dir.back() != '/')
	      dir += '/';
	    if (read_file (dir + name, text))
	      {
		CTAG(3,SCHEME) << "Loading Scheme file " << dir << name << '\n';
		return load_source (text, dir + name);
	      }
	  }
      if (const char* embedded = embedded_file (name))
	{
	  CTAG(3,SCHEME) << "Loading embedded Scheme file " << name << '\n';
	  return load_source (embedded, name);
	}
    }
  throw Scheme_error ("file not found in " SCHEME_LOAD_PATH " or among the files built into xrate", make_string (name));
}

sexp Scheme_interpreter::prim_load_from_path (sexp ctx, sexp self, sexp_sint_t, sexp name)
{
  return guard (ctx, self, [&] {
      from_context (ctx).load_from_path (string_arg (name));
      return SEXP_VOID;
    });
}

// ---------------------------------------------------------------------------
// Libraries (use-modules / import)
//
// Only libraries compiled into the binary can be loaded. A library is a
// chibi-style define-library form whose (include ...) files are also
// embedded. It is evaluated in its own environment (a child of the top-level
// environment); its exports are then copied into the top-level environment,
// except for names that are already defined there. Like Guile's use-modules,
// this means a grammar's own definitions are never overridden.

sexp Scheme_interpreter::prim_use_library (sexp ctx, sexp self, sexp_sint_t, sexp name)
{
  return guard (ctx, self, [&] {
      from_context (ctx).use_library (name);
      return SEXP_VOID;
    });
}

void Scheme_interpreter::use_library (sexp library_name)
{
  require (sexp_pairp (library_name), "library name must be a list, e.g. (srfi 1)", library_name);

  // (scheme ...) libraries are part of the R7RS core environment, which is always loaded.
  if (sexp_symbolp (sexp_car (library_name))
      && std::strcmp (sexp_string_data (sexp_symbol_to_string (ctx, sexp_car (library_name))), "scheme") == 0)
    return;

  // (srfi 1) -> srfi/1.sld
  std::string path;
  for (sexp p = library_name; sexp_pairp (p); p = sexp_cdr (p))
    {
      std::string part = write_string (sexp_car (p));
      path += (path.empty() ? "" : "/") + part;
    }
  path += ".sld";
  if (!embedded_file (path))
    throw Scheme_error ("library is not available (the libraries built into xrate are: (srfi 1))", library_name);

  const sexp lib_env = load_library (path);

  // copy the exports that are not already defined
  const sexp exports = sexp_env_ref (ctx, lib_env, sexp_intern (ctx, "%exports", -1), SEXP_NULL);
  Scheme_root sym (ctx), value (ctx);
  for (sexp p = exports; sexp_pairp (p); p = sexp_cdr (p))
    {
      sym = sexp_car (p);
      value = sexp_env_ref (ctx, lib_env, sym, SEXP_UNDEF);
      if (value.value == SEXP_UNDEF)
	throw Scheme_error ("library exports an undefined name", sym);
      if (!is_defined (sym))
	sexp_env_define (ctx, environment(), sym, value);
    }
}

sexp Scheme_interpreter::load_library (const std::string& path)
{
  const auto cached = libraries.find (path);
  if (cached != libraries.end())
    return cached->second;

  Scheme_root lib_env (ctx), decls (ctx), sym (ctx), exports (ctx, SEXP_NULL);
  lib_env = sexp_make_env (ctx);
  sexp_env_parent (lib_env.value) = environment();

  decls = read (embedded_file (path));
  require (sexp_pairp (decls.value) && sexp_car (decls.value) == sexp_intern (ctx, "define-library", -1)
	   && sexp_pairp (sexp_cdr (decls.value)),
	   "not a define-library form", decls);

  std::vector<sexp> export_list;
  process_library_declarations (sexp_cddr (decls.value), directory_of (path), lib_env, export_list);
  for (auto i = export_list.rbegin(); i != export_list.rend(); ++i)
    exports = sexp_cons (ctx, *i, exports);  // symbols are never collected, so no need to root them
  sym = sexp_intern (ctx, "%exports", -1);
  sexp_env_define (ctx, lib_env, sym, exports);

  sexp_preserve_object (ctx, lib_env);  // keep it alive for as long as the interpreter
  libraries[path] = lib_env;
  return lib_env;
}

void Scheme_interpreter::process_library_declarations (sexp decls, const std::string& dir, sexp lib_env, std::vector<sexp>& exports)
{
  Scheme_root d (ctx, decls), decl (ctx), clause (ctx);
  const sexp s_export = sexp_intern (ctx, "export", -1);
  const sexp s_import = sexp_intern (ctx, "import", -1);
  const sexp s_include = sexp_intern (ctx, "include", -1);
  const sexp s_begin = sexp_intern (ctx, "begin", -1);
  const sexp s_cond_expand = sexp_intern (ctx, "cond-expand", -1);
  const sexp s_else = sexp_intern (ctx, "else", -1);
  const sexp s_chibi = sexp_intern (ctx, "chibi", -1);

  for (; sexp_pairp (d.value); d = sexp_cdr (d.value))
    {
      decl = sexp_car (d.value);
      require (sexp_pairp (decl.value), "bad library declaration", decl);
      const sexp head = sexp_car (decl.value);
      if (head == s_export)
	{
	  for (sexp p = sexp_cdr (decl.value); sexp_pairp (p); p = sexp_cdr (p))
	    {
	      require (sexp_symbolp (sexp_car (p)), "only plain symbols can be exported", sexp_car (p));
	      exports.push_back (sexp_car (p));
	    }
	}
      else if (head == s_import)
	{
	  // imports resolve to the core environment, which is the library's parent
	}
      else if (head == s_include)
	{
	  for (sexp p = sexp_cdr (decl.value); sexp_pairp (p); p = sexp_cdr (p))
	    {
	      const std::string file = dir + string_arg (sexp_car (p));
	      const char* text = embedded_file (file);
	      require (text != nullptr, "included file is not built into xrate", sexp_car (p));
	      load_source (text, file, lib_env);
	    }
	}
      else if (head == s_begin)
	{
	  for (sexp p = sexp_cdr (decl.value); sexp_pairp (p); p = sexp_cdr (p))
	    check (sexp_eval (ctx, sexp_car (p), lib_env), "loading library");
	}
      else if (head == s_cond_expand)
	{
	  // choose the clause for chibi, else the 'else' clause
	  for (sexp p = sexp_cdr (decl.value); sexp_pairp (p); p = sexp_cdr (p))
	    {
	      clause = sexp_car (p);
	      if (sexp_pairp (clause.value) && (sexp_car (clause.value) == s_chibi || sexp_car (clause.value) == s_else))
		{
		  process_library_declarations (sexp_cdr (clause.value), dir, lib_env, exports);
		  break;
		}
	    }
	}
      else
	throw Scheme_error ("unsupported library declaration", decl);
    }
}

// ---------------------------------------------------------------------------
// Conversion

std::string Scheme_interpreter::write_string (sexp x)
{
  Scheme_root obj (ctx, x), out (ctx), str (ctx);
  out = sexp_open_output_string (ctx);
  check (sexp_write (ctx, obj, out), "printing a Scheme value");
  str = sexp_get_output_string (ctx, out);
  return std::string (sexp_string_data (str.value), sexp_string_size (str.value));
}

bool Scheme_interpreter::is_plain_data (sexp x)
{
  // iterate along list spines; recurse into elements
  for (;;)
    {
      if (sexp_pairp (x))
	{
	  if (!is_plain_data (sexp_car (x)))
	    return false;
	  x = sexp_cdr (x);
	}
      else if (sexp_vectorp (x))
	{
	  for (sexp_uint_t i = 0; i < sexp_vector_length (x); ++i)
	    if (!is_plain_data (sexp_vector_ref (x, sexp_make_fixnum (i))))
	      return false;
	  return true;
	}
      else
	return sexp_nullp (x) || sexp_numberp (x) || sexp_stringp (x) || sexp_symbolp (x)
	  || sexp_charp (x) || sexp_booleanp (x);
    }
}

// Writes x as the grammar's reader will read it, which differs from Scheme's
// 'write' in two places. A vector is written as a list, since the grammar has
// no vector syntax and would take #(1 2) as the symbol '#' followed by a list.
// A boolean or a character is refused, since no grammar keyword accepts #t or
// #\a; saying so here names the value, where the grammar-level complaint that
// would otherwise follow names only the form that contains it.
void Scheme_interpreter::write_grammar_datum (sexp x, std::string& out)
{
  if (sexp_nullp (x))
    {
      out += "()";
      return;
    }

  if (sexp_booleanp (x))
    THROWEXPR ("A Scheme boolean cannot be included in a grammar: " << write_string (x)
	       << "\n(No grammar keyword accepts #t or #f. Return a number or a symbol instead.)\n");

  if (sexp_charp (x))
    THROWEXPR ("A Scheme character cannot be included in a grammar: " << write_string (x)
	       << "\n(No grammar keyword accepts a character. Return a one-character string or symbol instead.)\n");

  if (sexp_vectorp (x))
    {
      out += '(';
      for (sexp_uint_t i = 0; i < sexp_vector_length (x); ++i)
	{
	  if (i)
	    out += ' ';
	  write_grammar_datum (sexp_vector_ref (x, sexp_make_fixnum (i)), out);
	}
      out += ')';
      return;
    }

  if (sexp_pairp (x))
    {
      out += '(';
      sexp tail = x;
      for (bool first = true; sexp_pairp (tail); tail = sexp_cdr (tail), first = false)
	{
	  if (!first)
	    out += ' ';
	  write_grammar_datum (sexp_car (tail), out);
	}
      if (!sexp_nullp (tail))  // an improper list, written as Scheme writes it
	{
	  out += " . ";
	  write_grammar_datum (tail, out);
	}
      out += ')';
      return;
    }

  out += write_string (x);
}

std::string Scheme_interpreter::write_datum (sexp x)
{
  if (!is_plain_data (x))
    THROWEXPR ("A Scheme value that is not plain data (such as a procedure or an alignment) cannot be included in a grammar: " << write_string (x)
	       << "\n(Only numbers, strings, symbols and lists or vectors of them can be.)\n");
  std::string text;
  write_grammar_datum (x, text);
  return text;
}

SExpr Scheme_interpreter::to_sexpr (sexp x)
{
  const sstring text = write_datum (x);
  // the SExpr parser returns a list of all the expressions it finds
  SExpr parsed (text.begin(), text.end());
  if (!(parsed.is_list() && parsed.child.size() == 1))
    THROWEXPR ("Could not convert Scheme value to an S-expression: " << text);
  SExpr result;
  result.swap (parsed.child.front());
  return result;
}

sexp Scheme_interpreter::read (const std::string& text)
{
  Scheme_root str (ctx), in (ctx);
  str = sexp_c_string (ctx, text.data(), (sexp_sint_t) text.size());
  in = sexp_open_input_string (ctx, str);
  const sexp result = sexp_read (ctx, in);
  if (sexp_exceptionp (result))
    check (result, "reading " + text);
  return result;
}

sexp Scheme_interpreter::from_sexpr (const SExpr& expr)
{
  return read (expr.to_parenthesized_string());
}

sexp Scheme_interpreter::make_string (const std::string& s)
{
  return sexp_c_string (ctx, s.data(), (sexp_sint_t) s.size());
}

sexp Scheme_interpreter::make_list (const std::vector<double>& v)
{
  Scheme_root list (ctx, SEXP_NULL), item (ctx);
  for (auto x = v.rbegin(); x != v.rend(); ++x)
    {
      item = sexp_make_flonum (ctx, *x);
      list = sexp_cons (ctx, item, list);
    }
  return list;
}

sexp Scheme_interpreter::make_list (const std::vector<sstring>& v)
{
  Scheme_root list (ctx, SEXP_NULL), item (ctx);
  for (auto s = v.rbegin(); s != v.rend(); ++s)
    {
      item = make_string (*s);
      list = sexp_cons (ctx, item, list);
    }
  return list;
}

// ---------------------------------------------------------------------------
// Definitions

void Scheme_interpreter::define (const std::string& name, sexp value)
{
  Scheme_root v (ctx, value), sym (ctx);
  sym = sexp_intern (ctx, name.c_str(), -1);
  check (sexp_env_define (ctx, environment(), sym, v), "defining " + name);
}

void Scheme_interpreter::define_primitive (const std::string& name, int num_args, Primitive f)
{
  check (sexp_define_foreign_aux (ctx, environment(), name.c_str(), num_args, 0, name.c_str(), f, NULL),
	 "defining primitive " + name);
}

bool Scheme_interpreter::is_defined (const std::string& name)
{
  return is_defined (sexp_intern (ctx, name.c_str(), -1));
}

bool Scheme_interpreter::is_defined (sexp symbol)
{
  // The compiler creates an undefined binding when it sees a reference to a
  // name that has not been defined yet, so check the value too.
  const sexp cell = sexp_env_cell (ctx, environment(), symbol, 0);
  return cell && sexp_pairp (cell) && sexp_cdr (cell) != SEXP_UNDEF;
}

// ---------------------------------------------------------------------------
// Foreign objects

sexp_uint_t Scheme_interpreter::register_type (const std::string& type_name, sexp_proc2 finalizer)
{
  Scheme_root name (ctx), type (ctx);
  name = make_string (type_name);
  type = sexp_register_c_type (ctx, name, finalizer);
  check (type, "registering type " + type_name);
  return sexp_type_tag (type.value);
}

sexp Scheme_interpreter::make_cpointer (const std::string& type_name, void* ptr)
{
  const auto tag = object_type_tags.find (type_name);
  if (tag == object_type_tags.end())
    THROWEXPR ("Scheme object type " << type_name << " has not been registered");
  return check (sexp_make_cpointer (ctx, tag->second, ptr, SEXP_FALSE, 0), "creating " + type_name);
}

bool Scheme_interpreter::is_object (const std::string& type_name, sexp x) const
{
  const auto tag = object_type_tags.find (type_name);
  return tag != object_type_tags.end() && sexp_pointerp (x)
    && (sexp_uint_t) sexp_pointer_tag (x) == tag->second
    && sexp_cpointer_value (x) != nullptr;
}

void* Scheme_interpreter::cpointer_arg (const std::string& type_name, sexp x)
{
  if (!is_object (type_name, x))
    throw Scheme_error ("expected a " + type_name + " object", x);
  return sexp_cpointer_value (x);
}

// ---------------------------------------------------------------------------
// Argument helpers

std::string Scheme_interpreter::string_arg (sexp x)
{
  require (sexp_stringp (x), "expected a string", x);
  return std::string (sexp_string_data (x), sexp_string_size (x));
}

double Scheme_interpreter::real_arg (sexp ctx, sexp x)
{
  if (sexp_fixnump (x))
    return (double) sexp_unbox_fixnum (x);
  if (sexp_flonump (x))
    return sexp_flonum_value (x);
#if SEXP_USE_BIGNUMS
  if (sexp_bignump (x))
    return sexp_bignum_to_double (x);
#endif
#if SEXP_USE_RATIOS
  if (sexp_ratiop (x))
    return sexp_ratio_to_double (ctx, x);
#endif
  throw Scheme_error ("expected a real number", x);
}

long Scheme_interpreter::integer_arg (sexp x)
{
  require (sexp_fixnump (x), "expected an integer", x);
  return (long) sexp_unbox_fixnum (x);
}
