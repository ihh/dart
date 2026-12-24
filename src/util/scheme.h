#ifndef SCHEME_INTERPRETER_INCLUDED
#define SCHEME_INTERPRETER_INCLUDED

// Embedded Scheme interpreter.
//
// xrate grammars may contain (&scheme ...) blocks that are evaluated by a
// Scheme interpreter during preprocessing. The interpreter is chibi-scheme
// (third_party/chibi-scheme), compiled into the binary together with the
// Scheme files it needs, so that no files are read at run time unless a
// grammar asks for them.
//
// This header wraps chibi's C API: object lifetimes, error translation,
// conversion to and from dart's SExpr class, and registration of
// primitives implemented in C++.

#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

#include "chibi/eval.h"
#include "util/dexception.h"
#include "util/sexpr.h"

// A Scheme source file compiled into the binary (see tools/embed-scheme.pl).
struct Scheme_embedded_file
{
  const char* name;  // name used to refer to the file, e.g. "xrate-stdlib.scm"
  const char* text;
};
// Table of embedded files, terminated by an entry whose name is null.
extern const Scheme_embedded_file scheme_embedded_files[];

// Registers a sexp variable with chibi's garbage collector for as long as the
// Scheme_root object exists. Any Scheme object that must survive an
// allocation (which may trigger a collection) needs to be rooted.
// Roots must be destroyed in the reverse order of their creation, which is
// automatic for local variables.
class Scheme_root
{
public:
  explicit Scheme_root (sexp ctx, sexp initial = SEXP_VOID);
  ~Scheme_root();
  Scheme_root (const Scheme_root&) = delete;
  Scheme_root& operator= (const Scheme_root&) = delete;

  Scheme_root& operator= (sexp x) { value = x; return *this; }
  operator sexp() const { return value; }

  sexp value;

private:
  sexp ctx;
  sexp_gc_var_t node;
};

// Thrown (in C++) by helpers that validate primitive arguments; converted to
// a Scheme error by Scheme_interpreter::guard().
struct Scheme_error
{
  std::string message;
  sexp irritant;
  Scheme_error (const std::string& message, sexp irritant = SEXP_NULL)
    : message (message), irritant (irritant)
  { }
};

class Scheme_interpreter
{
public:
  // Signature of a C++ function callable from Scheme with N arguments:
  //   sexp f (sexp ctx, sexp self, sexp_sint_t n, sexp arg1, ..., sexp argN)
  typedef sexp_proc1 Primitive;

  Scheme_interpreter();
  ~Scheme_interpreter();
  Scheme_interpreter (const Scheme_interpreter&) = delete;
  Scheme_interpreter& operator= (const Scheme_interpreter&) = delete;

  // The interpreter shared by all grammar preprocessing in this process.
  // Created on first use. Definitions made by one (&scheme ...) block are
  // visible to later blocks, as they were with the old Guile interpreter.
  static Scheme_interpreter& shared();

  // Find the interpreter that owns a chibi context (for use inside primitives).
  static Scheme_interpreter& from_context (sexp ctx);

  sexp context() const { return ctx; }
  sexp environment() const;

  // Evaluation. All of these throw a Dart_exception if Scheme signals an error.
  sexp eval (sexp expr);
  sexp eval (const SExpr& expr);            // evaluate the S-expression as Scheme code
  sexp eval_string (const std::string& code);  // evaluate every expression; return the last value
  // Evaluate every expression in 'text' in environment 'env' (default: top level).
  sexp load_source (const std::string& text, const std::string& source_name, sexp env = nullptr);
  // Load the first matching file from %load-path, falling back to the embedded files.
  sexp load_from_path (const std::string& name);

  // Embedded files.
  static const char* embedded_file (const std::string& name);  // null if absent
  void load_embedded (const std::string& name);  // throws if absent

  // Conversion between Scheme values and dart S-expressions.
  std::string write_string (sexp x);  // as Scheme's 'write' would print it
  // True if x is plain data (numbers, strings, symbols, characters, booleans
  // and lists or vectors of them) whose printed form can be read back.
  static bool is_plain_data (sexp x);
  // The form of x for inclusion in a grammar, which is what the grammar's own
  // reader accepts rather than what Scheme's 'write' produces: see the
  // definition. Throws if x is not plain data, or is of a type no grammar
  // keyword accepts.
  std::string write_datum (sexp x);
  void write_grammar_datum (sexp x, std::string& out);
  SExpr to_sexpr (sexp x);              // write_datum(x), parsed as an SExpr
  sexp read (const std::string& text);  // read one datum (not evaluated)
  sexp from_sexpr (const SExpr& expr);  // the S-expression as a Scheme datum (not evaluated)
  sexp make_string (const std::string& s);
  sexp make_list (const std::vector<double>& v);
  sexp make_list (const std::vector<sstring>& v);  // list of Scheme strings

  // Definitions in the top-level environment.
  void define (const std::string& name, sexp value);
  void define_primitive (const std::string& name, int num_args, Primitive f);
  bool is_defined (const std::string& name);
  bool is_defined (sexp symbol);

  // Bookkeeping so that each group of primitives is registered only once.
  bool has_extension (const std::string& name) const { return extensions.count (name) > 0; }
  void add_extension (const std::string& name) { extensions.insert (name); }

  // C++ objects owned by Scheme values ("foreign objects").
  // Each type is registered once per interpreter; the object is deleted when
  // the Scheme value is garbage-collected or the interpreter is destroyed.
  template<class T> void register_object_type (const std::string& type_name);
  template<class T> sexp make_object (const std::string& type_name, std::unique_ptr<T> object);
  template<class T> T& object_arg (const std::string& type_name, sexp x);  // throws Scheme_error on type mismatch
  bool is_object (const std::string& type_name, sexp x) const;

  // Argument helpers for primitives; they throw Scheme_error on type mismatch.
  static std::string string_arg (sexp x);
  static double real_arg (sexp ctx, sexp x);
  static long integer_arg (sexp x);

  // Run the body of a primitive, converting C++ exceptions into Scheme errors.
  // C++ exceptions must never propagate into chibi's C code.
  template<class Body> static sexp guard (sexp ctx, sexp self, Body body);

  // Describe a Scheme exception object (message, irritants and source location).
  std::string describe_exception (sexp exn);

private:
  sexp ctx;
  std::set<std::string> extensions;
  std::map<std::string, sexp_uint_t> object_type_tags;
  std::map<std::string, sexp> libraries;  // environments of libraries loaded by use-modules

  static std::map<sexp, Scheme_interpreter*>& registry();

  sexp check (sexp result, const std::string& what);  // throws if result is an exception
  void load_standard_environment();
  void register_builtin_primitives();
  sexp_uint_t register_type (const std::string& type_name, sexp_proc2 finalizer);
  sexp make_cpointer (const std::string& type_name, void* ptr);
  void* cpointer_arg (const std::string& type_name, sexp x);

  // use-modules / import support (see scheme/xrate-prelude.scm)
  void use_library (sexp library_name);
  sexp load_library (const std::string& path);
  void process_library_declarations (sexp decls, const std::string& dir, sexp lib_env, std::vector<sexp>& exports);

  // primitives that need access to the interpreter internals
  static sexp prim_load_from_path (sexp ctx, sexp self, sexp_sint_t n, sexp name);
  static sexp prim_use_library (sexp ctx, sexp self, sexp_sint_t n, sexp name);

  template<class T> static sexp finalize_object (sexp ctx, sexp self, sexp_sint_t n, sexp obj);
};

// Template definitions

template<class T>
sexp Scheme_interpreter::finalize_object (sexp ctx, sexp self, sexp_sint_t n, sexp obj)
{
  delete static_cast<T*> (sexp_cpointer_value (obj));
  sexp_cpointer_value (obj) = nullptr;
  return SEXP_VOID;
}

template<class T>
void Scheme_interpreter::register_object_type (const std::string& type_name)
{
  if (object_type_tags.count (type_name) == 0)
    object_type_tags[type_name] = register_type (type_name, &finalize_object<T>);
}

template<class T>
sexp Scheme_interpreter::make_object (const std::string& type_name, std::unique_ptr<T> object)
{
  sexp result = make_cpointer (type_name, object.get());
  object.release();  // now owned by the Scheme value
  return result;
}

template<class T>
T& Scheme_interpreter::object_arg (const std::string& type_name, sexp x)
{
  return *static_cast<T*> (cpointer_arg (type_name, x));
}

template<class Body>
sexp Scheme_interpreter::guard (sexp ctx, sexp self, Body body)
{
  std::string message;
  sexp irritant = SEXP_NULL;
  try
    {
      return body();
    }
  catch (const Scheme_error& e)
    {
      message = e.message;
      irritant = e.irritant;
    }
  catch (const Dart_exception& e)
    {
      message = e.what();
    }
  catch (const std::exception& e)
    {
      message = e.what();
    }
  catch (...)
    {
      message = "unknown C++ exception";
    }
  // strip trailing newlines from dart's exception messages
  while (!message.empty() && message.back() == '\n')
    message.pop_back();
  Scheme_root irritants (ctx, irritant);
  if (irritant != SEXP_NULL)
    irritants = sexp_list1 (ctx, irritants.value);
  return sexp_user_exception (ctx, self, message.c_str(), irritants);
}

#endif /* SCHEME_INTERPRETER_INCLUDED */
