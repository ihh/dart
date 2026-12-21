// Unit tests for xrate's embedded Scheme interpreter (src/util/scheme.h)
// and its use in grammar files (src/util/svisitor.h, src/ecfg/ecfg_scheme.h).
//
// Built and run by 'make test' (and 'make check-gc', with chibi's garbage
// collector forced to run very often). Prints one line per failed check and
// a summary; exits with status 1 if any check failed.

#include <cstring>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>

#include "util/scheme.h"
#include "util/svisitor.h"
#include "util/sexpr.h"
#include "seq/stockholm.h"
#include "ecfg/ecfg_scheme.h"

namespace {

int checks = 0;
int failures = 0;

void report (bool ok, const char* expr, const char* file, int line, const std::string& detail = std::string())
{
  ++checks;
  if (!ok)
    {
      ++failures;
      std::cout << file << ':' << line << ": check failed: " << expr;
      if (!detail.empty())
	std::cout << " (" << detail << ')';
      std::cout << '\n';
    }
}

std::string describe (const std::string& s) { return '"' + s + '"'; }
template<class T> std::string describe (const T& x) { std::ostringstream out; out << x; return out.str(); }

#define CHECK(expr) report (static_cast<bool> (expr), #expr, __FILE__, __LINE__)
#define CHECK_EQ(actual, expected)					\
  do {									\
    const auto check_actual = (actual);					\
    const auto check_expected = (expected);				\
    report (check_actual == check_expected, #actual " == " #expected, __FILE__, __LINE__, \
	    "got " + describe (check_actual) + ", expected " + describe (check_expected)); \
  } while (0)

// Checks that f throws a Dart_exception whose message contains 'text'.
void check_throws (const std::function<void()>& f, const std::string& text, const char* what, const char* file, int line)
{
  std::string message;
  bool threw = false;
  try
    {
      f();
    }
  catch (const Dart_exception& e)
    {
      threw = true;
      message = e.what();
    }
  report (threw && message.find (text) != std::string::npos, what, file, line,
	  threw ? "message was " + describe (message) : std::string ("nothing was thrown"));
}
#define CHECK_THROWS(statement, text) \
  check_throws ([&] { statement; }, text, "throws: " #statement, __FILE__, __LINE__)

// Evaluates Scheme code and returns the printed form of the result.
std::string eval (const std::string& code)
{
  Scheme_interpreter& scheme = Scheme_interpreter::shared();
  Scheme_root result (scheme.context(), scheme.eval_string (code));
  return scheme.write_string (result);
}

// Parses text as a list of grammar-file S-expressions.
SExpr parse (const std::string& text)
{
  return SExpr (text.begin(), text.end());
}

// The grammar-file text 'text', with its Scheme blocks expanded.
std::string expand (const std::string& text)
{
  SExpr sexpr = parse (text);
  ECFG_Scheme_evaluator evaluator;
  evaluator.initialize();
  evaluator.expand_Scheme_expressions (sexpr);
  return sexpr.to_string();
}

void test_evaluation()
{
  CHECK_EQ (eval ("(+ 1 2)"), "3");
  CHECK_EQ (eval ("(define x 10) (* x x)"), "100");
  CHECK_EQ (eval ("x"), "10");  // definitions persist
  CHECK_EQ (eval ("(list 'a \"b\" #\\c 1.5)"), "(a \"b\" #\\c 1.5)");
  CHECK_EQ (eval ("(guard (e (#t (error-object-message e))) (error \"oops\"))"), "\"oops\"");
  CHECK_THROWS (eval ("(car 1)"), "car: not a pair");
  CHECK_THROWS (eval ("(undefined-procedure 1)"), "undefined");
  CHECK_THROWS (eval ("(+ 1"), "Scheme error");
  CHECK_EQ (eval ("(+ x 1)"), "11");  // still usable after errors
}

void test_conversion()
{
  Scheme_interpreter& scheme = Scheme_interpreter::shared();
  const sexp ctx = scheme.context();

  // S-expressions to Scheme and back
  SExpr grammar = parse ("(grammar (name G) (rate (r 0.5)) (text \"quoted string\"))");
  Scheme_root datum (ctx, scheme.from_sexpr (grammar[0]));
  CHECK_EQ (scheme.write_string (datum), "(grammar (name G) (rate (r 0.5)) (text \"quoted string\"))");
  CHECK_EQ (scheme.to_sexpr (datum).to_parenthesized_string(), grammar[0].to_parenthesized_string());

  // only plain data can go into a grammar
  CHECK (Scheme_interpreter::is_plain_data (datum));
  Scheme_root procedure (ctx, scheme.eval_string ("car"));
  CHECK (!Scheme_interpreter::is_plain_data (procedure));
  CHECK_THROWS (scheme.write_datum (procedure), "not plain data");
  Scheme_root nested (ctx, scheme.eval_string ("(list 1 (vector 2 car))"));
  CHECK (!Scheme_interpreter::is_plain_data (nested));

  // C++ values to Scheme
  Scheme_root numbers (ctx, scheme.make_list (std::vector<double> { 1.5, 2 }));
  CHECK_EQ (scheme.write_string (numbers), "(1.5 2.0)");
  Scheme_root strings (ctx, scheme.make_list (std::vector<sstring> { sstring ("a"), sstring ("b") }));
  CHECK_EQ (scheme.write_string (strings), "(\"a\" \"b\")");
}

void test_definitions()
{
  Scheme_interpreter& scheme = Scheme_interpreter::shared();
  CHECK (scheme.is_defined ("car"));
  CHECK (!scheme.is_defined ("no-such-name"));
  // a name that is referred to before it is defined is still undefined
  eval ("(define (refers-to-later) later-name)");
  CHECK (!scheme.is_defined ("later-name"));
  eval ("(define later-name 5)");
  CHECK (scheme.is_defined ("later-name"));
  CHECK_EQ (eval ("(refers-to-later)"), "5");

  Scheme_root value (scheme.context(), scheme.make_string ("hello"));
  scheme.define ("cxx-defined", value);
  CHECK_EQ (eval ("cxx-defined"), "\"hello\"");

  // use-modules does not replace existing definitions
  eval ("(define (iota n) 'mine)");
  eval ("(use-modules (srfi srfi-1))");
  CHECK_EQ (eval ("(iota 3)"), "mine");
  CHECK_EQ (eval ("(first '(1 2))"), "1");
}

void test_expansion()
{
  CHECK_EQ (expand ("(a (&scheme (+ 1 2)) b)"), "(a 3 b)");
  CHECK_EQ (expand ("(a (&scheme 1 (if #f #f) \"s\" 'sym) b)"), "(a 1 \"s\" sym b)");
  CHECK_EQ (expand ("(a (&scheme-discard (define y 7)) (&scheme y))"), "(a 7)");
  // values that are lists are inserted whole
  CHECK_EQ (expand ("(&scheme (list 'x (list 1 2)))"), "(x (1 2))");
  // quotes and quasiquotes at the top level of a block
  CHECK_EQ (expand ("(&scheme '(p q) `(r ,(+ 1 1)))"), "(p q) (r 2)");
  // nested blocks, including blocks next to each other
  CHECK_EQ (expand ("(a (b (&scheme 1) (&scheme 2)) (c (d (&scheme 3))))"), "(a (b 1 2) (c (d 3)))");
  CHECK (SExpr_Scheme_evaluator::contains_Scheme_expressions (parse ("(a (b (&scheme 1)))")));
  CHECK (!SExpr_Scheme_evaluator::contains_Scheme_expressions (parse ("(a (b scheme))")));
  CHECK_THROWS (expand ("(&scheme car)"), "not plain data");
  CHECK_THROWS (expand ("(&scheme (car '()))"), "car");
  CHECK_THROWS (expand ("(&scheme 1 ')"), "must be followed by an expression");
}

void test_alignment_binding()
{
  Scheme_interpreter& scheme = Scheme_interpreter::shared();
  std::istringstream in ("# STOCKHOLM 1.0\nA acgt\nB acct\n//\n");
  Sequence_database seqdb;
  Stockholm stock;
  stock.read_Stockholm (in, seqdb);

  {
    ECFG_Scheme_evaluator outer;
    outer.initialize();
    CHECK_EQ (eval ("alignment"), "#f");
    {
      ECFG_Scheme_evaluator inner (&stock);
      inner.initialize();
      CHECK_EQ (eval ("(stockholm-column-count alignment)"), "4");
      eval ("(gc)");  // the alignment object must survive garbage collection
      CHECK_EQ (eval ("(cdr (cadddr (stockholm-unpack alignment)))"), "(() \"acct\" ())");
    }
    CHECK_EQ (eval ("alignment"), "#f");  // restored
  }
  CHECK (scheme.is_defined ("alignment"));
}

void test_objects()
{
  // Many alignment and tree objects, mostly garbage, then a collection:
  // their finalizers must run without disturbing the live ones.
  eval ("(define kept (stockholm-from-string \"# STOCKHOLM 1.0\\n#=GF NH (A:1,B:2);\\nA ac\\nB ag\\n//\\n\"))");
  eval ("(define (churn n) (if (> n 0) (begin (newick-from-stockholm (stockholm-from-string (stockholm->string kept))) (churn (- n 1)))))");
  eval ("(churn 200)");
  eval ("(gc)");
  CHECK_EQ (eval ("(newick->string (newick-from-stockholm kept))"), "\"(A:1.0000000000,B:2.0000000000);\"");
  CHECK_EQ (eval ("(stockholm-column-count kept)"), "2");
  CHECK_THROWS (eval ("(stockholm-column-count (newick-from-string \"(A,B);\"))"), "stockholm");
}

}  // namespace

int main()
{
  try
    {
      test_evaluation();
      test_conversion();
      test_definitions();
      test_expansion();
      test_alignment_binding();
      test_objects();
    }
  catch (const Dart_exception& e)
    {
      std::cout << "Unexpected exception: " << e.what() << '\n';
      ++failures;
    }
  std::cout << "# " << checks << " checks, " << failures << " failed\n";
  return failures ? 1 : 0;
}
