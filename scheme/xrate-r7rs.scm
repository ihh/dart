;; The rest of R7RS (scheme base)
;;
;; chibi-scheme provides much of (scheme base) through its library system,
;; which xrate's embedded interpreter leaves out. xrate instead loads, after
;; the core environment (init-7.scm), the Scheme files that chibi's
;; (scheme base) library is built from: scheme/define-values.scm,
;; scheme/extras.scm, srfi/9.scm (define-record-type) and
;; srfi/39/syntax-no-threads.scm (make-parameter, parameterize), followed by
;; this file. The C parts of those libraries (error-object?,
;; error-object-message, error-object-irritants, %make-parameter,
;; parameter-converter, %string->utf8, %utf8->string) are defined by xrate
;; in src/util/scheme.cc.
;;
;; when, unless, guard and guard-aux are from chibi-scheme's
;; lib/scheme/misc-macros.scm (which takes guard from the R7RS report), and
;; let-values and let*-values from its lib/srfi/11.sld.
;; Copyright (c) 2009-2021 Alex Shinn. BSD-style license: see
;; third_party/chibi-scheme/COPYING.
;;
;; Also defined here: the parts of the other R7RS-small libraries ((scheme
;; char), (scheme cxr), (scheme lazy), (scheme inexact), (scheme write),
;; (scheme case-lambda)) that chibi's core environment lacks. (scheme file),
;; (scheme process-context) and (scheme time) procedures are defined in
;; src/util/scheme.cc.
;;
;; Not available: binary ports (read-u8, peek-u8, write-u8,
;; open-input-bytevector, open-output-bytevector, get-output-bytevector),
;; exit, emergency-exit and command-line. include and include-ci read files
;; relative to the current directory. Characters are case-converted with
;; ASCII rules only.

(define-syntax when
  (syntax-rules ()
    ((when test . body)
     (if test (begin . body)))))

(define-syntax unless
  (syntax-rules ()
    ((unless test . body)
     (when (not test) . body))))

(define-syntax guard
  (syntax-rules ()
    ((guard (var clause ...) e1 e2 ...)
     ((call-with-current-continuation
       (lambda (guard-k)
         (with-exception-handler
          (lambda (condition)
            ((call-with-current-continuation
              (lambda (handler-k)
                (guard-k
                 (lambda ()
                   (let ((var condition))      ; clauses may SET! var
                     (guard-aux (handler-k (lambda ()
                                             ;; must be raise-continuable
                                             ;; in case the original
                                             ;; exception was continuable
                                             (raise-continuable condition)))
                                clause ...))))))))
          (lambda ()
            (let ((res (let () e1 e2 ...)))
              (guard-k (lambda () res)))))))))))

(define-syntax guard-aux
  (syntax-rules (else =>)
    ((guard-aux reraise (else result1 result2 ...))
     (begin result1 result2 ...))
    ((guard-aux reraise (test => result))
     (let ((temp test))
       (if temp (result temp) reraise)))
    ((guard-aux reraise (test => result) clause1 clause2 ...)
     (let ((temp test))
       (if temp (result temp) (guard-aux reraise clause1 clause2 ...))))
    ((guard-aux reraise (test))
     (or test reraise))
    ((guard-aux reraise (test) clause1 clause2 ...)
     (or test (guard-aux reraise clause1 clause2 ...)))
    ((guard-aux reraise (test result1 result2 ...))
     (if test (begin result1 result2 ...) reraise))
    ((guard-aux reraise (test result1 result2 ...) clause1 clause2 ...)
     (if test
         (begin result1 result2 ...)
         (guard-aux reraise clause1 clause2 ...)))))

(define-syntax let*-values
  (syntax-rules ()
    ((let*-values () . body)
     (let () . body))
    ((let*-values (((a) expr) . rest) . body)
     (let ((a expr)) (let*-values rest . body)))
    ((let*-values ((params expr) . rest) . body)
     (call-with-values (lambda () expr)
       (lambda params (let*-values rest . body))))))

(define-syntax let-values
  (syntax-rules ()
    ((let-values () . body)
     (let () . body))
    ((let-values ("step") (binds ...) bind expr maps () () . body)
     (let*-values (binds ... (bind expr)) (let maps . body)))
    ((let-values ("step") (binds ...) bind old-expr maps () ((params expr) . rest) . body)
     (let-values ("step") (binds ... (bind old-expr)) () expr maps params rest . body))
    ((let-values ("step") binds (bind ...) expr (maps ...) (x . y) rest . body)
     (let-values ("step") binds (bind ... tmp) expr (maps ... (x tmp)) y rest . body))
    ((let-values ("step") binds (bind ...) expr (maps ...) x rest . body)
     (let-values ("step") binds (bind ... . tmp) expr (maps ... (x tmp)) () rest . body))
    ((let-values ((params expr) . rest) . body)
     (let-values ("step") () () expr () params rest . body))))

;; Strings

(define (string-map proc str . strs)
  (list->string (apply map proc (map string->list (cons str strs)))))

(define (string-for-each proc str . strs)
  (apply for-each proc (map string->list (cons str strs))))

(define (string->utf8 str . o)
  (%string->utf8 (if (pair? o) (apply substring str o) str)))

(define (utf8->string bytes . o)
  (%utf8->string (if (pair? o) (apply bytevector-copy bytes o) bytes)))

;; Textual input and output

(define (read-line . o)
  (let ((in (if (pair? o) (car o) (current-input-port))))
    (let lp ((chars '()))
      (let ((c (read-char in)))
        (cond
         ((eof-object? c)
          (if (null? chars) c (list->string (reverse chars))))
         ((eqv? c #\newline)
          (list->string (reverse (if (and (pair? chars) (eqv? (car chars) #\return))
                                     (cdr chars)
                                     chars))))
         (else (lp (cons c chars))))))))

(define (read-string k . o)
  (let ((in (if (pair? o) (car o) (current-input-port))))
    (let lp ((i 0) (chars '()))
      (if (>= i k)
          (list->string (reverse chars))
          (let ((c (read-char in)))
            (if (eof-object? c)
                (if (null? chars) c (list->string (reverse chars)))
                (lp (+ i 1) (cons c chars))))))))

(define (write-string str . o)
  (let ((out (if (pair? o) (car o) (current-output-port))))
    (display (if (and (pair? o) (pair? (cdr o))) (apply substring str (cdr o)) str)
             out)))
;; (scheme char)

(define (char-foldcase c) (char-downcase c))
(define (digit-value c)
  (and (char-numeric? c) (- (char->integer c) (char->integer #\0))))
(define (string-upcase str) (string-map char-upcase str))
(define (string-downcase str) (string-map char-downcase str))
(define (string-foldcase str) (string-map char-foldcase str))

;; (scheme cxr)

(define (caaar x) (car (car (car x))))
(define (caadr x) (car (car (cdr x))))
(define (cadar x) (car (cdr (car x))))
(define (caddr x) (car (cdr (cdr x))))
(define (cdaar x) (cdr (car (car x))))
(define (cdadr x) (cdr (car (cdr x))))
(define (cddar x) (cdr (cdr (car x))))
(define (cdddr x) (cdr (cdr (cdr x))))
(define (caaaar x) (car (car (car (car x)))))
(define (caaadr x) (car (car (car (cdr x)))))
(define (caadar x) (car (car (cdr (car x)))))
(define (caaddr x) (car (car (cdr (cdr x)))))
(define (cadaar x) (car (cdr (car (car x)))))
(define (cadadr x) (car (cdr (car (cdr x)))))
(define (caddar x) (car (cdr (cdr (car x)))))
(define (cadddr x) (car (cdr (cdr (cdr x)))))
(define (cdaaar x) (cdr (car (car (car x)))))
(define (cdaadr x) (cdr (car (car (cdr x)))))
(define (cdadar x) (cdr (car (cdr (car x)))))
(define (cdaddr x) (cdr (car (cdr (cdr x)))))
(define (cddaar x) (cdr (cdr (car (car x)))))
(define (cddadr x) (cdr (cdr (car (cdr x)))))
(define (cdddar x) (cdr (cdr (cdr (car x)))))
(define (cddddr x) (cdr (cdr (cdr (cdr x)))))

;; (scheme lazy)

(define (make-promise x)
  (if (promise? x) x (delay x)))

;; (scheme inexact)

(define (nan? x) (not (= x x)))
(define (infinite? x) (and (= x x) (not (= x 0)) (= x (* 2 x))))
(define (finite? x) (not (or (nan? x) (infinite? x))))

;; (scheme write): chibi's write already handles shared structure

(define write-shared write)
(define write-simple write)

;; (scheme case-lambda), from the R7RS report (section 7.3)

(define-syntax case-lambda
  (syntax-rules ()
    ((case-lambda (params body0 ...) ...)
     (lambda args
       (let ((len (length args)))
         (letrec-syntax
             ((cl (syntax-rules ::: ()
                    ((cl)
                     (error "no matching clause"))
                    ((cl ((p :::) . body) . rest)
                     (if (= len (length '(p :::)))
                         (apply (lambda (p :::)
                                  . body)
                                args)
                         (cl . rest)))
                    ((cl ((p ::: . tail) . body)
                         . rest)
                     (if (>= len (length '(p :::)))
                         (apply
                          (lambda (p ::: . tail)
                            . body)
                          args)
                         (cl . rest))))))
           (cl (params body0 ...) ...)))))))

;; (scheme eval): every environment is xrate's top-level environment

(define (environment . import-sets) (interaction-environment))
