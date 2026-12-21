;; xrate prelude
;;
;; Loaded into xrate's embedded Scheme interpreter (chibi-scheme) after the
;; R7RS core environment. It provides the Guile-style procedures that grammars
;; written for earlier, Guile-based versions of xrate rely on.
;; See doc/XrateScheme.md.

;; (load-from-path "file.scm") loads the first file of that name found in the
;; directories listed in %load-path, or else among the files built into xrate
;; (such as "xrate-stdlib.scm").
(define (load-from-path file) (%xrate-load-from-path file))
(define primitive-load-path load-from-path)

;; Libraries. Only libraries built into xrate are available; currently that is
;; SRFI 1 (list library). Names that are already defined are not replaced.
;;   (use-modules (srfi srfi-1))   ; Guile style
;;   (import (srfi 1))             ; R7RS style
(define (%xrate-guile-module->library spec)
  ;; (srfi srfi-N) => (srfi N)
  (if (and (pair? spec) (eq? (car spec) 'srfi) (pair? (cdr spec)) (symbol? (cadr spec)))
      (let* ((name (symbol->string (cadr spec)))
             (len (string-length name)))
        (if (and (> len 5) (string=? (substring name 0 5) "srfi-")
                 (string->number (substring name 5 len)))
            (list 'srfi (string->number (substring name 5 len)))
            spec))
      spec))

(define-syntax use-modules
  (syntax-rules ()
    ((_ spec ...)
     (begin (%xrate-use-library (%xrate-guile-module->library 'spec)) ...))))

(define-syntax import
  (syntax-rules ()
    ((_ spec ...)
     (begin (%xrate-use-library 'spec) ...))))
