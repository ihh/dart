;; Helpers for xrate's Scheme tests (tests/scheme/*.eg).
;;
;; A test file is a grammar whose &scheme-discard blocks load this file and
;; then make checks:
;;
;;   (check NAME EXPR EXPECTED)          EXPR is equal? to EXPECTED
;;   (check-approx NAME EXPR EXPECTED)   numbers (or lists of numbers) agree to
;;                                       within a relative error of 1e-6
;;   (check-true NAME EXPR)              EXPR is true (not #f)
;;   (check-error NAME EXPR [TEXT])      evaluating EXPR raises an error,
;;                                       whose message contains TEXT if given
;;   (check-summary)                     reports the totals, and raises an
;;                                       error (so xrate exits with status 1)
;;                                       if any check failed
;;
;; Each check prints "ok - NAME" or "not ok - NAME: details", in the style of
;; the Test Anything Protocol. tests/run-tests.pl runs the files.

(define %checks-run 0)
(define %checks-failed 0)

(define (%check-report ok? name detail)
  (set! %checks-run (+ %checks-run 1))
  (cond
   (ok?
    (display "ok - ") (display name) (newline))
   (else
    (set! %checks-failed (+ %checks-failed 1))
    (display "not ok - ") (display name) (display ": ") (display detail) (newline))))

(define (%error-description e)
  (if (error-object? e)
      (let ((out (open-output-string)))
        (display (error-object-message e) out)
        (for-each (lambda (x) (display " " out) (write x out))
                  (error-object-irritants e))
        (get-output-string out))
      (let ((out (open-output-string)))
        (display "raised " out)
        (write e out)
        (get-output-string out))))

(define (%written x)
  (let ((out (open-output-string)))
    (write x out)
    (get-output-string out)))

;; Calls THUNK; returns (value . V) or (error . DESCRIPTION).
(define (%check-call thunk)
  (guard (e (#t (cons 'error (%error-description e))))
    (cons 'value (thunk))))

(define (%check-value name thunk expected same?)
  (let ((result (%check-call thunk)))
    (cond
     ((eq? (car result) 'error)
      (%check-report #f name (string-append "unexpected error: " (cdr result))))
     ((same? (cdr result) expected)
      (%check-report #t name ""))
     (else
      (%check-report #f name (string-append "got " (%written (cdr result))
                                            ", expected " (%written expected)))))))

(define (%approx=? a b)
  (cond
   ((and (number? a) (number? b))
    (or (= a b)
        (<= (abs (- a b)) (* 1e-6 (max (abs a) (abs b))))))
   ((and (pair? a) (pair? b))
    (and (%approx=? (car a) (car b)) (%approx=? (cdr a) (cdr b))))
   (else (equal? a b))))

(define (%string-contains? str text)
  (let ((n (string-length str)) (k (string-length text)))
    (let lp ((i 0))
      (cond ((> (+ i k) n) #f)
            ((string=? (substring str i (+ i k)) text) #t)
            (else (lp (+ i 1)))))))

(define-syntax check
  (syntax-rules ()
    ((_ name expr expected)
     (%check-value name (lambda () expr) expected equal?))))

(define-syntax check-approx
  (syntax-rules ()
    ((_ name expr expected)
     (%check-value name (lambda () expr) expected %approx=?))))

(define-syntax check-true
  (syntax-rules ()
    ((_ name expr)
     (%check-value name (lambda () (if expr #t #f)) #t eq?))))

(define-syntax check-error
  (syntax-rules ()
    ((_ name expr)
     (check-error name expr ""))
    ((_ name expr text)
     (let ((result (%check-call (lambda () expr))))
       (cond
        ((eq? (car result) 'value)
         (%check-report #f name (string-append "expected an error, got " (%written (cdr result)))))
        ((%string-contains? (cdr result) text)
         (%check-report #t name ""))
        (else
         (%check-report #f name (string-append "error message " (%written (cdr result))
                                               " does not contain " (%written text)))))))))

(define (check-summary)
  (display "# ") (display %checks-run) (display " checks, ")
  (display %checks-failed) (display " failed") (newline)
  (if (> %checks-failed 0)
      (error "Scheme checks failed:" %checks-failed)))
