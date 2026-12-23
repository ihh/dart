;; xrate standard library
;; Ian Holmes, August 13, 2011

;; The most basic map-reduce functional construct that we need:
;; (xrate-fold F (L1 L2 ... LN)) = (F L1 (F L2 ... (F LN '())))
;; Named apart from SRFI 1's `fold`, which it is not: SRFI 1 folds left and
;; passes the accumulator second, and `(import (srfi 1))` is available here.
(define xrate-fold
  (lambda (func items)
    (if (null? items)
	items
	(func (car items) (xrate-fold func (cdr items))))))

;; define ourselves a grep function
(define grep
  (lambda (predicate? items)
    (xrate-fold (lambda (item rest) (if (predicate? item) (cons item rest) rest))
		items)))

;; define a grep-not function
(define grep-not
  (lambda (predicate? items)
    (grep (lambda (item) (not (predicate? item))) items)))

;; define ourselves a Perl-style (spliced) map function
(define perl-map
  (lambda (func items)
    (xrate-fold (lambda (item rest) (append (func item) rest)) items)))

;; transition lookups
(define base-transition-table
  '((a g) (c t) (g a) (t c)))

;; genetic code lookups: the standard genetic code (NCBI translation table 1);
;; ! marks a stop codon
(define codon-translation-table
  '(((a a a) K)
    ((a a c) N)
    ((a a g) K)
    ((a a t) N)
    ((a c a) T)
    ((a c c) T)
    ((a c g) T)
    ((a c t) T)
    ((a g a) R)
    ((a g c) S)
    ((a g g) R)
    ((a g t) S)
    ((a t a) I)
    ((a t c) I)
    ((a t g) M)
    ((a t t) I)
    ((c a a) Q)
    ((c a c) H)
    ((c a g) Q)
    ((c a t) H)
    ((c c a) P)
    ((c c c) P)
    ((c c g) P)
    ((c c t) P)
    ((c g a) R)
    ((c g c) R)
    ((c g g) R)
    ((c g t) R)
    ((c t a) L)
    ((c t c) L)
    ((c t g) L)
    ((c t t) L)
    ((g a a) E)
    ((g a c) D)
    ((g a g) E)
    ((g a t) D)
    ((g c a) A)
    ((g c c) A)
    ((g c g) A)
    ((g c t) A)
    ((g g a) G)
    ((g g c) G)
    ((g g g) G)
    ((g g t) G)
    ((g t a) V)
    ((g t c) V)
    ((g t g) V)
    ((g t t) V)
    ((t a a) !)
    ((t a c) Y)
    ((t a g) !)
    ((t a t) Y)
    ((t c a) S)
    ((t c c) S)
    ((t c g) S)
    ((t c t) S)
    ((t g a) !)
    ((t g c) C)
    ((t g g) W)
    ((t g t) C)
    ((t t a) L)
    ((t t c) F)
    ((t t g) L)
    ((t t t) F)))

;; (translation '(x y z)) returns the translation of codon xyz
(define translation
  (lambda (codon)
    (let ((codon-trans (assoc codon codon-translation-table)))
      (if (pair? codon-trans)
	  (cadr codon-trans)
	  #f))))

;; (transition x) returns the transition mutant of base x
(define transition
  (lambda (base)
    (let ((base-trans (assoc base base-transition-table)))
      (if (pair? base-trans)
	  (cadr base-trans)
	  #f))))

;; (one-mismatch? valid-mismatch? x y)
;; returns true if x and y differ at exactly one position, satisfying (valid-mismatch? x_value y_value)
(define one-mismatch?
  (lambda (valid-mismatch? x y)
    (if (list? x)
	(if (null? x)
	    #f
	    (or
	     (and (equal? (car x) (car y)) (one-mismatch? valid-mismatch? (cdr x) (cdr y)))
	     (and (one-mismatch? valid-mismatch? (car x) (car y)) (equal? (cdr x) (cdr y)))))
	(valid-mismatch? x y))))

(define any-one-mismatch?
  (lambda (x y)
    (one-mismatch? (lambda (a b) (not (equal? a b))) x y)))

;; (transition? x y) returns true if x & y (which may be lists or atoms) differ by a single-base transition
(define transition?
  (lambda (x y)
    (one-mismatch? (lambda (xnuc ynuc) (equal? (transition xnuc) ynuc)) x y)))

;; (transversion? x y) returns true if x & y (which may be lists or atoms) differ by a single-base transversion
(define transversion?
  (lambda (x y)
    (one-mismatch? (lambda (xnuc ynuc) (and (not (equal? xnuc ynuc)) (not (equal? (transition xnuc) ynuc)))) x y)))

;; (synonymous? (a b c) (d e f)) returns true if abc and def are synonymous codons
(define synonymous?
  (lambda (codon1 codon2)
    (equal? (translation codon1) (translation codon2))))


;; (stop-codon? (x y z)) returns true if xyz is a stop codon
(define stop-codon?
  (lambda (codon)
    (equal? (translation codon) '!)))


;; all-codons returns a list of all codons
(define all-codons
  (lambda ()
    (map (lambda (arg) (car arg))
	 codon-translation-table)))

;; all-stop-codons returns a list of all stop codons
(define all-stop-codons
  (lambda ()
    (grep stop-codon? (all-codons))))


;; all-sense-codons returns a list of all sense (non-stop) codons
(define all-sense-codons
  (lambda ()
    (grep-not stop-codon? (all-codons))))


;; True of the three ways a term or factor can carry nothing: the exact
;; integer 0, #f, and the empty list. xrate-sum and xrate-chain drop such
;; terms, so a rate of 0 contributes no entry at all. Inexact 0.0 is not one of
;; them, and is written out as an entry whose rate is zero.
(define iszero? (lambda (x) (or (eqv? x 0) (eq? x #f) (null? x))))

;; (xrate-infix op (e1 e2 ... eN)) = (e1 op e2 op ... op eN)
(define xrate-infix
  (lambda (op exprs)
    (if (null? exprs)
	'()
	(cons (car exprs)
	      (perl-map (lambda (e) (list op e)) (cdr exprs))))))

;; a product, dropping any factor that is the literal 1
(define xrate-product
  (lambda (factors)
    (let ((nontrivial (grep-not (lambda (f) (equal? f 1)) factors)))
      (cond ((null? nontrivial) 1)
	    ((null? (cdr nontrivial)) (car nontrivial))
	    (else (xrate-infix '* nontrivial))))))

;; a sum, dropping any term that is the literal 0
(define xrate-sum
  (lambda (terms)
    (let ((nonzero (grep-not iszero? terms)))
      (cond ((null? nonzero) 0)
	    ((null? (cdr nonzero)) (car nonzero))
	    (else (xrate-infix '+ nonzero))))))

;; Wrap each parameter of a rate factor in (const ...), making its derivative
;; zero. The self-substitutions below are fictitious events, introduced for
;; the sake of the equilibrium distribution alone, so they must contribute to
;; no rate parameter's counts.
(define xrate-const
  (lambda (factor)
    (cond ((number? factor) factor)
	  ((pair? factor) (map xrate-const factor))
	  (else (list 'const factor)))))

;; (xrate-group-by keyfun items) partitions items by the value of (keyfun item),
;; returning a list of (key item ...).
(define xrate-group-into
  (lambda (key item groups)
    (cond ((null? groups) (list (cons key (list item))))
	  ((equal? (car (car groups)) key)
	   (cons (cons key (cons item (cdr (car groups)))) (cdr groups)))
	  (else (cons (car groups) (xrate-group-into key item (cdr groups)))))))

(define xrate-group-by
  (lambda (keyfun items)
    (xrate-fold (lambda (item groups) (xrate-group-into (keyfun item) item groups))
		items)))

;; Self-substitutions, after Bruno (1996): where the rate from s to d factorizes
;; as S_sd * pi_d, an entry
;;
;;    (mutate (from (s)) (to (s)) (rate f_ss))
;;
;; adds the expected number of substitution attempts out of s that were rejected
;; because the state they proposed was the one already there. xrate ignores such
;; an entry when it builds the rate matrix, so it changes no likelihood; what it
;; does is complete the counts the equilibrium M-step is derived from. For that
;; M-step to be the exact maximizer of the expected complete-data log-likelihood,
;; f_ss has to satisfy
;;
;;    d f_ss / d pi_a  =  h_s - S_sa          (with S_ss taken to be zero)
;;
;; for some h_s that does not depend on pi and is no smaller than any S_sa,
;; which is to say f_ss = sum_a pi_a (h_s - S_sa). Without it, the M-step for a
;; parametric equilibrium distribution reduces to pi proportional to the counts
;; of each state, which pulls the estimate towards the uniform distribution
;; whenever the rates out of a state depend on which state it is. See
;; doc/EM-audit.md section 6 and doc/grammar-format.md.
;;
;; (xrate-self-rate states initfun coeffun src) builds f_ss, where
;; (coeffun src dest) returns the coefficient of pi_dest, that is h_src - S_src,dest,
;; written as a sum of non-negative terms because the grammar language has no
;; subtraction. Destinations that share a coefficient are collected, so the
;; result stays a sum over the distinct values of S rather than over the states.
(define xrate-self-rate
  (lambda (states initfun coeffun src)
    (xrate-sum
     (map (lambda (group)
	    (let ((coeff (car group))
		  (eqm (xrate-sum (map initfun (cdr group)))))
	      (if (equal? coeff 1) eqm (list coeff '* eqm))))
	  (grep-not (lambda (group) (iszero? (car group)))
		    (xrate-group-by (lambda (dest) (coeffun src dest)) states))))))

;; function to build an xrate chain
;; (initfun x) should return initial probability of x
;; (mutfun x y) should return x->y mutation rate
(define xrate-chain
  (lambda (terminals states initfun mutfun)
    (quasiquote (chain
		 (update-policy parametric)
		 (terminal (unquote terminals))
		 (unquote-splicing (perl-map (lambda (state)
					       (let ((prob (initfun state)))
						 (if (iszero? prob)
						     '()
						     (quasiquote ((initial (state (unquote state)) (prob (unquote prob))))))))
					     states))
		 (unquote-splicing (perl-map (lambda (src)
					       (perl-map (lambda (dest)
							   (let ((rate (mutfun src dest)))
							     (if (iszero? rate)
								 '()
								 (quasiquote ((mutate (from (unquote src)) (to (unquote dest)) (rate (unquote rate)))))))) states)) states))))))

;; Codon chain
(define xrate-codon-chain
  (lambda (terminals initfun mutfun)
    (xrate-chain terminals (all-sense-codons) initfun mutfun)))

;; Simple parametric codon chain (single-substitution, transition/transversion, synonymous/nonsynonymous, c.f. Nielsen-Yang)
;;
;; The exchangeability of a one-mismatch pair is one of the four products
;; (transition or transversion) x (synonymous or nonsynonymous), and is zero
;; for every other pair, so h_s = (transition + transversion) x (synonymous +
;; nonsynonymous) serves for every state: it does not depend on pi and it is no
;; smaller than any of the four. The coefficient of pi_dest in the
;; self-substitution rate is then h minus whichever of the four products
;; applies, i.e. the sum of the other three, and h itself for a destination
;; that is more than one substitution away.
(define xrate-simple-codon-chain
  (lambda (terminals initfun transition-rate transversion-rate syn-rate nonsyn-rate)
    (let* ((ti-syn (xrate-product (xrate-const (list transition-rate syn-rate))))
	   (ti-non (xrate-product (xrate-const (list transition-rate nonsyn-rate))))
	   (tv-syn (xrate-product (xrate-const (list transversion-rate syn-rate))))
	   (tv-non (xrate-product (xrate-const (list transversion-rate nonsyn-rate))))
	   (not-ti-syn (xrate-sum (list ti-non tv-syn tv-non)))
	   (not-ti-non (xrate-sum (list ti-syn tv-syn tv-non)))
	   (not-tv-syn (xrate-sum (list ti-syn ti-non tv-non)))
	   (not-tv-non (xrate-sum (list ti-syn ti-non tv-syn)))
	   (all-four (xrate-sum (list ti-syn ti-non tv-syn tv-non))))
      (xrate-codon-chain
       terminals
       initfun
       (lambda (src dest)
	 (cond ((any-one-mismatch? src dest)
		(let ((syn-factor (if (synonymous? src dest) syn-rate nonsyn-rate))
		      (trans-factor (if (transition? src dest) transition-rate transversion-rate))
		      (dest-factor (initfun dest)))
		  ;; Adjacent factors multiply: PFunc_builder::init_pfunc takes a
		  ;; non-operator child as "default: multiply" and skips a '*'
		  ;; token, so (kappa omega pi_ttt) and (kappa * omega * pi_ttt)
		  ;; parse alike. xrate-product spells the sign; here the three
		  ;; factors are juxtaposed.
		  (quasiquote ((unquote trans-factor)
			       (unquote syn-factor)
			       (unquote dest-factor)))))
	       ((equal? src dest)
		(xrate-self-rate
		 (all-sense-codons)
		 initfun
		 (lambda (s d)
		   (if (any-one-mismatch? s d)
		       (if (transition? s d)
			   (if (synonymous? s d) not-ti-syn not-ti-non)
			   (if (synonymous? s d) not-tv-syn not-tv-non))
		       all-four))
		 src))
	       (else #f)))))))

;; codon-indexed parameters
(define xrate-codon-param
  (lambda (prefix codon)
    (string->symbol (apply string-append (map symbol->string (cons prefix codon))))))

;; Nielsen-Yang model (slightly generalized)
(define xrate-NY-codon-chain
  (lambda (terminals eqm-prefix transition-rate transversion-rate syn-rate nonsyn-rate)
    (xrate-simple-codon-chain
     terminals
     (lambda (codon) (xrate-codon-param eqm-prefix codon))
     transition-rate transversion-rate syn-rate nonsyn-rate)))

;; probability parameter declarations for Nielsen-Yang model
(define xrate-NY-prob-params
  (lambda (eqm-prefix)
    (let ((num-codons (length (all-sense-codons))))
      (quasiquote (pgroup (unquote (map (lambda (codon)
					  (quasiquote ((unquote (xrate-codon-param eqm-prefix codon)) (unquote (/ 1 num-codons)))))
					(all-sense-codons))))))))

;; rate parameter declarations for Nielsen-Yang model
(define xrate-NY-rate-params
  (lambda rate-param-list
    (quasiquote (rate (unquote-splicing (map (lambda (param)
					       (quasiquote ((unquote param) 1)))
					     rate-param-list))))))

;; DNA alphabet
(define xrate-dna-alphabet '(alphabet (name DNA) (token (a c g t)) (complement (t g c a))))

;; Nielsen-Yang model as an xrate phylo-grammar
;; We leave this as a function so that the genetic code can be changed
(define xrate-NY-grammar
  (lambda ()
    (quasiquote
     (grammar
      (name Nielsen-Yang)
      (parametric)
      (transform (from (START)) (to ()) (prob 1))
      (transform (from (START)) (to (EMIT)) (prob 1))
      (transform (from (EMIT)) (to (NY1 NY2 NY3 EMIT*)) (prob 1))
      (transform (from (EMIT*)) (to (START)) (prob 1))
      (unquote (xrate-NY-prob-params 'pi_))
      (unquote (xrate-NY-rate-params 'kappa 'omega))
      (unquote (xrate-NY-codon-chain '(NY1 NY2 NY3) 'pi_ 'kappa 1 'omega 1))))))

;; Nielsen-Yang model as an xrate (alphabet, phylo-grammar) pair
;; As with xrate-NY-grammar, this is left as a function so that the genetic code can be changed
(define xrate-NY-alphgram
  (lambda ()
    (list xrate-dna-alphabet (xrate-NY-grammar))))

;; Empirical codon frequencies of an alignment, for the equilibrium
;; distribution of a codon model.
;; (xrate-codon-frequencies ALIGNMENT METHOD) returns a list of (CODON FREQUENCY)
;; for the 61 sense codons, in the order of (all-sense-codons), counting the
;; codons of every row of ALIGNMENT that start at columns 1, 4, 7 ... and are
;; complete sense codons (no gap, ambiguous base or stop); u counts as t, and
;; case is ignored. METHOD is
;;   'F61   the frequency of each codon, with a pseudocount of 1 for each
;;   'F3x4  the product of the frequencies of its three bases at their codon
;;          positions, with a pseudocount of 1 for each base and position,
;;          normalized over the sense codons
;; With no alignment (ALIGNMENT is #f), or no complete codons, every sense
;; codon has frequency 1/61.
(define xrate-codon-frequencies
  (lambda (alignment method)
    (let* ((bases '(a c g t))
	   (codons (all-sense-codons))
	   (rows (if alignment (map caddr (cddr (stockholm-unpack alignment))) '()))
	   ;; base index (a=0 c=1 g=2 t=3) of a character, or #f
	   (index-of (lambda (c)
		       (let ((d (char-downcase c)))
			 (cond ((char=? d #\a) 0) ((char=? d #\c) 1) ((char=? d #\g) 2)
			       ((or (char=? d #\t) (char=? d #\u)) 3) (else #f)))))
	   (base-index (lambda (base) (- 4 (length (memq base bases)))))
	   (codon-index (lambda (codon)
			  (+ (* 16 (base-index (car codon))) (* 4 (base-index (cadr codon))) (base-index (caddr codon)))))
	   (sense? (let ((sense (make-vector 64 #f)))
		     (for-each (lambda (codon) (vector-set! sense (codon-index codon) #t)) codons)
		     (lambda (i) (vector-ref sense i))))
	   ;; counts of the complete sense codons, indexed by 16 b1 + 4 b2 + b3
	   (counts (make-vector 64 0))
	   (total 0))
      (for-each
       (lambda (row)
	 (let loop ((i 0))
	   (if (<= (+ i 3) (string-length row))
	       (let ((b1 (index-of (string-ref row i)))
		     (b2 (index-of (string-ref row (+ i 1))))
		     (b3 (index-of (string-ref row (+ i 2)))))
		 (if (and b1 b2 b3 (sense? (+ (* 16 b1) (* 4 b2) b3)))
		     (let ((k (+ (* 16 b1) (* 4 b2) b3)))
		       (vector-set! counts k (+ 1 (vector-ref counts k)))
		       (set! total (+ total 1))))
		 (loop (+ i 3))))))
       rows)
      (let* ((normalize (lambda (weights)
			  (let ((sum (apply + weights)))
			    (map (lambda (w) (/ w sum)) weights))))
	     (weights
	      (cond ((= total 0) (map (lambda (codon) 1) codons))
		    ((eq? method 'F61)
		     (map (lambda (codon) (+ 1 (vector-ref counts (codon-index codon)))) codons))
		    ((eq? method 'F3x4)
		     ;; base counts at each codon position, with a pseudocount of 1
		     (let ((position-counts (vector (make-vector 4 1) (make-vector 4 1) (make-vector 4 1))))
		       (do ((k 0 (+ k 1))) ((= k 64))
			 (let ((n (vector-ref counts k))
			       (b (list (quotient k 16) (modulo (quotient k 4) 4) (modulo k 4))))
			   (do ((pos 0 (+ pos 1))) ((= pos 3))
			     (let ((v (vector-ref position-counts pos)))
			       (vector-set! v (list-ref b pos) (+ n (vector-ref v (list-ref b pos))))))))
		       (map (lambda (codon)
			      (* (vector-ref (vector-ref position-counts 0) (base-index (car codon)))
				 (vector-ref (vector-ref position-counts 1) (base-index (cadr codon)))
				 (vector-ref (vector-ref position-counts 2) (base-index (caddr codon)))))
			    codons)))
		    (else (error "xrate-codon-frequencies: METHOD must be F61 or F3x4" method)))))
	(map list codons (normalize weights))))))

;; A parameter block of codon frequencies, from a list of (CODON FREQUENCY)
;; such as xrate-codon-frequencies returns: (BLOCK ((PREFIXaaa F) ...)), where
;; BLOCK is pgroup (trained) or const-pgroup (fixed).
(define xrate-codon-frequency-params
  (lambda (block eqm-prefix freqs)
    (list block
	  (map (lambda (cf) (list (xrate-codon-param eqm-prefix (car cf)) (exact->inexact (cadr cf))))
	       freqs))))
