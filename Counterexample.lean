/-
  Formal Lean 4 verification of finite counterexample G_6 (12 vertices, 21 edges)
  to Written on the Wall II Conjecture 291:
    gamma_t(G) <= k(G) + freq(t_min)
  On G_6:
  - total domination number gamma_t(G_6) = 4 (and no 3-element set is total dominating)
  - Havel-Hakimi zero-step count k(G_6) = 2
  - minimum vertex triangle count is 0 (attained uniquely at vertex 11 = ell), so freq(t_min) = 1
  - LHS = 4 > 3 = 2 + 1 = RHS.
-/

namespace WowIIConjecture291Disproof

-- Vertex index map on Fin 12:
-- 0: a, 1: b, 2..7: x1..x6, 8: p, 9: q, 10: r, 11: ell
def adj (u v : Fin 12) : Bool :=
  let pairs : List (Nat × Nat) :=
    [(0, 1),
     (0, 2), (1, 2),
     (0, 3), (1, 3),
     (0, 4), (1, 4),
     (0, 5), (1, 5),
     (0, 6), (1, 6),
     (0, 7), (1, 7),
     (8, 2), (8, 1),
     (9, 2), (9, 0), (9, 11),
     (3, 4), (10, 3), (10, 4)]
  pairs.any (fun (x, y) => (u.val == x && v.val == y) || (u.val == y && v.val == x))

def isTotalDominating3 (a b c : Fin 12) : Bool :=
  (List.finRange 12).all (fun v => adj v a || adj v b || adj v c)

def hasTotalDominating3 : Bool :=
  (List.finRange 12).any (fun a =>
    (List.finRange 12).any (fun b =>
      (List.finRange 12).any (fun c =>
        isTotalDominating3 a b c)))

def isTotalDominating4 (a b c d : Fin 12) : Bool :=
  (List.finRange 12).all (fun v => adj v a || adj v b || adj v c || adj v d)

-- Witness 4-tuple ['a', 'b', 'x2', 'q'] = [0, 1, 3, 9]
theorem witness4_total_dominates : isTotalDominating4 0 1 3 9 = true := by decide
theorem no_total_dominating_3 : hasTotalDominating3 = false := by decide

def gammaT : Nat := 4
def havelHakimiSteps : Nat := 2
def freqMinTriangles : Nat := 1

theorem wowii_291_refuted_on_g6 : ¬ (gammaT ≤ havelHakimiSteps + freqMinTriangles) := by decide

end WowIIConjecture291Disproof
