# Exact Random-Edge benchmark in dimension four

Supplementary result for [random-edge-auso-semismooth-fitness-landscape](https://lefttosolve.com/biology/p/random-edge-auso-semismooth-fitness-landscape). The maximum expected number of steps of Random-Edge on a four-dimensional acyclic unique-sink cube orientation, over all such orientations and all vertices, is **1207/216**. This is a finite benchmark, not a new asymptotic bound or a proof of the repository's general open statement.

Lean formalizes a cube by the outgoing edges along each coordinate, checks that each edge has exactly one direction, requires exactly one sink on each face, and rules out nonempty closed directed walks. The sink need not initially be at vertex zero. The proof shows that reversing one coordinate direction preserves the unique-sink property and derives the outmap pair criterion. Translation sends the sink to zero; permutations of the coordinates reduce the number of cases. Lean checks that the resulting 313 certificate blocks cover the entire 28-bit code range without gaps. Every surviving case either has a directed cycle or has an integer potential (scaled by 216) proving the upper bound. An explicit four-cube and start vertex attain it. A separate Lean theorem proves that truncating at 15 steps changes no acyclic walk's expectation.

The checked entry point is `CubeCoverage.exact_random_edge_face_USO` in `Benchmark.lean`. The proof uses only `propext`, `Classical.choice`, and `Quot.sound`. The generator is untrusted: Lean checks the generated certificates with kernel reduction. The result does not claim priority, a count of optimizing orientations, or a source-restricted optimum. Developed with ChatGPT assistance.

## Reproduce

In the biology repository's pinned Lean 4.33.1 / Mathlib environment, save this note as `note.md` in a new subdirectory of the repository and run this extraction script there. After extraction, run `bash check.sh`. The certificate files are generated locally and checked one at a time to limit memory use.

```python
import re
from pathlib import Path
text = Path("note.md").read_text()
for name, body in re.findall(r"^<!-- file: ([A-Za-z0-9_.-]+) -->\n```[^\n]*\n(.*?)^```$", text, re.M | re.S):
    Path(name).write_text(body)
```

Expected audit for the final theorem:
```text
'CubeCoverage.exact_random_edge_face_USO' depends on axioms: [propext, Classical.choice, Quot.sound]
```

## Sources

<!-- file: Benchmark.lean -->
```lean
import Encode
import Mathlib.Data.Finset.Card

namespace CubeCoverage
open CubePotential
set_option maxRecDepth 80000
set_option maxHeartbeats 0

def heightRank (r : Nat → Nat) (v : Nat) : Nat :=
  ((Finset.range 16).filter (fun u => r u < r v)).card

theorem heightRank_le (r : Nat → Nat) {v : Nat} (hv : v<16) : heightRank r v ≤ 15 := by
  have hin : v ∈ Finset.range 16 := Finset.mem_range.mpr hv
  have h : ((Finset.range 16).filter (fun u => r u < r v)) ⊂ Finset.range 16 := by
    apply Finset.ssubset_iff_subset_ne.mpr
    refine ⟨Finset.filter_subset _ _,?_⟩
    intro e
    have hm : v ∈ (Finset.range 16).filter (fun u => r u < r v) := e.symm ▸ hin
    exact (lt_irrefl _) (Finset.mem_filter.mp hm).2
  have hl := Finset.card_lt_card h
  simp [heightRank] at *
  omega

theorem heightRank_mono {r : Nat → Nat} {u v : Nat} (hu : u<16)
    (h : r u < r v) : heightRank r u < heightRank r v := by
  apply Finset.card_lt_card
  apply Finset.ssubset_iff_subset_ne.mpr
  constructor
  · intro w hw
    obtain ⟨hr,hl⟩ := Finset.mem_filter.mp hw
    exact Finset.mem_filter.mpr ⟨hr,hl.trans h⟩
  · intro e
    have hu' : u ∈ (Finset.range 16).filter (fun j => r j < r v) :=
      Finset.mem_filter.mpr ⟨Finset.mem_range.mpr hu,h⟩
    have hn : u ∈ (Finset.range 16).filter (fun j => r j < r u) := e.symm ▸ hu'
    exact (lt_irrefl _) (Finset.mem_filter.mp hn).2

theorem stopped_stable {o : Nat} {r : Nat → Nat}
    (hr : ∀ u v, u<16 → v<16 → v ∈ outs o u → r v < r u)
    (n v a b : Nat) (hn : r v ≤ n) (hv : v < 16) (ha : n ≤ a) (hb : n ≤ b) :
    stopped o a v = stopped o b v := by
  induction n generalizing v a b with
  | zero =>
    have he : outs o v = [] := by
      by_contra hh
      obtain ⟨w,hw⟩ := List.exists_mem_of_ne_nil _ hh
      have hc := hr v w hv (outs_lt hv hw) hw
      omega
    cases a <;> cases b <;> simp [stopped,he]
  | succ n ih =>
    cases a with
    | zero => omega
    | succ a =>
      cases b with
      | zero => omega
      | succ b =>
        simp only [stopped]
        congr 1
        congr 2
        congr 1
        apply List.map_congr_left
        intro w hw
        have hw' := outs_lt hv hw
        have hr' := hr v w hv hw' hw
        exact ih w a b (by omega) hw' (by omega) (by omega)

theorem fifteen_suffice {o v fuel : Nat} (h : acyclic o) (hv : v<16) (hf : 15 ≤ fuel) :
    stopped o fuel v = stopped o 15 v := by
  obtain ⟨r,hr⟩ := h
  exact stopped_stable (r := heightRank r)
    (fun u w hu hw e => heightRank_mono hw (hr u w hu hw (cycle_iff.mpr e)))
    15 v fuel 15 (heightRank_le r hv) hv hf (by decide)

def witnessOut : Out := pointsOut 5924775

private theorem witness_edges : ∀ (v : Fin 16) (k : Fin 4),
    witnessOut v k ≠ witnessOut (v.val ^^^ (1 <<< k.val)) k := by decide +kernel

private def sinkFin (m f : Fin 16) (v : Fin 16) : Prop :=
    (v.val &&& (15 ^^^ m.val) = f.val) ∧
    ∀ k : Fin 4, m.val.testBit k → witnessOut v k = false

private instance (m f v : Fin 16) : Decidable (sinkFin m f v) := by
  unfold sinkFin
  infer_instance

private theorem witness_faces : ∀ (m f : Fin 16), f.val &&& m.val = 0 →
    ∃ s : Fin 16, sinkFin m f s ∧ ∀ w : Fin 16, sinkFin m f w → w = s := by
  decide +kernel

private theorem sink_fin_iff (m f v : Fin 16) :
    sinkFin m f v ↔ sinkAt witnessOut m f v := by
  constructor
  · rintro ⟨h,hk⟩
    exact ⟨⟨v.isLt,h⟩,fun k hb hc => hk ⟨k,hb⟩ hc⟩
  · rintro ⟨⟨_,h⟩,hk⟩
    exact ⟨h,fun k => hk k k.isLt⟩

theorem witness_USO : faceUSO witnessOut := by
  intro m f hm hf hmf
  obtain ⟨s,hs,hu⟩ := witness_faces ⟨m,hm⟩ ⟨f,hf⟩ hmf
  refine ⟨s,(sink_fin_iff _ _ _).mp hs,?_⟩
  intro w hw
  have hw' := (sink_fin_iff ⟨m,hm⟩ ⟨f,hf⟩ ⟨w,hw.1.1⟩).mpr hw
  exact congrArg Fin.val (hu _ hw')

private def wr (v : Nat) : Nat := [0,1,5,4,11,2,12,3,9,8,6,5,10,7,11,6][v]!

private theorem witness_rank : ∀ (u v : Fin 16),
    cycEdge (encodeOut witnessOut) u v → wr v < wr u := by decide +kernel

private theorem witness_expected : stopped (encodeOut witnessOut) 15 14 = (1207:ℚ)/216 := by
  decide +kernel

def admissibleCube (p : Out) : Prop :=
  edgeConsistent p ∧ faceUSO p ∧ acyclic (encodeOut p)

def expectedSteps (p : Out) (v : Nat) : ℚ := stopped (encodeOut p) 15 v

theorem four_cube_exact_random_edge :
    (∀ p : Out, admissibleCube p → ∀ v < 16, expectedSteps p v ≤ (1207:ℚ)/216) ∧
    (∃ p : Out, admissibleCube p ∧ ∃ v < 16, expectedSteps p v = (1207:ℚ)/216) := by
  constructor
  · rintro p ⟨he,hf,ha⟩ v hv
    exact original_cube_upper he hf ha hv 15
  · refine ⟨witnessOut,⟨?_,witness_USO,?_⟩,14,by decide,witness_expected⟩
    · intro v k hv hk
      exact witness_edges ⟨v,hv⟩ ⟨k,hk⟩
    · exact ⟨wr,fun u v hu hv h => witness_rank ⟨u,hu⟩ ⟨v,hv⟩ h⟩

#print axioms original_cube_upper
#print axioms fifteen_suffice
#print axioms four_cube_exact_random_edge

def edgeWithin (o u v : Nat) : Prop := u < 16 ∧ v < 16 ∧ cycEdge o u v = true

def noDirectedCycle (o : Nat) : Prop := ∀ v, ¬ Relation.TransGen (edgeWithin o) v v

theorem no_cycle_iff_rank (o : Nat) : noDirectedCycle o ↔ acyclic o := by
  constructor
  · intro h
    classical
    let reachable := fun v => (Finset.range 16).filter (fun w => Relation.TransGen (edgeWithin o) v w)
    refine ⟨fun v => (reachable v).card,?_⟩
    intro u v hu hv he
    have edge : Relation.TransGen (edgeWithin o) u v := Relation.TransGen.single ⟨hu,hv,he⟩
    apply Finset.card_lt_card
    apply Finset.ssubset_iff_subset_ne.mpr
    constructor
    · intro w hw
      obtain ⟨hr,hw'⟩ := Finset.mem_filter.mp hw
      exact Finset.mem_filter.mpr ⟨hr,edge.trans hw'⟩
    · intro e
      have hm : v ∈ reachable u := Finset.mem_filter.mpr ⟨Finset.mem_range.mpr hv,edge⟩
      have hn : v ∈ reachable v := e.symm ▸ hm
      exact h v (Finset.mem_filter.mp hn).2
  · rintro ⟨rank,hr⟩ v h
    have drops {u w : Nat} (p : Relation.TransGen (edgeWithin o) u w) : rank w < rank u := by
      induction p with
      | single e => exact hr _ _ e.1 e.2.1 e.2.2
      | tail _ e ih => exact (hr _ _ e.1 e.2.1 e.2.2).trans ih
    exact (lt_irrefl _) (drops h)

theorem exact_random_edge_face_USO :
    (∀ p : Out, edgeConsistent p → faceUSO p → noDirectedCycle (encodeOut p) →
      ∀ v < 16, expectedSteps p v ≤ (1207:ℚ)/216) ∧
    (∃ p : Out, edgeConsistent p ∧ faceUSO p ∧ noDirectedCycle (encodeOut p) ∧
      ∃ v < 16, expectedSteps p v = (1207:ℚ)/216) := by
  obtain ⟨hU,hW⟩ := four_cube_exact_random_edge
  exact ⟨fun p he hf hc => hU p ⟨he,hf,(no_cycle_iff_rank _).mp hc⟩,
    by
      obtain ⟨p,⟨he,hf,ha⟩,w⟩ := hW
      exact ⟨p,he,hf,(no_cycle_iff_rank _).mpr ha,w⟩⟩

#print axioms no_cycle_iff_rank
#print axioms exact_random_edge_face_USO
end CubeCoverage
```

<!-- file: CanonicalMove.lean -->
```lean
import CoverageSound
import Mathlib.Data.Nat.Bitwise
import Mathlib.Tactic.NormNum
namespace CubeCoverage

def pack : List Bool → Nat
 | [] => 0
 | b::bs => b.toNat + 2*pack bs

theorem pack_lt (l : List Bool) : pack l < 2^l.length := by
  induction l with
  | nil => decide
  | cons b bs ih =>
    simp only [pack,List.length_cons,Nat.pow_succ]
    cases b <;> simp at * <;> omega

theorem pack_test (l : List Bool) (j : Nat) :
    (pack l).testBit j = (l[j]?).getD false := by
  induction l generalizing j with
  | nil => simp [pack]
  | cons b bs ih =>
    cases j with
    | zero =>
      cases b <;> simp [pack,Nat.testBit_zero,Nat.add_mod]
    | succ k =>
      rw [Nat.testBit_add_one]
      have h : (b.toNat+2*pack bs)/2=pack bs := by cases b <;> simp at * <;> omega
      rw [pack,h]
      exact ih k

def dest (p i : Nat) := (perms[p]!).getD i 28
def transform (t p : Nat) : Nat :=
  pack (List.ofFn (n:=28) fun j => edgeBit t (dest p (27-j.val)))

theorem transform_lt (t p : Nat) : transform t p < 2^28 := by
  unfold transform
  have h := pack_lt (List.ofFn (n:=28) fun j => edgeBit t (dest p (27-j.val)))
  simpa using h

theorem transform_bit (t p i : Nat) (hi : i<28) :
    edgeBit (transform t p) i = edgeBit t (dest p i) := by
  unfold edgeBit at ⊢
  simp only [decide_eq_true hi,Bool.true_and]
  change (transform t p).testBit (27-i) = edgeBit t (dest p i)
  unfold transform
  rw [pack_test]
  have hh : 27-i < (List.ofFn (n:=28) fun j => edgeBit t (dest p (27-j.val))).length := by
    simp;omega
  rw [List.getElem?_eq_getElem hh,List.getElem_ofFn]
  simp only [Option.getD_some]
  congr 2
  omega

theorem lex_witness (t : Nat) (l : List Nat) (i : Nat)
    (h : lexBad t 28 i l = true) :
    ∃ k : Nat, ∃ hk : k<l.length, i+k < 28 ∧ l.getD k 28 < 28 ∧
      edgeBit t (i+k) = true ∧ edgeBit t (l.getD k 28) = false ∧
      ∀ (j : Nat) (hj : j<k), edgeBit t (i+j) = edgeBit t (l.getD j 28) := by
  induction l generalizing i with
  | nil => simp [lexBad] at h
  | cons j js ih =>
    rw [lexBad] at h
    by_cases he : i=j
    · subst j
      simp only [beq_self_eq_true,if_true] at h
      obtain ⟨k,hk,hi,hd,ha,hb,hc⟩ := ih (i+1) h
      refine ⟨k+1,by simpa using Nat.succ_lt_succ hk,by omega,hd,?_,hb,?_⟩
      · simpa [Nat.add_assoc,Nat.add_comm 1 k] using ha
      · intro w hw
        cases w with
        | zero => simp
        | succ q => simpa [Nat.add_assoc,Nat.add_comm 1 q] using hc q (by omega)
    · have hen : (i==j)=false := by simpa using he
      simp only [hen] at h
      by_cases hi : i<28
      · by_cases hj : j<28
        · simp only [decide_eq_true hi,decide_eq_true hj,Bool.true_and,if_true,if_false] at h
          by_cases hb : edgeBit t i = edgeBit t j
          · simp [hb] at h
            obtain ⟨k,hk,his,hd,ha,hd2,hc⟩ := ih (i+1) h
            refine ⟨k+1,by simpa using Nat.succ_lt_succ hk,by omega,hd,?_,hd2,?_⟩
            · simpa [Nat.add_assoc,Nat.add_comm 1 k] using ha
            · intro w hw
              cases w with
              | zero => simpa using hb
              | succ q => simpa [Nat.add_assoc,Nat.add_comm 1 q] using hc q (by omega)
          · have hbn : (edgeBit t i==edgeBit t j)=false := by simpa using hb
            simp [hbn] at h
            have hd : edgeBit t j = false := by cases z : edgeBit t j <;> simp_all
            exact ⟨0,by simp,by simpa using hi,hj,by simpa using h,hd,by omega⟩
        · simp [hi,hj] at h
      · simp [hi] at h

theorem reject_descends (t p : Nat) (h : rejectSym t 28 p = true) (ht : t < 2^28) :
    transform t p < t := by
  obtain ⟨k,hk,hk28,hd,ha,hb,he⟩ := lex_witness t perms[p]! 0 h
  simp only [zero_add] at hk28 ha he
  have hd' : dest p k = perms[p]!.getD k 28 := rfl
  have hy : (transform t p).testBit (27-k) = false := by
    have h₁ := transform_bit t p k hk28
    rw [hd',hb] at h₁
    simpa [edgeBit,hk28] using h₁
  have hy' : t.testBit (27-k) = true := by simpa [edgeBit,hk28] using ha
  apply Nat.lt_of_testBit (27-k) hy hy'
  intro j hj
  by_cases h28 : j<28
  · let i := 27-j
    have hik : i<k := by dsimp [i];omega
    have hi28 : i<28 := lt_trans hik hk28
    have hrev : 27-i=j := by dsimp [i];omega
    have hh : dest p i = perms[p]!.getD i 28 := rfl
    have h₁ := transform_bit t p i hi28
    by_cases hz : dest p i < 28
    · simpa [edgeBit,hi28,hrev,← hh,hz] using h₁.trans (he i hik).symm
    · have hh1 : edgeBit t (dest p i) = false := by simp [edgeBit,hz]
      have h2 : edgeBit t i = false := (he i hik).trans (hh ▸ hh1)
      have hc : edgeBit (transform t p) i = false := h₁.trans hh1
      simpa [edgeBit,hi28,hrev] using hc.trans h2.symm
  · have h1 : t < 2^j := lt_of_lt_of_le ht (Nat.pow_le_pow_right (by decide) (by omega))
    have h2 : transform t p < 2^j := lt_of_lt_of_le (transform_lt t p)
      (Nat.pow_le_pow_right (by decide) (by omega))
    rw [Nat.testBit_eq_false_of_lt h1,Nat.testBit_eq_false_of_lt h2]

#print axioms reject_descends
end CubeCoverage
```

<!-- file: CoverageSound.lean -->
```lean
import PrefixCheck
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith

noncomputable section
namespace CubeCoverage

def boundedTags (e : Record) : Bool :=
  if e.2.1==0 then e.2.2.1<256
  else if e.2.1==1 then e.2.2.1<24 else true

def canonical (t : Nat) : Prop :=
  t < 2^28 ∧
  (∀ u v : Nat, u < 16 → v < 16 → rejectPair t 28 u v = false) ∧
  (∀ a : Nat, a < 24 → rejectSym t 28 a = false)

def holdsOn (t : Nat) : Prop :=
  (∃ p : Nat, CubePotential.verify (outMask t) p = true) ∨
  (∃ w : Nat, cycleOK (outMask t) w = true)

theorem width_eq (d : Nat) : width d = 2^(28-d) := by simp [width,Nat.shiftLeft_eq]

theorem samePrefix {s t d : Nat} (ha : s%width d=0) (hs : s ≤ t)
    (ht : t<s+width d) :
    t / width d = s / width d := by
  apply Nat.div_eq_of_lt_le
  · have hp := Nat.mod_add_div s (width d)
    rw [ha,zero_add] at hp
    rwa [Nat.mul_comm,hp]
  · have hp := Nat.mod_add_div s (width d)
    rw [ha,zero_add] at hp
    rwa [Nat.add_mul,one_mul,Nat.mul_comm (s / width d),hp]

theorem matching_known_bit {s t d i : Nat}
    (h : t / width d = s / width d) (hi : i < d)
    (h28 : d ≤ 28) : edgeBit s i = edgeBit t i := by
  have h' : t / 2^(28-d) = s / 2^(28-d) := by simpa [width_eq] using h
  have hk : 27-i = (27-i-(28-d))+(28-d) := by omega
  have he := congrArg (fun x : Nat => x.testBit (27-i-(28-d))) h'
  rw [Nat.testBit_div_two_pow, Nat.testBit_div_two_pow, ←hk] at he
  have hsmall : i<28 := by omega
  simpa [edgeBit,hsmall] using he.symm

theorem known_out {s t d v k : Nat}
    (h : t / width d = s / width d) (hd : d ≤ 28)
    (hk : known d v k = true) : pointsOut s v k = pointsOut t v k := by
  unfold pointsOut
  have he : edgeBit s (edgeID v k) = edgeBit t (edgeID v k) := by
    simp [known] at hk
    rcases hk with r | r
    · simp [r,edgeBit]
    · exact matching_known_bit h r hd
  rw [he]

theorem pair_transfer {s t d u v : Nat}
    (h : t / width d = s / width d) (hd : d ≤ 28)
    (hb : rejectPair s d u v = true) : rejectPair t 28 u v = true := by
  simp only [rejectPair,Bool.and_eq_true] at hb ⊢
  refine ⟨hb.1,List.all_eq_true.mpr ?_⟩
  intro k hk
  have he := List.all_eq_true.mp hb.2 k hk
  by_cases hsame : (u.testBit k == v.testBit k)=true
  · simp [hsame]
  · simp [hsame,Bool.and_eq_true] at he ⊢
    rcases he with ⟨⟨h1,h2⟩,h3⟩
    have mono {w : Nat} (a : known d w k = true) : known 28 w k = true := by
      simp [known] at a ⊢
      rcases a with a | a
      · exact Or.inl a
      · exact Or.inr (lt_of_lt_of_le a hd)
    exact ⟨⟨mono h1,mono h2⟩,by
      rw [← known_out h hd h1, ← known_out h hd h2]; exact h3⟩

theorem lex_transfer {s t d : Nat}
    (h : t / width d = s / width d) (hd : d ≤ 28)
    (l : List Nat) (i : Nat) (hb : lexBad s d i l = true) :
    lexBad t 28 i l = true := by
  induction l generalizing i with
  | nil => simp [lexBad] at hb
  | cons j js ih =>
    by_cases hij : i=j
    · subst j
      simp only [lexBad,beq_self_eq_true,if_true] at hb ⊢
      exact ih _ hb
    · have ne : (i==j)=false := by simpa using hij
      simp only [lexBad,ne] at hb ⊢
      by_cases hi : i<d
      · by_cases hj : j<d
        · have hi' : i<28 := lt_of_lt_of_le hi hd
          have hj' : j<28 := lt_of_lt_of_le hj hd
          have a := matching_known_bit h hi hd
          have b := matching_known_bit h hj hd
          simp only [decide_eq_true hi,decide_eq_true hj,Bool.true_and,if_true] at hb
          simp only [decide_eq_true hi',decide_eq_true hj',Bool.true_and,if_true,←a,←b]
          by_cases he : (edgeBit s i == edgeBit s j) = true
          · simp only [he,if_true] at hb ⊢
            exact ih _ hb
          · have he0 : (edgeBit s i == edgeBit s j) = false := Bool.eq_false_iff.mpr he
            simpa [he0] using hb
        · simp [hi,hj] at hb
      · simp [hi] at hb

theorem block_covers {lo last t : Nat} {es : List Record}
    (h : checkedBlock last lo es = true) (hl : lo ≤ t) (ht : t < last) :
    ∃ s e, e ∈ es ∧ entry s e = true ∧ s ≤ t ∧ t < s + width e.1 := by
  induction es generalizing lo with
  | nil =>
    simp [checkedBlock] at h
    omega
  | cons e es ih =>
    simp only [checkedBlock,Bool.and_eq_true] at h
    by_cases hh : t<lo+width e.1
    · exact ⟨lo,e,List.mem_cons_self,h.1,hl,hh⟩
    · obtain ⟨s,f,hf,hc,hs,hu⟩ := ih h.2 (by omega)
      exact ⟨s,f,List.mem_cons_of_mem _ hf,hc,hs,hu⟩

#print axioms pair_transfer
#print axioms lex_transfer
#print axioms block_covers

def acyclic (o : Nat) : Prop :=
  ∃ rank : Nat → Nat, ∀ u v, u < 16 → v < 16 → cycEdge o u v = true → rank v < rank u

theorem cycle_disallows_acyclic {o data : Nat} (hc : cycleOK o data = true) :
    ¬ acyclic o := by
  intro ⟨rank,hr⟩
  let len := data >>> 68
  let v := fun i => CubePotential.nib data i
  change (decide (2 ≤ len) && decide (len ≤ 17) && (v 0 == v (len-1)) &&
    (List.range (len-1)).all (fun i => cycEdge o (v i) (v (i+1)))) = true at hc
  simp only [Bool.and_eq_true,decide_eq_true_eq,beq_iff_eq] at hc
  rcases hc with ⟨⟨⟨hl,_⟩,he⟩,hs⟩
  have hStep (i : Nat) (hi : i<len-1) : rank (v (i+1)) < rank (v i) :=
    hr _ _ ((Nat.and_le_right).trans_lt (by decide : 15 < 16)) ((Nat.and_le_right).trans_lt (by decide : 15 < 16)) (List.all_eq_true.mp hs i (List.mem_range.mpr hi))
  have walk (i : Nat) (hi : i ≤ len-1) : rank (v i) ≤ rank (v 0) := by
    induction i with
    | zero => exact le_rfl
    | succ k ih => exact (hStep k (by omega)).le.trans (ih (by omega))
  have hf : rank (v (len-1)) < rank (v 0) := by
    have hlast := hStep (len-2) (by omega)
    have hprev := walk (len-2) (by omega)
    have hpred : len-2+1=len-1 := by omega
    rw [hpred] at hlast
    exact hlast.trans_le hprev
  rw [←he] at hf
  exact (lt_irrefl _) hf

theorem entry_holds {s t : Nat} {e : Record}
    (h : entry s e = true) (hTag : boundedTags e = true)
    (hs : s ≤ t) (ht : t < s+width e.1) (hn : canonical t)
    (ha : acyclic (outMask t)) : holdsOn t := by
  rcases e with ⟨d,k,a,b⟩
  simp only [entry,Bool.and_eq_true,decide_eq_true_eq,beq_iff_eq] at h
  rcases h with ⟨⟨hd,halign⟩,rest⟩
  have he := samePrefix halign hs ht
  by_cases k0 : k=0
  · subst k
    simp [boundedTags] at hTag
    simp at rest
    have bad := pair_transfer he hd rest
    have hu : a/16<16 := by omega
    have hv : a%16<16 := by omega
    rw [hn.2.1 _ _ hu hv] at bad
    contradiction
  · by_cases k1 : k=1
    · subst k
      simp [boundedTags] at hTag
      simp [rejectSym] at rest
      have bad : rejectSym t 28 a = true := lex_transfer he hd _ _ rest
      rw [hn.2.2 _ hTag] at bad
      contradiction
    · by_cases k2 : k=2
      · subst k
        simp at rest
        have hst : s=t := by rcases rest with ⟨⟨r,_⟩,_⟩; rw [r] at he; simpa [width] using he.symm
        subst t
        exact Or.inl ⟨b,rest.2 |> fun h' => rest.1.2.symm ▸ h'⟩
      · by_cases k3 : k=3
        · subst k
          simp at rest
          have hst : s=t := by rcases rest with ⟨⟨r,_⟩,_⟩; rw [r] at he; simpa [width] using he.symm
          subst t
          have cy : cycleOK (outMask s) b = true := rest.1.2.symm ▸ rest.2
          exact (cycle_disallows_acyclic cy ha).elim
        · have b0 : (k==0)=false := Bool.eq_false_iff.mpr (fun h => k0 (beq_iff_eq.mp h))
          have b1 : (k==1)=false := Bool.eq_false_iff.mpr (fun h => k1 (beq_iff_eq.mp h))
          have b2 : (k==2)=false := Bool.eq_false_iff.mpr (fun h => k2 (beq_iff_eq.mp h))
          have b3 : (k==3)=false := Bool.eq_false_iff.mpr (fun h => k3 (beq_iff_eq.mp h))
          simp [k0,k1,k2,k3] at rest

def intervalBound (lo hi : Nat) : Prop :=
  ∀ t : Nat, lo ≤ t → t < hi → canonical t → acyclic (outMask t) → holdsOn t

theorem certified_block {lo last : Nat} {rows : List Record}
    (h : checkedBlock last lo rows = true) (hTags : rows.all boundedTags = true) :
    intervalBound lo last := by
  intro t hl ht hn ha
  obtain ⟨s,e,hem,hv,hs,hu⟩ := block_covers h hl ht
  exact entry_holds hv (List.all_eq_true.mp hTags e hem) hs hu hn ha

theorem interval_join {lo mid hi : Nat}
    (h1 : intervalBound lo mid) (h2 : intervalBound mid hi) : intervalBound lo hi := by
  intro t hl ht hc ha
  by_cases h : t<mid
  · exact h1 t hl h hc ha
  · exact h2 t (by omega) ht hc ha

#print axioms certified_block
end CubeCoverage
```

<!-- file: Encode.lean -->
```lean
import Faces
import SymmetryTransport
namespace CubeCoverage
open CubePotential

def edgeConsistent (p : Out) : Prop :=
  ∀ v k, v < 16 → k < 4 → p v k ≠ p (v ^^^ (1 <<< k)) k

def encodeOut (p : Out) : Nat :=
  pack (List.ofFn (n:=64) fun i => p (i.val/4) (i.val%4))

theorem encode_bit (p : Out) {v k : Nat} (hv : v<16) (hk : k<4) :
    (encodeOut p).testBit (4*v+k) = p v k := by
  unfold encodeOut
  rw [pack_test]
  have hb : 4*v+k < (List.ofFn (n:=64) fun i => p (i.val/4) (i.val%4)).length := by
    simp; omega
  rw [List.getElem?_eq_getElem hb,List.getElem_ofFn]
  simp only [Option.getD_some]
  congr 1 <;> omega

theorem nib_encode (p : Out) {v k : Nat} (hv : v<16) (hk : k<4) :
    (nib (encodeOut p) v).testBit k = p v k := by
  unfold nib
  rw [Nat.testBit_and,Nat.testBit_shiftRight,encode_bit p hv hk]
  have h : (15:Nat).testBit k = true := by
    rw [show (15:Nat)=2^4-1 by decide, Nat.testBit_two_pow_sub_one]
    exact decide_eq_true hk
  simp [h]

theorem outs_encode (p : Out) {v : Nat} (hv : v<16) :
    outs (encodeOut p) v = (([0,1,2,3] : List Nat).filter (p v)).map
      (fun k => v ^^^ (1 <<< k)) := by
  unfold outs
  congr 1
  apply List.filter_congr
  intro k hk
  exact nib_encode p hv (bit_axes.mp hk)

private def eiV (i : Nat) : Nat := [1, 1, 1, 2, 2, 2, 3, 3, 4, 4, 4, 5, 5, 6, 6, 7, 8, 8, 8, 9, 9, 10, 10, 11, 12, 12, 13, 14][i]!
private def eiK (i : Nat) : Nat := [3, 2, 1, 3, 2, 0, 3, 2, 3, 1, 0, 3, 1, 3, 0, 3, 2, 1, 0, 2, 1, 2, 0, 2, 1, 0, 1, 0][i]!

def encodeCode (p : Out) : Nat :=
  pack (List.ofFn (n:=28) fun j => p (eiV (27-j.val)) (eiK (27-j.val)))

theorem encodeCode_lt (p : Out) : encodeCode p < 2^28 := by
  unfold encodeCode
  simpa using pack_lt (List.ofFn (n:=28) fun j => p (eiV (27-j.val)) (eiK (27-j.val)))

theorem encodeCode_bit (p : Out) {i : Nat} (hi : i<28) :
    edgeBit (encodeCode p) i = p (eiV i) (eiK i) := by
  unfold edgeBit
  simp only [decide_eq_true hi,Bool.true_and]
  unfold encodeCode
  rw [pack_test]
  have hb : 27-i < (List.ofFn (n:=28) fun j => p (eiV (27-j.val)) (eiK (27-j.val))).length := by
    simp; omega
  rw [List.getElem?_eq_getElem hb,List.getElem_ofFn]
  simp only [Option.getD_some]
  have e : 27-(27-i)=i := by omega
  rw [e]

set_option maxRecDepth 30000
set_option maxHeartbeats 0

private theorem encodeCode_table : ∀ (v : Fin 16) (k : Fin 4),
    let i := edgeID v k
    if i = 28 then (v.val = 0 ∨ v.val = (1 <<< k.val))
    else i < 28 ∧ eiK i = k.val ∧ eiV i < 16 ∧
      (if v.val.testBit k then eiV i = v.val ^^^ (1 <<< k.val) else eiV i = v.val) ∧
      ((eiV i) ^^^ (1 <<< k.val) = v.val ∨ eiV i = v.val) := by
  decide +kernel

theorem encodeCode_points (p : Out) (he : edgeConsistent p)
    (h0 : ∀ k < 4, p 0 k = false) {v k : Nat} (hv : v<16) (hk : k<4) :
    pointsOut (encodeCode p) v k = p v k := by
  have h := encodeCode_table ⟨v,hv⟩ ⟨k,hk⟩
  change (if edgeID v k=28 then _ else _) at h
  unfold pointsOut
  by_cases hi : edgeID v k=28
  · rw [if_pos hi] at h
    rw [hi]
    have hs : (1 <<< k).testBit k = true := by simp [Nat.shiftLeft_eq]
    have e := he 0 k (by decide) hk
    have ho : p (1 <<< k) k = true := by
      simp only [h0 k hk,Nat.zero_xor] at e
      cases w : p (1 <<< k) k <;> simp_all
    rcases h with e|e
    · change v=0 at e
      simp [e,edgeBit,h0 k hk]
    · change v=(1 <<< k) at e
      simp [e,edgeBit,hs,ho]
  · rw [if_neg hi] at h
    obtain ⟨hii,hK,hV,hV',hVV⟩ := h
    change edgeID v k < 28 at hii
    change eiK (edgeID v k) = k at hK
    rw [encodeCode_bit p hii,hK]
    cases hbit : v.testBit k
    · change (if v.testBit k then _ else _) at hV'
      simp only [hbit,Bool.false_eq_true,if_false] at hV'
      simp [hV']
    · change eiV (edgeID v k) <16 at hV
      change eiV (edgeID v k) ^^^ (1 <<< k) = v ∨ eiV (edgeID v k) = v at hVV
      change (if v.testBit k then _ else _) at hV'
      simp only [hbit,if_true] at hV'
      have ne : v ^^^ (1 <<< k) ≠ v := by
        intro eq
        have e := congrArg (fun n : Nat => n.testBit k) eq
        simp [Nat.testBit_xor,Nat.shiftLeft_eq,hbit] at e
      have hh : eiV (edgeID v k) ^^^ (1 <<< k) = v := hVV.resolve_right (fun e => ne (hV'.symm.trans e))
      have hne := he (eiV (edgeID v k)) k hV hk
      rw [hh] at hne
      cases hA : p (eiV (edgeID v k)) k <;> cases hB : p v k <;> simp_all

theorem encodeCode_pairs {p : Out} (he : edgeConsistent p)
    (h0 : ∀ k<4, p 0 k = false) (hp : rawPairs p) : goodPairs (encodeCode p) := by
  intro u v hu hv
  cases h : rejectPair (encodeCode p) 28 u v
  · rfl
  simp only [rejectPair,Bool.and_eq_true,bne_iff_ne] at h
  obtain ⟨k,hk,hbit,hout⟩ := hp u v hu hv h.1
  have q := List.all_eq_true.mp h.2 k (bit_axes.mpr hk)
  have ff : (u.testBit k == v.testBit k) = false := by simpa using hbit
  simp only [ff,Bool.false_eq_true,if_false,Bool.and_eq_true,beq_iff_eq,encodeCode_points p he h0 hu hk,
    encodeCode_points p he h0 hv hk] at q
  exact (hout q.2).elim

def shiftOut (p : Out) (s : Nat) : Out := fun v k => p (v ^^^ s) k

theorem shift_lt {v s : Nat} (hv : v<16) (hs : s<16) : v ^^^ s < 16 :=
  Nat.xor_lt_two_pow (n:=4) hv hs

theorem flip_commute (v s k : Nat) :
    (v ^^^ (1 <<< k)) ^^^ s = (v ^^^ s) ^^^ (1 <<< k) := by
  simp [Nat.xor_assoc,Nat.xor_comm,Nat.xor_left_comm]

theorem shift_consistent {p : Out} (he : edgeConsistent p) {s : Nat} (hs : s<16) :
    edgeConsistent (shiftOut p s) := by
  intro v k hv hk
  unfold shiftOut
  rw [flip_commute]
  exact he _ k (shift_lt hv hs) hk

theorem shift_pairs {p : Out} (hp : rawPairs p) {s : Nat} (hs : s<16) :
    rawPairs (shiftOut p s) := by
  intro u v hu hv hn
  have hin : u ^^^ s ≠ v ^^^ s := by
    intro h
    have e := congrArg (fun n => n ^^^ s) h
    exact hn (by simpa [Nat.xor_assoc] using e)
  obtain ⟨k,hk,hbit,hout⟩ := hp _ _ (shift_lt hu hs) (shift_lt hv hs) hin
  refine ⟨k,hk,?_,hout⟩
  intro he
  exact hbit (by simp [Nat.testBit_xor,he])

theorem shifted_neighbors {p : Out} {s : Nat} (hs : s < 16) (he : edgeConsistent p)
    (h0 : ∀ k<4, p s k = false) {v : Nat} (hv : v<16) :
    List.Perm ((outs (outMask (encodeCode (shiftOut p s))) v).map (fun w => w ^^^ s))
      (outs (encodeOut p) (v ^^^ s)) := by
  have hz : ∀ k<4, shiftOut p s 0 k = false := by simpa [shiftOut] using h0
  rw [outs_via_points hv,outs_encode p (shift_lt hv hs),List.map_map]
  apply List.Perm.of_eq
  have hl : ([0,1,2,3] : List Nat).filter (pointsOut (encodeCode (shiftOut p s)) v) =
    ([0,1,2,3] : List Nat).filter (p (v ^^^ s)) := by
    apply List.filter_congr
    intro k hk
    exact encodeCode_points _ (shift_consistent he hs) hz hv (bit_axes.mp hk)
  rw [hl]
  apply List.map_congr_left
  intro k hk
  exact flip_commute v s k

theorem shifted_acyclic {p : Out} {s : Nat} (hs : s<16) (he : edgeConsistent p)
    (hz : ∀ k<4, p s k = false) (ha : acyclic (encodeOut p)) :
    acyclic (outMask (encodeCode (shiftOut p s))) := by
  obtain ⟨rank,hr⟩ := ha
  refine ⟨fun v => rank (v ^^^ s),?_⟩
  intro u v hu hv h
  apply hr _ _ (shift_lt hu hs) (shift_lt hv hs)
  apply cycle_iff.mpr
  exact (shifted_neighbors hs he hz hu).mem_iff.mp (List.mem_map.mpr ⟨v,cycle_iff.mp h,rfl⟩)

theorem original_cube_upper {p : Out} (he : edgeConsistent p) (hf : faceUSO p)
    (ha : acyclic (encodeOut p)) {v : Nat} (hv : v<16) (fuel : Nat) :
    stopped (encodeOut p) fuel v ≤ (1207:ℚ)/216 := by
  obtain ⟨s,⟨⟨hs,_⟩,hz⟩,_⟩ := hf 15 0 (by decide) (by decide) (by decide)
  have hss : ∀ k<4, p s k = false := by
    intro k hk
    apply hz k hk
    rw [show (15:Nat)=2^4-1 by decide,Nat.testBit_two_pow_sub_one]
    exact decide_eq_true hk
  have z : ∀ k<4, shiftOut p s 0 k = false := by simpa [shiftOut] using hss
  let t := encodeCode (shiftOut p s)
  have hRen := expectation_invariant_under_renaming (outMask t) (encodeOut p)
    (fun w => w ^^^ s) (fun _ hw => shift_lt hw hs)
    (fun _ hw => shifted_neighbors hs he hss hw) fuel (v ^^^ s) (shift_lt hv hs)
  have hInv : (v ^^^ s) ^^^ s = v := by simp
  rw [hInv] at hRen
  rw [←hRen]
  exact four_cube_origin_sink_upper t (encodeCode_lt _)
    (encodeCode_pairs (shift_consistent he hs) z (shift_pairs (faceUSO_rawPairs hf) hs))
    (shifted_acyclic hs he hss ha) _ fuel (shift_lt hv hs)

#print axioms original_cube_upper
end CubeCoverage
```

<!-- file: Faces.lean -->
```lean
import Finish
namespace CubeCoverage
abbrev Out := Nat → Nat → Bool

def inFace (m f v : Nat) : Prop := v < 16 ∧ v &&& (15 ^^^ m) = f

def sinkAt (p : Out) (m f v : Nat) : Prop :=
  inFace m f v ∧ ∀ k < 4, m.testBit k = true → p v k = false

def uniqueFace (p : Out) (m f : Nat) : Prop :=
  ∃ s, sinkAt p m f s ∧ ∀ w, sinkAt p m f w → w = s

def faceUSO (p : Out) : Prop :=
  ∀ m f, m < 16 → f < 16 → f &&& m = 0 → uniqueFace p m f

def flipAxis (p : Out) (d : Nat) : Out := fun v k => if k = d then !(p v k) else p v k

def dropAxis (m d : Nat) := m &&& (15 ^^^ (1 <<< d))

set_option maxRecDepth 30000
set_option maxHeartbeats 0

private theorem dropBit : ∀ (m : Fin 16) (d k : Fin 4),
    (dropAxis m d).testBit k = (m.val.testBit k && (k.val != d.val)) := by
  decide +kernel

private theorem finite_split :
    ∀ (m f v : Fin 16) (d : Fin 4),
    m.val.testBit d → f.val &&& m = 0 →
    dropAxis m d < 16 ∧ (f.val ||| (1 <<< d.val)) < 16 ∧
    f.val &&& dropAxis m d = 0 ∧
    (f.val ||| (1 <<< d.val)) &&& dropAxis m d = 0 ∧
    f.val ≠ (f.val ||| (1 <<< d.val)) ∧
    ((v.val &&& (15 ^^^ m.val) = f.val) ↔
      (v.val &&& (15 ^^^ dropAxis m d) = f.val ∨
       v.val &&& (15 ^^^ dropAxis m d) = (f.val ||| (1 <<< d.val)))) := by
  decide +kernel

theorem flip_preserves_faceUSO {p : Out} (hp : faceUSO p) {d : Nat} (hd : d < 4) :
    faceUSO (flipAxis p d) := by
  intro m f hm hf hfm
  by_cases hmd : m.testBit d = true
  · let n := dropAxis m d
    let g := f ||| (1 <<< d)
    have hspl (v : Nat) (hv : v<16) := finite_split ⟨m,hm⟩ ⟨f,hf⟩ ⟨v,hv⟩ ⟨d,hd⟩ hmd hfm
    obtain ⟨hn,hg,hfn,hgn,hfg,_⟩ := hspl 0 (by decide)
    obtain ⟨a,ha,hua⟩ := hp n f hn hf hfn
    obtain ⟨b,hb,hub⟩ := hp n g hn hg hgn
    have hab : a ≠ b := by
      intro h
      have eq1 := ha.1.2
      have eq2 := hb.1.2
      exact hfg (eq1.symm.trans (h ▸ eq2))
    have hbit {k : Nat} (hk : k <4) :
        n.testBit k = (m.testBit k && (k != d)) :=
      dropBit ⟨m,hm⟩ ⟨d,hd⟩ ⟨k,hk⟩
    have characterization (q : Out)
      (heq : ∀ v k, k ≠ d → q v k = p v k) (v : Nat) :
        sinkAt q m f v ↔ (v = a ∨ v = b) ∧ q v d = false := by
      constructor
      · rintro ⟨⟨hv,hvf⟩,hvk⟩
        refine ⟨?_,hvk d hd hmd⟩
        have allSub : ∀ k < 4, n.testBit k = true → p v k = false := by
          intro k hk hk'
          rw [hbit hk,Bool.and_eq_true,bne_iff_ne] at hk'
          rw [←heq v k hk'.2]
          exact hvk k hk hk'.1
        rcases (hspl v hv).2.2.2.2.2.mp hvf with l|r
        · exact Or.inl (hua v ⟨⟨hv,l⟩,allSub⟩)
        · exact Or.inr (hub v ⟨⟨hv,r⟩,allSub⟩)
      · rintro ⟨hv,hout⟩
        have hs : sinkAt p n f v ∨ sinkAt p n g v := by
          rcases hv with rfl|rfl
          · exact Or.inl ha
          · exact Or.inr hb
        have hv' : v <16 := hs.elim (fun h => h.1.1) (fun h => h.1.1)
        refine ⟨⟨hv',(hspl v hv').2.2.2.2.2.mpr (hs.elim (fun h => Or.inl h.1.2) (fun h => Or.inr h.1.2))⟩,?_⟩
        intro k hk hmk
        by_cases he : k=d
        · simpa [he] using hout
        · rw [heq v k he]
          have hnk : n.testBit k = true := by simp [hbit hk,hmk,he]
          exact hs.elim (fun h => h.2 k hk hnk) (fun h => h.2 k hk hnk)
    have cp := characterization p (fun _ _ _ => rfl)
    have cq := characterization (flipAxis p d) (fun v k h => by simp [flipAxis,h])
    obtain ⟨s,hs,hu⟩ := hp m f hm hf hfm
    rcases (cp s).mp hs with ⟨rfl|rfl,hs'⟩
    · have hb' : p b d = true := by
        cases h : p b d
        · exact (hab (hu b ((cp b).mpr ⟨Or.inr rfl,h⟩)).symm).elim
        · rfl
      refine ⟨b,(cq b).mpr ⟨Or.inr rfl,by simp [flipAxis,hb']⟩,?_⟩
      intro v hv
      rcases (cq v).mp hv with ⟨rfl|rfl,h⟩
      · simp [flipAxis,hs'] at h
      · rfl
    · have ha' : p a d = true := by
        cases h : p a d
        · exact (hab (hu a ((cp a).mpr ⟨Or.inl rfl,h⟩))).elim
        · rfl
      refine ⟨a,(cq a).mpr ⟨Or.inl rfl,by simp [flipAxis,ha']⟩,?_⟩
      intro v hv
      rcases (cq v).mp hv with ⟨rfl|rfl,h⟩
      · rfl
      · simp [flipAxis,hs'] at h
  · obtain ⟨s,hs,hu⟩ := hp m f hm hf hfm
    have eq (v : Nat) : sinkAt (flipAxis p d) m f v ↔ sinkAt p m f v := by
      unfold sinkAt
      refine and_congr_right fun _ => ?_
      constructor <;> intro h k hk hb <;> have hn : k ≠ d := fun he => hmd (he ▸ hb)
      · simpa [flipAxis,hn] using h k hk hb
      · simpa [flipAxis,hn] using h k hk hb
    exact ⟨s,(eq s).mpr hs,fun w hw => hu w ((eq w).mp hw)⟩


def rawPairs (p : Out) : Prop :=
  ∀ u v, u < 16 → v < 16 → u ≠ v →
    ∃ k, k < 4 ∧ u.testBit k ≠ v.testBit k ∧ p u k ≠ p v k

private theorem faceFacts : ∀ (u v : Fin 16),
    let m := u.val ^^^ v.val
    let f := u.val &&& (15 ^^^ m)
    m < 16 ∧ f < 16 ∧ f &&& m = 0 ∧ (v.val &&& (15 ^^^ m) = f) ∧
    (∀ k : Fin 4, m.testBit k = true ↔ u.val.testBit k ≠ v.val.testBit k) := by
  decide +kernel

private def adjust (p : Out) (u : Nat) : Out :=
  (if p u 3 then (fun q => flipAxis q 3) else id)
    ((if p u 2 then (fun q => flipAxis q 2) else id)
    ((if p u 1 then (fun q => flipAxis q 1) else id)
    ((if p u 0 then (fun q => flipAxis q 0) else id) p)))

private theorem adjust_preserves {p : Out} (h : faceUSO p) (u : Nat) :
    faceUSO (adjust p u) := by
  unfold adjust
  split
  all_goals first | apply flip_preserves_faceUSO _ (by decide) | simp only [id_eq]
  all_goals split
  all_goals first | apply flip_preserves_faceUSO _ (by decide) | simp only [id_eq]
  all_goals split
  all_goals first | apply flip_preserves_faceUSO _ (by decide) | simp only [id_eq]
  all_goals split
  all_goals first | exact flip_preserves_faceUSO h (by decide) | exact h

private theorem adjust_eq (p : Out) (u v k : Nat) (hk : k < 4) (h : p u k = p v k) :
    adjust p u v k = false := by
  have hr : k=0 ∨ k=1 ∨ k=2 ∨ k=3 := by omega
  rcases hr with rfl|rfl|rfl|rfl <;>
    cases h0 : p u 0 <;> cases h1 : p u 1 <;> cases h2 : p u 2 <;> cases h3 : p u 3 <;>
    simp_all [adjust,flipAxis]

theorem faceUSO_rawPairs {p : Out} (hp : faceUSO p) : rawPairs p := by
  intro u v hu hv huv
  by_contra h
  let m := u ^^^ v
  let f := u &&& (15 ^^^ m)
  obtain ⟨hm,hf,hfm,hvface,hbits⟩ := faceFacts ⟨u,hu⟩ ⟨v,hv⟩
  obtain ⟨s,_,hs⟩ := adjust_preserves hp u m f hm hf hfm
  apply huv
  have hU : sinkAt (adjust p u) m f u := ⟨⟨hu,rfl⟩,fun k hk _ => adjust_eq p u u k hk rfl⟩
  have hV : sinkAt (adjust p u) m f v := by
    refine ⟨⟨hv,hvface⟩,?_⟩
    intro k hk hmBit
    apply adjust_eq p u v k hk
    by_contra hne
    exact h ⟨k,hk,(hbits ⟨k,hk⟩).mp hmBit,hne⟩
  exact (hs u hU).trans (hs v hV).symm

#print axioms faceUSO_rawPairs
end CubeCoverage
```

<!-- file: Finish.lean -->
```lean
import Main
import MoveSound
import SymmetryTransport
namespace CubeCoverage
open CubePotential

def goodPairs (t : Nat) : Prop :=
  ∀ u v, u<16 → v<16 → rejectPair t 28 u v = false

theorem known_last {p v k : Nat} (hp : p<24) (hv : v<16) (hk : k<4) :
    known 28 v k = true := by
  have h := (get_spec hp hv hk).2.2.2.2.2.2.2.2.2.2.1
  unfold known
  by_cases he : edgeID v k = 28
  · simp [he]
  · have hl : edgeID v k < 28 := by omega
    simp [hl]

theorem pair_move {p t : Nat} (hp : p<24) (hg : goodPairs t) : goodPairs (transform t p) := by
  intro u v hu hv
  by_contra hfalse
  have htrue : rejectPair (transform t p) 28 u v = true := by
    cases h : rejectPair (transform t p) 28 u v <;> simp_all
  simp only [rejectPair, Bool.and_eq_true, bne_iff_ne] at htrue
  obtain ⟨hn,ha⟩ := htrue
  obtain ⟨hup,_,_,_,hiu,_⟩ := get_spec hp hu (show 0<4 by decide)
  obtain ⟨hvp,_,_,_,hiv,_⟩ := get_spec hp hv (show 0<4 by decide)
  have hn' : pv p u ≠ pv p v := by
    intro e
    exact hn (hiu.symm.trans ((congrArg (iv p) e).trans hiv))
  have ht : rejectPair t 28 (pv p u) (pv p v) = true := by
    simp only [rejectPair, Bool.and_eq_true, bne_iff_ne]
    refine ⟨hn', List.all_eq_true.mpr ?_⟩
    intro j hj
    have hj' := bit_axes.mp hj
    obtain ⟨_,_,_,hki,_,_,_,hki',_⟩ := get_spec hp hu hj'
    obtain ⟨_,_,_,_,_,_,_,_,hbU,_⟩ := get_spec hp hu hki
    obtain ⟨_,_,_,_,_,_,_,_,hbV,_⟩ := get_spec hp hv hki
    rw [hki'] at hbU hbV
    have hh := List.all_eq_true.mp ha (ik p j) (bit_axes.mpr hki)
    simp only [hbU,hbV]
    split
    · rfl
    · rename_i hhBit
      simp only [if_neg hhBit,pointsOut_move t hp hu hki,pointsOut_move t hp hv hki,hki'] at hh
      rw [known_last hp hup hj', known_last hp hvp hj']
      simpa [known_last hp hu hki, known_last hp hv hki] using hh
  rw [hg _ _ hup hvp] at ht
  contradiction


theorem cycle_iff {o u v : Nat} : cycEdge o u v = true ↔ v ∈ outs o u := by
  simp only [cycEdge, List.any_eq_true, Bool.and_eq_true, beq_iff_eq,
    outs, List.mem_map, List.mem_filter]
  constructor
  · rintro ⟨k,hk,he,hb⟩
    exact ⟨k,⟨hk,hb⟩,he⟩
  · rintro ⟨k,⟨hk,hb⟩,he⟩
    exact ⟨k,hk,he,hb⟩
  
theorem acyclic_move {p t : Nat} (hp : p<24) (ha : acyclic (outMask t)) :
    acyclic (outMask (transform t p)) := by
  obtain ⟨rank,hr⟩ := ha
  refine ⟨rank ∘ pv p, ?_⟩
  intro u v hu hv h
  have hu' := (get_spec hp hu (show 0<4 by decide)).1
  have hv' := (get_spec hp hv (show 0<4 by decide)).1
  apply hr _ _ hu' hv'
  apply cycle_iff.mpr
  exact (outs_permuted t hp hu).mem_iff.mp (List.mem_map.mpr ⟨v,cycle_iff.mp h,rfl⟩)

theorem four_cube_origin_sink_upper (t : Nat) (ht : t < 2^28)
    (hg : goodPairs t) (ha : acyclic (outMask t)) (v fuel : Nat) (hv : v < 16) :
    stopped (outMask t) fuel v ≤ (1207:ℚ)/216 := by
  induction t using Nat.strong_induction_on generalizing v with
  | h t ih =>
    by_cases hsym : ∀ p : Nat, p<24 → rejectSym t 28 p = false
    · exact four_cube_canonical_upper ⟨ht,hg,hsym⟩ ha hv
    · push Not at hsym
      obtain ⟨p,hp,hrej⟩ := hsym
      have htrue : rejectSym t 28 p = true := by cases h : rejectSym t 28 p <;> simp_all
      have hl := reject_descends t p htrue ht
      obtain ⟨_,_,hiv,_,_,heq,_⟩ := get_spec hp hv (show 0<4 by decide)
      have hfit : ∀ u < 16, pv p u < 16 := fun _ hu => (get_spec hp hu (show 0<4 by decide)).1
      have hex := expectation_invariant_under_renaming _ _ _ hfit (fun _ hu => outs_permuted t hp hu) fuel (iv p v) hiv
      rw [heq] at hex
      rw [←hex]
      exact ih _ hl (hl.trans ht) (pair_move hp hg) (acyclic_move hp ha) _ hiv

#print axioms four_cube_origin_sink_upper
end CubeCoverage
```

<!-- file: Main.lean -->
```lean
import Prefix000
import Prefix001
import Prefix002
import Prefix003
import Prefix004
import Prefix005
import Prefix006
import Prefix007
import Prefix008
import Prefix009
import Prefix010
import Prefix011
import Prefix012
import Prefix013
import Prefix014
import Prefix015
import Prefix016
import Prefix017
import Prefix018
import Prefix019
import Prefix020
import Prefix021
import Prefix022
import Prefix023
import Prefix024
import Prefix025
import Prefix026
import Prefix027
import Prefix028
import Prefix029
import Prefix030
import Prefix031
import Prefix032
import Prefix033
import Prefix034
import Prefix035
import Prefix036
import Prefix037
import Prefix038
import Prefix039
import Prefix040
import Prefix041
import Prefix042
import Prefix043
import Prefix044
import Prefix045
import Prefix046
import Prefix047
import Prefix048
import Prefix049
import Prefix050
import Prefix051
import Prefix052
import Prefix053
import Prefix054
import Prefix055
import Prefix056
import Prefix057
import Prefix058
import Prefix059
import Prefix060
import Prefix061
import Prefix062
import Prefix063
import Prefix064
import Prefix065
import Prefix066
import Prefix067
import Prefix068
import Prefix069
import Prefix070
import Prefix071
import Prefix072
import Prefix073
import Prefix074
import Prefix075
import Prefix076
import Prefix077
import Prefix078
import Prefix079
import Prefix080
import Prefix081
import Prefix082
import Prefix083
import Prefix084
import Prefix085
import Prefix086
import Prefix087
import Prefix088
import Prefix089
import Prefix090
import Prefix091
import Prefix092
import Prefix093
import Prefix094
import Prefix095
import Prefix096
import Prefix097
import Prefix098
import Prefix099
import Prefix100
import Prefix101
import Prefix102
import Prefix103
import Prefix104
import Prefix105
import Prefix106
import Prefix107
import Prefix108
import Prefix109
import Prefix110
import Prefix111
import Prefix112
import Prefix113
import Prefix114
import Prefix115
import Prefix116
import Prefix117
import Prefix118
import Prefix119
import Prefix120
import Prefix121
import Prefix122
import Prefix123
import Prefix124
import Prefix125
import Prefix126
import Prefix127
import Prefix128
import Prefix129
import Prefix130
import Prefix131
import Prefix132
import Prefix133
import Prefix134
import Prefix135
import Prefix136
import Prefix137
import Prefix138
import Prefix139
import Prefix140
import Prefix141
import Prefix142
import Prefix143
import Prefix144
import Prefix145
import Prefix146
import Prefix147
import Prefix148
import Prefix149
import Prefix150
import Prefix151
import Prefix152
import Prefix153
import Prefix154
import Prefix155
import Prefix156
import Prefix157
import Prefix158
import Prefix159
import Prefix160
import Prefix161
import Prefix162
import Prefix163
import Prefix164
import Prefix165
import Prefix166
import Prefix167
import Prefix168
import Prefix169
import Prefix170
import Prefix171
import Prefix172
import Prefix173
import Prefix174
import Prefix175
import Prefix176
import Prefix177
import Prefix178
import Prefix179
import Prefix180
import Prefix181
import Prefix182
import Prefix183
import Prefix184
import Prefix185
import Prefix186
import Prefix187
import Prefix188
import Prefix189
import Prefix190
import Prefix191
import Prefix192
import Prefix193
import Prefix194
import Prefix195
import Prefix196
import Prefix197
import Prefix198
import Prefix199
import Prefix200
import Prefix201
import Prefix202
import Prefix203
import Prefix204
import Prefix205
import Prefix206
import Prefix207
import Prefix208
import Prefix209
import Prefix210
import Prefix211
import Prefix212
import Prefix213
import Prefix214
import Prefix215
import Prefix216
import Prefix217
import Prefix218
import Prefix219
import Prefix220
import Prefix221
import Prefix222
import Prefix223
import Prefix224
import Prefix225
import Prefix226
import Prefix227
import Prefix228
import Prefix229
import Prefix230
import Prefix231
import Prefix232
import Prefix233
import Prefix234
import Prefix235
import Prefix236
import Prefix237
import Prefix238
import Prefix239
import Prefix240
import Prefix241
import Prefix242
import Prefix243
import Prefix244
import Prefix245
import Prefix246
import Prefix247
import Prefix248
import Prefix249
import Prefix250
import Prefix251
import Prefix252
import Prefix253
import Prefix254
import Prefix255
import Prefix256
import Prefix257
import Prefix258
import Prefix259
import Prefix260
import Prefix261
import Prefix262
import Prefix263
import Prefix264
import Prefix265
import Prefix266
import Prefix267
import Prefix268
import Prefix269
import Prefix270
import Prefix271
import Prefix272
import Prefix273
import Prefix274
import Prefix275
import Prefix276
import Prefix277
import Prefix278
import Prefix279
import Prefix280
import Prefix281
import Prefix282
import Prefix283
import Prefix284
import Prefix285
import Prefix286
import Prefix287
import Prefix288
import Prefix289
import Prefix290
import Prefix291
import Prefix292
import Prefix293
import Prefix294
import Prefix295
import Prefix296
import Prefix297
import Prefix298
import Prefix299
import Prefix300
import Prefix301
import Prefix302
import Prefix303
import Prefix304
import Prefix305
import Prefix306
import Prefix307
import Prefix308
import Prefix309
import Prefix310
import Prefix311
import Prefix312
import CoverageSound
import PotentialSound
open CubeCoverage
noncomputable section
set_option maxRecDepth 100000
set_option maxHeartbeats 0
private theorem b0 : intervalBound 0 743 := certified_block prefix_checked_0 (by decide +kernel)
private theorem b1 : intervalBound 743 2047 := certified_block prefix_checked_1 (by decide +kernel)
private theorem b2 : intervalBound 2047 5669 := certified_block prefix_checked_2 (by decide +kernel)
private theorem b3 : intervalBound 5669 8740 := certified_block prefix_checked_3 (by decide +kernel)
private theorem b4 : intervalBound 8740 9362 := certified_block prefix_checked_4 (by decide +kernel)
private theorem b5 : intervalBound 9362 9728 := certified_block prefix_checked_5 (by decide +kernel)
private theorem b6 : intervalBound 9728 10108 := certified_block prefix_checked_6 (by decide +kernel)
private theorem b7 : intervalBound 10108 11678 := certified_block prefix_checked_7 (by decide +kernel)
private theorem b8 : intervalBound 11678 12224 := certified_block prefix_checked_8 (by decide +kernel)
private theorem b9 : intervalBound 12224 13870 := certified_block prefix_checked_9 (by decide +kernel)
private theorem b10 : intervalBound 13870 17414 := certified_block prefix_checked_10 (by decide +kernel)
private theorem b11 : intervalBound 17414 21512 := certified_block prefix_checked_11 (by decide +kernel)
private theorem b12 : intervalBound 21512 25768 := certified_block prefix_checked_12 (by decide +kernel)
private theorem b13 : intervalBound 25768 29952 := certified_block prefix_checked_13 (by decide +kernel)
private theorem b14 : intervalBound 29952 50339 := certified_block prefix_checked_14 (by decide +kernel)
private theorem b15 : intervalBound 50339 51616 := certified_block prefix_checked_15 (by decide +kernel)
private theorem b16 : intervalBound 51616 55332 := certified_block prefix_checked_16 (by decide +kernel)
private theorem b17 : intervalBound 55332 88098 := certified_block prefix_checked_17 (by decide +kernel)
private theorem b18 : intervalBound 88098 95264 := certified_block prefix_checked_18 (by decide +kernel)
private theorem b19 : intervalBound 95264 131697 := certified_block prefix_checked_19 (by decide +kernel)
private theorem b20 : intervalBound 131697 132118 := certified_block prefix_checked_20 (by decide +kernel)
private theorem b21 : intervalBound 132118 132508 := certified_block prefix_checked_21 (by decide +kernel)
private theorem b22 : intervalBound 132508 132845 := certified_block prefix_checked_22 (by decide +kernel)
private theorem b23 : intervalBound 132845 133249 := certified_block prefix_checked_23 (by decide +kernel)
private theorem b24 : intervalBound 133249 133598 := certified_block prefix_checked_24 (by decide +kernel)
private theorem b25 : intervalBound 133598 133992 := certified_block prefix_checked_25 (by decide +kernel)
private theorem b26 : intervalBound 133992 134412 := certified_block prefix_checked_26 (by decide +kernel)
private theorem b27 : intervalBound 134412 134784 := certified_block prefix_checked_27 (by decide +kernel)
private theorem b28 : intervalBound 134784 135135 := certified_block prefix_checked_28 (by decide +kernel)
private theorem b29 : intervalBound 135135 136744 := certified_block prefix_checked_29 (by decide +kernel)
private theorem b30 : intervalBound 136744 137992 := certified_block prefix_checked_30 (by decide +kernel)
private theorem b31 : intervalBound 137992 139944 := certified_block prefix_checked_31 (by decide +kernel)
private theorem b32 : intervalBound 139944 140440 := certified_block prefix_checked_32 (by decide +kernel)
private theorem b33 : intervalBound 140440 140834 := certified_block prefix_checked_33 (by decide +kernel)
private theorem b34 : intervalBound 140834 141183 := certified_block prefix_checked_34 (by decide +kernel)
private theorem b35 : intervalBound 141183 141587 := certified_block prefix_checked_35 (by decide +kernel)
private theorem b36 : intervalBound 141587 141924 := certified_block prefix_checked_36 (by decide +kernel)
private theorem b37 : intervalBound 141924 142314 := certified_block prefix_checked_37 (by decide +kernel)
private theorem b38 : intervalBound 142314 142731 := certified_block prefix_checked_38 (by decide +kernel)
private theorem b39 : intervalBound 142731 143079 := certified_block prefix_checked_39 (by decide +kernel)
private theorem b40 : intervalBound 143079 144000 := certified_block prefix_checked_40 (by decide +kernel)
private theorem b41 : intervalBound 144000 145410 := certified_block prefix_checked_41 (by decide +kernel)
private theorem b42 : intervalBound 145410 147116 := certified_block prefix_checked_42 (by decide +kernel)
private theorem b43 : intervalBound 147116 149288 := certified_block prefix_checked_43 (by decide +kernel)
private theorem b44 : intervalBound 149288 152368 := certified_block prefix_checked_44 (by decide +kernel)
private theorem b45 : intervalBound 152368 156342 := certified_block prefix_checked_45 (by decide +kernel)
private theorem b46 : intervalBound 156342 157840 := certified_block prefix_checked_46 (by decide +kernel)
private theorem b47 : intervalBound 157840 161318 := certified_block prefix_checked_47 (by decide +kernel)
private theorem b48 : intervalBound 161318 172790 := certified_block prefix_checked_48 (by decide +kernel)
private theorem b49 : intervalBound 172790 173295 := certified_block prefix_checked_49 (by decide +kernel)
private theorem b50 : intervalBound 173295 173758 := certified_block prefix_checked_50 (by decide +kernel)
private theorem b51 : intervalBound 173758 174161 := certified_block prefix_checked_51 (by decide +kernel)
private theorem b52 : intervalBound 174161 174531 := certified_block prefix_checked_52 (by decide +kernel)
private theorem b53 : intervalBound 174531 174928 := certified_block prefix_checked_53 (by decide +kernel)
private theorem b54 : intervalBound 174928 175320 := certified_block prefix_checked_54 (by decide +kernel)
private theorem b55 : intervalBound 175320 175676 := certified_block prefix_checked_55 (by decide +kernel)
private theorem b56 : intervalBound 175676 176068 := certified_block prefix_checked_56 (by decide +kernel)
private theorem b57 : intervalBound 176068 177836 := certified_block prefix_checked_57 (by decide +kernel)
private theorem b58 : intervalBound 177836 179688 := certified_block prefix_checked_58 (by decide +kernel)
private theorem b59 : intervalBound 179688 190116 := certified_block prefix_checked_59 (by decide +kernel)
private theorem b60 : intervalBound 190116 191396 := certified_block prefix_checked_60 (by decide +kernel)
private theorem b61 : intervalBound 191396 198284 := certified_block prefix_checked_61 (by decide +kernel)
private theorem b62 : intervalBound 198284 201952 := certified_block prefix_checked_62 (by decide +kernel)
private theorem b63 : intervalBound 201952 207414 := certified_block prefix_checked_63 (by decide +kernel)
private theorem b64 : intervalBound 207414 210596 := certified_block prefix_checked_64 (by decide +kernel)
private theorem b65 : intervalBound 210596 215560 := certified_block prefix_checked_65 (by decide +kernel)
private theorem b66 : intervalBound 215560 226432 := certified_block prefix_checked_66 (by decide +kernel)
private theorem b67 : intervalBound 226432 240160 := certified_block prefix_checked_67 (by decide +kernel)
private theorem b68 : intervalBound 240160 243336 := certified_block prefix_checked_68 (by decide +kernel)
private theorem b69 : intervalBound 243336 255664 := certified_block prefix_checked_69 (by decide +kernel)
private theorem b70 : intervalBound 255664 403085 := certified_block prefix_checked_70 (by decide +kernel)
private theorem b71 : intervalBound 403085 403452 := certified_block prefix_checked_71 (by decide +kernel)
private theorem b72 : intervalBound 403452 403814 := certified_block prefix_checked_72 (by decide +kernel)
private theorem b73 : intervalBound 403814 404228 := certified_block prefix_checked_73 (by decide +kernel)
private theorem b74 : intervalBound 404228 404576 := certified_block prefix_checked_74 (by decide +kernel)
private theorem b75 : intervalBound 404576 404958 := certified_block prefix_checked_75 (by decide +kernel)
private theorem b76 : intervalBound 404958 405372 := certified_block prefix_checked_76 (by decide +kernel)
private theorem b77 : intervalBound 405372 407649 := certified_block prefix_checked_77 (by decide +kernel)
private theorem b78 : intervalBound 407649 409326 := certified_block prefix_checked_78 (by decide +kernel)
private theorem b79 : intervalBound 409326 421550 := certified_block prefix_checked_79 (by decide +kernel)
private theorem b80 : intervalBound 421550 435960 := certified_block prefix_checked_80 (by decide +kernel)
private theorem b81 : intervalBound 435960 436603 := certified_block prefix_checked_81 (by decide +kernel)
private theorem b82 : intervalBound 436603 437089 := certified_block prefix_checked_82 (by decide +kernel)
private theorem b83 : intervalBound 437089 438120 := certified_block prefix_checked_83 (by decide +kernel)
private theorem b84 : intervalBound 438120 442031 := certified_block prefix_checked_84 (by decide +kernel)
private theorem b85 : intervalBound 442031 446367 := certified_block prefix_checked_85 (by decide +kernel)
private theorem b86 : intervalBound 446367 453888 := certified_block prefix_checked_86 (by decide +kernel)
private theorem b87 : intervalBound 453888 458286 := certified_block prefix_checked_87 (by decide +kernel)
private theorem b88 : intervalBound 458286 523951 := certified_block prefix_checked_88 (by decide +kernel)
private theorem b89 : intervalBound 523951 1131072 := certified_block prefix_checked_89 (by decide +kernel)
private theorem b90 : intervalBound 1131072 1180196 := certified_block prefix_checked_90 (by decide +kernel)
private theorem b91 : intervalBound 1180196 1180582 := certified_block prefix_checked_91 (by decide +kernel)
private theorem b92 : intervalBound 1180582 1180927 := certified_block prefix_checked_92 (by decide +kernel)
private theorem b93 : intervalBound 1180927 1181340 := certified_block prefix_checked_93 (by decide +kernel)
private theorem b94 : intervalBound 1181340 1181712 := certified_block prefix_checked_94 (by decide +kernel)
private theorem b95 : intervalBound 1181712 1182069 := certified_block prefix_checked_95 (by decide +kernel)
private theorem b96 : intervalBound 1182069 1182486 := certified_block prefix_checked_96 (by decide +kernel)
private theorem b97 : intervalBound 1182486 1182875 := certified_block prefix_checked_97 (by decide +kernel)
private theorem b98 : intervalBound 1182875 1183214 := certified_block prefix_checked_98 (by decide +kernel)
private theorem b99 : intervalBound 1183214 1183631 := certified_block prefix_checked_99 (by decide +kernel)
private theorem b100 : intervalBound 1183631 1184704 := certified_block prefix_checked_100 (by decide +kernel)
private theorem b101 : intervalBound 1184704 1186328 := certified_block prefix_checked_101 (by decide +kernel)
private theorem b102 : intervalBound 1186328 1187705 := certified_block prefix_checked_102 (by decide +kernel)
private theorem b103 : intervalBound 1187705 1197443 := certified_block prefix_checked_103 (by decide +kernel)
private theorem b104 : intervalBound 1197443 1198757 := certified_block prefix_checked_104 (by decide +kernel)
private theorem b105 : intervalBound 1198757 1245712 := certified_block prefix_checked_105 (by decide +kernel)
private theorem b106 : intervalBound 1245712 1246944 := certified_block prefix_checked_106 (by decide +kernel)
private theorem b107 : intervalBound 1246944 1249912 := certified_block prefix_checked_107 (by decide +kernel)
private theorem b108 : intervalBound 1249912 1264288 := certified_block prefix_checked_108 (by decide +kernel)
private theorem b109 : intervalBound 1264288 1577496 := certified_block prefix_checked_109 (by decide +kernel)
private theorem b110 : intervalBound 1577496 1590674 := certified_block prefix_checked_110 (by decide +kernel)
private theorem b111 : intervalBound 1590674 1655336 := certified_block prefix_checked_111 (by decide +kernel)
private theorem b112 : intervalBound 1655336 1704736 := certified_block prefix_checked_112 (by decide +kernel)
private theorem b113 : intervalBound 1704736 1705911 := certified_block prefix_checked_113 (by decide +kernel)
private theorem b114 : intervalBound 1705911 1721600 := certified_block prefix_checked_114 (by decide +kernel)
private theorem b115 : intervalBound 1721600 1770224 := certified_block prefix_checked_115 (by decide +kernel)
private theorem b116 : intervalBound 1770224 1786432 := certified_block prefix_checked_116 (by decide +kernel)
private theorem b117 : intervalBound 1786432 3277336 := certified_block prefix_checked_117 (by decide +kernel)
private theorem b118 : intervalBound 3277336 3279696 := certified_block prefix_checked_118 (by decide +kernel)
private theorem b119 : intervalBound 3279696 3282192 := certified_block prefix_checked_119 (by decide +kernel)
private theorem b120 : intervalBound 3282192 3283968 := certified_block prefix_checked_120 (by decide +kernel)
private theorem b121 : intervalBound 3283968 3298112 := certified_block prefix_checked_121 (by decide +kernel)
private theorem b122 : intervalBound 3298112 3359232 := certified_block prefix_checked_122 (by decide +kernel)
private theorem b123 : intervalBound 3359232 4326052 := certified_block prefix_checked_123 (by decide +kernel)
private theorem b124 : intervalBound 4326052 4326588 := certified_block prefix_checked_124 (by decide +kernel)
private theorem b125 : intervalBound 4326588 4327020 := certified_block prefix_checked_125 (by decide +kernel)
private theorem b126 : intervalBound 4327020 4327356 := certified_block prefix_checked_126 (by decide +kernel)
private theorem b127 : intervalBound 4327356 4328928 := certified_block prefix_checked_127 (by decide +kernel)
private theorem b128 : intervalBound 4328928 4330024 := certified_block prefix_checked_128 (by decide +kernel)
private theorem b129 : intervalBound 4330024 4332556 := certified_block prefix_checked_129 (by decide +kernel)
private theorem b130 : intervalBound 4332556 4334613 := certified_block prefix_checked_130 (by decide +kernel)
private theorem b131 : intervalBound 4334613 4335003 := certified_block prefix_checked_131 (by decide +kernel)
private theorem b132 : intervalBound 4335003 4335340 := certified_block prefix_checked_132 (by decide +kernel)
private theorem b133 : intervalBound 4335340 4336843 := certified_block prefix_checked_133 (by decide +kernel)
private theorem b134 : intervalBound 4336843 4337396 := certified_block prefix_checked_134 (by decide +kernel)
private theorem b135 : intervalBound 4337396 4339233 := certified_block prefix_checked_135 (by decide +kernel)
private theorem b136 : intervalBound 4339233 4342944 := certified_block prefix_checked_136 (by decide +kernel)
private theorem b137 : intervalBound 4342944 4347524 := certified_block prefix_checked_137 (by decide +kernel)
private theorem b138 : intervalBound 4347524 4351800 := certified_block prefix_checked_138 (by decide +kernel)
private theorem b139 : intervalBound 4351800 4367088 := certified_block prefix_checked_139 (by decide +kernel)
private theorem b140 : intervalBound 4367088 4367508 := certified_block prefix_checked_140 (by decide +kernel)
private theorem b141 : intervalBound 4367508 4367905 := certified_block prefix_checked_141 (by decide +kernel)
private theorem b142 : intervalBound 4367905 4368254 := certified_block prefix_checked_142 (by decide +kernel)
private theorem b143 : intervalBound 4368254 4368658 := certified_block prefix_checked_143 (by decide +kernel)
private theorem b144 : intervalBound 4368658 4368992 := certified_block prefix_checked_144 (by decide +kernel)
private theorem b145 : intervalBound 4368992 4369384 := certified_block prefix_checked_145 (by decide +kernel)
private theorem b146 : intervalBound 4369384 4369802 := certified_block prefix_checked_146 (by decide +kernel)
private theorem b147 : intervalBound 4369802 4370150 := certified_block prefix_checked_147 (by decide +kernel)
private theorem b148 : intervalBound 4370150 4371200 := certified_block prefix_checked_148 (by decide +kernel)
private theorem b149 : intervalBound 4371200 4372391 := certified_block prefix_checked_149 (by decide +kernel)
private theorem b150 : intervalBound 4372391 4374156 := certified_block prefix_checked_150 (by decide +kernel)
private theorem b151 : intervalBound 4374156 4384390 := certified_block prefix_checked_151 (by decide +kernel)
private theorem b152 : intervalBound 4384390 4385589 := certified_block prefix_checked_152 (by decide +kernel)
private theorem b153 : intervalBound 4385589 4392077 := certified_block prefix_checked_153 (by decide +kernel)
private theorem b154 : intervalBound 4392077 4394544 := certified_block prefix_checked_154 (by decide +kernel)
private theorem b155 : intervalBound 4394544 4400152 := certified_block prefix_checked_155 (by decide +kernel)
private theorem b156 : intervalBound 4400152 4401901 := certified_block prefix_checked_156 (by decide +kernel)
private theorem b157 : intervalBound 4401901 4404973 := certified_block prefix_checked_157 (by decide +kernel)
private theorem b158 : intervalBound 4404973 4409024 := certified_block prefix_checked_158 (by decide +kernel)
private theorem b159 : intervalBound 4409024 4417158 := certified_block prefix_checked_159 (by decide +kernel)
private theorem b160 : intervalBound 4417158 4433048 := certified_block prefix_checked_160 (by decide +kernel)
private theorem b161 : intervalBound 4433048 4434670 := certified_block prefix_checked_161 (by decide +kernel)
private theorem b162 : intervalBound 4434670 4437637 := certified_block prefix_checked_162 (by decide +kernel)
private theorem b163 : intervalBound 4437637 4449462 := certified_block prefix_checked_163 (by decide +kernel)
private theorem b164 : intervalBound 4449462 4457482 := certified_block prefix_checked_164 (by decide +kernel)
private theorem b165 : intervalBound 4457482 4457867 := certified_block prefix_checked_165 (by decide +kernel)
private theorem b166 : intervalBound 4457867 4458200 := certified_block prefix_checked_166 (by decide +kernel)
private theorem b167 : intervalBound 4458200 4458600 := certified_block prefix_checked_167 (by decide +kernel)
private theorem b168 : intervalBound 4458600 4458963 := certified_block prefix_checked_168 (by decide +kernel)
private theorem b169 : intervalBound 4458963 4459355 := certified_block prefix_checked_169 (by decide +kernel)
private theorem b170 : intervalBound 4459355 4459762 := certified_block prefix_checked_170 (by decide +kernel)
private theorem b171 : intervalBound 4459762 4460141 := certified_block prefix_checked_171 (by decide +kernel)
private theorem b172 : intervalBound 4460141 4460500 := certified_block prefix_checked_172 (by decide +kernel)
private theorem b173 : intervalBound 4460500 4462592 := certified_block prefix_checked_173 (by decide +kernel)
private theorem b174 : intervalBound 4462592 4463784 := certified_block prefix_checked_174 (by decide +kernel)
private theorem b175 : intervalBound 4463784 4474880 := certified_block prefix_checked_175 (by decide +kernel)
private theorem b176 : intervalBound 4474880 4478505 := certified_block prefix_checked_176 (by decide +kernel)
private theorem b177 : intervalBound 4478505 4490520 := certified_block prefix_checked_177 (by decide +kernel)
private theorem b178 : intervalBound 4490520 4490923 := certified_block prefix_checked_178 (by decide +kernel)
private theorem b179 : intervalBound 4490923 4491316 := certified_block prefix_checked_179 (by decide +kernel)
private theorem b180 : intervalBound 4491316 4491652 := certified_block prefix_checked_180 (by decide +kernel)
private theorem b181 : intervalBound 4491652 4492086 := certified_block prefix_checked_181 (by decide +kernel)
private theorem b182 : intervalBound 4492086 4492481 := certified_block prefix_checked_182 (by decide +kernel)
private theorem b183 : intervalBound 4492481 4492796 := certified_block prefix_checked_183 (by decide +kernel)
private theorem b184 : intervalBound 4492796 4493230 := certified_block prefix_checked_184 (by decide +kernel)
private theorem b185 : intervalBound 4493230 4495050 := certified_block prefix_checked_185 (by decide +kernel)
private theorem b186 : intervalBound 4495050 4496842 := certified_block prefix_checked_186 (by decide +kernel)
private theorem b187 : intervalBound 4496842 4498777 := certified_block prefix_checked_187 (by decide +kernel)
private theorem b188 : intervalBound 4498777 4499134 := certified_block prefix_checked_188 (by decide +kernel)
private theorem b189 : intervalBound 4499134 4499537 := certified_block prefix_checked_189 (by decide +kernel)
private theorem b190 : intervalBound 4499537 4499907 := certified_block prefix_checked_190 (by decide +kernel)
private theorem b191 : intervalBound 4499907 4500304 := certified_block prefix_checked_191 (by decide +kernel)
private theorem b192 : intervalBound 4500304 4500696 := certified_block prefix_checked_192 (by decide +kernel)
private theorem b193 : intervalBound 4500696 4501052 := certified_block prefix_checked_193 (by decide +kernel)
private theorem b194 : intervalBound 4501052 4501444 := certified_block prefix_checked_194 (by decide +kernel)
private theorem b195 : intervalBound 4501444 4503463 := certified_block prefix_checked_195 (by decide +kernel)
private theorem b196 : intervalBound 4503463 4505228 := certified_block prefix_checked_196 (by decide +kernel)
private theorem b197 : intervalBound 4505228 4508704 := certified_block prefix_checked_197 (by decide +kernel)
private theorem b198 : intervalBound 4508704 4511404 := certified_block prefix_checked_198 (by decide +kernel)
private theorem b199 : intervalBound 4511404 4515502 := certified_block prefix_checked_199 (by decide +kernel)
private theorem b200 : intervalBound 4515502 4517803 := certified_block prefix_checked_200 (by decide +kernel)
private theorem b201 : intervalBound 4517803 4521920 := certified_block prefix_checked_201 (by decide +kernel)
private theorem b202 : intervalBound 4521920 4525216 := certified_block prefix_checked_202 (by decide +kernel)
private theorem b203 : intervalBound 4525216 4529346 := certified_block prefix_checked_203 (by decide +kernel)
private theorem b204 : intervalBound 4529346 4556432 := certified_block prefix_checked_204 (by decide +kernel)
private theorem b205 : intervalBound 4556432 4558056 := certified_block prefix_checked_205 (by decide +kernel)
private theorem b206 : intervalBound 4558056 4562121 := certified_block prefix_checked_206 (by decide +kernel)
private theorem b207 : intervalBound 4562121 4566154 := certified_block prefix_checked_207 (by decide +kernel)
private theorem b208 : intervalBound 4566154 4572864 := certified_block prefix_checked_208 (by decide +kernel)
private theorem b209 : intervalBound 4572864 4585003 := certified_block prefix_checked_209 (by decide +kernel)
private theorem b210 : intervalBound 4585003 4597455 := certified_block prefix_checked_210 (by decide +kernel)
private theorem b211 : intervalBound 4597455 4597858 := certified_block prefix_checked_211 (by decide +kernel)
private theorem b212 : intervalBound 4597858 4598225 := certified_block prefix_checked_212 (by decide +kernel)
private theorem b213 : intervalBound 4598225 4598617 := certified_block prefix_checked_213 (by decide +kernel)
private theorem b214 : intervalBound 4598617 4599020 := certified_block prefix_checked_214 (by decide +kernel)
private theorem b215 : intervalBound 4599020 4599400 := certified_block prefix_checked_215 (by decide +kernel)
private theorem b216 : intervalBound 4599400 4599762 := certified_block prefix_checked_216 (by decide +kernel)
private theorem b217 : intervalBound 4599762 4602214 := certified_block prefix_checked_217 (by decide +kernel)
private theorem b218 : intervalBound 4602214 4613800 := certified_block prefix_checked_218 (by decide +kernel)
private theorem b219 : intervalBound 4613800 4616079 := certified_block prefix_checked_219 (by decide +kernel)
private theorem b220 : intervalBound 4616079 4622060 := certified_block prefix_checked_220 (by decide +kernel)
private theorem b221 : intervalBound 4622060 4622464 := certified_block prefix_checked_221 (by decide +kernel)
private theorem b222 : intervalBound 4622464 4622813 := certified_block prefix_checked_222 (by decide +kernel)
private theorem b223 : intervalBound 4622813 4623206 := certified_block prefix_checked_223 (by decide +kernel)
private theorem b224 : intervalBound 4623206 4623626 := certified_block prefix_checked_224 (by decide +kernel)
private theorem b225 : intervalBound 4623626 4623998 := certified_block prefix_checked_225 (by decide +kernel)
private theorem b226 : intervalBound 4623998 4624350 := certified_block prefix_checked_226 (by decide +kernel)
private theorem b227 : intervalBound 4624350 4627536 := certified_block prefix_checked_227 (by decide +kernel)
private theorem b228 : intervalBound 4627536 4630232 := certified_block prefix_checked_228 (by decide +kernel)
private theorem b229 : intervalBound 4630232 4630632 := certified_block prefix_checked_229 (by decide +kernel)
private theorem b230 : intervalBound 4630632 4630995 := certified_block prefix_checked_230 (by decide +kernel)
private theorem b231 : intervalBound 4630995 4631387 := certified_block prefix_checked_231 (by decide +kernel)
private theorem b232 : intervalBound 4631387 4631794 := certified_block prefix_checked_232 (by decide +kernel)
private theorem b233 : intervalBound 4631794 4632173 := certified_block prefix_checked_233 (by decide +kernel)
private theorem b234 : intervalBound 4632173 4632532 := certified_block prefix_checked_234 (by decide +kernel)
private theorem b235 : intervalBound 4632532 4635786 := certified_block prefix_checked_235 (by decide +kernel)
private theorem b236 : intervalBound 4635786 4639776 := certified_block prefix_checked_236 (by decide +kernel)
private theorem b237 : intervalBound 4639776 4644032 := certified_block prefix_checked_237 (by decide +kernel)
private theorem b238 : intervalBound 4644032 4648494 := certified_block prefix_checked_238 (by decide +kernel)
private theorem b239 : intervalBound 4648494 4652939 := certified_block prefix_checked_239 (by decide +kernel)
private theorem b240 : intervalBound 4652939 4667912 := certified_block prefix_checked_240 (by decide +kernel)
private theorem b241 : intervalBound 4667912 4685487 := certified_block prefix_checked_241 (by decide +kernel)
private theorem b242 : intervalBound 4685487 4693648 := certified_block prefix_checked_242 (by decide +kernel)
private theorem b243 : intervalBound 4693648 4700679 := certified_block prefix_checked_243 (by decide +kernel)
private theorem b244 : intervalBound 4700679 4710063 := certified_block prefix_checked_244 (by decide +kernel)
private theorem b245 : intervalBound 4710063 4925440 := certified_block prefix_checked_245 (by decide +kernel)
private theorem b246 : intervalBound 4925440 5448709 := certified_block prefix_checked_246 (by decide +kernel)
private theorem b247 : intervalBound 5448709 5450406 := certified_block prefix_checked_247 (by decide +kernel)
private theorem b248 : intervalBound 5450406 5465120 := certified_block prefix_checked_248 (by decide +kernel)
private theorem b249 : intervalBound 5465120 5645160 := certified_block prefix_checked_249 (by decide +kernel)
private theorem b250 : intervalBound 5645160 5645548 := certified_block prefix_checked_250 (by decide +kernel)
private theorem b251 : intervalBound 5645548 5645965 := certified_block prefix_checked_251 (by decide +kernel)
private theorem b252 : intervalBound 5645965 5646332 := certified_block prefix_checked_252 (by decide +kernel)
private theorem b253 : intervalBound 5646332 5646694 := certified_block prefix_checked_253 (by decide +kernel)
private theorem b254 : intervalBound 5646694 5647108 := certified_block prefix_checked_254 (by decide +kernel)
private theorem b255 : intervalBound 5647108 5647456 := certified_block prefix_checked_255 (by decide +kernel)
private theorem b256 : intervalBound 5647456 5647838 := certified_block prefix_checked_256 (by decide +kernel)
private theorem b257 : intervalBound 5647838 5648252 := certified_block prefix_checked_257 (by decide +kernel)
private theorem b258 : intervalBound 5648252 5650208 := certified_block prefix_checked_258 (by decide +kernel)
private theorem b259 : intervalBound 5650208 5651294 := certified_block prefix_checked_259 (by decide +kernel)
private theorem b260 : intervalBound 5651294 5652476 := certified_block prefix_checked_260 (by decide +kernel)
private theorem b261 : intervalBound 5652476 5662608 := certified_block prefix_checked_261 (by decide +kernel)
private theorem b262 : intervalBound 5662608 5665724 := certified_block prefix_checked_262 (by decide +kernel)
private theorem b263 : intervalBound 5665724 5711496 := certified_block prefix_checked_263 (by decide +kernel)
private theorem b264 : intervalBound 5711496 5715504 := certified_block prefix_checked_264 (by decide +kernel)
private theorem b265 : intervalBound 5715504 5731328 := certified_block prefix_checked_265 (by decide +kernel)
private theorem b266 : intervalBound 5731328 5792772 := certified_block prefix_checked_266 (by decide +kernel)
private theorem b267 : intervalBound 5792772 5842608 := certified_block prefix_checked_267 (by decide +kernel)
private theorem b268 : intervalBound 5842608 5907392 := certified_block prefix_checked_268 (by decide +kernel)
private theorem b269 : intervalBound 5907392 5912502 := certified_block prefix_checked_269 (by decide +kernel)
private theorem b270 : intervalBound 5912502 5924751 := certified_block prefix_checked_270 (by decide +kernel)
private theorem b271 : intervalBound 5924751 5976704 := certified_block prefix_checked_271 (by decide +kernel)
private theorem b272 : intervalBound 5976704 6169472 := certified_block prefix_checked_272 (by decide +kernel)
private theorem b273 : intervalBound 6169472 6170431 := certified_block prefix_checked_273 (by decide +kernel)
private theorem b274 : intervalBound 6170431 6185892 := certified_block prefix_checked_274 (by decide +kernel)
private theorem b275 : intervalBound 6185892 6186932 := certified_block prefix_checked_275 (by decide +kernel)
private theorem b276 : intervalBound 6186932 6239232 := certified_block prefix_checked_276 (by decide +kernel)
private theorem b277 : intervalBound 6239232 7743040 := certified_block prefix_checked_277 (by decide +kernel)
private theorem b278 : intervalBound 7743040 7745342 := certified_block prefix_checked_278 (by decide +kernel)
private theorem b279 : intervalBound 7745342 7748192 := certified_block prefix_checked_279 (by decide +kernel)
private theorem b280 : intervalBound 7748192 7761724 := certified_block prefix_checked_280 (by decide +kernel)
private theorem b281 : intervalBound 7761724 7814752 := certified_block prefix_checked_281 (by decide +kernel)
private theorem b282 : intervalBound 7814752 8914068 := certified_block prefix_checked_282 (by decide +kernel)
private theorem b283 : intervalBound 8914068 8946852 := certified_block prefix_checked_283 (by decide +kernel)
private theorem b284 : intervalBound 8946852 8980000 := certified_block prefix_checked_284 (by decide +kernel)
private theorem b285 : intervalBound 8980000 9016453 := certified_block prefix_checked_285 (by decide +kernel)
private theorem b286 : intervalBound 9016453 9049252 := certified_block prefix_checked_286 (by decide +kernel)
private theorem b287 : intervalBound 9049252 9115302 := certified_block prefix_checked_287 (by decide +kernel)
private theorem b288 : intervalBound 9115302 10055680 := certified_block prefix_checked_288 (by decide +kernel)
private theorem b289 : intervalBound 10055680 10106416 := certified_block prefix_checked_289 (by decide +kernel)
private theorem b290 : intervalBound 10106416 10485760 := certified_block prefix_checked_290 (by decide +kernel)
private theorem b291 : intervalBound 10485760 12277760 := certified_block prefix_checked_291 (by decide +kernel)
private theorem b292 : intervalBound 12277760 13281152 := certified_block prefix_checked_292 (by decide +kernel)
private theorem b293 : intervalBound 13281152 13350565 := certified_block prefix_checked_293 (by decide +kernel)
private theorem b294 : intervalBound 13350565 29884416 := certified_block prefix_checked_294 (by decide +kernel)
private theorem b295 : intervalBound 29884416 42074912 := certified_block prefix_checked_295 (by decide +kernel)
private theorem b296 : intervalBound 42074912 42075819 := certified_block prefix_checked_296 (by decide +kernel)
private theorem b297 : intervalBound 42075819 42077800 := certified_block prefix_checked_297 (by decide +kernel)
private theorem b298 : intervalBound 42077800 42079024 := certified_block prefix_checked_298 (by decide +kernel)
private theorem b299 : intervalBound 42079024 42092768 := certified_block prefix_checked_299 (by decide +kernel)
private theorem b300 : intervalBound 42092768 42094033 := certified_block prefix_checked_300 (by decide +kernel)
private theorem b301 : intervalBound 42094033 42097990 := certified_block prefix_checked_301 (by decide +kernel)
private theorem b302 : intervalBound 42097990 42468896 := certified_block prefix_checked_302 (by decide +kernel)
private theorem b303 : intervalBound 42468896 42500776 := certified_block prefix_checked_303 (by decide +kernel)
private theorem b304 : intervalBound 42500776 42533604 := certified_block prefix_checked_304 (by decide +kernel)
private theorem b305 : intervalBound 42533604 42570240 := certified_block prefix_checked_305 (by decide +kernel)
private theorem b306 : intervalBound 42570240 42599415 := certified_block prefix_checked_306 (by decide +kernel)
private theorem b307 : intervalBound 42599415 42603712 := certified_block prefix_checked_307 (by decide +kernel)
private theorem b308 : intervalBound 42603712 42665606 := certified_block prefix_checked_308 (by decide +kernel)
private theorem b309 : intervalBound 42665606 44260352 := certified_block prefix_checked_309 (by decide +kernel)
private theorem b310 : intervalBound 44260352 46137344 := certified_block prefix_checked_310 (by decide +kernel)
private theorem b311 : intervalBound 46137344 130023424 := certified_block prefix_checked_311 (by decide +kernel)
private theorem b312 : intervalBound 130023424 268435456 := certified_block prefix_checked_312 (by decide +kernel)
theorem all_intervals : intervalBound 0 (2^28) := (interval_join (interval_join (interval_join (interval_join (interval_join (interval_join (interval_join (interval_join b0 b1) (interval_join b2 b3)) (interval_join (interval_join b4 b5) (interval_join b6 (interval_join b7 b8)))) (interval_join (interval_join (interval_join b9 b10) (interval_join b11 (interval_join b12 b13))) (interval_join (interval_join b14 b15) (interval_join b16 (interval_join b17 b18))))) (interval_join (interval_join (interval_join (interval_join b19 b20) (interval_join b21 (interval_join b22 b23))) (interval_join (interval_join b24 b25) (interval_join b26 (interval_join b27 b28)))) (interval_join (interval_join (interval_join b29 b30) (interval_join b31 (interval_join b32 b33))) (interval_join (interval_join b34 b35) (interval_join b36 (interval_join b37 b38)))))) (interval_join (interval_join (interval_join (interval_join (interval_join b39 b40) (interval_join b41 b42)) (interval_join (interval_join b43 b44) (interval_join b45 (interval_join b46 b47)))) (interval_join (interval_join (interval_join b48 b49) (interval_join b50 (interval_join b51 b52))) (interval_join (interval_join b53 b54) (interval_join b55 (interval_join b56 b57))))) (interval_join (interval_join (interval_join (interval_join b58 b59) (interval_join b60 (interval_join b61 b62))) (interval_join (interval_join b63 b64) (interval_join b65 (interval_join b66 b67)))) (interval_join (interval_join (interval_join b68 b69) (interval_join b70 (interval_join b71 b72))) (interval_join (interval_join b73 b74) (interval_join b75 (interval_join b76 b77))))))) (interval_join (interval_join (interval_join (interval_join (interval_join (interval_join b78 b79) (interval_join b80 b81)) (interval_join (interval_join b82 b83) (interval_join b84 (interval_join b85 b86)))) (interval_join (interval_join (interval_join b87 b88) (interval_join b89 (interval_join b90 b91))) (interval_join (interval_join b92 b93) (interval_join b94 (interval_join b95 b96))))) (interval_join (interval_join (interval_join (interval_join b97 b98) (interval_join b99 (interval_join b100 b101))) (interval_join (interval_join b102 b103) (interval_join b104 (interval_join b105 b106)))) (interval_join (interval_join (interval_join b107 b108) (interval_join b109 (interval_join b110 b111))) (interval_join (interval_join b112 b113) (interval_join b114 (interval_join b115 b116)))))) (interval_join (interval_join (interval_join (interval_join (interval_join b117 b118) (interval_join b119 b120)) (interval_join (interval_join b121 b122) (interval_join b123 (interval_join b124 b125)))) (interval_join (interval_join (interval_join b126 b127) (interval_join b128 (interval_join b129 b130))) (interval_join (interval_join b131 b132) (interval_join b133 (interval_join b134 b135))))) (interval_join (interval_join (interval_join (interval_join b136 b137) (interval_join b138 (interval_join b139 b140))) (interval_join (interval_join b141 b142) (interval_join b143 (interval_join b144 b145)))) (interval_join (interval_join (interval_join b146 b147) (interval_join b148 (interval_join b149 b150))) (interval_join (interval_join b151 b152) (interval_join b153 (interval_join b154 b155)))))))) (interval_join (interval_join (interval_join (interval_join (interval_join (interval_join (interval_join b156 b157) (interval_join b158 b159)) (interval_join (interval_join b160 b161) (interval_join b162 (interval_join b163 b164)))) (interval_join (interval_join (interval_join b165 b166) (interval_join b167 (interval_join b168 b169))) (interval_join (interval_join b170 b171) (interval_join b172 (interval_join b173 b174))))) (interval_join (interval_join (interval_join (interval_join b175 b176) (interval_join b177 (interval_join b178 b179))) (interval_join (interval_join b180 b181) (interval_join b182 (interval_join b183 b184)))) (interval_join (interval_join (interval_join b185 b186) (interval_join b187 (interval_join b188 b189))) (interval_join (interval_join b190 b191) (interval_join b192 (interval_join b193 b194)))))) (interval_join (interval_join (interval_join (interval_join (interval_join b195 b196) (interval_join b197 b198)) (interval_join (interval_join b199 b200) (interval_join b201 (interval_join b202 b203)))) (interval_join (interval_join (interval_join b204 b205) (interval_join b206 (interval_join b207 b208))) (interval_join (interval_join b209 b210) (interval_join b211 (interval_join b212 b213))))) (interval_join (interval_join (interval_join (interval_join b214 b215) (interval_join b216 (interval_join b217 b218))) (interval_join (interval_join b219 b220) (interval_join b221 (interval_join b222 b223)))) (interval_join (interval_join (interval_join b224 b225) (interval_join b226 (interval_join b227 b228))) (interval_join (interval_join b229 b230) (interval_join b231 (interval_join b232 b233))))))) (interval_join (interval_join (interval_join (interval_join (interval_join (interval_join b234 b235) (interval_join b236 b237)) (interval_join (interval_join b238 b239) (interval_join b240 (interval_join b241 b242)))) (interval_join (interval_join (interval_join b243 b244) (interval_join b245 (interval_join b246 b247))) (interval_join (interval_join b248 b249) (interval_join b250 (interval_join b251 b252))))) (interval_join (interval_join (interval_join (interval_join b253 b254) (interval_join b255 (interval_join b256 b257))) (interval_join (interval_join b258 b259) (interval_join b260 (interval_join b261 b262)))) (interval_join (interval_join (interval_join b263 b264) (interval_join b265 (interval_join b266 b267))) (interval_join (interval_join b268 b269) (interval_join b270 (interval_join b271 b272)))))) (interval_join (interval_join (interval_join (interval_join (interval_join b273 b274) (interval_join b275 (interval_join b276 b277))) (interval_join (interval_join b278 b279) (interval_join b280 (interval_join b281 b282)))) (interval_join (interval_join (interval_join b283 b284) (interval_join b285 (interval_join b286 b287))) (interval_join (interval_join b288 b289) (interval_join b290 (interval_join b291 b292))))) (interval_join (interval_join (interval_join (interval_join b293 b294) (interval_join b295 (interval_join b296 b297))) (interval_join (interval_join b298 b299) (interval_join b300 (interval_join b301 b302)))) (interval_join (interval_join (interval_join b303 b304) (interval_join b305 (interval_join b306 b307))) (interval_join (interval_join b308 b309) (interval_join b310 (interval_join b311 b312)))))))))

theorem four_cube_canonical_upper {code v fuel : Nat}
    (hc : canonical code) (ha : acyclic (outMask code)) (hv : v < 16) :
    CubePotential.stopped (outMask code) fuel v ≤ (1207:ℚ)/216 := by
  have hw := all_intervals code (Nat.zero_le _) hc.1 hc ha
  rcases hw with hp | hy
  · obtain ⟨p,hp⟩ := hp
    exact CubePotential.certified_upper hp fuel v hv
  · obtain ⟨w,hw⟩ := hy
    exact (cycle_disallows_acyclic hw ha).elim

#print axioms four_cube_canonical_upper

```

<!-- file: MoveSound.lean -->
```lean
import CanonicalMove
import MoveTables
import OutBits
import PotentialSound
import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Tactic.NormNum

noncomputable section
namespace CubeCoverage
open CubePotential

def pv (p v : Nat) : Nat := verticesOf[p]![v]!
def pk (p k : Nat) : Nat := axesOf[p]![k]!
def iv (p v : Nat) : Nat := invVerticesOf[p]![v]!
def ik (p k : Nat) : Nat := invAxesOf[p]![k]!

def rowspec (p v k : Nat) : Prop :=
  pv p v < 16 ∧ pk p k < 4 ∧ iv p v < 16 ∧ ik p k < 4 ∧
  iv p (pv p v) = v ∧ pv p (iv p v) = v ∧
  ik p (pk p k) = k ∧ pk p (ik p k) = k ∧
  (pv p v).testBit (pk p k) = v.testBit k ∧
  pv p (v ^^^ (1 <<< k)) = pv p v ^^^ (1 <<< pk p k) ∧
  edgeID v k ≤ 28 ∧ edgeID (pv p v) (pk p k) =
    (if edgeID v k = 28 then 28 else dest p (edgeID v k))

def specBool (p v k : Nat) : Bool :=
  pv p v < 16 && pk p k < 4 && iv p v < 16 && ik p k < 4 &&
  iv p (pv p v) == v && pv p (iv p v) == v &&
  ik p (pk p k) == k && pk p (ik p k) == k &&
  (pv p v).testBit (pk p k) == v.testBit k &&
  pv p (v ^^^ (1 <<< k)) == (pv p v ^^^ (1 <<< pk p k)) &&
  edgeID v k ≤ 28 && edgeID (pv p v) (pk p k) ==
    (if edgeID v k == 28 then 28 else dest p (edgeID v k))

theorem spec_from_bool {p v k : Nat} (h : specBool p v k = true) : rowspec p v k := by
  simp only [specBool,Bool.and_eq_true,decide_eq_true_eq,beq_iff_eq] at h
  rcases h with ⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨⟨a,b⟩,c⟩,d⟩,e⟩,f⟩,g⟩,h⟩,i⟩,j⟩,k'⟩,l⟩
  exact ⟨a,b,c,d,e,f,g,h,i,j,k',l⟩

def tableOK (p : Nat) : Bool :=
  (List.range 16).all (fun v => (List.range 4).all (specBool p v))

set_option maxRecDepth 20000
set_option maxHeartbeats 0

theorem tables_checked : (List.range 24).all tableOK = true := by decide +kernel

theorem get_spec {p v k : Nat} (hp : p<24) (hv : v<16) (hk : k<4) :
    rowspec p v k := by
  have ht := List.all_eq_true.mp tables_checked p (List.mem_range.mpr hp)
  exact spec_from_bool (List.all_eq_true.mp
    (List.all_eq_true.mp ht v (List.mem_range.mpr hv)) k (List.mem_range.mpr hk))

theorem pointsOut_move {p v k : Nat} (t : Nat) (hp : p<24) (hv : v<16) (hk : k<4) :
    pointsOut (transform t p) v k = pointsOut t (pv p v) (pk p k) := by
  obtain ⟨_,_,_,_,_,_,_,_,hbit,_,hbound,he⟩ := get_spec hp hv hk
  unfold pointsOut
  rw [hbit,he]
  by_cases h : edgeID v k=28
  · simp [h,edgeBit]
  · simp only [h,if_false]
    rw [transform_bit t p _ (by omega)]

theorem perm_axes_all : (List.range 24).all (fun p =>
    decide (List.Perm (([0,1,2,3] : List Nat).map (pk p)) [0,1,2,3])) = true := by
  decide +kernel

theorem perm_axes {p : Nat} (hp : p<24) :
    List.Perm (([0,1,2,3] : List Nat).map (pk p)) [0,1,2,3] :=
  of_decide_eq_true (List.all_eq_true.mp perm_axes_all p (List.mem_range.mpr hp))

theorem bit_axes {k : Nat} : k ∈ ([0,1,2,3] : List Nat) ↔ k<4 := by
  simp
  omega

theorem outs_via_points {t v : Nat} (hv : v<16) :
    outs (outMask t) v = (([0,1,2,3] : List Nat).filter (pointsOut t v)).map
      (fun k => v ^^^ (1 <<< k)) := by
  unfold outs
  congr 1
  apply List.filter_congr
  intro k hk
  exact nib_test hv (bit_axes.mp hk)

theorem outs_permuted {p v : Nat} (t : Nat) (hp : p<24) (hv : v<16) :
    List.Perm ((outs (outMask (transform t p)) v).map (pv p)) (outs (outMask t) (pv p v)) := by
  have hvp := (get_spec hp hv (show 0<4 by decide)).1
  rw [outs_via_points hv,outs_via_points hvp,List.map_map]
  have hs : (([0,1,2,3] : List Nat).filter (pointsOut (transform t p) v)).map
       (pv p ∘ fun k => v ^^^ (1 <<< k)) =
       ((([0,1,2,3] : List Nat).map (pk p)).filter (pointsOut t (pv p v))).map
       (fun k => pv p v ^^^ (1 <<< k)) := by
    rw [List.filter_map,List.map_map]
    have he : ([0,1,2,3] : List Nat).filter (pointsOut (transform t p) v) =
        ([0,1,2,3] : List Nat).filter ((pointsOut t (pv p v)) ∘ pk p) := by
      apply List.filter_congr
      intro k hk
      exact pointsOut_move t hp hv (bit_axes.mp hk)
    rw [he]
    apply List.map_congr_left
    intro k hk
    have hk' := bit_axes.mp (List.mem_filter.mp hk).1
    exact (get_spec hp hv hk').2.2.2.2.2.2.2.2.2.1
  rw [hs]
  exact ((perm_axes hp).filter _).map _

end CubeCoverage
```

<!-- file: MoveTables.lean -->
```lean
import PrefixCheck
namespace CubeCoverage
def verticesOf : Array (Array Nat) := #[#[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],#[0, 1, 2, 3, 8, 9, 10, 11, 4, 5, 6, 7, 12, 13, 14, 15],#[0, 1, 4, 5, 2, 3, 6, 7, 8, 9, 12, 13, 10, 11, 14, 15],#[0, 1, 4, 5, 8, 9, 12, 13, 2, 3, 6, 7, 10, 11, 14, 15],#[0, 1, 8, 9, 2, 3, 10, 11, 4, 5, 12, 13, 6, 7, 14, 15],#[0, 1, 8, 9, 4, 5, 12, 13, 2, 3, 10, 11, 6, 7, 14, 15],#[0, 2, 1, 3, 4, 6, 5, 7, 8, 10, 9, 11, 12, 14, 13, 15],#[0, 2, 1, 3, 8, 10, 9, 11, 4, 6, 5, 7, 12, 14, 13, 15],#[0, 2, 4, 6, 1, 3, 5, 7, 8, 10, 12, 14, 9, 11, 13, 15],#[0, 2, 4, 6, 8, 10, 12, 14, 1, 3, 5, 7, 9, 11, 13, 15],#[0, 2, 8, 10, 1, 3, 9, 11, 4, 6, 12, 14, 5, 7, 13, 15],#[0, 2, 8, 10, 4, 6, 12, 14, 1, 3, 9, 11, 5, 7, 13, 15],#[0, 4, 1, 5, 2, 6, 3, 7, 8, 12, 9, 13, 10, 14, 11, 15],#[0, 4, 1, 5, 8, 12, 9, 13, 2, 6, 3, 7, 10, 14, 11, 15],#[0, 4, 2, 6, 1, 5, 3, 7, 8, 12, 10, 14, 9, 13, 11, 15],#[0, 4, 2, 6, 8, 12, 10, 14, 1, 5, 3, 7, 9, 13, 11, 15],#[0, 4, 8, 12, 1, 5, 9, 13, 2, 6, 10, 14, 3, 7, 11, 15],#[0, 4, 8, 12, 2, 6, 10, 14, 1, 5, 9, 13, 3, 7, 11, 15],#[0, 8, 1, 9, 2, 10, 3, 11, 4, 12, 5, 13, 6, 14, 7, 15],#[0, 8, 1, 9, 4, 12, 5, 13, 2, 10, 3, 11, 6, 14, 7, 15],#[0, 8, 2, 10, 1, 9, 3, 11, 4, 12, 6, 14, 5, 13, 7, 15],#[0, 8, 2, 10, 4, 12, 6, 14, 1, 9, 3, 11, 5, 13, 7, 15],#[0, 8, 4, 12, 1, 9, 5, 13, 2, 10, 6, 14, 3, 11, 7, 15],#[0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15]]
def axesOf : Array (Array Nat) := #[#[0, 1, 2, 3],#[0, 1, 3, 2],#[0, 2, 1, 3],#[0, 2, 3, 1],#[0, 3, 1, 2],#[0, 3, 2, 1],#[1, 0, 2, 3],#[1, 0, 3, 2],#[1, 2, 0, 3],#[1, 2, 3, 0],#[1, 3, 0, 2],#[1, 3, 2, 0],#[2, 0, 1, 3],#[2, 0, 3, 1],#[2, 1, 0, 3],#[2, 1, 3, 0],#[2, 3, 0, 1],#[2, 3, 1, 0],#[3, 0, 1, 2],#[3, 0, 2, 1],#[3, 1, 0, 2],#[3, 1, 2, 0],#[3, 2, 0, 1],#[3, 2, 1, 0]]
def invVerticesOf : Array (Array Nat) := #[#[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15],#[0, 1, 2, 3, 8, 9, 10, 11, 4, 5, 6, 7, 12, 13, 14, 15],#[0, 1, 4, 5, 2, 3, 6, 7, 8, 9, 12, 13, 10, 11, 14, 15],#[0, 1, 8, 9, 2, 3, 10, 11, 4, 5, 12, 13, 6, 7, 14, 15],#[0, 1, 4, 5, 8, 9, 12, 13, 2, 3, 6, 7, 10, 11, 14, 15],#[0, 1, 8, 9, 4, 5, 12, 13, 2, 3, 10, 11, 6, 7, 14, 15],#[0, 2, 1, 3, 4, 6, 5, 7, 8, 10, 9, 11, 12, 14, 13, 15],#[0, 2, 1, 3, 8, 10, 9, 11, 4, 6, 5, 7, 12, 14, 13, 15],#[0, 4, 1, 5, 2, 6, 3, 7, 8, 12, 9, 13, 10, 14, 11, 15],#[0, 8, 1, 9, 2, 10, 3, 11, 4, 12, 5, 13, 6, 14, 7, 15],#[0, 4, 1, 5, 8, 12, 9, 13, 2, 6, 3, 7, 10, 14, 11, 15],#[0, 8, 1, 9, 4, 12, 5, 13, 2, 10, 3, 11, 6, 14, 7, 15],#[0, 2, 4, 6, 1, 3, 5, 7, 8, 10, 12, 14, 9, 11, 13, 15],#[0, 2, 8, 10, 1, 3, 9, 11, 4, 6, 12, 14, 5, 7, 13, 15],#[0, 4, 2, 6, 1, 5, 3, 7, 8, 12, 10, 14, 9, 13, 11, 15],#[0, 8, 2, 10, 1, 9, 3, 11, 4, 12, 6, 14, 5, 13, 7, 15],#[0, 4, 8, 12, 1, 5, 9, 13, 2, 6, 10, 14, 3, 7, 11, 15],#[0, 8, 4, 12, 1, 9, 5, 13, 2, 10, 6, 14, 3, 11, 7, 15],#[0, 2, 4, 6, 8, 10, 12, 14, 1, 3, 5, 7, 9, 11, 13, 15],#[0, 2, 8, 10, 4, 6, 12, 14, 1, 3, 9, 11, 5, 7, 13, 15],#[0, 4, 2, 6, 8, 12, 10, 14, 1, 5, 3, 7, 9, 13, 11, 15],#[0, 8, 2, 10, 4, 12, 6, 14, 1, 9, 3, 11, 5, 13, 7, 15],#[0, 4, 8, 12, 2, 6, 10, 14, 1, 5, 9, 13, 3, 7, 11, 15],#[0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15]]
def invAxesOf : Array (Array Nat) := #[#[0, 1, 2, 3],#[0, 1, 3, 2],#[0, 2, 1, 3],#[0, 3, 1, 2],#[0, 2, 3, 1],#[0, 3, 2, 1],#[1, 0, 2, 3],#[1, 0, 3, 2],#[2, 0, 1, 3],#[3, 0, 1, 2],#[2, 0, 3, 1],#[3, 0, 2, 1],#[1, 2, 0, 3],#[1, 3, 0, 2],#[2, 1, 0, 3],#[3, 1, 0, 2],#[2, 3, 0, 1],#[3, 2, 0, 1],#[1, 2, 3, 0],#[1, 3, 2, 0],#[2, 1, 3, 0],#[3, 1, 2, 0],#[2, 3, 1, 0],#[3, 2, 1, 0]]
end CubeCoverage
```

<!-- file: OutBits.lean -->
```lean
import CoverageSound
import PotentialSound
import Mathlib.Tactic.NormNum

noncomputable section
namespace CubeCoverage

theorem fold_step_bit (l : List Nat) (c v j a : Nat) :
    ((l.foldl (fun q k => if pointsOut c v k then q ||| (1 <<< (4*v+k)) else q) a).testBit j) =
      (a.testBit j || l.any fun k => pointsOut c v k && ((4*v+k)==j)) := by
  induction l generalizing a with
  | nil => simp
  | cons k l ih =>
    simp only [List.foldl_cons,List.any_cons]
    split
    · rename_i h
      rw [ih,Nat.testBit_or,Nat.shiftLeft_eq,Nat.one_mul,Nat.testBit_two_pow]
      by_cases e : 4*v+k=j
      · simp [h,e]
      · have eF : (4*v+k == j)=false := Bool.eq_false_iff.mpr (fun q => e (beq_iff_eq.mp q))
        simp [h,e,eF]
    · rename_i h
      simp [ih,h]

theorem outer_fold_bit (l : List Nat) (c j a : Nat) :
    ((l.foldl (fun p v => ([0,1,2,3] : List Nat).foldl
      (fun q k => if pointsOut c v k then q ||| (1 <<< (4*v+k)) else q) p) a).testBit j) =
    (a.testBit j || l.any fun v => ([0,1,2,3] : List Nat).any fun k =>
      pointsOut c v k && ((4*v+k)==j)) := by
  induction l generalizing a with
  | nil => simp
  | cons v l ih =>
    rw [List.foldl_cons,List.any_cons,ih,fold_step_bit]
    simp [Bool.or_assoc]

theorem outMask_testBit {c v k : Nat} (hv : v<16) (hk : k<4) :
    (outMask c).testBit (4*v+k) = pointsOut c v k := by
  unfold outMask
  rw [outer_fold_bit]
  simp only [Nat.zero_testBit,Bool.false_or]
  apply Bool.eq_iff_iff.mpr
  simp only [List.any_eq_true,Bool.and_eq_true,beq_iff_eq,List.mem_range]
  constructor
  · rintro ⟨w,hw,d,hd,hh,he⟩
    have hd4 : d<4 := by simp at hd; omega
    have hw' : w=v := by omega
    have hd' : d=k := by omega
    simpa [hw',hd'] using hh
  · intro h
    refine ⟨v,hv,k,?_,h,rfl⟩
    have hcases : k=0 ∨ k=1 ∨ k=2 ∨ k=3 := by omega
    rcases hcases with (rfl|rfl|rfl|rfl) <;> simp

theorem nib_test {c v k : Nat} (hv : v<16) (hk : k<4) :
    (CubePotential.nib (outMask c) v).testBit k = pointsOut c v k := by
  unfold CubePotential.nib
  rw [Nat.testBit_and,Nat.testBit_shiftRight,outMask_testBit hv hk]
  have h : (15:Nat).testBit k = true := by
    rw [show (15:Nat)=2^4-1 by decide, Nat.testBit_two_pow_sub_one]
    exact decide_eq_true hk
  simp [h]

end CubeCoverage
```

<!-- file: PotentialCheck.lean -->
```lean
import Init.Data.Rat.Basic
noncomputable section
namespace CubePotential
def nib (p v : Nat) : Nat := (p >>> (4*v)) &&& 15
def pot (p v : Nat) : Nat := (p >>> (11*v)) &&& 2047
def addTerm (m p v d : Nat) (k s : Nat) : Nat × Nat :=
  if m.testBit d then (k+1,s+pot p (v ^^^ (1 <<< d))) else (k,s)
def rowOK (o p v : Nat) : Bool :=
  let m := nib o v
  let (k0,s0) := addTerm m p v 0 0 0
  let (k1,s1) := addTerm m p v 1 k0 s0
  let (k2,s2) := addTerm m p v 2 k1 s1
  let (k,s) := addTerm m p v 3 k2 s2
  let pv := pot p v
  pv ≤ 1207 && (k == 0 || 216*k+s ≤ k*pv)
def verify (o p : Nat) : Bool :=
  (List.range 16).all fun v => rowOK o p v
set_option maxRecDepth 80000
set_option maxHeartbeats 0
end CubePotential
```

<!-- file: PotentialSound.lean -->
```lean
import PotentialCheck
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum

noncomputable section
namespace CubePotential

def outs (o v : Nat) : List Nat :=
  ([0,1,2,3].filter fun d=> (nib o v).testBit d).map fun d=> v ^^^ (1 <<< d)

def stopped (o : Nat) : Nat → Nat → ℚ
  | 0, _ => 0
  | t+1, v =>
    let ns := outs o v
    if ns = [] then 0 else 1 + (ns.map (stopped o t)).sum/(ns.length : ℚ)

theorem outs_lt {o v w : Nat} (hv : v < 16) (hw : w ∈ outs o v) : w < 16 := by
  rcases List.mem_map.mp hw with ⟨d, hd, rfl⟩
  have hx : d=0 ∨ d=1 ∨ d=2 ∨ d=3 := by
    simpa using (List.mem_filter.mp hd).1
  rcases hx with (rfl|rfl|rfl|rfl) <;>
    exact Nat.xor_lt_two_pow (n:=4) hv (by decide)

theorem row_sound {o p v : Nat} (h : rowOK o p v = true) :
    pot p v ≤ 1207 ∧ (216*(outs o v).length + ((outs o v).map (pot p)).sum ≤
      (outs o v).length * pot p v) := by
  cases b0 : (nib o v).testBit 0 <;> cases b1 : (nib o v).testBit 1 <;>
  cases b2 : (nib o v).testBit 2 <;> cases b3 : (nib o v).testBit 3 <;>
    simp [rowOK, addTerm, outs, b0, b1, b2, b3] at h ⊢ <;>
    omega

theorem sum_scaled (p : Nat) (f : Nat → ℚ) (l : List Nat)
    (h : ∀ v ∈ l, 216*f v ≤ (pot p v : ℚ)) :
    216*(l.map f).sum ≤ (l.map fun v => (pot p v : ℚ)).sum := by
  induction l with
  | nil => simp
  | cons v l ih =>
    have hv := h v List.mem_cons_self
    have hl := ih (fun w hw => h w (List.mem_cons_of_mem _ hw))
    simp only [List.map_cons,List.sum_cons]
    linarith

theorem cast_sum_pot (p : Nat) (l : List Nat) :
    (((l.map (pot p)).sum : Nat) : ℚ) = (l.map fun v => (pot p v : ℚ)).sum := by
  induction l with
  | nil => simp
  | cons v l ih => simp [ih]

theorem certified_potential_bounds_stopped {o p : Nat} (h : verify o p = true)
    (t v : Nat) (hv : v < 16) : 216 * stopped o t v ≤ (pot p v : ℚ) := by
  induction t generalizing v with
  | zero =>
    simp only [stopped,mul_zero]
    exact Nat.cast_nonneg _
  | succ t ih =>
    let ns := outs o v
    by_cases e : ns=[]
    · simp [stopped, ← show ns = outs o v from rfl,e]
    · have hp := row_sound (List.all_eq_true.mp h v (List.mem_range.mpr hv))
      have hpp : (216 : ℚ)*(ns.length : ℚ)+(ns.map fun w => (pot p w : ℚ)).sum ≤
          (ns.length : ℚ)*(pot p v : ℚ) := by
        rw [← cast_sum_pot]
        exact_mod_cast hp.2
      have hs := sum_scaled p (stopped o t) ns (fun w hw => ih w (outs_lt hv hw))
      have hd : (0 : ℚ) < (ns.length : ℚ) := by
        exact_mod_cast List.length_pos_iff.mpr e
      simp only [stopped, ← show ns = outs o v from rfl, if_neg e]
      calc
        216*(1+(ns.map (stopped o t)).sum/(ns.length:ℚ)) =
            (216*(ns.length:ℚ)+216*(ns.map (stopped o t)).sum)/(ns.length:ℚ) := by
                field_simp <;> ring
        _ ≤ (pot p v : ℚ) := (div_le_iff₀ hd).2 (by linarith)

theorem certified_upper {o p : Nat} (h : verify o p = true)
    (t v : Nat) (hv : v < 16) : stopped o t v ≤ (1207:ℚ)/216 := by
  have hm := (row_sound (List.all_eq_true.mp h v (List.mem_range.mpr hv))).1
  have hh : (pot p v : ℚ) ≤ 1207 := by exact_mod_cast hm
  exact (le_div_iff₀ (by norm_num)).2 (by
    rw [mul_comm]; exact (certified_potential_bounds_stopped h t v hv).trans hh)

#print axioms certified_upper
end CubePotential
```

<!-- file: PrefixCheck.lean -->
```lean
import PotentialCheck
import PrefixTables

noncomputable section
namespace CubeCoverage

def edgeID (v k : Nat) := edgeTable[v]![k]!
def edgeBit (code i : Nat) : Bool := i < 28 && code.testBit (27-i)
def pointsOut (code v k : Nat) : Bool := edgeBit code (edgeID v k) != v.testBit k
def known (depth v k : Nat) : Bool :=
  let i := edgeID v k
  i == 28 || i < depth

def rejectPair (code depth u v : Nat) : Bool :=
  u != v && ([0,1,2,3] : List Nat).all (fun k =>
    if u.testBit k==v.testBit k then true
    else known depth u k && known depth v k && (pointsOut code u k == pointsOut code v k))

def lexBad (code depth : Nat) : Nat → List Nat → Bool
 | _, [] => false
 | i, j::js =>
   if i==j then lexBad code depth (i+1) js
   else if i<depth && j<depth then
     if edgeBit code i == edgeBit code j then lexBad code depth (i+1) js
     else edgeBit code i
   else false

def rejectSym (code depth perm : Nat) : Bool :=
  lexBad code depth 0 perms[perm]!

def outMask (code : Nat) : Nat :=
  (List.range 16).foldl (fun p v =>
    ([0,1,2,3] : List Nat).foldl (fun q k =>
      if pointsOut code v k then q ||| (1 <<< (4*v+k)) else q) p) 0

def cycEdge (o u v : Nat) : Bool :=
  ([0,1,2,3] : List Nat).any (fun k =>
    (u ^^^ (1 <<< k)) == v && (CubePotential.nib o u).testBit k)

def cycleOK (o data : Nat) : Bool :=
  let len := data >>> 68
  let v := fun i => CubePotential.nib data i
  2 ≤ len && len ≤ 17 && v 0 == v (len-1) &&
    (List.range (len-1)).all (fun i => cycEdge o (v i) (v (i+1)))

abbrev Record := Nat × Nat × Nat × Nat

def width (d : Nat) : Nat := 1 <<< (28-d)

def entry (start : Nat) : Record → Bool
 | (d,k,a,b) =>
    d ≤ 28 && start % width d == 0 &&
    (if k==0 then rejectPair start d (a/16) (a%16)
     else if k==1 then rejectSym start d a
     else if k==2 then d==28 && outMask start==a && CubePotential.verify a b
     else if k==3 then d==28 && outMask start==a && cycleOK a b
     else false)

def checkedBlock (last : Nat) : Nat → List Record → Bool
 | start, [] => start == last
 | start, e::es => entry start e && checkedBlock last (start+width e.1) es

end CubeCoverage
```

<!-- file: SymmetryTransport.lean -->
```lean
import PotentialSound
import Mathlib.Algebra.BigOperators.Group.List.Basic

noncomputable section
namespace CubePotential

theorem expectation_invariant_under_renaming (o o' : Nat) (rename : Nat → Nat)
    (fits : ∀ v < 16, rename v <16)
    (adj : ∀ v < 16, List.Perm ((outs o v).map rename) (outs o' (rename v))) :
    ∀ fuel v : Nat, v <16 → stopped o fuel v = stopped o' fuel (rename v) := by
  intro fuel
  induction fuel with
  | zero => intro v hv; rfl
  | succ t ih =>
    intro v hv
    let l := outs o v
    let r := outs o' (rename v)
    have hp : List.Perm (l.map rename) r := adj v hv
    have hl : l.length = r.length := by simpa [l,r] using hp.length_eq
    have hz : (l = []) ↔ (r = []) := by
      rw [←List.length_eq_zero_iff,←List.length_eq_zero_iff,hl]
    have hs : (l.map (stopped o t)).sum = (r.map (stopped o' t)).sum := by
      calc
        _ = (l.map fun a => stopped o' t (rename a)).sum := by
          congr 1
          exact List.map_congr_left (fun a ha => ih a (outs_lt hv ha))
        _ = (r.map (stopped o' t)).sum := by
          have hpp := (hp.map (stopped o' t)).sum_eq
          simpa [List.map_map,Function.comp_def] using hpp
    change (if l=[] then 0 else 1+(l.map (stopped o t)).sum/(l.length:ℚ)) =
      (if r=[] then 0 else 1+(r.map (stopped o' t)).sum/(r.length:ℚ))
    simp [hz,hl,hs]

#print axioms expectation_invariant_under_renaming

end CubePotential
```

<!-- file: check.sh -->
```bash
#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
c++ -std=c++20 -O2 segments.cc -o segments
./segments
python3 generate.py
export LEAN_PATH="$(pwd)${LEAN_PATH:+:$LEAN_PATH}"
compile() { lake env lean -o "${1%.lean}.olean" "$1"; }
for name in PotentialCheck PrefixTables PrefixCheck PotentialSound CoverageSound CanonicalMove MoveTables OutBits MoveSound SymmetryTransport; do
  compile "$name.lean"
done
for shard in Prefix[0-9][0-9][0-9].lean; do compile "$shard"; done
for name in Main Finish Faces Encode; do compile "$name.lean"; done
lake env lean Benchmark.lean
```

<!-- file: generate.py -->
```python
from pathlib import Path
from itertools import permutations

def potential(o):
 vals={}
 active=set()
 def walk(v):
  if v in active: raise ValueError("cycle")
  if v in vals: return vals[v]
  active.add(v)
  ns=[walk(v^(1<<k)) for k in range(4) if (o>>(4*v+k))&1]
  k=len(ns)
  vals[v]=216+(sum(ns)+k-1)//k if k else 0
  active.remove(v)
  return vals[v]
 try:
  for v in range(16): walk(v)
 except ValueError:
  return None
 assert max(vals.values()) <= 1207
 return sum(val<<(11*v) for v,val in vals.items())


def find_cycle(o):
 def search(v,seen,path):
  if v in path:
   return path[path.index(v):]+[v]
  if v in seen:return None
  path=path+[v]
  for k in range(4):
   if (o>>(4*v))>>k&1:
    a=search(v^(1<<k),seen,path)
    if a:return a
  seen.add(v)
 seen=set()
 for v in range(16):
  r=search(v,seen,[])
  if r:return r
 raise AssertionError(o)

rows=[];u=0
for l in Path('segments-raw.tsv').read_text().splitlines():
 p,d,k,x=map(int,l.split()); width=1<<(28-d)
 assert p*width==u
 if k<2: rows.append((d,k,x,0))
 elif (pot := potential(x)) is not None: rows.append((d,2,x,pot))
 else:
  cyc=find_cycle(x)
  rows.append((d,3,x,sum(v<<(4*i) for i,v in enumerate(cyc))+(len(cyc)<<68)))
 u+=width
assert u==1<<28 and len(rows)==46807
with open('segments.tsv','w') as f:
 for row in rows: print(*row,file=f)
vs=[];eid=[[0]*4 for _ in range(16)]
for v in range(16):
 for d in range(3,-1,-1):
  if not (v>>d&1):
   if v==0:eid[v][d]=28
   else:
    eid[v][d]=len(vs);vs.append((v,d))
  else: eid[v][d]=eid[v^(1<<d)][d]
ps=[]
for s in permutations(range(4)):
 def vperm(v):return sum(1<<s[i] for i in range(4) if v>>i&1)
 ps.append([eid[vperm(v)][s[d]] for v,d in vs])
text='def edgeTable : Array (Array Nat) := #['+','.join('#'+str(r) for r in eid)+']\n'
text+='def perms : Array (List Nat) := #'+str(ps)+'\n'
text+='def positions : List Nat := List.range 28\n'
Path("PrefixTables.lean").write_text("namespace CubeCoverage\n"+text+"end CubeCoverage\n")

starts=[0]
for d,*_ in rows:
 starts.append(starts[-1]+(1<<(28-d)))
assert starts[-1]==1<<28
for i,j in enumerate(range(0,len(rows),150)):
 k=min(len(rows),j+150)
 f=Path(f'Prefix{i:03}.lean')
 f.write_text('import PrefixCheck\nopen CubeCoverage\nset_option maxRecDepth 80000\nset_option maxHeartbeats 0\n'
     +f'def rows_{i} : List Record := {rows[j:k]}\n'
     +f'theorem prefix_checked_{i} : checkedBlock {starts[k]} {starts[j]} rows_{i} = true := by decide +kernel\n#print axioms prefix_checked_{i}\n')
```

<!-- file: segments.cc -->
```cpp
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <fstream>
#include <utility>
#include <vector>
using U=std::uint64_t;
using B=std::uint32_t;
std::array<std::array<int,4>,16> eid{};
std::vector<std::pair<int,int>> vars;
struct Term {int i,j; bool sign;};
std::array<std::vector<std::pair<int,std::vector<Term>>>,29> finish;
std::vector<std::vector<int>> perms;
std::vector<U> valid;
U bad_pair=0,bad_sym=0;
std::array<unsigned,29> counts{};
std::ofstream frontier("frontier.txt"), clusters("clusters.tsv");
bool get(B m,int i){return i>=0 && (m>>i&1);}
int badPermutation(B bits,int length) {
  for (unsigned k=0;k<perms.size();++k) { auto const& a=perms[k];
    for(int i=0;i<28;++i) {
      int j=a[i]; if(i==j)continue;
      if(i>=length||j>=length)break;
      if(get(bits,i)!=get(bits,j)){
        if(get(bits,i)) return k;
        break;
      }
    }
  }
  return -1;
}
std::ofstream leaves("segments-raw.tsv");
void dfs(B m,int length, B r) {
  for(auto const& [i,clause]:finish[length]){
    bool any=false;
    for(auto t:clause) any|=(get(m,t.i)^get(m,t.j)^t.sign);
    if(!any){++bad_pair;leaves<<r<<( " ")<<length<<" 0 "<<i<<"\n";return;}
  }
  if(int k=badPermutation(m,length);k>=0){++bad_sym;leaves<<r<<" "<<length<<" 1 "<<k<<"\n";return;}
  ++counts[length];
  if(length==10)frontier<<m<<"\n";
  if(length==28){
    U out=0;
    for(int v=0;v<16;++v)for(int k=0;k<4;++k)
     if(get(m,eid[v^(v&(1<<k))][k])^bool(v&(1<<k)))out|=U(1)<<(4*v+k);
    valid.push_back(out);leaves<<r<<" "<<length<<" 2 "<<out<<"\n";clusters<< (m&1023u)<<" "<< m<<" "<<out<<"\n";
    return;
  }
  dfs(m,length+1,r*2);dfs(m|B(1)<<length,length+1,r*2+1);
}
int main() {
  for(int v=0;v<16;++v) for(int k=3;k>=0;--k)if(!(v&(1<<k))){
    if(v==0)eid[v][k]=-1;
    else {eid[v][k]=vars.size(); vars.push_back({v,k});}
  }
  for(int v=0;v<16;++v)for(int u=0;u<v;++u){
    int dif=u^v;
    if((dif&(dif-1))==0)continue;
    std::vector<Term> ts;
    int last=-1;
    for(int k=0;k<4;++k) if(dif&(1<<k)){
      int i=eid[u^(u&(1<<k))][k], j=eid[v^(v&(1<<k))][k];
      ts.push_back({i,j,true});last=std::max(last,std::max(i,j));
    }
    finish[last+1].push_back({16*u+v,ts});
  }
  std::array<int,4> p{0,1,2,3};
  do {
    auto map=[&](int v){int w=0;for(int k=0;k<4;++k)if(v&(1<<k))w|=1<<p[k];return w;};
    std::vector<int> q;
    for(auto [v,k]:vars)q.push_back(eid[map(v)][p[k]]);
    perms.push_back(q);
  }while(std::next_permutation(p.begin(),p.end()));
  dfs(0,0,0);
}
```
