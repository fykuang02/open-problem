import Std

/- Deterministic island estimate for PC-91522. Sites are integers, and a true
   value denotes a one. No probabilistic or simulation inputs are used here. -/
namespace GklFront

def step (x : Int → Prop) (i : Int) : Prop :=
  (x i ∧ (x (i+1) ∨ x (i+3))) ∨ (¬ x i ∧ x (i-1) ∧ x (i-3))

def mark (x : Int → Prop) (i : Int) : Prop :=
  (x i ∧ x (i+1)) ∨ (x (i-1) ∧ ¬ x i ∧ ¬ x (i+1) ∧ x (i+2))

def evolve (x : Int → Prop) : Nat → Int → Prop
  | 0 => x
  | n+1 => step (evolve x n)

/-- An old one that survives witnesses a mark within two sites. -/
theorem survives (x : Int → Prop) (i : Int) (hi : x i) (hn : step x i) :
    ∃ j, i ≤ j ∧ j ≤ i+2 ∧ mark x j := by
  by_cases h : x (i+1)
  · exact ⟨i, by omega, by omega, Or.inl ⟨hi,h⟩⟩
  have h3 : x (i+3) := by
    rcases hn with ⟨_,hh⟩ | ⟨ha,_⟩
    · exact hh.resolve_left h
    · exact False.elim (ha hi)
  by_cases h2 : x (i+2)
  · refine ⟨i+2, by omega, by omega, Or.inl ⟨h2, ?_⟩⟩
    rwa [show i+2+1=i+3 by omega]
  · refine ⟨i+1, by omega, by omega, Or.inr ⟨?_,h,?_,?_⟩⟩
    · rwa [show i+1-1=i by omega]
    · rwa [show i+1+1=i+2 by omega]
    · rwa [show i+1+2=i+3 by omega]

/-- Every new mark can be traced strictly to the right in one step. -/
theorem predecessor (x : Int → Prop) (k : Int) (hm : mark (step x) k) :
    ∃ j, k+1 ≤ j ∧ j ≤ k+4 ∧ mark x j := by
  rcases hm with ⟨h0,h1⟩ | ⟨hl,h0,_,hr⟩
  · by_cases h : x (k+1)
    · obtain ⟨j,a,b,c⟩ := survives x (k+1) h h1
      exact ⟨j, a, by omega,c⟩
    · have hk : x k := by
        rcases h1 with ⟨hh,_⟩ | ⟨_,hh,_⟩
        · exact False.elim (h hh)
        · rwa [show k+1-1=k by omega] at hh
      obtain ⟨j,a,b,c⟩ := survives x k hk h0
      have ne : k ≠ j := by
        intro eq
        subst j
        rcases c with ⟨_,hh⟩ | ⟨_,hh,_⟩
        · exact h hh
        · exact hh hk
      exact ⟨j,by omega,by omega,c⟩
  · have h : x (k+2) := by
      rcases hr with ⟨h,_⟩ | ⟨h,hp,hq⟩
      · exact h
      · rw [show k+2-3=k-1 by omega] at hq
        rw [show k+2-1=k+1 by omega] at hp
        have hk : x k := by
          rcases hl with ⟨_,hh⟩ | ⟨hf,_⟩
          · rw [show k-1+1=k by omega, show k-1+3=k+2 by omega] at hh
            exact hh.resolve_right h
          · exact False.elim (hf hq)
        exact False.elim (h0 (Or.inl ⟨hk,Or.inl hp⟩))
    obtain ⟨j,a,b,c⟩ := survives x (k+2) h hr
    exact ⟨j,by omega,by omega,c⟩

theorem retreat (x : Int → Prop) (R : Int) (h : ∀ i, x i → i ≤ R) (t : Nat)
    (k : Int) (hm : mark (evolve x t) k) : k + t < R := by
  induction t generalizing k with
  | zero =>
    change mark x k at hm
    rcases hm with ⟨_,z⟩ | ⟨_,_,_,z⟩
    · have := h _ z
      omega
    · have := h _ z
      omega
  | succ t ih =>
    obtain ⟨j,a,_,c⟩ := predecessor (evolve x t) k hm
    have := ih j c
    omega

theorem cone (x : Int → Prop) (L R : Int) (h : ∀ i, x i → L ≤ i ∧ i ≤ R)
    (t : Nat) (i : Int) (hi : evolve x t i) : L ≤ i ∧ i ≤ R+t := by
  induction t generalizing i with
  | zero => simpa using h i hi
  | succ t ih =>
    change step (evolve x t) i at hi
    rcases hi with ⟨a,_⟩ | ⟨_,b,_⟩
    · have := ih i a
      omega
    · have := ih _ b
      omega

/-- For width w=R-L+1 this gives t-(i-L)/3 ≤ w-1 at every occupied site. -/
theorem front (x : Int → Prop) (L R : Int) (hne : L ≤ R)
    (h : ∀ i, x i → L ≤ i ∧ i ≤ R) (t : Nat) (i : Int) (hi : evolve x t i) :
    3*((t:Int) - (R-L)) ≤ i-L := by
  induction t generalizing i with
  | zero =>
    have := cone x L R h 0 i hi
    omega
  | succ t ih =>
    have basic := cone x L R h (t+1) i hi
    change step (evolve x t) i at hi
    by_cases hold : evolve x t i
    · obtain ⟨j,a,_,c⟩ := survives (evolve x t) i hold hi
      have := retreat x R (fun z hz => (h z hz).2) t j c
      omega
    · rcases hi with ⟨z,_⟩ | ⟨_,_,z⟩
      · contradiction
      · have := ih _ z
        omega

theorem extinct (x : Int → Prop) (L R : Int) (hne : L ≤ R)
    (h : ∀ i, x i → L ≤ i ∧ i ≤ R) (t : Nat) (ht : 2*(R-L) < (t:Int)) :
    ∀ i, ¬ evolve x t i := by
  intro i hi
  have := cone x L R h t i hi
  have := front x L R hne h t i hi
  omega

#print axioms survives
#print axioms predecessor
#print axioms retreat
#print axioms cone
#print axioms front
#print axioms extinct
end GklFront
