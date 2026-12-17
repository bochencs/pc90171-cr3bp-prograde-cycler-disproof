import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Order.Compact
import Mathlib.Topology.Order.IsLUB
import Mathlib.Topology.Algebra.Ring.Real

/-!
Topological step for PC-90171. The ambient Hausdorff space can be the
space of initial triples. The hypotheses about the shooting curve and
the Jacobi constant are inputs to these lemmas.
-/
open Set

namespace PC90171

variable {X : Type*} [TopologicalSpace X] [T2Space X]
variable {A : Set X} {a b : ℝ} {γ : ℝ → X} {C : X → ℝ}

/-- A continuous arc with excluded endpoints and a local parametrization
of all nearby points of A at every interior point is a whole component. -/
theorem arc_component
    (hc : ContinuousOn γ (Icc a b))
    (hadm : γ '' Ioo a b ⊆ A)
    (ha : γ a ∉ A) (hb : γ b ∉ A)
    (hloc : ∀ t ∈ Ioo a b, ∃ U : Set X, IsOpen U ∧ γ t ∈ U ∧ U ∩ A ⊆ γ '' Ioo a b)
    {s : ℝ} (hs : s ∈ Ioo a b) :
    connectedComponentIn A (γ s) = γ '' Ioo a b := by
  let J := γ '' Ioo a b
  let K := γ '' Icc a b
  let D := connectedComponentIn A (γ s)
  have hsJ : γ s ∈ J := mem_image_of_mem γ hs
  have hsA : γ s ∈ A := hadm hsJ
  have hJK : J ⊆ K := image_mono Ioo_subset_Icc_self
  have hKA : K ∩ A ⊆ J := by
    rintro x ⟨⟨t, ht, rfl⟩, hx⟩
    have hat : a < t := lt_of_le_of_ne ht.1 (fun h => ha (h.symm ▸ hx))
    have htb : t < b := lt_of_le_of_ne ht.2 (fun h => hb (h ▸ hx))
    exact mem_image_of_mem γ ⟨hat, htb⟩
  have hK : IsClosed K := (isCompact_Icc.image_of_continuousOn hc).isClosed
  let W := {U : Set X | IsOpen U ∧ U ∩ A ⊆ J}
  let O := ⋃₀ W
  have ho : IsOpen O := isOpen_sUnion (fun _ h => h.1)
  have hJO : J ⊆ O := by
    rintro _ ⟨t, ht, rfl⟩
    obtain ⟨U, hU, htU, hUA⟩ := hloc t ht
    exact mem_sUnion.mpr ⟨U, ⟨hU, hUA⟩, htU⟩
  have hOA : O ∩ A ⊆ J := by
    rintro x ⟨hx, hxA⟩
    obtain ⟨U, hU, hxU⟩ := mem_sUnion.mp hx
    exact hU.2 ⟨hxU, hxA⟩
  have hDA : D ⊆ A := connectedComponentIn_subset _ _
  have hcover : D ⊆ O ∪ Kᶜ := by
    intro x hx
    by_cases hxK : x ∈ K
    · exact Or.inl (hJO (hKA ⟨hxK, hDA hx⟩))
    · exact Or.inr hxK
  have hDO : (D ∩ O).Nonempty := ⟨γ s, mem_connectedComponentIn hsA, hJO hsJ⟩
  have hD : IsPreconnected D := isPreconnected_connectedComponentIn
  apply Subset.antisymm
  · intro x hx
    by_cases hxK : x ∈ K
    · exact hKA ⟨hxK, hDA hx⟩
    · obtain ⟨z, hzD, hzO, hzK⟩ := hD O Kᶜ ho hK.isOpen_compl hcover hDO ⟨x, hx, hxK⟩
      exact (hzK (hJK (hOA ⟨hzO, hDA hzD⟩))).elim
  · have hpre : IsPreconnected J :=
      isPreconnected_Ioo.image γ (hc.mono Ioo_subset_Icc_self)
    exact hpre.subset_connectedComponentIn hsJ hadm

/-- The component is non-singleton and the supremum of C is precisely the
value at the missing left endpoint. Every value in the component is smaller. -/
theorem arc_unattained_supremum
    (hc : ContinuousOn γ (Icc a b))
    (hadm : γ '' Ioo a b ⊆ A)
    (ha : γ a ∉ A) (hb : γ b ∉ A)
    (hloc : ∀ t ∈ Ioo a b, ∃ U : Set X, IsOpen U ∧ γ t ∈ U ∧ U ∩ A ⊆ γ '' Ioo a b)
    (hC : ContinuousOn (C ∘ γ) (Icc a b))
    (hdec : StrictAntiOn (C ∘ γ) (Icc a b))
    {s : ℝ} (hs : s ∈ Ioo a b) :
    (connectedComponentIn A (γ s)).Nontrivial ∧
    sSup (C '' connectedComponentIn A (γ s)) = C (γ a) ∧
    (∀ x ∈ connectedComponentIn A (γ s), C x < C (γ a)) := by
  rw [arc_component hc hadm ha hb hloc hs]
  have hab : a < b := hs.1.trans hs.2
  have haa : a ∈ Icc a b := ⟨le_rfl, hab.le⟩
  have hlt : ∀ x ∈ γ '' Ioo a b, C x < C (γ a) := by
    rintro _ ⟨t, ht, rfl⟩
    exact hdec haa (Ioo_subset_Icc_self ht) ht.1
  refine ⟨?_, ?_, hlt⟩
  · obtain ⟨t, hat, hts⟩ := exists_between hs.1
    have ht : t ∈ Ioo a b := ⟨hat, hts.trans hs.2⟩
    have hts' : C (γ s) < C (γ t) :=
      hdec (Ioo_subset_Icc_self ht) (Ioo_subset_Icc_self hs) hts
    exact ⟨γ s, mem_image_of_mem γ hs, γ t, mem_image_of_mem γ ht,
      fun e => hts'.ne (congrArg C e)⟩
  · apply IsLUB.csSup_eq _ ⟨C (γ s), mem_image_of_mem C (mem_image_of_mem γ hs)⟩
    apply isLUB_of_mem_closure
    · rintro _ ⟨x, hx, rfl⟩
      exact (hlt x hx).le
    · rw [image_image]
      have ha' : a ∈ closure (Ioo a b) := by rw [closure_Ioo hab.ne]; exact haa
      exact ((hC a haa).mono Ioo_subset_Icc_self).mem_closure_image ha'


/-- Write t=Y/eps, f(t)=p_L(t eps)/eps. The verified signs force a
unique missing endpoint, with f negative immediately to its right. -/
theorem boundary {f : ℝ → ℝ}
    (hf : ContinuousOn f (Icc (-5) 0))
    (hd : DifferentiableOn ℝ f (Ioo (-5) 0))
    (h0 : -(70:ℝ)/100 < f 0 ∧ f 0 < -(64:ℝ)/100)
    (hp : ∀ t ∈ Ioo (-5) 0, -(17:ℝ)/100 < deriv f t ∧ deriv f t < -(15:ℝ)/100) :
    ∃ r ∈ Ioo (-5) (-3), f r = 0 ∧
      (∀ s ∈ Ioo r 0, f s < 0) ∧ (∀ s ∈ Icc (-5) 0, f s = 0 → s = r) := by
  have hdec : StrictAntiOn f (Icc (-5) 0) := by
    apply strictAntiOn_of_deriv_neg (convex_Icc _ _) hf
    rw [interior_Icc]
    exact fun t ht => lt_trans (hp t ht).2 (by norm_num)
  obtain ⟨u, hu, heu⟩ := exists_deriv_eq_slope f (show (-5:ℝ) < 0 by norm_num) hf hd
  have hn : (-5:ℝ) ≤ -3 := by norm_num
  obtain ⟨v, hv, hev⟩ := exists_deriv_eq_slope f (show (-3:ℝ) < 0 by norm_num)
    (hf.mono (Icc_subset_Icc_left hn)) (hd.mono (Ioo_subset_Ioo_left hn))
  have hpos : 0 < f (-5) := by linarith [(hp u hu).2, h0.1]
  have hneg : f (-3) < 0 := by
    have hv' : v ∈ Ioo (-5:ℝ) 0 := ⟨lt_of_le_of_lt hn hv.1, hv.2⟩
    linarith [(hp v hv').1, h0.2]
  have hsub : Icc (-5:ℝ) (-3) ⊆ Icc (-5) 0 :=
    Icc_subset_Icc_right (by norm_num)
  obtain ⟨r,hr,he⟩ := intermediate_value_Icc' hn (hf.mono hsub)
    (show (0:ℝ) ∈ Icc (f (-3)) (f (-5)) from ⟨hneg.le, hpos.le⟩)
  have hr5 : -5 < r := lt_of_le_of_ne hr.1 (by intro h; rw [← h] at he; exact hpos.ne' he)
  have hr3 : r < -3 := lt_of_le_of_ne hr.2 (by intro h; rw [h] at he; exact hneg.ne he)
  refine ⟨r, ⟨hr5, hr3⟩, he, ?_, ?_⟩
  · rintro s ⟨hrs,hs⟩
    exact (hdec (hsub hr) ⟨(hr5.trans hrs).le,hs.le⟩ hrs).trans_eq he
  · exact fun s hs e => hdec.injOn hs (hsub hr) (e.trans he.symm)

/-- The monotone last segment of a(tau) when the terminal
velocity tends to zero. Here f=a, v=a', w=a''. -/
theorem last_segment {f v w : ℝ → ℝ} (ha : f b = 0) (hv : v b ≤ 0) (hw : w b = 0)
    (hdf : ∀ t ∈ Icc a b, HasDerivAt f (v t) t)
    (hdv : ∀ t ∈ Icc a b, HasDerivAt v (w t) t)
    (hcw : ContinuousOn w (Icc a b))
    (hdw : ∀ t ∈ Ioo a b, deriv w t < 0) :
    ∀ t ∈ Ico a b, 0 < f t := by
  have dw : StrictAntiOn w (Icc a b) := by
    apply strictAntiOn_of_deriv_neg (convex_Icc _ _) hcw
    rwa [interior_Icc]
  have dv : StrictMonoOn v (Icc a b) := by
    apply strictMonoOn_of_deriv_pos (convex_Icc _ _) (fun t ht => (hdv t ht).continuousAt.continuousWithinAt)
    rw [interior_Icc]
    intro t ht
    have hi := Ioo_subset_Icc_self ht
    rw [(hdv t hi).deriv, ← hw]
    exact dw hi ⟨hi.1.trans hi.2, le_rfl⟩ ht.2
  have df : StrictAntiOn f (Icc a b) := by
    apply strictAntiOn_of_deriv_neg (convex_Icc _ _) (fun t ht => (hdf t ht).continuousAt.continuousWithinAt)
    rw [interior_Icc]
    intro t ht
    have hi := Ioo_subset_Icc_self ht
    rw [(hdf t hi).deriv]
    exact (dv hi ⟨hi.1.trans hi.2, le_rfl⟩ ht.2).trans_le hv
  intro t ht
  rw [← ha]
  exact df (Ico_subset_Icc_self ht) ⟨ht.1.trans ht.2.le, le_rfl⟩ ht.2

end PC90171
