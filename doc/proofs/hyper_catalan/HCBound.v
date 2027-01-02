(* Copyright Jeremy W. Murphy 2027.
   Distributed under the Boost Software License, Version 1.0.
   (See accompanying file LICENSE_1_0.txt or copy at
   https://www.boost.org/LICENSE_1_0.txt) *)

(* When the floating-point hyper-Catalan number of boost/math/special_functions/hyper_catalan.hpp is exact.

   The arithmetic is Flocq's FLX format of precision prec (no underflow or overflow), rounded to nearest with any rule
   for ties. README.md states the results. *)
From Coq Require Import Reals Lra Psatz ZArith List Arith.
From Flocq Require Import Core Relative.
From HCB Require Import Gamma.
Import ListNotations.
Open Scope R_scope.

Section Bound.

Variable prec : Z.
Hypothesis prec_gt_1 : (1 < prec)%Z.
Variable choice : Z -> bool.

Local Instance prec_gt_0 : Prec_gt_0 prec.
Proof. unfold Prec_gt_0. lia. Qed.

Definition F (x : R) : Prop := generic_format radix2 (FLX_exp prec) x.
Definition fl (x : R) : R := round radix2 (FLX_exp prec) (Znearest choice) x.
Definition u : R := / 2 * bpow radix2 (- prec + 1).

Lemma u_ge_0 : 0 <= u.
Proof. unfold u. apply Rmult_le_pos; [lra | apply bpow_ge_0]. Qed.

Lemma u_lt_1 : u < 1.
Proof.
  unfold u. assert (bpow radix2 (- prec + 1) <= bpow radix2 0) by (apply bpow_le; lia).
  simpl in H. lra.
Qed.

(* u 2^(prec - 1) = 1/2. *)
Lemma u_half : u * bpow radix2 (prec - 1) = / 2.
Proof.
  unfold u. rewrite Rmult_assoc, <- bpow_plus. replace (- prec + 1 + (prec - 1))%Z with 0%Z by lia.
  simpl. lra.
Qed.

Lemma fl_err : forall x, Rabs (fl x - x) <= u * Rabs x.
Proof. intros x. apply relative_error_N_FLX. lia. Qed.

Lemma F_fl : forall x, F (fl x).
Proof. intros x. apply generic_format_round; auto with typeclass_instances. Qed.

Lemma fl_F : forall x, F x -> fl x = x.
Proof. intros x Hx. apply round_generic; auto with typeclass_instances. Qed.

Notation g := (gamma u).

(* x approximates X with relative error at most gamma_k. *)
Definition rel (k x X : R) : Prop := Rabs (x - X) <= g k * Rabs X.

Lemma g_ge_0 : forall k, 0 <= k -> k * u < 1 -> 0 <= g k.
Proof. intros k Hk H. apply gamma_ge_0; [apply u_ge_0 | lra | lra]. Qed.

Lemma rel_refl : forall X, rel 0 X X.
Proof. intros X. unfold rel. rewrite gamma_0, Rminus_diag, Rabs_R0. lra. Qed.

Lemma rel_le : forall a b x X, 0 <= a <= b -> b * u < 1 -> rel a x X -> rel b x X.
Proof.
  intros a b x X Hab Hb H. unfold rel in *.
  assert (g a <= g b) by (apply gamma_le; [apply u_ge_0 | lra | lra]).
  pose proof (Rabs_pos X). nra.
Qed.

(* Higham, Lemma 3.3. *)
Lemma rel_trans : forall a b x y z, 0 <= a -> 0 <= b -> (a + b) * u < 1 -> rel a x y -> rel b y z -> rel (a + b) x z.
Proof.
  intros a b x y z Ha Hb Hu Hxy Hyz. unfold rel in *.
  assert (a * u < 1) by (pose proof u_ge_0; nra). assert (b * u < 1) by (pose proof u_ge_0; nra).
  pose proof (g_ge_0 a Ha H). pose proof (g_ge_0 b Hb H0).
  pose proof (gamma_add u u_ge_0 a b Ha Hb Hu).
  assert (Rabs y <= (1 + g b) * Rabs z).
  { replace y with (z + (y - z)) by ring. pose proof (Rabs_triang z (y - z)). lra. }
  replace (x - z) with ((x - y) + (y - z)) by ring. pose proof (Rabs_triang (x - y) (y - z)).
  pose proof (Rabs_pos z). nra.
Qed.

Lemma rel_mul : forall a b x X y Y, 0 <= a -> 0 <= b -> (a + b) * u < 1 -> rel a x X -> rel b y Y ->
  rel (a + b) (x * y) (X * Y).
Proof.
  intros a b x X y Y Ha Hb Hu Hx Hy. unfold rel in *.
  assert (a * u < 1) by (pose proof u_ge_0; nra). assert (b * u < 1) by (pose proof u_ge_0; nra).
  pose proof (g_ge_0 a Ha H). pose proof (g_ge_0 b Hb H0).
  pose proof (gamma_add u u_ge_0 a b Ha Hb Hu).
  assert (Rabs x <= (1 + g a) * Rabs X).
  { replace x with (X + (x - X)) by ring. pose proof (Rabs_triang X (x - X)). lra. }
  replace (x * y - X * Y) with (x * (y - Y) + (x - X) * Y) by ring.
  pose proof (Rabs_triang (x * (y - Y)) ((x - X) * Y)). rewrite !Rabs_mult in *.
  pose proof (Rabs_pos X). pose proof (Rabs_pos Y). pose proof (Rabs_pos x).
  pose proof (Rabs_pos (y - Y)). pose proof (Rabs_pos (x - X)).
  assert (Rabs x * Rabs (y - Y) <= (1 + g a) * Rabs X * (g b * Rabs Y)) by
    (apply Rmult_le_compat; nra).
  assert (Rabs (x - X) * Rabs Y <= g a * Rabs X * Rabs Y) by (apply Rmult_le_compat_r; nra).
  assert ((g a + g b + g a * g b) * (Rabs X * Rabs Y) <= g (a + b) * (Rabs X * Rabs Y)) by
    (apply Rmult_le_compat_r; nra).
  lra.
Qed.

Lemma rel_fl : forall x, rel 1 (fl x) x.
Proof.
  intros x. unfold rel. pose proof (fl_err x). pose proof (u_le_gamma_1 u u_ge_0 u_lt_1).
  pose proof (Rabs_pos x). nra.
Qed.

(* A rounded value's reciprocal: |1/(1 + d) - 1| <= u / (1 - u) = gamma_1. *)
Lemma rel_inv : forall x X, Rabs (x - X) <= u * Rabs X -> X <> 0 -> rel 1 (/ x) (/ X).
Proof.
  intros x X H HX. unfold rel. pose proof u_ge_0. pose proof u_lt_1.
  assert (HaX : 0 < Rabs X) by (apply Rabs_pos_lt, HX).
  assert (Hax : (1 - u) * Rabs X <= Rabs x).
  { replace X with (x - (x - X)) at 2 by ring. pose proof (Rabs_triang x (- (x - X))).
    rewrite Rabs_Ropp in H2. replace (x + - (x - X)) with X in H2 by ring. nra. }
  assert (Hx : x <> 0) by (intros E; rewrite E, Rabs_R0 in Hax; nra).
  replace (/ x - / X) with ((X - x) * (/ x * / X)) by (field; split; assumption).
  rewrite Rabs_mult, Rabs_mult, !Rabs_inv. unfold gamma. rewrite Rmult_1_l.
  rewrite <- Rabs_Ropp, Ropp_minus_distr.
  assert (0 < Rabs x) by nra.
  apply Rle_trans with (u * Rabs X * (/ Rabs x * / Rabs X)).
  - apply Rmult_le_compat_r; [| assumption]. apply Rmult_le_pos; apply Rlt_le, Rinv_0_lt_compat; assumption.
  - replace (u * Rabs X * (/ Rabs x * / Rabs X)) with (u / Rabs x) by (field; lra).
    replace (u / (1 - u) * / Rabs X) with (u / ((1 - u) * Rabs X)) by (field; lra).
    apply Rmult_le_compat_l; [lra|]. apply Rinv_le_contravar; nra.
Qed.

(* ceil(fl(x - 1/2)), as `ceil(x - 0.5)` computes it. *)
Definition to_integer (x : R) : R := IZR (Zceil (fl (x - / 2))).

(* A float in [1/2, 2^(prec-1)) has an ulp of at most 1/2, so x - 1/2 is a float. *)
Lemma sub_half_exact : forall x, F x -> / 2 <= x -> x < bpow radix2 (prec - 1) -> fl (x - / 2) = x - / 2.
Proof.
  intros x Fx Hlo Hhi. apply fl_F.
  assert (Hx0 : x <> 0) by lra.
  set (e := cexp radix2 (FLX_exp prec) x).
  assert (He : (e <= -1)%Z).
  { unfold e, cexp, FLX_exp.
    assert (mag radix2 x <= prec - 1)%Z by (apply mag_le_bpow; [assumption | rewrite Rabs_pos_eq; lra]). lia. }
  set (m := Ztrunc (scaled_mantissa radix2 (FLX_exp prec) x)).
  assert (Hxm : x = F2R (Float radix2 m e)) by exact Fx.
  assert (Hhalf : / 2 = F2R (Float radix2 (Zpower radix2 (- 1 - e)) e)).
  { unfold F2R. cbn [Fnum Fexp]. rewrite IZR_Zpower by lia. rewrite <- bpow_plus.
    replace (- 1 - e + e)%Z with (-1)%Z by lia. simpl. lra. }
  assert (Hsub : x - / 2 = F2R (Float radix2 (m - Zpower radix2 (- 1 - e)) e)).
  { rewrite Hxm at 1. rewrite Hhalf. unfold F2R. cbn [Fnum Fexp]. rewrite minus_IZR. ring. }
  rewrite Hsub. apply generic_format_F2R. intros Hm. rewrite <- Hsub.
  unfold cexp, FLX_exp. fold e.
  destruct (Req_dec (x - / 2) 0) as [Hz | Hz].
  - exfalso. apply Hm. apply eq_IZR. apply (Rmult_eq_reg_r (bpow radix2 e)); [| apply Rgt_not_eq, bpow_gt_0].
    rewrite Rmult_0_l. change (F2R (Float radix2 (m - Zpower radix2 (- 1 - e)) e) = 0). rewrite <- Hsub. exact Hz.
  - assert (mag radix2 (x - / 2) <= mag radix2 x)%Z.
    { apply mag_le_abs; [assumption|]. rewrite !Rabs_pos_eq; lra. }
    unfold e, cexp, FLX_exp. lia.
Qed.

(* Then to_integer x is within 1/2 of x, and is b if the integer b is within less than 1/2 of x. *)
Lemma to_integer_near : forall x, F x -> / 2 <= x -> x < bpow radix2 (prec - 1) -> Rabs (to_integer x - x) <= / 2.
Proof.
  intros x Fx Hlo Hhi. unfold to_integer. rewrite sub_half_exact by assumption.
  pose proof (Zceil_ub (x - / 2)). pose proof (Zceil_lb (x - / 2)). apply Rabs_le. lra.
Qed.

Lemma to_integer_exact : forall x b, F x -> / 2 <= x -> x < bpow radix2 (prec - 1) -> Rabs (x - IZR b) < / 2 ->
  to_integer x = IZR b.
Proof.
  intros x b Fx Hlo Hhi Hb. unfold to_integer. rewrite sub_half_exact by assumption.
  apply Rabs_def2 in Hb. destruct Hb. f_equal. apply Zceil_imp. rewrite minus_IZR. simpl. lra.
Qed.

(* |to_integer x - x| <= 1/2 + u x, for any x >= 1/2. *)
Lemma to_integer_err : forall x, / 2 <= x -> Rabs (to_integer x - x) <= / 2 + u * x.
Proof.
  intros x Hx. unfold to_integer. set (z := fl (x - / 2)).
  pose proof (fl_err (x - / 2)) as E. fold z in E. rewrite (Rabs_pos_eq (x - / 2)) in E by lra.
  apply Rabs_le_inv in E. pose proof u_ge_0.
  pose proof (Zceil_ub z). pose proof (Zceil_lb z). apply Rabs_le. nra.
Qed.

(* The code tests the rounded result: to_integer x < 2^k implies x < 2^k, because 2^k - 1/2 is a float. *)
Lemma to_integer_below : forall x k, (0 <= k <= prec - 1)%Z -> to_integer x < bpow radix2 k -> x < bpow radix2 k.
Proof.
  intros x k Hk Hr. destruct (Rlt_le_dec x (bpow radix2 k)) as [Hx | Hx]; [exact Hx | exfalso].
  assert (Fh : F (bpow radix2 k - / 2)).
  { apply generic_format_FLX. apply (FLX_spec _ _ _ (Float radix2 (Zpower radix2 (k + 1) - 1) (-1))).
    - unfold F2R. cbn [Fnum Fexp]. rewrite minus_IZR, IZR_Zpower by lia. rewrite bpow_plus. simpl. change (Z.pow_pos 2 1) with 2%Z. field.
    - assert (0 < Zpower radix2 (k + 1))%Z by (apply Zpower_gt_0; lia).
      assert (Zpower radix2 (k + 1) <= Zpower radix2 prec)%Z by (apply Zpower_le; lia). cbn [Fnum]. lia. }
  assert (Hz : bpow radix2 k - / 2 <= fl (x - / 2)).
  { rewrite <- (fl_F _ Fh). apply round_le; auto with typeclass_instances. lra. }
  pose proof (Zceil_ub (fl (x - / 2))).
  assert (Hp : IZR (Zpower radix2 k) = bpow radix2 k) by (apply IZR_Zpower; lia).
  unfold to_integer in Hr. rewrite <- Hp in Hr, Hz.
  assert (Zpower radix2 k - 1 < Zceil (fl (x - / 2)))%Z by (apply lt_IZR; rewrite minus_IZR; lra).
  apply lt_IZR in Hr. lia.
Qed.

(* An integer below 2^prec in magnitude is a float. *)
Lemma F_IZR : forall n, (Z.abs n < Zpower radix2 prec)%Z -> F (IZR n).
Proof.
  intros n Hn. apply generic_format_FLX. apply (FLX_spec _ _ _ (Float radix2 n 0)); [| exact Hn].
  unfold F2R. cbn [Fnum Fexp]. simpl. ring.
Qed.

(* So is the integer to_integer x. *)
Lemma F_to_integer : forall x, F (to_integer x).
Proof.
  intros x. unfold to_integer. set (z := fl (x - / 2)). assert (Fz : F z) by apply F_fl.
  destruct (Z_lt_le_dec (cexp radix2 (FLX_exp prec) z) 0) as [Hneg | Hnonneg].
  - destruct (Req_dec z 0) as [Hz | Hz].
    + rewrite Hz, Zceil_IZR. apply generic_format_0.
    + assert (Hmag : (mag radix2 z <= prec - 1)%Z) by (unfold cexp, FLX_exp in Hneg; lia).
      assert (Habs : Rabs z < bpow radix2 (prec - 1)).
      { apply Rlt_le_trans with (bpow radix2 (mag radix2 z)); [apply bpow_mag_gt | apply bpow_le; lia]. }
      apply Rabs_def2 in Habs. destruct Habs as [Hhi Hlo].
      pose proof (Zceil_ub z). pose proof (Zceil_lb z).
      assert (Hp : IZR (Zpower radix2 (prec - 1)) = bpow radix2 (prec - 1)) by (apply IZR_Zpower; lia).
      assert (Hup : (Zceil z <= Zpower radix2 (prec - 1))%Z).
      { apply Zlt_succ_le. apply lt_IZR. rewrite succ_IZR, Hp. lra. }
      assert (Hdown : (- Zpower radix2 (prec - 1) < Zceil z)%Z).
      { apply lt_IZR. rewrite opp_IZR, Hp. lra. }
      assert (Hlt : (Zpower radix2 (prec - 1) < Zpower radix2 prec)%Z).
      { apply lt_IZR. rewrite Hp, IZR_Zpower by lia. apply bpow_lt. lia. }
      apply F_IZR. lia.
  - set (e := cexp radix2 (FLX_exp prec) z) in *.
    set (m := Ztrunc (scaled_mantissa radix2 (FLX_exp prec) z)).
    assert (Hzm : z = IZR (m * Zpower radix2 e)).
    { unfold F, generic_format in Fz. rewrite Fz at 1. unfold F2R. cbn [Fnum Fexp].
      rewrite mult_IZR, IZR_Zpower by exact Hnonneg. reflexivity. }
    rewrite Hzm, Zceil_IZR, <- Hzm. exact Fz.
Qed.

(* Binomial coefficients are integers, at least 1. *)
Lemma C_n_0 : forall n, C n 0 = 1.
Proof.
  intros n. unfold C. rewrite Nat.sub_0_r. simpl fact. rewrite Rmult_1_l.
  field. apply INR_fact_neq_0.
Qed.

Lemma C_n_n : forall n, C n n = 1.
Proof.
  intros n. unfold C. rewrite Nat.sub_diag. simpl fact. rewrite Rmult_1_r.
  field. apply INR_fact_neq_0.
Qed.

Lemma C_integer : forall n k, (k <= n)%nat -> exists z : Z, C n k = IZR z.
Proof.
  induction n as [|n IH]; intros k Hk.
  - assert (k = 0%nat) by lia. subst. exists 1%Z. apply C_n_0.
  - destruct k as [|k].
    + exists 1%Z. apply C_n_0.
    + destruct (Nat.eq_dec k n) as [-> | Hne].
      * exists 1%Z. apply C_n_n.
      * assert (k < n)%nat by lia.
        destruct (IH k ltac:(lia)) as [z1 H1]. destruct (IH (S k) ltac:(lia)) as [z2 H2].
        exists (z1 + z2)%Z. rewrite <- pascal by assumption. rewrite H1, H2, plus_IZR. reflexivity.
Qed.

Lemma C_pos : forall n k, (k <= n)%nat -> 0 < C n k.
Proof.
  intros n k Hk. unfold C. apply Rdiv_lt_0_compat; [apply INR_fact_lt_0|].
  apply Rmult_lt_0_compat; apply INR_fact_lt_0.
Qed.

Lemma C_ge_1 : forall n k, (k <= n)%nat -> 1 <= C n k.
Proof.
  intros n k Hk. destruct (C_integer n k Hk) as [z Hz]. pose proof (C_pos n k Hk) as Hp. rewrite Hz in *.
  apply IZR_le. apply lt_IZR in Hp. lia.
Qed.

Lemma C_n_1 : forall n, (1 <= n)%nat -> C n 1 = INR n.
Proof.
  intros n Hn. destruct n as [|n]; [lia|]. unfold C. replace (S n - 1)%nat with n by lia.
  rewrite fact_simpl, mult_INR. simpl (fact 1). rewrite Rmult_1_l. field. apply INR_fact_neq_0.
Qed.

(* The factorial table: t_j = j! (1 + e_j), |e_j| <= u, for j <= L. The entries are at most 170, so they are below
   2^prec: every conversion of an integer to T is exact. *)
Variable t : nat -> R.
Variable L : nat.
Hypothesis t_err : forall j, (j <= L)%nat -> Rabs (t j - INR (fact j)) <= u * INR (fact j).
Hypothesis L_small : (Z.of_nat L < Zpower radix2 prec)%Z.
Hypothesis u_small : 20 * u <= 1.

Lemma F_INR : forall N, (N <= L)%nat -> F (INR N).
Proof. intros N HN. rewrite INR_IZR_INZ. apply F_IZR. lia. Qed.

(* binomial_coefficient<T>(N, k), for 0 <= k <= N <= max_factorial<T>. *)
Definition bc (N k : nat) : R :=
  if (orb (k =? 0) (k =? N))%nat then 1
  else if (orb (k =? 1) (k =? N - 1))%nat then INR N
  else to_integer (fl (fl (t N / t (N - k)) / t k)).

Lemma F_bc : forall N k, (N <= L)%nat -> F (bc N k).
Proof.
  intros N k HN. unfold bc.
  destruct (orb (k =? 0) (k =? N))%nat; [apply generic_format_FLX_1; exact prec_gt_0 |].
  destruct (orb (k =? 1) (k =? N - 1))%nat; [apply F_INR, HN | apply F_to_integer].
Qed.

Lemma g5_le : g 5 <= / 3.
Proof. pose proof u_ge_0. unfold gamma. apply Rmult_le_reg_r with (1 - 5 * u); [lra|]. field_simplify; lra. Qed.

(* 2 gamma_5 <= gamma_10, and 2 u (1 + gamma_5) <= gamma_5. *)
Lemma g5_g10 : 2 * g 5 <= g 10.
Proof.
  pose proof u_ge_0. unfold gamma.
  apply Rle_trans with (10 * u / (1 - 5 * u)).
  - right. field. lra.
  - unfold Rdiv. apply Rmult_le_compat_l; [lra|]. apply Rinv_le_contravar; lra.
Qed.

Lemma u_g5 : 2 * u * (1 + g 5) <= g 5.
Proof.
  pose proof u_ge_0. rewrite one_plus_gamma by (apply u_ge_0 || lra). unfold gamma.
  replace (2 * u * / (1 - 5 * u)) with (2 * u / (1 - 5 * u)) by (field; lra).
  unfold Rdiv. apply Rmult_le_compat_r; [apply Rlt_le, Rinv_0_lt_compat; lra | lra].
Qed.

(* A binomial coefficient from the table is within gamma_10 of the exact one. *)
Lemma bc_err : forall N k, (N <= L)%nat -> (1 <= k <= N - 1)%nat -> rel 10 (bc N k) (C N k).
Proof.
  intros N k HN Hk. pose proof u_ge_0 as Hu.
  assert (Hrel0 : forall x, x = C N k -> rel 10 x (C N k)).
  { intros x ->. apply rel_le with 0; [lra | lra | apply rel_refl]. }
  unfold bc.
  destruct (orb (k =? 0) (k =? N))%nat eqn:E0.
  { apply Bool.orb_true_iff in E0. destruct E0 as [E | E]; apply Nat.eqb_eq in E; lia. }
  destruct (orb (k =? 1) (k =? N - 1))%nat eqn:E1.
  { apply Hrel0. apply Bool.orb_true_iff in E1. destruct E1 as [E | E]; apply Nat.eqb_eq in E; subst.
    - symmetry. apply C_n_1. lia.
    - rewrite pascal_step1 by lia. replace (N - (N - 1))%nat with 1%nat by lia. symmetry. apply C_n_1. lia. }
  apply Bool.orb_false_iff in E1. destruct E1 as [E1 E2]. apply Nat.eqb_neq in E1, E2.
  set (y := fl (fl (t N / t (N - k)) / t k)).
  (* y = b (1 + theta_5): three table entries and two divisions. *)
  assert (Hy : rel 5 y (C N k)).
  { assert (R1 : rel 1 (t N) (INR (fact N))).
    { unfold rel. rewrite (Rabs_pos_eq (INR (fact N))) by apply pos_INR.
      pose proof (t_err N HN). pose proof (u_le_gamma_1 u Hu u_lt_1). pose proof (pos_INR (fact N)). nra. }
    assert (Rk : forall j, (j <= L)%nat -> rel 1 (/ t j) (/ INR (fact j))).
    { intros j Hj. apply rel_inv; [| apply INR_fact_neq_0]. rewrite (Rabs_pos_eq (INR (fact j))) by apply pos_INR.
      apply t_err, Hj. }
    assert (R2 : rel 2 (t N / t (N - k)) (INR (fact N) / INR (fact (N - k)))).
    { replace 2 with (1 + 1) by ring. apply rel_mul; try lra; [exact R1 | apply Rk; lia]. }
    assert (R3 : rel 3 (fl (t N / t (N - k))) (INR (fact N) / INR (fact (N - k)))).
    { replace 3 with (1 + 2) by ring. apply rel_trans with (t N / t (N - k)); try lra; [apply rel_fl | exact R2]. }
    assert (R4 : rel 4 (fl (t N / t (N - k)) / t k) (INR (fact N) / INR (fact (N - k)) / INR (fact k))).
    { replace 4 with (3 + 1) by ring. apply rel_mul; try lra; [exact R3 | apply Rk; lia]. }
    replace (C N k) with (INR (fact N) / INR (fact (N - k)) / INR (fact k)).
    - replace 5 with (1 + 4) by ring. apply rel_trans with (fl (t N / t (N - k)) / t k); try lra.
      + apply rel_fl.
      + exact R4.
    - unfold C. field. split; apply INR_fact_neq_0. }
  assert (Hb1 : 1 <= C N k) by (apply C_ge_1; lia).
  destruct (C_integer N k ltac:(lia)) as [zb Hzb].
  unfold rel in Hy. rewrite (Rabs_pos_eq (C N k)) in Hy by lra.
  pose proof g5_le. pose proof g5_g10. pose proof u_g5.
  assert (Hg5 : 0 <= g 5) by (apply g_ge_0; lra).
  apply Rabs_le_inv in Hy as Hy'.
  assert (Hy_half : / 2 <= y) by nra.
  assert (Fy : F y) by apply F_fl.
  unfold rel. rewrite (Rabs_pos_eq (C N k)) by lra.
  destruct (Rlt_le_dec y (bpow radix2 (prec - 1))) as [Hsmall | Hlarge].
  - destruct (Rlt_le_dec (Rabs (y - C N k)) (/ 2)) as [Hnear | Hfar].
    + rewrite Hzb in Hnear |- *. rewrite (to_integer_exact y zb) by assumption. rewrite Rminus_diag, Rabs_R0.
      rewrite <- Hzb. nra.
    + pose proof (to_integer_near y Fy Hy_half Hsmall).
      replace (to_integer y - C N k) with ((to_integer y - y) + (y - C N k)) by ring.
      pose proof (Rabs_triang (to_integer y - y) (y - C N k)). nra.
  - pose proof (to_integer_err y Hy_half).
    assert (/ 2 <= u * y) by (rewrite <- u_half; apply Rmult_le_compat_l; assumption).
    replace (to_integer y - C N k) with ((to_integer y - y) + (y - C N k)) by ring.
    pose proof (Rabs_triang (to_integer y - y) (y - C N k)).
    assert (u * y <= u * ((1 + g 5) * C N k)) by (apply Rmult_le_compat_l; lra).
    nra.
Qed.

(* A type m = [m2, m3, ...] as a list of counts. *)
Fixpoint edges_from (k : nat) (l : list nat) : nat :=
  match l with [] => 0 | f :: l' => k * f + edges_from (S k) l' end.
Definition edges (m : list nat) : nat := edges_from 2 m.  (* E - 1 = sum k m_k *)
Definition faces (m : list nat) : nat := list_sum m.     (* F = sum m_k *)
Fixpoint shapes (l : list nat) : nat :=                  (* D, the number of nonzero counts *)
  match l with [] => 0 | f :: l' => (if f =? 0 then 0 else 1) + shapes l' end.
Fixpoint prod_fact (l : list nat) : R :=
  match l with [] => 1 | f :: l' => INR (fact f) * prod_fact l' end.

(* hyper_catalan_multinomial: std::accumulate of times_binomial, which skips faces == 0 or faces == partial, and
   otherwise multiplies by hyper_catalan_binomial(partial, faces, 1) = 1 * binomial_coefficient(partial, k). *)
Fixpoint multinomial_fp (acc : R) (partial : nat) (l : list nat) : R :=
  match l with
  | [] => acc
  | f :: l' =>
      let p := (partial + f)%nat in
      multinomial_fp (if orb (f =? 0) (f =? p) then acc else fl (acc * fl (1 * bc p (Nat.min f (p - f))))) p l'
  end.

Fixpoint multinomial_exact (acc : R) (partial : nat) (l : list nat) : R :=
  match l with
  | [] => acc
  | f :: l' => let p := (partial + f)%nat in multinomial_exact (acc * C p f) p l'
  end.

(* The steps that multiply: a nonzero count after the first. *)
Fixpoint steps (partial : nat) (l : list nat) : nat :=
  match l with
  | [] => 0
  | f :: l' => (if orb (f =? 0) (partial =? 0) then 0 else 1) + steps (partial + f) l'
  end.

Lemma steps_le : forall l partial, partial <> 0%nat -> (steps partial l <= shapes l)%nat.
Proof.
  induction l as [|f l IH]; intros partial Hp; simpl; [lia|].
  specialize (IH (partial + f)%nat ltac:(lia)).
  destruct (f =? 0) eqn:Ef; destruct (partial =? 0) eqn:Ep; simpl; try apply Nat.eqb_eq in Ep; try lia.
Qed.

Lemma steps_first : forall l, (1 <= shapes l)%nat -> (steps 0 l + 1 <= shapes l)%nat.
Proof.
  induction l as [|f l IH]; intros H; simpl in *; [lia|].
  destruct (f =? 0) eqn:Ef; simpl in *.
  - apply Nat.eqb_eq in Ef. subst. simpl. apply IH. lia.
  - apply Nat.eqb_neq in Ef. pose proof (steps_le l f Ef). lia.
Qed.

Lemma C_min : forall p f, (f <= p)%nat -> C p (Nat.min f (p - f)) = C p f.
Proof.
  intros p f Hf. destruct (Nat.le_ge_cases f (p - f)) as [H | H].
  - rewrite Nat.min_l by exact H. reflexivity.
  - rewrite Nat.min_r by exact H. symmetry. apply pascal_step1, Hf.
Qed.

Lemma faces_cons : forall f l, faces (f :: l) = (f + faces l)%nat.
Proof. reflexivity. Qed.

Lemma steps_cons : forall partial f l,
  steps partial (f :: l) = ((if orb (f =? 0) (partial =? 0) then 0 else 1) + steps (partial + f) l)%nat.
Proof. reflexivity. Qed.

Lemma multinomial_err : forall l partial acc X a, (partial + faces l <= L)%nat -> 0 <= a ->
  (a + 11 * INR (steps partial l)) * u < 1 -> rel a acc X ->
  rel (a + 11 * INR (steps partial l)) (multinomial_fp acc partial l) (multinomial_exact X partial l).
Proof.
  induction l as [|f l IH]; intros partial acc X a HL Ha Hu Hrel.
  - cbn [multinomial_fp multinomial_exact steps]. rewrite Rmult_0_r, Rplus_0_r. exact Hrel.
  - rewrite faces_cons in HL. rewrite steps_cons in Hu |- *. cbn [multinomial_fp multinomial_exact].
    set (p := (partial + f)%nat).
    destruct (orb (f =? 0) (partial =? 0)) eqn:Etriv; cbn iota in Hu |- *.
    + (* faces == 0 or faces == partial: the binomial is 1. *)
      assert (Hskip : orb (f =? 0) (f =? p) = true).
      { apply Bool.orb_true_iff in Etriv. apply Bool.orb_true_iff.
        destruct Etriv as [E | E]; apply Nat.eqb_eq in E; [left | right]; apply Nat.eqb_eq; unfold p; lia. }
      rewrite Hskip. rewrite Nat.add_0_l in Hu |- *.
      assert (HC : C p f = 1).
      { apply Bool.orb_true_iff in Etriv. destruct Etriv as [E | E]; apply Nat.eqb_eq in E.
        - subst. apply C_n_0.
        - unfold p. rewrite E. apply C_n_n. }
      rewrite HC, Rmult_1_r. apply IH; [unfold p; lia | exact Ha | exact Hu | exact Hrel].
    + apply Bool.orb_false_iff in Etriv. destruct Etriv as [Ef Ep]. apply Nat.eqb_neq in Ef, Ep.
      assert (Hskip : orb (f =? 0) (f =? p) = false).
      { apply Bool.orb_false_iff. split; apply Nat.eqb_neq; unfold p; lia. }
      rewrite Hskip. rewrite plus_INR in Hu |- *. rewrite INR_1 in Hu |- *. fold p in Hu |- *.
      assert (Hs := pos_INR (steps p l)).
      assert (Hbc : rel 10 (bc p (Nat.min f (p - f))) (C p f)).
      { rewrite <- C_min by (unfold p; lia). apply bc_err; unfold p; lia. }
      rewrite Rmult_1_l, (fl_F (bc p _)) by (apply F_bc; unfold p; lia).
      replace (a + 11 * (1 + INR (steps p l))) with ((a + 11) + 11 * INR (steps p l)) by ring.
      pose proof u_ge_0.
      apply IH; [unfold p; lia | lra | lra |].
      replace (a + 11) with (1 + (a + 10)) by ring.
      apply rel_trans with (acc * bc p (Nat.min f (p - f))); try lra; [nra | apply rel_fl |].
      apply rel_mul; try lra; [nra | exact Hrel | exact Hbc].
Qed.

(* powered_hyper_catalan(1, counts, multinomial), before its final rounding: hyper_catalan_binomial(n, F, 1 / n),
   with n = E <= max_factorial<T>, then result *= multinomial and result *= r = 1. *)
Definition hc_fp (m : list nat) : R :=
  let n := S (edges m) in
  let B := fl (fl (/ INR n) * bc n (Nat.min (faces m) (n - faces m))) in
  fl (fl (B * multinomial_fp 1 0 m) * 1).

Definition hc_exact (m : list nat) : R :=
  let n := S (edges m) in C n (faces m) / INR n * multinomial_exact 1 0 m.

Lemma edges_from_ge : forall l k, (k * faces l <= edges_from k l)%nat.
Proof.
  induction l as [|f l IH]; intros k; simpl; [lia|]. unfold faces in *. simpl.
  specialize (IH (S k)). nia.
Qed.

Lemma faces_pos : forall l, (1 <= shapes l)%nat -> (1 <= faces l)%nat.
Proof.
  induction l as [|f l IH]; intros H; simpl in *; [lia|]. unfold faces in *. simpl.
  destruct (f =? 0) eqn:Ef; [apply Nat.eqb_eq in Ef; subst; simpl in *; apply IH; lia | apply Nat.eqb_neq in Ef; lia].
Qed.

(* The product before its last rounding, which a fused multiply-add also leaves unrounded: hc_fp m = fl (hc_product m). *)
Definition hc_product (m : list nat) : R :=
  let n := S (edges m) in
  fl (fl (/ INR n) * bc n (Nat.min (faces m) (n - faces m))) * multinomial_fp 1 0 m.

Lemma hc_fp_product : forall m, hc_fp m = fl (hc_product m).
Proof. intros m. unfold hc_fp, hc_product. cbv zeta. rewrite Rmult_1_r, (fl_F (fl _)) by apply F_fl. reflexivity. Qed.

(* |y - C_m| <= gamma_(11 D + 1) C_m for the product y. *)
Lemma hc_product_err : forall m, (S (edges m) <= L)%nat -> (1 <= shapes m)%nat ->
  (11 * INR (shapes m) + 2) * u < 1 -> rel (11 * INR (shapes m) + 1) (hc_product m) (hc_exact m).
Proof.
  intros m HL HD Hu. pose proof u_ge_0 as Hu0.
  set (n := S (edges m)) in *. set (Fc := faces m) in *. set (D := shapes m) in *.
  assert (HF1 : (1 <= Fc)%nat) by (apply faces_pos, HD).
  assert (HFE : (2 * Fc <= edges m)%nat) by apply edges_from_ge.
  assert (HDr : 1 <= INR D) by (apply (le_INR 1), HD).
  unfold hc_product, hc_exact. fold n Fc.
  (* B = binomial(n, F) / n (1 + theta_12). *)
  assert (HB : rel 12 (fl (fl (/ INR n) * bc n (Nat.min Fc (n - Fc)))) (/ INR n * C n Fc)).
  { assert (H13 : 13 * u < 1) by nra.
    replace 12 with (1 + 11) by ring.
    apply rel_trans with (fl (/ INR n) * bc n (Nat.min Fc (n - Fc))); try lra; [apply rel_fl |].
    replace 11 with (1 + 10) by ring. apply rel_mul; try lra; [apply rel_fl |].
    rewrite <- C_min by (unfold n; lia). apply bc_err; unfold n in *; lia. }
  (* M = F! / m! (1 + theta_(11 (D - 1))). *)
  assert (HM : rel (11 * (INR D - 1)) (multinomial_fp 1 0 m) (multinomial_exact 1 0 m)).
  { pose proof (steps_first m HD) as Hs. fold D in Hs.
    assert (Hsr : INR (steps 0 m) <= INR D - 1).
    { apply le_INR in Hs. rewrite plus_INR, INR_1 in Hs. lra. }
    assert (HsD : 0 <= INR (steps 0 m)) by apply pos_INR.
    apply rel_le with (0 + 11 * INR (steps 0 m)); [lra | lra |].
    apply multinomial_err; [| lra | nra | apply rel_refl].
    unfold n, Fc in *. lia. }
  replace (11 * INR D + 1) with (12 + 11 * (INR D - 1)) by ring.
  replace (C n Fc / INR n) with (/ INR n * C n Fc) by (unfold Rdiv; ring).
  apply rel_mul; try lra; [exact HB | exact HM].
Qed.

(* Theorem 1: |x - C_m| <= gamma_(11 D + 2) C_m. *)
Theorem hc_err : forall m, (S (edges m) <= L)%nat -> (1 <= shapes m)%nat ->
  (11 * INR (shapes m) + 2) * u < 1 -> rel (11 * INR (shapes m) + 2) (hc_fp m) (hc_exact m).
Proof.
  intros m HL HD Hu. pose proof u_ge_0 as Hu0.
  assert (HDr : 1 <= INR (shapes m)) by (apply (le_INR 1), HD).
  rewrite hc_fp_product.
  replace (11 * INR (shapes m) + 2) with (1 + (11 * INR (shapes m) + 1)) by ring.
  apply rel_trans with (hc_product m); try lra; [apply rel_fl | apply hc_product_err; assumption].
Qed.

(* The exact value is C_m = (E - 1)! / ((V - 1)! m2! m3! ...), with V - 1 = E - F. *)
Lemma prod_fact_pos : forall l, 0 < prod_fact l.
Proof.
  induction l as [|f l IH]; cbn [prod_fact]; [lra|]. apply Rmult_lt_0_compat; [apply INR_fact_lt_0 | exact IH].
Qed.

Lemma multinomial_exact_closed : forall l partial acc,
  multinomial_exact acc partial l = acc * INR (fact (partial + faces l)) / (INR (fact partial) * prod_fact l).
Proof.
  induction l as [|f l IH]; intros partial acc.
  - cbn [multinomial_exact prod_fact]. unfold faces. cbn [list_sum fold_right]. rewrite Nat.add_0_r.
    field. apply INR_fact_neq_0.
  - cbn [multinomial_exact prod_fact]. rewrite IH, faces_cons.
    replace (partial + f + faces l)%nat with (partial + (f + faces l))%nat by lia.
    unfold C. replace (partial + f - f)%nat with partial by lia.
    pose proof (prod_fact_pos l).
    field. repeat split; try apply INR_fact_neq_0; lra.
Qed.

Theorem hc_exact_closed : forall m, (faces m <= edges m)%nat ->
  hc_exact m = INR (fact (edges m)) / (INR (fact (S (edges m) - faces m)) * prod_fact m).
Proof.
  intros m Hfe. unfold hc_exact. rewrite multinomial_exact_closed, Nat.add_0_l. unfold C.
  rewrite (fact_simpl (edges m)), mult_INR. cbn [fact]. rewrite Rmult_1_l.
  pose proof (prod_fact_pos m). rewrite INR_1, Rmult_1_l.
  assert (HS : INR (S (edges m)) <> 0) by (apply not_0_INR; lia).
  pose proof (INR_fact_neq_0 (faces m)). pose proof (INR_fact_neq_0 (S (edges m) - faces m)).
  set (a := INR (S (edges m))) in *. set (b := INR (fact (edges m))). set (c := INR (fact (faces m))) in *.
  set (d := INR (fact (S (edges m) - faces m))) in *. set (e := prod_fact m) in *.
  field. repeat split; lra.
Qed.

Lemma hc_exact_pos : forall m, (faces m <= edges m)%nat -> 0 < hc_exact m.
Proof.
  intros m Hfe. rewrite hc_exact_closed by exact Hfe. pose proof (prod_fact_pos m).
  apply Rdiv_lt_0_compat; [apply INR_fact_lt_0 | apply Rmult_lt_0_compat; [apply INR_fact_lt_0 | lra]].
Qed.

(* Theorem 2: with N = 11 D + 2 <= 2^c, if x < 2^(prec - 2 - c), then ceil(x - 0.5) returns C_m, which is an
   integer (it counts the subdivisions of type m). *)
Theorem hc_exact_when_small : forall m c z, (S (edges m) <= L)%nat -> (1 <= shapes m)%nat -> (0 <= c)%Z ->
  4 * (11 * INR (shapes m) + 2) * u <= 1 -> 11 * INR (shapes m) + 2 <= bpow radix2 c ->
  hc_fp m < bpow radix2 (prec - 2 - c) -> hc_exact m = IZR z -> to_integer (hc_fp m) = IZR z.
Proof.
  intros m c z HL HD Hc Hu4 HN Hx Hz. pose proof u_ge_0 as Hu0.
  set (N := 11 * INR (shapes m) + 2) in *. set (x := hc_fp m) in *. set (X := hc_exact m) in *.
  assert (HDr : 1 <= INR (shapes m)) by (apply (le_INR 1), HD).
  assert (HN0 : 13 <= N) by (unfold N; lra).
  assert (Hrel : rel N x X) by (apply hc_err; [exact HL | exact HD | unfold N in Hu4 |- *; lra]).
  assert (HX0 : 0 < X).
  { apply hc_exact_pos. pose proof (edges_from_ge m 2). unfold edges. lia. }
  assert (HX1 : 1 <= X) by (rewrite Hz in HX0 |- *; apply IZR_le; apply lt_IZR in HX0; lia).
  unfold rel in Hrel. rewrite (Rabs_pos_eq X) in Hrel by lra.
  (* N u x < 1/4, since N <= 2^c and u 2^(prec - 2) = 1/4. *)
  assert (Hq : u * bpow radix2 (prec - 2) = / 4).
  { unfold u. rewrite Rmult_assoc, <- bpow_plus. replace (- prec + 1 + (prec - 2))%Z with (-1)%Z by lia.
    simpl. lra. }
  assert (Hsplit : bpow radix2 (prec - 2) = bpow radix2 c * bpow radix2 (prec - 2 - c)).
  { rewrite <- bpow_plus. f_equal. lia. }
  assert (Hx0 : 0 <= x).
  { apply Rabs_le_inv in Hrel. unfold gamma in Hrel.
    assert (N * u <= / 4) by lra. assert (0 <= N * u / (1 - N * u) * X) by
      (apply Rmult_le_pos; [apply Rmult_le_pos; [nra | apply Rlt_le, Rinv_0_lt_compat; lra] | lra]).
    assert (N * u / (1 - N * u) <= / 3) by (apply Rmult_le_reg_r with (1 - N * u); [lra|]; field_simplify; lra).
    nra. }
  assert (HNux : N * u * x < / 4).
  { assert (0 < bpow radix2 (prec - 2 - c)) by apply bpow_gt_0.
    apply Rle_lt_trans with (bpow radix2 c * u * x).
    - apply Rmult_le_compat_r; [exact Hx0|]. apply Rmult_le_compat_r; [exact Hu0 | exact HN].
    - rewrite <- Hq, Hsplit. assert (0 < bpow radix2 c) by apply bpow_gt_0.
      replace (u * (bpow radix2 c * bpow radix2 (prec - 2 - c))) with (bpow radix2 c * u * bpow radix2 (prec - 2 - c))
        by ring.
      apply Rmult_lt_compat_l; [nra | exact Hx]. }
  (* gamma_N X <= N u x / (1 - 2 N u) < 1/2. *)
  assert (Hnear : Rabs (x - IZR z) < / 2).
  { rewrite <- Hz. unfold gamma in Hrel. set (a := N * u) in *.
    assert (Ha : 0 <= a <= / 4) by (unfold a; split; nra).
    apply Rabs_le_inv in Hrel as [Hlo Hhi].
    assert (HXle : X * (1 - 2 * a) <= x * (1 - a)).
    { assert (a / (1 - a) * X * (1 - a) = a * X) by (field; lra).
      assert (X - x <= a / (1 - a) * X) by lra.
      assert ((X - x) * (1 - a) <= a / (1 - a) * X * (1 - a)) by (apply Rmult_le_compat_r; lra). nra. }
    assert (Hg : a / (1 - a) * X <= a * x / (1 - 2 * a)).
    { apply Rmult_le_reg_r with ((1 - a) * (1 - 2 * a)); [nra|].
      replace (a / (1 - a) * X * ((1 - a) * (1 - 2 * a))) with (a * (X * (1 - 2 * a))) by (field; lra).
      replace (a * x / (1 - 2 * a) * ((1 - a) * (1 - 2 * a))) with (a * (x * (1 - a))) by (field; lra).
      apply Rmult_le_compat_l; lra. }
    assert (a * x / (1 - 2 * a) < / 2).
    { apply Rmult_lt_reg_r with (1 - 2 * a); [lra|]. replace (a * x / (1 - 2 * a) * (1 - 2 * a)) with (a * x)
        by (field; lra). nra. }
    apply Rabs_def1; lra. }
  apply to_integer_exact; [apply F_fl | | | exact Hnear].
  - apply Rabs_def2 in Hnear. rewrite <- Hz in Hnear. lra.
  - apply Rlt_le_trans with (bpow radix2 (prec - 2 - c)); [exact Hx | apply bpow_le; lia].
Qed.

(* As the code tests it: if the rounded result is below 2^(prec - 2 - c), it is C_m. *)
Corollary hc_exact_when_result_small : forall m c z, (S (edges m) <= L)%nat -> (1 <= shapes m)%nat ->
  (0 <= c <= prec - 2)%Z -> 4 * (11 * INR (shapes m) + 2) * u <= 1 -> 11 * INR (shapes m) + 2 <= bpow radix2 c ->
  to_integer (hc_fp m) < bpow radix2 (prec - 2 - c) -> hc_exact m = IZR z -> to_integer (hc_fp m) = IZR z.
Proof.
  intros m c z HL HD Hc Hu4 HN Hr Hz. apply hc_exact_when_small with c; try assumption; [lia |].
  apply to_integer_below; [lia | exact Hr].
Qed.

(* Theorem 2 when the code's last multiplication is fused into its subtraction of 1/2, as by an FMA: the result is then
   to_integer (hc_product m), and the same test gives C_m. *)
Theorem hc_exact_when_result_small_fused : forall m c z, (S (edges m) <= L)%nat -> (1 <= shapes m)%nat ->
  (0 <= c <= prec - 2)%Z -> 8 * (11 * INR (shapes m) + 2) * u <= 1 -> 11 * INR (shapes m) + 2 <= bpow radix2 c ->
  to_integer (hc_product m) < bpow radix2 (prec - 2 - c) -> hc_exact m = IZR z -> to_integer (hc_product m) = IZR z.
Proof.
  intros m c z HL HD Hc Hu8 HN Hr Hz. pose proof u_ge_0 as Hu0.
  assert (HDr : 1 <= INR (shapes m)) by (apply (le_INR 1), HD).
  assert (Hy : hc_product m < bpow radix2 (prec - 2 - c)) by (apply to_integer_below; [lia | exact Hr]).
  assert (Hrel : rel (11 * INR (shapes m) + 1) (hc_product m) (hc_exact m)) by (apply hc_product_err; [exact HL | exact HD | nra]).
  set (N := 11 * INR (shapes m) + 2) in *. set (y := hc_product m) in *. set (X := hc_exact m) in *.
  assert (HN0 : 13 <= N) by (unfold N; lra).
  assert (HX0 : 0 < X).
  { apply hc_exact_pos. pose proof (edges_from_ge m 2). unfold edges. lia. }
  assert (HX1 : 1 <= X) by (rewrite Hz in HX0 |- *; apply IZR_le; apply lt_IZR in HX0; lia).
  unfold rel in Hrel. rewrite (Rabs_pos_eq X) in Hrel by lra. unfold gamma in Hrel.
  set (a := (11 * INR (shapes m) + 1) * u) in *.
  assert (HaN : a <= N * u) by (unfold a, N; nra).
  assert (Ha : 0 <= a <= / 8) by (split; [unfold a; nra | lra]).
  apply Rabs_le_inv in Hrel as [Hlo Hhi].
  assert (Ha7 : a / (1 - a) <= / 7).
  { apply Rmult_le_reg_r with (1 - a); [lra|]. replace (a / (1 - a) * (1 - a)) with a by (field; lra). lra. }
  assert (Hy0 : 0 <= y).
  { assert (a / (1 - a) * X <= / 7 * X) by (apply Rmult_le_compat_r; lra). lra. }
  (* N u y < 1/4, since N <= 2^c and u 2^(prec - 2) = 1/4. *)
  assert (Hq : u * bpow radix2 (prec - 2) = / 4).
  { unfold u. rewrite Rmult_assoc, <- bpow_plus. replace (- prec + 1 + (prec - 2))%Z with (-1)%Z by lia.
    simpl. lra. }
  assert (Hsplit : bpow radix2 (prec - 2) = bpow radix2 c * bpow radix2 (prec - 2 - c)).
  { rewrite <- bpow_plus. f_equal. lia. }
  assert (HNuy : N * u * y < / 4).
  { assert (0 < bpow radix2 (prec - 2 - c)) by apply bpow_gt_0.
    apply Rle_lt_trans with (bpow radix2 c * u * y).
    - apply Rmult_le_compat_r; [exact Hy0|]. apply Rmult_le_compat_r; [exact Hu0 | exact HN].
    - rewrite <- Hq, Hsplit. assert (0 < bpow radix2 c) by apply bpow_gt_0.
      replace (u * (bpow radix2 c * bpow radix2 (prec - 2 - c))) with (bpow radix2 c * u * bpow radix2 (prec - 2 - c))
        by ring.
      apply Rmult_lt_compat_l; [nra | exact Hy]. }
  (* |y - X| <= a y / (1 - 2 a) < 1/3. *)
  assert (HXle : X * (1 - 2 * a) <= y * (1 - a)).
  { assert (a / (1 - a) * X * (1 - a) = a * X) by (field; lra).
    assert (X - y <= a / (1 - a) * X) by lra.
    assert ((X - y) * (1 - a) <= a / (1 - a) * X * (1 - a)) by (apply Rmult_le_compat_r; lra). nra. }
  assert (Hg : a / (1 - a) * X <= a * y / (1 - 2 * a)).
  { apply Rmult_le_reg_r with ((1 - a) * (1 - 2 * a)); [nra|].
    replace (a / (1 - a) * X * ((1 - a) * (1 - 2 * a))) with (a * (X * (1 - 2 * a))) by (field; lra).
    replace (a * y / (1 - 2 * a) * ((1 - a) * (1 - 2 * a))) with (a * (y * (1 - a))) by (field; lra).
    apply Rmult_le_compat_l; lra. }
  assert (Hthird : a * y / (1 - 2 * a) < / 3).
  { apply Rmult_lt_reg_r with (1 - 2 * a); [lra|]. replace (a * y / (1 - 2 * a) * (1 - 2 * a)) with (a * y)
      by (field; lra).
    assert (a * y <= N * u * y) by (apply Rmult_le_compat_r; lra). lra. }
  (* fl(y - 1/2) is within u y < 1/52 of y - 1/2, so in (X - 1, X). *)
  assert (Huy : u * y < / 52).
  { assert (13 * (u * y) <= N * u * y) by (replace (N * u * y) with (N * (u * y)) by ring; apply Rmult_le_compat_r; nra).
    lra. }
  pose proof (fl_err (y - / 2)) as Hfl. rewrite (Rabs_pos_eq (y - / 2)) in Hfl by lra.
  apply Rabs_le_inv in Hfl as [Hfl_lo Hfl_hi].
  assert (u * (y - / 2) <= u * y) by (apply Rmult_le_compat_l; lra).
  unfold to_integer. f_equal. apply Zceil_imp. rewrite minus_IZR, <- Hz. simpl. lra.
Qed.

End Bound.
