(* Copyright Jeremy W. Murphy 2026.
   Distributed under the Boost Software License, Version 1.0.
   (See accompanying file LICENSE_1_0.txt or copy at
   https://www.boost.org/LICENSE_1_0.txt) *)

(* The constants gamma_k = k u / (1 - k u) of Higham, "Accuracy and Stability of Numerical Algorithms", section 3.1,
   for a unit roundoff u, and the facts about them that the error analysis uses. *)
From Coq Require Import Reals Lra Psatz.
Open Scope R_scope.

Section Gamma.

Variable u : R.
Hypothesis u_ge_0 : 0 <= u.

Definition gamma (k : R) : R := k * u / (1 - k * u).

Lemma one_plus_gamma : forall k, k * u < 1 -> 1 + gamma k = / (1 - k * u).
Proof. intros k H. unfold gamma. field. lra. Qed.

Lemma gamma_0 : gamma 0 = 0.
Proof. unfold gamma, Rdiv. rewrite !Rmult_0_l. reflexivity. Qed.

Lemma gamma_ge_0 : forall k, 0 <= k -> k * u < 1 -> 0 <= gamma k.
Proof.
  intros k Hk H. unfold gamma, Rdiv. apply Rmult_le_pos.
  - nra.
  - apply Rlt_le, Rinv_0_lt_compat. lra.
Qed.

Lemma gamma_le : forall a b, 0 <= a <= b -> b * u < 1 -> gamma a <= gamma b.
Proof.
  intros a b Hab Hb.
  assert (a * u < 1) by nra.
  cut (1 + gamma a <= 1 + gamma b); [lra|].
  rewrite !one_plus_gamma by assumption.
  apply Rinv_le_contravar; nra.
Qed.

(* Higham, Lemma 3.3: (1 + gamma_a)(1 + gamma_b) <= 1 + gamma_(a+b). *)
Lemma gamma_mul : forall a b, 0 <= a -> 0 <= b -> (a + b) * u < 1 ->
  (1 + gamma a) * (1 + gamma b) <= 1 + gamma (a + b).
Proof.
  intros a b Ha Hb H.
  assert (a * u < 1) by nra. assert (b * u < 1) by nra.
  rewrite !one_plus_gamma by assumption.
  rewrite <- Rinv_mult.
  assert (0 <= a * u * (b * u)) by (apply Rmult_le_pos; nra).
  apply Rinv_le_contravar; nra.
Qed.

(* gamma_a + gamma_b + gamma_a gamma_b <= gamma_(a+b). *)
Lemma gamma_add : forall a b, 0 <= a -> 0 <= b -> (a + b) * u < 1 ->
  gamma a + gamma b + gamma a * gamma b <= gamma (a + b).
Proof. intros a b Ha Hb H. pose proof (gamma_mul a b Ha Hb H). nra. Qed.

Lemma u_le_gamma_1 : u < 1 -> u <= gamma 1.
Proof.
  intros H. unfold gamma. rewrite Rmult_1_l. unfold Rdiv.
  rewrite <- (Rmult_1_r u) at 1. apply Rmult_le_compat_l; [lra|].
  rewrite <- Rinv_1. apply Rinv_le_contravar; lra.
Qed.

(* (1 + gamma_k)^n <= 1 + gamma_(n k). *)
Lemma gamma_pow : forall n k, 0 <= k -> INR n * k * u < 1 -> (1 + gamma k) ^ n <= 1 + gamma (INR n * k).
Proof.
  induction n as [|n IH]; intros k Hk H.
  - simpl. rewrite Rmult_0_l, gamma_0. lra.
  - rewrite S_INR in *. simpl pow.
    assert (0 <= INR n) by apply pos_INR.
    assert (INR n * k * u < 1) by nra.
    assert (0 <= gamma k) by (apply gamma_ge_0; nra).
    apply Rle_trans with ((1 + gamma k) * (1 + gamma (INR n * k))).
    + apply Rmult_le_compat_l; [lra|]. apply IH; assumption.
    + replace ((INR n + 1) * k) with (k + INR n * k) by ring.
      apply gamma_mul; nra.
Qed.

(* Bernoulli's inequality. *)
Lemma bernoulli : forall n, u <= 1 -> 1 - INR n * u <= (1 - u) ^ n.
Proof.
  induction n as [|n IH]; intros H.
  - simpl. lra.
  - rewrite S_INR. simpl pow.
    specialize (IH H). assert (0 <= INR n) by apply pos_INR.
    assert (0 <= INR n * (u * u)) by (apply Rmult_le_pos; nra).
    apply Rle_trans with ((1 - u) * (1 - INR n * u)); [nra|].
    apply Rmult_le_compat_l; lra.
Qed.

(* If (1 - u)^n T <= S then T <= (1 + gamma_n) S. *)
Lemma unround : forall n T S, u <= 1 -> 0 <= T -> (1 - u) ^ n * T <= S -> INR n * u < 1 ->
  T <= (1 + gamma (INR n)) * S.
Proof.
  intros n T S H HT HS Hn.
  pose proof (bernoulli n H) as Hb.
  rewrite one_plus_gamma by assumption.
  apply (Rmult_le_reg_l (1 - INR n * u)); [lra|].
  rewrite <- Rmult_assoc, Rinv_r, Rmult_1_l by lra.
  nra.
Qed.

End Gamma.

Lemma pow_le_1_mono : forall q j k, 0 <= q <= 1 -> (j <= k)%nat -> q ^ k <= q ^ j.
Proof.
  intros q j k Hq Hjk. induction Hjk as [|k Hjk IH].
  - lra.
  - simpl. assert (0 <= q ^ k) by (apply pow_le; lra). nra.
Qed.
