import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "verify"))
import verify_zero_float as vzf


def test_suite1_nontracial_tilted_qubit():
    r = vzf.suite1_nontracial_tilted_qubit()
    assert r["HARM_exact_identity_alpha_1_and_kappa_1"] is True
    assert r["SLD_kappa_500_lt_minus_33"] is True
    assert r["strict_5_metric_delta_and_c_ordering_certified"] is True


def test_suite2_simultaneous_healing_nogo():
    r = vzf.suite2_simultaneous_healing_nogo()
    assert r["simultaneous_healing_nogo_verified"] is True


def test_suite3_pauli_weight_and_ising():
    r = vzf.suite3_pauli_weight_cancellation_and_ising_finite_om()
    assert r["pauli_weight_cancellation_n2_n3_exact"] is True
    assert r["uncoupled_n2_r2_Om100_kappa_SLD_in_49_51_over_100"] is True
    assert r["uncoupled_n2_r20_Om500_HARM_lt_minus_2_5"] is True
    assert r["uncoupled_n2_r20_Om500_SLD_lt_minus_1_5"] is True
    assert r["entangling_ZZ_Om100_kappa_SLD_lt_minus_68"] is True


def test_suite4_ising_graphs_and_stars():
    r = vzf.suite4_ising_graphs_and_stars()
    assert r["internal_edge_commutation_all_4_signs_exact"] is True
    assert r["K2_full_15x15_lam2_1_2_nullity"] >= 1
    assert r["P3_full_63x63_lam2_4_3_nullity"] >= 1
    assert r["S4_all_14_cuts_lam2_9_4_attained"] >= 1
    assert r["K4_all_14_cuts_lam2_9_4_attained"] >= 1
    assert r["C4_all_14_cuts_lam2_2_attained"] >= 1
    assert r["C4_K22_reduced_3x3_lam2_2_nullity"] == 2
    assert len(r["stars_Tk_k1_to_k8_certified"]) == 7


def test_suite5_ghz_biclique():
    r = vzf.suite5_ghz_biclique_coherence()
    assert r["ghz_commutator_2p_verified_p1_p2_p3"] is True
    assert r["K23_lam2_18_5_beats_S4_16_5"] is True
    assert r["K36_optimal_1_to_2_lam2_12_beats_S8_64_9"] is True


def test_suite6_ast_audit():
    r = vzf.suite6_ast_audit()
    assert r["status"] == "ZERO_FLOAT_AST_CLEAN"
    assert r["float_consts"] == 0
