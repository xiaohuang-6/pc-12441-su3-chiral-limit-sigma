#!/usr/bin/env python3
"""38 adversarial math, physics, schema, and SHA-256 manifest tamper tests for PC-12441.

Every test constructs an isolated temporary copy (or in-memory mutation) and verifies that
our validation gates REJECT the tampered artifact. Zero mutations touch the working repo.
"""
from __future__ import annotations

import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__:
    print("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.", file=sys.stderr)
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent


def _expect_fail(name: str, fn) -> None:
    try:
        fn()
    except Exception:
        return
    raise AssertionError(f"TAMPER_NOT_REJECTED: {name}")


def _validate_t1(d: dict) -> None:
    assert d["schema"] == "pc-12441/t1-v1"
    assert d["all_passed"] is True
    assert d["n_checks"] == len(d["checks"]) and d["n_checks"] >= 35
    assert all(v is True for v in d["checks"].values())
    assert d["bce99_su3_mapping"]["su3_basis_K4_K6_zero"]["d5"] == "-16*C2"
    assert d["su2_bce99_eq53"]["r6"] == "6*C3 + 2*C4"
    assert d["su3_double_logs"]["I"]["ls2"] == "75/256"
    assert d["su3_double_logs"]["S"]["ls2"] == "15/512"
    for rep in ("I", "S", "A", "SA", "SS", "AA"):
        assert d["checks"][f"unitarity_1L_{rep}_l{d['partial_waves'][rep]['l']}"] is True
        assert d["checks"][f"unitarity_2L_{rep}_l{d['partial_waves'][rep]['l']}"] is True
    assert d["checks"]["su3_CH_L0_I"] is True
    assert d["checks"]["su3_CH_K4_K6_I"] is True
    assert d["checks"]["nnlo_RG_BCE99_Table3_Table4_exact"] is True
    assert d["checks"]["sheet_V_unique_rim_adjacency_2L"] is True
    # Check exact t2_I closed form contains n*s/(32*pi)
    assert d["partial_waves"]["I"]["t2_closed_form"] == "n*s/(32*pi)"
    assert d["partial_waves"]["S"]["t2_closed_form"] == "n*s/(64*pi)"
    assert d["partial_waves"]["SS"]["t2_closed_form"] == "-s/(32*pi)"


def _validate_t2(d: dict) -> None:
    assert d["schema"] == "pc-12441/t2-v1"
    assert d["dps"] >= 80
    r8 = d["repro_8095_check"]
    assert abs(r8["GNP02_1L_I_re"] - 312.018) < 0.01
    assert abs(r8["GNP02_1L_I_im"] - (-144.723)) < 0.01
    assert abs(r8["GNP02_1L_S_re"] - 421.512) < 0.01
    assert abs(r8["GNP02_1L_II_re"] - 414.997) < 0.01
    assert len(d["lec_scan"]) == 12
    be_i = d["lec_scan"]["BE14_NNLO"]["at_native"]["2L_C_I"]
    assert be_i["certified"] is True
    assert be_i["final_K_rad_MeV"] < 1e-40
    assert be_i["contraction_sup"] < 1.0
    assert 200.0 < be_i["re_MeV"] < 400.0
    assert -250.0 < be_i["im_MeV"] < -50.0
    assert d["origin_disks"]["BE14_F71_2L_C"]["all_8_sheets_pole_free_R_MeV"] > 100.0
    assert d["origin_disks"]["BE14_F71_2L_C"]["singlet_V_pole_free_R_MeV"] > 150.0
    assert d["winding_counts"]["GNP02_F80_1L_box_1_1200_m700_m1"]["V"] == 2
    assert d["winding_counts"]["GNP02_F80_1L_box_1_1200_m700_m1"]["I"] == 0
    for em, dists in d["rim_adjacency_2L_BE14_F71"].items():
        assert dists["V"] < 1e-6
        assert all(dists[k] > 0.1 for k in dists if k != "V")
    assert d["sheetI_uhp_audit"]["GNP02_1L_I_uhp_poles"] == 0
    assert d["sheetI_uhp_audit"]["BE14_2L_I_uhp_poles"] == 1
    assert d["sheetI_uhp_audit"]["BE14_2L_S_uhp_poles"] == 1
    # Verify exact monotonic decreasing mass in large-n_f singlet 1L pure-loop trend
    nfs = [r["1L_BE14"]["re_MeV"] for r in d["large_nf_trajectory_F71"]]
    assert all(nfs[i] > nfs[i + 1] for i in range(len(nfs) - 1))
    # Verify perturbative 2L RG invariance error < 1e-65 across all mu
    for row in d["mu_rg_scan_BE14_F71"]:
        assert row["pert_t4_rg_err"] < 1e-65
        assert row["pert_t6_rg_err"] < 1e-65
    # Verify 16 corners in C hypercube
    assert d["C_hypercube_20e6_BE14_F71"]["I"]["count"] == 16


def _validate_t3(d: dict) -> None:
    assert d["schema"] == "pc-12441/t3-v1"
    cm = d["su3_crossing_matrix"]
    assert cm["C_st_squared_is_I"] is True
    assert cm["C_su_equals_P_Cst_P"] is True
    assert cm["C_st_maps_LO_T2_exactly"] is True
    assert cm["row_sums_8_0_0_0_0"] is True
    dr = d["dispersion_roy_type"]
    assert dr["exact_1L_Roy_identity_err_with_UV_rem"] < 1e-40
    assert dr["exact_2L_doublelog_disp_rel_err"] < 1e-4
    kd = dr["SP_Roy_kernel_derivation"]
    assert kd["residue_1_over_sp_plus_t_cancels_identically"] is True
    assert kd["exact_LO_subtraction_matches_T2"] is True
    assert kd["u_over_t_ratios"] == {"k_00": 1, "k_01": -1, "k_10": -1, "k_11": 1}
    assert all(v["rel_err"] < 1e-6 for v in kd["exact_1L_ChPT_5ch_verify_L2_1e6"].values())
    cs_sub = dr["crossing_symmetric_O_p4_subtraction_subspace"]
    assert cs_sub["rank"] == 3
    assert cs_sub["nullspace_constraints_Nb_eq_0"] == [[1, -5, -4, 20, 0], [-1, -4, -16, 0, 9]]
    sp_runs = dr["single_pass_IAM_driven_Roy_type"]
    assert len(sp_runs) == 6
    assert all(r["iterated"] is False and r["self_consistent"] is False for r in sp_runs)
    assert all(r["pole_bsub_zero_residual"] < 1e-12 and r["pole_bsub_zero_crossing_viol_Nb"] == 0.0 for r in sp_runs)
    assert all(r["cs3_IAM_fitted_S_M_m0p04"]["fitted_to_IAM"] is True and r["cs3_IAM_fitted_S_M_m0p04"]["independent_of_IAM"] is False for r in sp_runs)
    assert all(r["cs3_IAM_fitted_S_M_m0p04"]["crossing_viol_Nb_norm"] < 1e-12 for r in sp_runs)
    b0_runs = dr["iterated_exact_twice_subtracted_b0"]
    assert len(b0_runs) == 6
    assert all(r["iterated"] is True and r["self_consistent"] is True and r["fitted_to_IAM"] is False for r in b0_runs)
    assert all(r["crossing_viol_Nb_norm"] == 0.0 and r["max_fixed_point_residual"] < 1e-11 and r["pole_residual"] < 1e-12 for r in b0_runs)
    cs3_runs = dr["iterated_cs3_IAM_fitted_SM_scan"]
    assert len(cs3_runs) == 10
    assert all(r["fitted_to_IAM"] is True and r["independent_of_IAM"] is False and r["crossing_viol_Nb_norm"] < 1e-12 for r in cs3_runs)
    w_runs = dr["withdrawn_indep5_crossing_violation_audit"]
    assert len(w_runs) == 4 and all(r["withdrawn"] is True and r["crossing_viol_Nb_norm"] > 1.0 for r in w_runs)
    dc = d["dilaton_chpt"]
    assert abs(dc["su3_FD_over_F0_crit_singlet_signflip"] - (7.0 / 3.0) ** 0.5) < 1e-10
    assert dc["su3_FD_over_F0_crit_27_repulsive"] == 1.0
    assert dc["dilaton_positivity_d2_identity_verified"] is True
    assert abs(dc["stegeman_zwicky_2512_table2_audit"]["chi2_over_6_calc"] - 0.6627) < 0.01


def _validate_audit(d: dict) -> None:
    assert d["schema"] == "pc-12441/audit-v1"
    assert d["n_checked_by_calculation"] == len(d["checked_by_calculation"])
    assert d["n_flagged"] == sum(1 for c in d["checked_by_calculation"] if c["flagged"])
    assert d["n_flagged"] >= 3
    for c in d["checked_by_calculation"]:
        assert "verified" not in c and "confirmed" not in c
        exp_flag = c["rel_diff"] > c["tol_rel"]
        assert c["flagged"] == exp_flag


def _validate_hpc(d: dict) -> None:
    assert d["classification"] == "synthetic_toy_benchmark_no_qcd_input"
    assert d["total_rows"] == 48000
    assert d["total_trajectories"] == 1200
    assert d["max_unitarity_err_above_both_thresholds"] < 1e-10


def main() -> None:
    t1 = json.loads((ROOT / "data" / "results_t1.json").read_text())
    t2 = json.loads((ROOT / "data" / "results_t2.json").read_text())
    t3 = json.loads((ROOT / "data" / "results_t3.json").read_text())
    aud = json.loads((ROOT / "data" / "audit_report.json").read_text())
    hpc = json.loads((ROOT / "data" / "hpc_pivot_audit.json").read_text())

    # Sanity: untampered must pass!
    _validate_t1(t1); _validate_t2(t2); _validate_t3(t3); _validate_audit(aud); _validate_hpc(hpc)

    tests = []
    def add(name, fn):
        tests.append((name, fn))

    # T1 mutations (1..8)
    def m1(): x = copy.deepcopy(t1); x["all_passed"] = False; _validate_t1(x)
    def m2(): x = copy.deepcopy(t1); x["checks"]["unitarity_2L_I_l0"] = False; _validate_t1(x)
    def m3(): x = copy.deepcopy(t1); x["checks"]["su3_CH_L0_I"] = False; _validate_t1(x)
    def m4(): x = copy.deepcopy(t1); x["checks"]["su3_CH_K4_K6_I"] = False; _validate_t1(x)
    def m5(): x = copy.deepcopy(t1); x["checks"]["nnlo_RG_BCE99_Table3_Table4_exact"] = False; _validate_t1(x)
    def m6(): x = copy.deepcopy(t1); x["partial_waves"]["I"]["t2_closed_form"] = "n*s/(16*pi)"; _validate_t1(x)
    def m7(): x = copy.deepcopy(t1); x["bce99_su3_mapping"]["su3_basis_K4_K6_zero"]["d5"] = "+16*C2"; _validate_t1(x)
    def m8(): x = copy.deepcopy(t1); x["su2_bce99_eq53"]["r6"] = "6*C3 - 2*C4"; _validate_t1(x)
    add("T1_all_passed_false", m1); add("T1_unitarity_2L_I_flip", m2)
    add("T1_CH_L0_flip", m3); add("T1_CH_K4_K6_flip", m4)
    add("T1_RG_BCE99_flip", m5); add("T1_wrong_t2_I_factor", m6)
    add("T1_wrong_d5_sign", m7); add("T1_wrong_r6_sign", m8)

    # T2 mutations (9..18)
    def m9(): x = copy.deepcopy(t2); x["repro_8095_check"]["GNP02_1L_I_re"] = 320.0; _validate_t2(x)
    def m10(): x = copy.deepcopy(t2); x["lec_scan"]["BE14_NNLO"]["at_native"]["2L_C_I"]["contraction_sup"] = 1.01; _validate_t2(x)
    def m11(): x = copy.deepcopy(t2); x["lec_scan"]["BE14_NNLO"]["at_native"]["2L_C_I"]["final_K_rad_MeV"] = 1e-10; _validate_t2(x)
    def m12(): x = copy.deepcopy(t2); x["lec_scan"]["BE14_NNLO"]["at_native"]["2L_C_I"]["certified"] = False; _validate_t2(x)
    def m13(): x = copy.deepcopy(t2); x["origin_disks"]["BE14_F71_2L_C"]["all_8_sheets_pole_free_R_MeV"] = 0.0; _validate_t2(x)
    def m14(): x = copy.deepcopy(t2); x["winding_counts"]["GNP02_F80_1L_box_1_1200_m700_m1"]["V"] = 1; _validate_t2(x)
    def m15(): x = copy.deepcopy(t2); x["rim_adjacency_2L_BE14_F71"]["400"]["II"] = 1e-9; _validate_t2(x)
    def m16(): x = copy.deepcopy(t2); x["sheetI_uhp_audit"]["GNP02_1L_I_uhp_poles"] = 1; _validate_t2(x)
    def m17(): x = copy.deepcopy(t2); x["mu_rg_scan_BE14_F71"][0]["pert_t6_rg_err"] = 1e-10; _validate_t2(x)
    def m18(): x = copy.deepcopy(t2); x["large_nf_trajectory_F71"][1]["1L_BE14"]["re_MeV"] = 999.0; _validate_t2(x)
    add("T2_gnp02_8095_shift", m9); add("T2_krawczyk_contraction_ge_1", m10)
    add("T2_krawczyk_rad_loose", m11); add("T2_krawczyk_uncert", m12)
    add("T2_origin_disk_zero", m13); add("T2_winding_V_wrong", m14)
    add("T2_rim_adj_II_spoof", m15); add("T2_sheetI_ghost", m16)
    add("T2_rg_mu_drift", m17); add("T2_large_nf_nonmonotonic", m18)

    # T3 mutations (19..28)
    def m19(): x = copy.deepcopy(t3); x["su3_crossing_matrix"]["C_st_squared_is_I"] = False; _validate_t3(x)
    def m20(): x = copy.deepcopy(t3); x["dispersion_roy_type"]["exact_1L_Roy_identity_err_with_UV_rem"] = 1e-6; _validate_t3(x)
    def m21(): x = copy.deepcopy(t3); x["dispersion_roy_type"]["exact_2L_doublelog_disp_rel_err"] = 0.05; _validate_t3(x)
    def m22(): x = copy.deepcopy(t3); x["dilaton_chpt"]["su3_FD_over_F0_crit_singlet_signflip"] = 1.0; _validate_t3(x)
    def m23(): x = copy.deepcopy(t3); x["dilaton_chpt"]["dilaton_positivity_d2_identity_verified"] = False; _validate_t3(x)
    def m24(): x = copy.deepcopy(t3); x["dilaton_chpt"]["stegeman_zwicky_2512_table2_audit"]["chi2_over_6_calc"] = 2.5; _validate_t3(x)
    def m31(): x = copy.deepcopy(t3); x["dispersion_roy_type"]["SP_Roy_kernel_derivation"]["residue_1_over_sp_plus_t_cancels_identically"] = False; _validate_t3(x)
    def m32(): x = copy.deepcopy(t3); x["dispersion_roy_type"]["SP_Roy_kernel_derivation"]["u_over_t_ratios"]["k_01"] = 1; _validate_t3(x)
    def m33(): x = copy.deepcopy(t3); x["dispersion_roy_type"]["single_pass_IAM_driven_Roy_type"][0]["self_consistent"] = True; _validate_t3(x)
    def m34(): x = copy.deepcopy(t3); x["dispersion_roy_type"]["iterated_exact_twice_subtracted_b0"][0]["max_fixed_point_residual"] = 1e-3; _validate_t3(x)
    def m35(): x = copy.deepcopy(t3); x["dispersion_roy_type"]["crossing_symmetric_O_p4_subtraction_subspace"]["rank"] = 5; _validate_t3(x)
    def m36(): x = copy.deepcopy(t3); x["dispersion_roy_type"]["iterated_exact_twice_subtracted_b0"][0]["crossing_viol_Nb_norm"] = 0.5; _validate_t3(x)
    def m37(): x = copy.deepcopy(t3); x["dispersion_roy_type"]["iterated_cs3_IAM_fitted_SM_scan"][0]["independent_of_IAM"] = True; _validate_t3(x)
    def m38(): x = copy.deepcopy(t3); x["dispersion_roy_type"]["withdrawn_indep5_crossing_violation_audit"][0]["withdrawn"] = False; _validate_t3(x)
    add("T3_crossing_sq_false", m19); add("T3_1L_roy_err_high", m20)
    add("T3_2L_disp_err_high", m21); add("T3_dchpt_wrong_crit_ratio", m22)
    add("T3_dilaton_pos_false", m23); add("T3_2512_chi2_wrong", m24)
    add("T3_roy_residue_cancel_false", m31); add("T3_roy_ut_ratio_wrong", m32)
    add("T3_single_pass_mislabeled_sc", m33); add("T3_iterated_roy_res_high", m34)
    add("T3_cs_subspace_rank_wrong", m35); add("T3_b0_crossing_viol", m36)
    add("T3_cs3_mislabeled_indep", m37); add("T3_indep5_not_withdrawn", m38)

    # Audit & HPC mutations (25..27)
    def m25(): x = copy.deepcopy(aud); x["checked_by_calculation"][0]["flagged"] = True; _validate_audit(x)
    def m26(): x = copy.deepcopy(aud); x["checked_by_calculation"][0]["verified"] = True; _validate_audit(x)
    def m27(): x = copy.deepcopy(hpc); x["classification"] = "full_qcd_result"; _validate_hpc(x)
    add("T4_audit_flag_mismatch", m25); add("T4_hardcoded_verified_bool", m26)
    add("T4_hpc_toy_misclassified", m27)

    # Subprocess / Manifest / -O / PYTHONOPTIMIZE tamper tests (28..30)
    def m28():
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "repo"
            shutil.copytree(ROOT, dst, ignore=shutil.ignore_patterns(".git", "__pycache__"))
            f = dst / "data" / "results_t1.json"
            f.write_text(f.read_text() + " ")
            r = subprocess.run([sys.executable, str(dst / "scripts" / "build_manifest.py"), "--verify"],
                               capture_output=True, text=True)
            if r.returncode != 0:
                raise RuntimeError("rejected as expected")

    def m29():
        r = subprocess.run([sys.executable, "-O", str(ROOT / "scripts" / "t1_nnlo_sun_algebra.py")],
                           capture_output=True, text=True)
        if r.returncode == 2:
            raise RuntimeError("refused -O as expected")

    def m30():
        env = dict(os.environ); env["PYTHONOPTIMIZE"] = "1"
        r = subprocess.run([sys.executable, str(ROOT / "scripts" / "t2_arb_twoloop_poles.py")],
                           capture_output=True, text=True, env=env)
        if r.returncode == 2:
            raise RuntimeError("refused PYTHONOPTIMIZE=1 as expected")

    add("MANIFEST_byte_tamper_rejected", m28)
    add("PY_O_refused_exit2", m29)
    add("PYTHONOPTIMIZE_1_refused_exit2", m30)

    for nm, fn in tests:
        _expect_fail(nm, fn)
    print(f"TAMPER_TESTS_REJECTED={len(tests)}/{len(tests)}")


if __name__ == "__main__":
    main()
