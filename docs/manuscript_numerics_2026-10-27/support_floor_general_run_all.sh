#!/bin/bash
U=.; E=$U/experiments   # run from the repository root
H10=$U/hamiltonians/N2_at_different_stretch_distances/10o/minimal_examples_no_cheating_orbenes
H14=$U/hamiltonians/N2_at_different_stretch_distances/14o/minimal_examples_no_cheating_orbenes
S=docs/manuscript_numerics_2026-10-27/support_floor_general.py
echo "# run $(date -u +%FT%TZ)"
# Fe2S2 cross-check of the first implementation
python3 -I $S $U/hamiltonians/Fe2S2/FFP/fe2s2_10e10o_casscf_FCIDUMP_20260805 -116.51718030417177 --full \
  capped $E/Fe2S2_sweep_end_to_end_2026-10-21/ucsf_cache/ucsf__fe2s2_10e10o_casscf_FCIDUMP_20260805__csf0-9__ucsf0-9__senmax10__mp20.0__avoFalse__ampen-csf__e9960717 \
  legacy $E/Fe2S2_sweep_important_reruns/ucsf_cache/ucsf__fe2s2_10e10o_casscf_FCIDUMP_20260805__csf0-9__ucsf0-9__senmax10__mp20.0__avoFalse__ampen-csf__9f17d0fd
python3 -I $S $H10/n2_1_10_ccpvdz_10o10e_FCIDUMP -109.04823164388019 --full \
  capped $E/N2_sweep_end_to_end_2026-10-22/ucsf_cache/ucsf__n2_1_10_ccpvdz_10o10e_FCIDUMP__csf0-9__ucsf0-9__senmax6__mp20.0__avoFalse__ampen-csf__8c61920e \
  legacy $E/N2_sweep_important_reruns/ucsf_cache/ucsf__n2_1_10_ccpvdz_10o10e_FCIDUMP__csf0-9__ucsf0-9__senmax6__mp20.0__avoFalse__ampen-csf__9246369a
python3 -I $S $H10/n2_1_50_ccpvdz_10o10e_FCIDUMP -108.92301971830987 --full \
  capped $E/N2_sweep_end_to_end_2026-10-22/ucsf_cache/ucsf__n2_1_50_ccpvdz_10o10e_FCIDUMP__csf0-9__ucsf0-9__senmax6__mp20.0__avoFalse__ampen-csf__57133246 \
  legacy $E/N2_sweep_important_reruns/ucsf_cache/ucsf__n2_1_50_ccpvdz_10o10e_FCIDUMP__csf0-9__ucsf0-9__senmax6__mp20.0__avoFalse__ampen-csf__a50e3de9
python3 -I $S $H10/n2_2_50_ccpvdz_10o10e_FCIDUMP -108.75703369194126 --full \
  capped $E/N2_sweep_end_to_end_2026-10-22/ucsf_cache/ucsf__n2_2_50_ccpvdz_10o10e_FCIDUMP__csf0-9__ucsf0-9__senmax6__mp20.0__avoFalse__ampen-csf__bd128f39 \
  legacy $E/N2_sweep_important_reruns/ucsf_cache/ucsf__n2_2_50_ccpvdz_10o10e_FCIDUMP__csf0-9__ucsf0-9__senmax6__mp20.0__avoFalse__ampen-csf__b27abd71
python3 -I $S $H14/n2_1_10_ccpvdz_14o10e_FCIDUMP -109.1147362994588 \
  capped $E/N2_14o_sweep_psi0_referenced_angles/ucsf_cache/ucsf__n2_1_10_ccpvdz_14o10e_FCIDUMP__csf0-13__ucsf0-13__senmax8__mp20.0__avoFalse__ampen-csf__csfspan1e-12__a61323fa
python3 -I $S $H14/n2_1_50_ccpvdz_14o10e_FCIDUMP -108.99221111838293 \
  capped $E/N2_14o_sweep_psi0_referenced_angles/ucsf_cache/ucsf__n2_1_50_ccpvdz_14o10e_FCIDUMP__csf0-13__ucsf0-13__senmax8__mp20.0__avoFalse__ampen-csf__csfspan1e-12__81e9a540
python3 -I $S $H14/n2_2_50_ccpvdz_14o10e_FCIDUMP -108.82052344375998 \
  capped $E/N2_14o_sweep_psi0_referenced_angles/ucsf_cache/ucsf__n2_2_50_ccpvdz_14o10e_FCIDUMP__csf0-13__ucsf0-13__senmax8__mp20.0__avoFalse__ampen-csf__csfspan1e-12__41a6e1c4
echo "# done $(date -u +%FT%TZ)"
