# Resolution log
1. Wrote clean-room verifier `../final_resolution/verification/verify_independent.py` (numpy; fixed seeds; sha256 of script in log).
2. First run produced spurious Prop 5(b) failures; traced to my own sign error and a mistyped c2 (read constant from the rendered PDF page 3), and a doubled square in the Prop 2 check. Fixed; rerun: 0 violations (ISS-012).
3. New exploratory experiment ID FPC-VER-001 (Theorem 7, Lemma 4). Outputs: out_FPC-VER-001/{verification_log.json, raw_theorem7_n*.npz}.
4. ISS-001, 002, 009, 010, 011, 013 not resolved; reasons in register.
