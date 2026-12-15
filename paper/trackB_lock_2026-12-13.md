# Track B lock file (2026-12-15)

Light pre-registration for the author's own use. The timestamp is a public GitHub tag, not an external registry. This file was written before any `Response_*` or `AnonymDeath` cell was read for the audit.

LOOKUP_SHA256: 2aa72800436adc77263f7db38731846d9a135bd189a8c93a73e2f9652b6411db
AUDIT_SCRIPT_SHA256: c29ef9eff83b90395c01795e1bf56e04a27ef7f6750e7657866ae83289f8fc6c
PLAN_SHA256: 16992e00a4dc8be4af86cfc9ce60fb55c296f10d2b24d74e1914c3770501a14e
EXPOSURE_NOTE_SHA256: 123c1365529658c8ae88c4354f22a17fc99c4fb5da6a263f3a10235e81e59900
TESTS_SHA256: a6f82754dea5a8453ad8bc89f7350a01640cfce2870040497f12291908798f90
REGISTRATION_URL: https://github.com/vihansanthosh516-byte/Glioblastoma-Anisotropic-PDE-Adaptive-Therapy/releases/tag/prereg-light-2026-12-15
PREREG_TYPE: light (public git tag; for author use only; not an external registry)
PROVENANCE: later_or_no_reply (TCIA not contacted)

## Hashes
- All hashes are SHA-256 of the file with CRLF converted to LF.
- `src/trackB_audit.py` checks LOOKUP, AUDIT_SCRIPT and PLAN, and refuses to run on any mismatch.
- It does not check EXPOSURE_NOTE or TESTS. Those two are recorded here for the audit trail.
- The full manifest, including [D], [P], [F2] and the scripts that produced them, is in `paper/trackB_lock_DRAFT_2026-12-13.md`, section 1.
- Files covered:
  - lookup: `src/trackB_label_lookup.json`
  - script: `src/trackB_audit.py`
  - plan: `paper/trackB_plan_loop5_2026-12-14.md`
  - exposure note: `paper/trackB_exposure_note_2026-12-13.md`
  - tests: `tests/test_trackB_audit.py`

## Exposure (from the exposure note)
- B1 is partly exposed: crude all-row counts were seen (96 patients with a progression label; 40 of them with a later non-progression label).
- B2 is exposed: 33 patients with any pseudo-progression label were seen.
- B is not confirmatory.

## Run commands (plan section 15, step 7)
1. `.venv\Scripts\python.exe src\trackB_audit.py --denominators-only`. Log the counts.
2. `.venv\Scripts\python.exe src\trackB_audit.py --provenance later_or_no_reply`. Run once.

Before step 1, the tag `prereg-light-2026-12-15` must exist on GitHub. It must point to a commit that contains this file and every file hashed above. The script checks only the URL format, not that the tag exists.

## Deviations from plan loop 5 (recorded before any label cell was read)
1. **Registration** (plan section 15, step 4): the plan requires OSF or AsPredicted. A public GitHub release tag replaces it. This is a weaker timestamp: the author controls the repository, and a tag can be deleted and recreated.
2. **Provenance question** (plan section 8; section 15, step 6): the TCIA question was **not sent**. Provenance at the freeze is `later_or_no_reply`, so the headline carries the sentence: "Label timing is undocumented; these are label-consistency figures, not clinical rates."
3. **Data dictionary** (plan section 15, step 3): the TCIA data dictionary and descriptor were **not downloaded**, so no label-definition text is quoted here. The meanings of the labels, including the compound labels and blank cells, are undocumented.
4. **Searches** (plan section 10.2; section 15, step 5): the 10.2 searches were **not run**, and the three ML papers were not screened. Section 10.3 is not finalised. Any novelty or "replication" status stays unverified.
5. **Fixed exposure field in the audit script**: the script's `b2_exposure_status` field says "possibly exposed unless …". Per the exposure note, **B2 is exposed**, and the write-up must say so. The script was not edited, so its hash stays as recorded above.
