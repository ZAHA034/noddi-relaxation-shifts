# Amendments (after PROTOCOL.sha256)
A1 (2026-11-28). Extraction of MS, SVD and AD was split among three workers, one per disease, each following the same written brief; their rows are unverified by a second reader except where stated (York 2022 was read only through a summary of the article page and needs a hand check).
A2. Studies printing medians with IQR (Dobrynina 2024) are computed but flagged "median_not_mean" and excluded from the main set (protocol requires group means).
A3. The disease label of each row is set from the worker tag (MS, SVD, AD); the original wording is kept as disease_detail in data/rows_*.json.
A4. The weighted and rank analyses were implemented and self-tested on synthetic data, but no disease x tissue class reached 5 distinct full-text cohorts, so none was run on real rows (protocol threshold unchanged).
