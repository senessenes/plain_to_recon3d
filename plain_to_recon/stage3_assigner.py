"""Stage 3: Probability Calibrator + Thresholded Hungarian Assignment (Connected Components).

Solves global 1-to-1 metabolite assignment while allowing any low-confidence or
out-of-Recon3D metabolite to remain UNMATCHED via a threshold tau.
Decomposes the bipartite graph into connected components for exact, millisecond runtime
with zero external solver dependencies.
"""

from __future__ import annotations

import math
from collections import defaultdict, deque
from dataclasses import dataclass

import numpy as np


@dataclass
class Assignment:
    query_idx: int
    query: str
    assigned_base_id: str | None  # None means UNMATCHED
    probability: float
    was_reassigned_by_hungarian: bool
    greedy_base_id: str | None
    greedy_probability: float


def _hungarian_min_cost(cost: list[list[float]]) -> list[int]:
    """Exact O(n^2 * m) Kuhn-Munkres / Hungarian algorithm for rectangular matrices (n <= m).

    Returns list `match_col` of length n where row i is assigned to column match_col[i].
    """
    n = len(cost)
    m = len(cost[0])
    # 1-indexed arrays for classic potentials implementation
    u = [0.0] * (n + 1)
    v = [0.0] * (m + 1)
    p = [0] * (m + 1)
    way = [0] * (m + 1)

    for i in range(1, n + 1):
        p[0] = i
        j0 = 0
        minv = [math.inf] * (m + 1)
        used = [False] * (m + 1)
        while True:
            used[j0] = True
            i0 = p[j0]
            delta = math.inf
            j1 = 0
            row_i0 = cost[i0 - 1]
            for j in range(1, m + 1):
                if not used[j]:
                    cur = row_i0[j - 1] - u[i0] - v[j]
                    if cur < minv[j]:
                        minv[j] = cur
                        way[j] = j0
                    if minv[j] < delta:
                        delta = minv[j]
                        j1 = j
            for j in range(m + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    minv[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while True:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            if j0 == 0:
                break

    match_col = [-1] * n
    for j in range(1, m + 1):
        if p[j] > 0:
            match_col[p[j] - 1] = j - 1
    return match_col


def assign_hungarian_with_unmatched(
    queries: list[str],
    candidate_lists: list[list[tuple[str, float]]],
    threshold: float = 0.25,
) -> list[Assignment]:
    """Global 1-to-1 assignment maximizing sum of log-probabilities with No-Match option.

    Args:
        queries: List of N query metabolite names.
        candidate_lists: For each query i, list of (base_id, calibrated_prob) pairs.
        threshold: Minimum probability tau to consider an assignment. Any query whose
            best available match is below tau is assigned to UNMATCHED (None).
    """
    n_q = len(queries)
    eps = 1e-9
    tau = max(eps, min(1.0 - eps, threshold))
    unmatched_cost = -math.log(tau)

    # Filter edges >= threshold and record greedy top-1
    filtered: list[dict[str, float]] = []
    greedy_top: list[tuple[str | None, float]] = []
    cand_to_queries: dict[str, list[int]] = defaultdict(list)

    for qi, cands in enumerate(candidate_lists):
        if cands:
            best_bid, best_p = max(cands, key=lambda x: x[1])
            greedy_top.append((best_bid if best_p >= tau else None, best_p))
        else:
            greedy_top.append((None, 0.0))

        edges: dict[str, float] = {}
        for bid, p in cands:
            p_clamped = max(eps, min(1.0 - eps, float(p)))
            if p_clamped >= tau:
                if bid not in edges or p_clamped > edges[bid]:
                    edges[bid] = p_clamped
        for bid in edges:
            cand_to_queries[bid].append(qi)
        filtered.append(edges)

    # Find connected components of queries sharing at least one candidate >= threshold
    visited_q = [False] * n_q
    results: list[Assignment | None] = [None] * n_q

    for start_q in range(n_q):
        if visited_q[start_q]:
            continue
        if not filtered[start_q]:
            visited_q[start_q] = True
            g_bid, g_p = greedy_top[start_q]
            results[start_q] = Assignment(
                query_idx=start_q,
                query=queries[start_q],
                assigned_base_id=None,
                probability=g_p,
                was_reassigned_by_hungarian=False,
                greedy_base_id=g_bid,
                greedy_probability=g_p,
            )
            continue

        # BFS over bipartite graph
        comp_q: list[int] = []
        comp_c_set: set[str] = set()
        queue = deque([start_q])
        visited_q[start_q] = True
        while queue:
            qi = queue.popleft()
            comp_q.append(qi)
            for bid in filtered[qi]:
                if bid not in comp_c_set:
                    comp_c_set.add(bid)
                    for nq in cand_to_queries[bid]:
                        if not visited_q[nq]:
                            visited_q[nq] = True
                            queue.append(nq)

        # Fast path: single-query component (no collision possible!)
        if len(comp_q) == 1:
            qi = comp_q[0]
            best_bid, best_p = max(filtered[qi].items(), key=lambda x: x[1])
            g_bid, g_p = greedy_top[qi]
            results[qi] = Assignment(
                query_idx=qi,
                query=queries[qi],
                assigned_base_id=best_bid,
                probability=best_p,
                was_reassigned_by_hungarian=False,
                greedy_base_id=g_bid,
                greedy_probability=g_p,
            )
            continue

        # Multi-query component: build cost matrix [n_comp_q x (n_comp_c + n_comp_q)]
        # Last n_comp_q columns are dedicated UNMATCHED dummy columns (cost = -log(tau))
        comp_c = sorted(comp_c_set)
        c_index = {bid: j for j, bid in enumerate(comp_c)}
        nq = len(comp_q)
        nc = len(comp_c)
        big_m = unmatched_cost + 50.0  # prohibitive cost for non-edges

        cost = [[big_m] * (nc + nq) for _ in range(nq)]
        for row_i, qi in enumerate(comp_q):
            for bid, p in filtered[qi].items():
                cost[row_i][c_index[bid]] = -math.log(p)
            # Dedicated dummy UNMATCHED column for row_i
            cost[row_i][nc + row_i] = unmatched_cost

        matched_cols = _hungarian_min_cost(cost)
        for row_i, qi in enumerate(comp_q):
            col = matched_cols[row_i]
            g_bid, g_p = greedy_top[qi]
            if col < nc:
                assigned_bid = comp_c[col]
                assigned_p = filtered[qi][assigned_bid]
            else:
                assigned_bid = None
                assigned_p = 0.0
            results[qi] = Assignment(
                query_idx=qi,
                query=queries[qi],
                assigned_base_id=assigned_bid,
                probability=assigned_p,
                was_reassigned_by_hungarian=(assigned_bid != g_bid),
                greedy_base_id=g_bid,
                greedy_probability=g_p,
            )

    return [r for r in results if r is not None]


class CalibratedMetaScorer:
    """Lightweight L2-regularized Logistic Regression meta-scorer trained via PyTorch L-BFGS."""

    def __init__(self, weights: np.ndarray, bias: float, mean: np.ndarray, std: np.ndarray) -> None:
        self.weights = weights.astype(np.float64)
        self.bias = float(bias)
        self.mean = mean.astype(np.float64)
        self.std = np.where(std > 1e-8, std, 1.0).astype(np.float64)

    @classmethod
    def fit(cls, X: np.ndarray, y: np.ndarray, l2: float = 1.0) -> "CalibratedMetaScorer":
        import torch

        mean = X.mean(axis=0)
        std = X.std(axis=0)
        std_safe = np.where(std > 1e-8, std, 1.0)
        Xn = (X - mean) / std_safe

        xt = torch.tensor(Xn, dtype=torch.float64)
        yt = torch.tensor(y, dtype=torch.float64)
        w = torch.zeros(X.shape[1], dtype=torch.float64, requires_grad=True)
        b = torch.zeros(1, dtype=torch.float64, requires_grad=True)

        opt = torch.optim.LBFGS([w, b], lr=1.0, max_iter=200)
        loss_fn = torch.nn.BCEWithLogitsLoss()

        def closure():
            opt.zero_grad()
            logits = xt @ w + b
            loss = loss_fn(logits, yt) + 0.5 * l2 / len(yt) * (w @ w)
            loss.backward()
            return loss

        opt.step(closure)
        return cls(w.detach().numpy(), float(b.detach().item()), mean, std_safe)

    def predict_proba(self, X: np.ndarray) -> np.ndarray:
        Xn = (X - self.mean) / self.std
        logits = Xn @ self.weights + self.bias
        return 1.0 / (1.0 + np.exp(-np.clip(logits, -30.0, 30.0)))


# Columns of the 8-feature pair matrix built by eval_stage3_e2e.build_feature_matrix
_F_LOGIT, _F_DENSE, _F_SPARSE, _F_EXACT = 0, 2, 3, 7


def query_level_features(X: np.ndarray, slices: list[tuple[int, int]]) -> np.ndarray:
    """Per-query features describing how convincing the best candidate is.

    [max CE logit, top-1 minus top-2 CE logit, max dense score, max sparse score, any exact hit]
    """
    out = np.zeros((len(slices), 5), dtype=np.float64)
    for i, (s, e) in enumerate(slices):
        if e <= s:
            continue
        lg = np.sort(X[s:e, _F_LOGIT])[::-1]
        out[i] = [
            lg[0],
            lg[0] - lg[1] if len(lg) > 1 else 0.0,
            X[s:e, _F_DENSE].max(),
            X[s:e, _F_SPARSE].max(),
            X[s:e, _F_EXACT].max(),
        ]
    return out


class ListwiseNullCalibrator:
    """Listwise calibrator with an explicit "no correct candidate" option.

    For each query, P(candidate j) and P(none) come from one softmax over
    [null score, candidate scores]: candidate score = w·x_j, null score = v·q + b, where q
    are query-level features. Unlike a pointwise calibrator, it is trained on queries whose
    answer is not among the candidates (out-of-Recon3D compounds, Stage 1 misses), so a
    weak best candidate does not automatically receive high probability.
    """

    def __init__(self, w, v, b, mx, sx, mq, sq) -> None:
        self.w, self.v, self.b = w, v, float(b)
        self.mx, self.sx, self.mq, self.sq = mx, sx, mq, sq

    @staticmethod
    def _pad(Xn: np.ndarray, slices, kmax: int) -> tuple[np.ndarray, np.ndarray]:
        n, f = len(slices), Xn.shape[1]
        P = np.zeros((n, kmax, f), dtype=np.float64)
        M = np.zeros((n, kmax), dtype=bool)
        for i, (s, e) in enumerate(slices):
            k = min(e - s, kmax)
            P[i, :k] = Xn[s : s + k]
            M[i, :k] = True
        return P, M

    @classmethod
    def fit(
        cls,
        X: np.ndarray,
        slices: list[tuple[int, int]],
        targets: list[int],
        l2: float = 1.0,
    ) -> "ListwiseNullCalibrator":
        """targets[i] = index of the correct candidate within query i, or -1 if none is correct."""
        import torch

        Q = query_level_features(X, slices)
        mx, sx = X.mean(0), np.where(X.std(0) > 1e-8, X.std(0), 1.0)
        mq, sq = Q.mean(0), np.where(Q.std(0) > 1e-8, Q.std(0), 1.0)
        kmax = max(e - s for s, e in slices)
        P, M = cls._pad((X - mx) / sx, slices, kmax)

        xt = torch.tensor(P)
        mt = torch.tensor(M)
        qt = torch.tensor((Q - mq) / sq)
        yt = torch.tensor([t + 1 for t in targets], dtype=torch.long)  # 0 = null class
        w = torch.zeros(X.shape[1], dtype=torch.float64, requires_grad=True)
        v = torch.zeros(Q.shape[1], dtype=torch.float64, requires_grad=True)
        b = torch.zeros(1, dtype=torch.float64, requires_grad=True)
        opt = torch.optim.LBFGS([w, v, b], lr=1.0, max_iter=300, line_search_fn="strong_wolfe")
        n = len(slices)

        def closure():
            opt.zero_grad()
            cand = (xt @ w).masked_fill(~mt, -1e9)
            null = (qt @ v + b).unsqueeze(1)
            logits = torch.cat([null, cand], dim=1)
            loss = torch.nn.functional.cross_entropy(logits, yt) + 0.5 * l2 / n * (w @ w + v @ v)
            loss.backward()
            return loss

        opt.step(closure)
        return cls(
            w.detach().numpy(), v.detach().numpy(), b.detach().item(), mx, sx, mq, sq
        )

    def predict(self, X: np.ndarray, slices: list[tuple[int, int]]) -> tuple[np.ndarray, np.ndarray]:
        """Return (per-pair probabilities in the row order of X, per-query P(none))."""
        Q = (query_level_features(X, slices) - self.mq) / self.sq
        Xn = (X - self.mx) / self.sx
        pair = np.zeros(len(X), dtype=np.float64)
        null = np.zeros(len(slices), dtype=np.float64)
        for i, (s, e) in enumerate(slices):
            scores = np.concatenate([[Q[i] @ self.v + self.b], Xn[s:e] @ self.w])
            scores -= scores.max()
            p = np.exp(scores)
            p /= p.sum()
            null[i] = p[0]
            pair[s:e] = p[1:]
        return pair, null

    # ------------------------------------------------------------------ persistence
    def to_dict(self) -> dict:
        return {
            "type": "ListwiseNullCalibrator",
            "w": self.w.tolist(),
            "v": self.v.tolist(),
            "b": self.b,
            "mx": self.mx.tolist(),
            "sx": self.sx.tolist(),
            "mq": self.mq.tolist(),
            "sq": self.sq.tolist(),
        }

    @classmethod
    def from_dict(cls, d: dict) -> "ListwiseNullCalibrator":
        if d.get("type") != "ListwiseNullCalibrator":
            raise ValueError(f"Not a ListwiseNullCalibrator: {d.get('type')!r}")
        arr = lambda k: np.asarray(d[k], dtype=np.float64)  # noqa: E731
        return cls(arr("w"), arr("v"), d["b"], arr("mx"), arr("sx"), arr("mq"), arr("sq"))

    def save(self, path, metadata: dict) -> None:
        """Write parameters + metadata (model, features, selected tau ...) as JSON."""
        import json
        from pathlib import Path

        Path(path).write_text(
            json.dumps({"calibrator": self.to_dict(), "metadata": metadata}, indent=2, ensure_ascii=False),
            encoding="utf-8",
        )

    @classmethod
    def load(cls, path) -> tuple["ListwiseNullCalibrator", dict]:
        import json
        from pathlib import Path

        d = json.loads(Path(path).read_text(encoding="utf-8"))
        return cls.from_dict(d["calibrator"]), d.get("metadata", {})
