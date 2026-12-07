"""Training-only calculations for the prespecified R1 benchmark."""
import itertools
from functools import lru_cache

import numpy as np
from scipy import special, stats


def robust_z(vector):
    center = np.nanmedian(vector)
    scale = 1.4826 * np.nanmedian(np.abs(vector - center))
    if not np.isfinite(scale) or scale < 1e-8:
        scale = np.nanstd(vector)
    if not np.isfinite(scale) or scale < 1e-8:
        return np.full_like(vector, np.nan)
    return np.clip((vector - center) / scale, -15, 15)


def route(tier, glob, eb, target):
    return np.select([tier == 1, tier >= 2], [eb, np.maximum(target, glob)], default=glob)


class Fold:
    def __init__(self, arms, values, eligible, target):
        self.eligible = eligible
        self.target = target
        self.contexts = sorted(arms.context.unique())
        self.studies = sorted(arms.study.unique())
        self.full = (1 << len(self.studies)) - 1
        self.units = {}
        self.arms = {}
        self.context_mask = {}
        self.edges = []
        for context, group in arms.groupby("context"):
            mask = 0
            for study, unit in group.groupby("study"):
                bit = 1 << self.studies.index(study)
                mask |= bit
                subset = values[unit.index]
                self.arms[context, bit] = subset
                self.units[context, bit] = robust_z(np.nanmean(subset, axis=0))
            self.context_mask[context] = mask
        for _, block in arms.groupby("block"):
            for a, b in itertools.combinations(block.itertuples(), 2):
                bit = 1 << self.studies.index(a.study)
                measured = np.isfinite(values[a.Index, eligible]) & np.isfinite(values[b.Index, eligible])
                self.edges.append((bit, self.contexts.index(a.context), self.contexts.index(b.context), measured))
        # Bounds apply per test arm; independent folds can run in separate processes.
        self.context = lru_cache(maxsize=192)(self._context)
        self.vote = lru_cache(maxsize=480)(self._vote)

    def clear(self):
        self.context.cache_clear()
        self.vote.cache_clear()

    def _context(self, context, mask):
        bits = [1 << i for i in range(len(self.studies)) if mask & (1 << i)]
        u = np.stack([self.units[context, bit] for bit in bits])
        mean = np.nanmean(u, axis=0)
        z_study = robust_z(mean)
        ue = u[:, self.eligible]
        n = np.isfinite(ue).sum(axis=0)
        raw = np.nan_to_num(mean[self.eligible])
        ss = np.nansum((ue - raw) ** 2, axis=0)
        return z_study, n, raw, ss

    def sample(self, mask, rng):
        bits = [1 << i for i in range(len(self.studies)) if mask & (1 << i)]
        pick = rng.choice(bits, max(2, round(0.8 * len(bits))), replace=False)
        return int(pick.sum())

    def fit(self, mask, score=False, resolve=False):
        present = [c for c in self.contexts if mask & self.context_mask[c]]
        parts = {c: self.context(c, mask & self.context_mask[c]) for c in present}
        means = np.stack([p[0][self.eligible] for p in parts.values()])
        flip = (means <= -2.5).any(axis=0) & (means >= 2.5).any(axis=0)
        count = np.stack([p[1] for p in parts.values()])
        raw = np.stack([p[2] for p in parts.values()])
        rep = count >= 2
        nr = np.where(rep, count, 0)
        k = rep.sum(axis=0)
        total = nr.sum(axis=0)
        df = total - k
        ss = sum(p[3] for p in parts.values())
        w0 = np.nanmedian(np.divide(ss, df, out=np.full_like(ss, np.nan), where=df > 0))
        noise = (ss + 4 * w0) / (df + 4)
        mbar = (nr * raw).sum(axis=0) / np.maximum(1, total)
        q = (nr * (raw - mbar) ** 2).sum(axis=0)
        tested = (k >= 2) & (noise > 0)
        tier = np.zeros(len(k), dtype=np.uint8)
        if tested.any():
            f = q[tested] / ((k[tested] - 1) * noise[tested])
            p = special.fdtrc(k[tested] - 1, df[tested] + 4, f)
            tier[tested] = stats.false_discovery_control(p) <= 0.20
        tier[flip] = 3
        support = np.zeros_like(tier)
        if resolve and flip.any():
            locations = np.flatnonzero(flip)
            direct = np.zeros((len(present), len(present), len(locations)), bool)
            for bit, ai, bi, measured in self.edges:
                if bit & mask:
                    a, b = present.index(self.contexts[ai]), present.index(self.contexts[bi])
                    direct[a, b] |= measured[locations]
                    direct[b, a] = direct[a, b]
            connected = direct.copy()
            for i in range(len(present)):
                connected |= connected[:, i, None, :] & connected[None, i, :, :]
            m = means[:, locations]
            opposite = (m[:, None, :] <= -2.5) & (m[None, :, :] >= 2.5)
            direct_flip = (opposite & direct).any(axis=(0, 1))
            ident = (opposite & connected).any(axis=(0, 1))
            tier[locations[ident]] = 2
            support[locations] = np.where(direct_flip, 2, ident.astype(int))
        if not score:
            return tier
        # Match 06b's arm-weighted within-context global, including its
        # whole-training-matrix normalization before applying DepMap eligibility.
        arm_means = []
        for c in present:
            blocks = [v for (ctx, bit), v in self.arms.items() if ctx == c and bit & mask]
            arm_means.append(robust_z(np.nanmean(np.concatenate(blocks), axis=0)))
        glob = robust_z(np.nanmean(arm_means, axis=0))[self.eligible]
        balanced = robust_z(np.nanmean([p[0] for p in parts.values()], axis=0))[self.eligible]
        other = robust_z(np.nanmean([v for c, v in zip(present, arm_means) if c != self.target], axis=0))[self.eligible]
        target = parts[self.target][0][self.eligible]
        nc = parts[self.target][1]
        denom = total - (nr ** 2).sum(axis=0) / np.maximum(1, total)
        tau = np.divide(np.maximum(0, q - (k - 1) * noise), denom,
                        out=np.zeros_like(q), where=tested & (denom > 0))
        shrink = np.divide(tau, tau + noise / np.maximum(1, nc), out=np.zeros_like(q),
                           where=(tau > 0) & (nc > 0))
        shrink = np.where(nc == 1, np.minimum(shrink, 0.5), shrink)
        eb = shrink * target + (1 - shrink) * glob
        ctx_bits = self.context_mask[self.target] & mask
        n_study = ctx_bits.bit_count()
        n_arm = sum(len(v) for (c, bit), v in self.arms.items() if c == self.target and bit & mask)
        eff = n_study + 0.5 * (n_arm - n_study)
        fixed = eff / (eff + 2)
        # 06b takes the MAD of the difference before restricting to DepMap.
        other_all = robust_z(np.nanmean([v for c, v in zip(present, arm_means) if c != self.target], axis=0))
        diff = parts[self.target][0] - other_all
        sigma = 1.4826 * np.nanmedian(abs(diff - np.nanmedian(diff)))
        het = np.maximum(0, 1 - 2 * sigma ** 2 / (diff[self.eligible] ** 2 + 1e-12))
        het *= 0.75 if n_study == 1 else 0.90
        pred = dict(Global_Immune_Avg=glob, Global_study_balanced=balanced,
                    Context_Matched=target, Fixed_EB=fixed * target + (1 - fixed) * glob,
                    Het_EB=het * target + (1 - het) * glob,
                    Router_conservative=route(tier, glob, eb, target))
        return tier, support, pred, eb, np.isfinite(other)

    def _vote(self, mask):
        # Both alarm classes use exactly the same score. Their combined
        # vote is sufficient for the prespecified stability fallback.
        return self.fit(mask)

    def stable(self, mask, pred, eb, rng):
        ctx_votes = np.zeros_like(eb)
        alarm_votes = np.zeros_like(eb)
        n = 0
        for _ in range(20):
            sample = self.sample(mask, rng)
            if sample & self.context_mask[self.target]:
                tier = self.vote(sample)
                ctx_votes += tier == 1
                alarm_votes += tier >= 2
                n += 1
        if not n:
            return pred["Router_conservative"], n
        stable = np.where(alarm_votes >= 0.6 * n, 3, (ctx_votes >= 0.6 * n).astype(int))
        return route(stable, pred["Global_Immune_Avg"], eb, pred["Context_Matched"]), n
