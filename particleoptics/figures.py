# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/figures.py
# 입력 (Input): matplotlib Figure 와 AERONET 비교 또는 불확실도의 계산 결과
# 출력 (Output): Figure 에 그린 그림
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""AERONET 비교와 불확실도의 그림."""
from __future__ import annotations

import numpy as np
from matplotlib import rc_context

from .aeronet import QUANTITIES, difference
from .analysis import INPUTS, OUTPUTS
from .plots import fitted

LABELS = {"bext": "Extinction AOD", "ssa": "SSA", "g": "Asymmetry factor g", "lidar": "Lidar ratio [sr]",
          "depol": "Linear depolarization ratio"}
UNCERTAIN = {"bext": "Extinction", "ssa": "SSA", "g": "Asymmetry factor g", "lidar": "Lidar ratio [sr]", "depol": "Depol. ratio"}
MODELS = (("sphere", "sphere", "#1f6fb4", "s--"), ("model", "spheroids + sphericity", "#d1600a", "^-."))


def _three(v: float) -> str:
    return f"{v:.0f}" if abs(v) >= 100 else f"{v:.3g}"


def _clean(ax):
    ax.spines[["top", "right"]].set_visible(False)


def draw_retrieval(fig, record, sphere: dict, model: dict) -> None:
    """역산 한 건: 입경분포와 다섯 물리량의 파장별 비교."""
    fig.clear()
    fonts, f = fitted(fig, 9.5, 6)
    with rc_context(fonts):
        axes = fig.subplots(2, 3).ravel()
        axes[0].plot(2 * np.array(record.radii), record.dvdlnr, "o-", ms=3 * f, color="#444444")
        axes[0].set(xscale="log", xlabel="Diameter [µm]", ylabel="dV/dlnr [µm$^3$ µm$^{-2}$]")
        _clean(axes[0])
        wl = np.array(record.wavelengths) * 1000
        for ax, q in zip(axes[1:], QUANTITIES):
            ax.plot(wl, record.values[q], "ko-", ms=4 * f, label="AERONET")
            for r, (_, label, color, style) in zip((sphere, model), MODELS):
                ax.plot(wl, r[q], style, color=color, ms=4 * f, mfc="none", label=label)
            ax.set(xlabel="Wavelength [nm]", ylabel=LABELS[q])
            if q in ("ssa", "g"):
                lo, hi = ax.get_ylim()
                ax.set_ylim(min(lo, hi - 0.1), hi)  # 작은 차이가 크게 보이지 않게 폭을 0.1 이상으로 한다
            _clean(ax)
        axes[1].legend(frameon=False, fontsize=7 * f)
        sph = f"{record.sphericity:.0f}%" if np.isfinite(record.sphericity) else "not given"
        fig.suptitle(f"{record.site} {record.time:%Y-%m-%d %H:%M} UTC, sphericity {sph}, "
                     f"Ångström exponent {record.angstrom:.2f}", fontsize=9 * f)


def draw_statistics(fig, records, results: dict, channel: int) -> None:
    """모든 역산: 파장 하나에서 AERONET 값과 계산값의 산점도와 차이의 중앙값."""
    count = len(results["sphere"]["bext"])
    fig.clear()
    fonts, f = fitted(fig, 9.5, 6)
    with rc_context(fonts):
        axes = fig.subplots(2, 3).ravel()
        lines = [f"n = {count}", "median difference (5-95%)", ""]
        for ax, q in zip(axes, QUANTITIES):
            seen = np.array([r.values[q][channel] for r in records[:count]])
            ok = np.isfinite(seen)
            unit = "%" if QUANTITIES[q][2] else ""
            lines.append({"bext": "Extinction", "ssa": "SSA", "g": "g", "lidar": "Lidar ratio", "depol": "Depol. ratio"}[q])
            for name, label, color, style in MODELS:
                y = results[name][q][:, channel]
                good = ok & np.isfinite(y)
                if not good.any():
                    continue
                ax.plot(seen[good], y[good], style[0], color=color, ms=2.5 * f, mfc="none", mew=0.6, alpha=0.6, label=label)
                mid, lo, hi = np.percentile(difference(q, y, seen)[good], (50, 5, 95))
                form = "{:+.1f}" if unit else "{:+.3f}"
                lines.append(f"  {name:7s}" + f"{form.format(mid)}{unit} ({form.format(lo)}, {form.format(hi)})")
            lo, hi = np.nanmin(seen, initial=np.inf), np.nanmax(seen, initial=-np.inf)
            if ok.any():
                ax.plot([lo, hi], [lo, hi], "-", color="0.4", lw=1)
            if q == "lidar":
                ax.set(xscale="log", yscale="log")
            ax.set(xlabel="AERONET", ylabel="Calculated", title=LABELS[q])
            _clean(ax)
        axes[0].legend(frameon=False, fontsize=7 * f, markerscale=2)
        axes[5].set_axis_off()
        axes[5].text(-0.1, 1.0, "\n".join(lines), family="monospace", fontsize=6.3 * f, va="top", transform=axes[5].transAxes)
        fig.suptitle(f"{', '.join(sorted({r.site for r in records}))}, "
                     f"{records[0].wavelengths[channel] * 1000:.0f} nm", fontsize=9 * f)


def draw_uncertainty(fig, u, title: str) -> None:
    """물리량마다 결과의 분포(위)와 입력별 표준편차(아래)."""
    fig.clear()
    fonts, f = fitted(fig, 9.5, 6)
    shown = [q for q in OUTPUTS if np.isfinite(u.samples[q]).any() and np.nanmax(np.abs(u.samples[q])) > 1e-9]
    with rc_context(fonts):
        axes = fig.subplots(2, len(shown), squeeze=False)
        for i, q in enumerate(shown):
            v = u.samples[q][np.isfinite(u.samples[q])]
            mid, lo, hi = u.interval(q)
            ax = axes[0, i]
            ax.hist(np.clip(v, *np.percentile(v, (0.5, 99.5))), bins=25, color="#9db8d2")
            ax.axvline(u.base[q], color="black", lw=1.2)
            ax.axvspan(lo, hi, color="#1f6fb4", alpha=0.12, lw=0)
            ax.set(title=f"{UNCERTAIN[q]}\n{_three(mid)} ({_three(lo)}–{_three(hi)})", yticks=[])
            ax.title.set_fontsize(8 * f)
            ax.tick_params(axis="x", labelsize=7 * f)
            _clean(ax)
            ax = axes[1, i]
            items = sorted(u.alone[q].items(), key=lambda t: t[1] if np.isfinite(t[1]) else -1)
            ax.barh([INPUTS[n].short for n, _ in items], [s for _, s in items], color="#d1600a", height=0.6)
            ax.set_xlabel("Std. dev. from\nthis input alone")
            ax.tick_params(axis="x", labelsize=7 * f)
            ax.locator_params(axis="x", nbins=3)
            _clean(ax)
        fig.suptitle(f"{title}\nline: input values as given; shaded: 90% interval; {len(u.samples['ssa'])} samples", fontsize=9 * f)
