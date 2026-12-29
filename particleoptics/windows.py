# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/windows.py
# 입력 (Input): 화면에서 넣은 값, 입경분포 표, AERONET 역산 파일
# 출력 (Output): 혼합과 입경분포, 비교와 불확실도의 그림, CSV
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""딸린 창들: 혼합 편집, 내부 혼합, 실측 입경분포, AERONET 비교, 불확실도."""
from __future__ import annotations

import csv
import threading
import tkinter as tk
from dataclasses import replace
from tkinter import filedialog, messagebox, ttk

import numpy as np
from matplotlib import rc_context
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from . import aeronet, kernels
from .aerosol import SHAPES, Component, Material, Mixture, Particle, Population, SizeTable, bulk
from .analysis import INPUTS, OUTPUTS, monodisperse, outside_table, relevant_inputs, uncertainty
from .figures import draw_retrieval, draw_statistics, draw_uncertainty
from .i18n import tr
from .library import save_user
from .mixing import RULES, internal_mixture
from .opac import COMPONENTS, HUMIDITIES, TYPES, aerosol_type
from .plots import FONTS, Scene, plain_log
from .sizes import KINDS, parse_size_table

FILES = [("AERONET 역산", "*.all *.alm *.hyb *.alm15 *.alm20 *.hyb15 *.hyb20 *.csv *.txt"), ("모든 파일", "*.*")]


def in_background(root, work, done) -> None:
    """work() 를 다른 스레드에서 돌리고 결과(또는 예외)를 화면 스레드의 done 에 넘긴다."""
    result = []

    def run():
        try:
            result.append(work())
        except Exception as e:  # 스레드의 오류를 화면으로 넘긴다
            result.append(e)

    def poll():
        if result:
            done(result[0])
        else:
            root.after(30, poll)
    threading.Thread(target=run, daemon=True).start()
    root.after(10, poll)


def number(var: tk.StringVar, label: str) -> float:
    try:
        v = float(var.get())
    except ValueError:
        v = float("nan")
    if not np.isfinite(v):
        raise ValueError(tr("{}: 숫자를 입력하십시오.", label))
    return v


class Window(tk.Toplevel):
    """화면 크기에 맞춘 창과 맨 아래의 안내 줄."""

    def __init__(self, parent, title: str, width: int, height: int):
        super().__init__(parent)
        self.root = parent
        self.title(title)
        self.transient(parent)
        w, h = min(width, self.winfo_screenwidth() - 40), min(height, self.winfo_screenheight() - 100)
        self.geometry(f"{w}x{h}")
        self.minsize(min(w, 640), min(h, 380))
        self.status = tk.StringVar()
        self._jobs = {}
        ttk.Label(self, textvariable=self.status, relief="sunken", padding=3, wraplength=w - 20).pack(
            side="bottom", fill="x")

    def figure(self, parent) -> None:
        self.fig = Figure(figsize=(3, 2), layout="constrained")
        self.canvas = FigureCanvasTkAgg(self.fig, parent)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

    def later(self, fn, ms: int = 200) -> None:
        """fn 을 잠시 뒤에 한 번만 부른다. 그사이 같은 fn 을 다시 예약하면 앞의 것을 취소한다."""
        if fn.__name__ in self._jobs:
            self.after_cancel(self._jobs.pop(fn.__name__))

        def run():
            self._jobs.pop(fn.__name__, None)
            fn()
        self._jobs[fn.__name__] = self.after(ms, run)

    def alive(self) -> bool:
        return bool(self.winfo_exists())

    def error(self, e) -> None:
        messagebox.showerror(tr("오류"), str(e), parent=self)

    def destroy(self):
        for job in self._jobs.values():
            self.after_cancel(job)
        self._jobs.clear()
        super().destroy()


# ---- 외부 혼합 ----
AERONET_SHAPE, MAIN_SHAPE = "비구형 (AERONET 형)", "주 화면의 모양"


class MixtureEditor(Window):
    """성분마다 물질, 입경분포, 모양이 다른 입자를 섞는다. on_apply(Mixture)."""

    def __init__(self, parent, scene: Scene, mixture: Mixture, materials: dict[str, Material], on_apply):
        super().__init__(parent, tr("혼합 (여러 성분)"), 940, 560)
        self.scene, self.materials, self.on_apply = scene, materials, on_apply
        self.parts: list[Component] = list(mixture.components)
        self.name = tk.StringVar(value=mixture.name)
        self.kind, self.rh = tk.StringVar(value="Continental average"), tk.StringVar(value="50")
        self.dust = tk.BooleanVar(value=False)
        self.mat, self.shape = tk.StringVar(), tk.StringVar(value=tr(SHAPES["sphere"]))
        self.values = {n: tk.StringVar() for n in ("number", "dg", "sigma_g")}
        self._build()
        self.refresh()

    def _build(self):
        top = ttk.LabelFrame(self, text=tr("OPAC 혼합 유형"), padding=6)
        top.pack(fill="x", padx=6, pady=6)
        ttk.Combobox(top, textvariable=self.kind, values=list(TYPES), state="readonly", width=24).pack(side="left")
        ttk.Label(top, text=tr("상대습도 [%]")).pack(side="left", padx=(12, 4))
        ttk.Combobox(top, textvariable=self.rh, values=HUMIDITIES, state="readonly", width=5).pack(side="left")
        ttk.Checkbutton(top, text=tr("광물 먼지를 비구형으로 (종횡비 2.0, 0.5 = 80:20)"), variable=self.dust).pack(
            side="left", padx=12)
        ttk.Button(top, text=tr("목록에 불러오기"), command=self._load_type).pack(side="left")

        low = ttk.Frame(self, padding=6)
        low.pack(side="bottom", fill="x")
        ttk.Label(low, text=tr("혼합 이름 (영문)")).pack(side="left")
        ttk.Entry(low, textvariable=self.name, width=30).pack(side="left", padx=4)
        ttk.Button(low, text=tr("닫기"), command=self.destroy).pack(side="right")
        self.apply_button = ttk.Button(low, text=tr("주 화면에 쓰기"), command=self._apply)
        self.apply_button.pack(side="right", padx=4)

        form = ttk.LabelFrame(self, text=tr("성분"), padding=6)
        form.pack(side="bottom", fill="x", padx=6)
        row = ttk.Frame(form)
        row.pack(fill="x")
        c = ttk.Combobox(row, textvariable=self.mat, values=list(self.materials), state="readonly", width=34)
        c.pack(side="left")
        c.bind("<<ComboboxSelected>>", lambda _: self._defaults())
        for n, label in (("number", "N [cm⁻³]"), ("dg", "Dg [µm]"), ("sigma_g", "σg")):
            ttk.Label(row, text=label).pack(side="left", padx=(10, 3))
            ttk.Entry(row, textvariable=self.values[n], width=9).pack(side="left")
        ttk.Combobox(row, textvariable=self.shape, state="readonly", width=22,
                     values=(tr(SHAPES["sphere"]), tr(AERONET_SHAPE), tr(MAIN_SHAPE))).pack(side="left", padx=(10, 0))
        row = ttk.Frame(form)
        row.pack(fill="x", pady=(6, 0))
        for label, fn in ((tr("성분 추가"), self._add), (tr("고른 성분에 적용"), self._change), (tr("고른 성분 삭제"), self._delete),
                          (tr("주 화면의 입자를 추가"), self._add_main)):
            ttk.Button(row, text=label, command=fn).pack(side="left", padx=(0, 6))

        columns = {"material": (tr("물질"), 270), "number": ("N [cm⁻³]", 90), "dg": ("Dg [µm]", 80), "sigma_g": ("σg", 60),
                   "shape": (tr("모양"), 160), "share": (tr("소산 기여 [%]"), 100), "lidar": (tr("라이다 비 [sr]"), 100)}
        self.tree = ttk.Treeview(self, columns=list(columns), show="headings", height=6, selectmode="browse")
        for k, (label, width) in columns.items():
            self.tree.heading(k, text=label)
            self.tree.column(k, width=width, anchor="w" if k in ("material", "shape") else "e")
        self.tree.pack(fill="both", expand=True, padx=6, pady=(0, 6))
        self.tree.bind("<<TreeviewSelect>>", lambda _: self._select())

    def _load_type(self):
        mix = aerosol_type(self.kind.get(), int(self.rh.get()), aeronet.SPHEROID if self.dust.get() else Particle())
        self.parts = list(mix.components)
        self.name.set(mix.name)
        self.refresh()

    def _defaults(self):
        """OPAC 성분이면 그 입경분포를 채운다."""
        c = COMPONENTS.get(self.mat.get())
        p = c.populations[0] if c else self.scene.population if isinstance(self.scene.population, Population) else Population()
        self.values["dg"].set(f"{p.dg:.6g}")
        self.values["sigma_g"].set(f"{p.sigma_g:.6g}")
        self.shape.set(tr(SHAPES["sphere"]))
        if not self.values["number"].get():
            self.values["number"].set("1000")

    def _index(self) -> int | None:
        s = self.tree.selection()
        return self.tree.index(s[0]) if s else None

    def _select(self):
        i = self._index()
        if i is None:
            return
        c = self.parts[i]
        self.mat.set(c.material.name)
        for n, v in self.values.items():
            v.set(f"{getattr(c.population, n):.6g}")
        self.shape.set({"sphere": tr(SHAPES["sphere"])}.get(
            c.particle.shape, tr(AERONET_SHAPE if c.particle == aeronet.SPHEROID else MAIN_SHAPE)))

    def _component(self, old: Component | None = None) -> Component:
        v = {n: number(x, label) for (n, x), label in zip(self.values.items(), ("N", "Dg", "σg"))}
        name = self.mat.get()
        if not name:
            raise ValueError(tr("물질을 고르십시오."))
        mat = old.material if old and old.material.name == name else self.materials[name]
        if old and isinstance(old.population, SizeTable):  # 측정한 분포는 모양을 두고 양만 바꾼다
            p = old.population
            pop = replace(p, values=tuple(x * v["number"] / p.number for x in p.values))
        elif old and old.material.name == name:
            pop = replace(old.population, **v)
        elif name in COMPONENTS:
            pop = replace(COMPONENTS[name].populations[0], **v)
        else:
            pop = Population(**v)
        shape = self.shape.get()
        if old and self.shape.get() == tr(MAIN_SHAPE) and old.particle.shape != "sphere" and old.particle != aeronet.SPHEROID:
            part = old.particle
        else:
            part = {tr(SHAPES["sphere"]): Particle(), tr(AERONET_SHAPE): aeronet.SPHEROID,
                    tr(MAIN_SHAPE): self.scene.particle}[shape]
        pop.bins(8)  # 범위 확인
        return Component(mat, pop, part)

    def _try(self, fn):
        try:
            fn()
        except ValueError as e:
            self.status.set(tr("확인 필요: {}", e))
        else:
            self.refresh()

    def _add(self):
        self._try(lambda: self.parts.append(self._component()))

    def _change(self):
        i = self._index()
        if i is None:
            return self.status.set(tr("고칠 성분을 목록에서 고르십시오."))

        def change():
            self.parts[i] = self._component(self.parts[i])
        self._try(change)

    def _delete(self):
        i = self._index()
        if i is None:
            return self.status.set(tr("삭제할 성분을 목록에서 고르십시오."))
        del self.parts[i]
        self.refresh()

    def _add_main(self):
        s = self.scene
        if isinstance(s.population, Mixture):
            return self.status.set(tr("주 화면의 계산 대상을 입경분포로 바꾸고 이 창을 다시 여십시오."))
        self.parts.append(Component(s.material, s.population, s.particle))
        self.refresh()

    def refresh(self):
        """목록과 성분별 소산 기여를 다시 쓴다."""
        chosen = self._index()
        self.tree.delete(*self.tree.get_children())
        wl = self.scene.wavelength
        self.apply_button.config(state="normal" if self.parts else "disabled")
        if not self.parts:
            return self.status.set(tr("성분을 추가하거나 OPAC 혼합 유형을 불러오십시오."))
        try:
            r = [bulk(c.population, wl, c.material, c.particle, 480) for c in self.parts]
            total = bulk(Mixture(tuple(self.parts)), wl, count=480)
        except ValueError as e:
            r = total = None
            self.status.set(tr("확인 필요: {}", e))
        for i, c in enumerate(self.parts):
            p = c.population
            self.tree.insert("", "end", values=(
                c.material.name, f"{p.number:.4g}", f"{p.dg:.4g}", f"{p.sigma_g:.3g}",
                tr(AERONET_SHAPE if c.particle == aeronet.SPHEROID else SHAPES[c.particle.shape]),
                f"{100 * r[i]['bext'] / total['bext']:.1f}" if r else "", f"{r[i]['lidar']:.3g}" if r and np.isfinite(r[i]["lidar"]) else "-"))
        if chosen is not None and chosen < len(self.parts):
            self.tree.selection_set(self.tree.get_children()[chosen])
        if total:
            self.status.set(tr("파장 {:.3g} µm: 소산 {:.4g} Mm⁻¹, SSA {:.3f}, g {:.3f}",
                               wl, total['bext'], total['ssa'], total['g'])
                            + (tr(", 라이다 비 {:.3g} sr, 편광소멸도 {:.3f}", total['lidar'], total['depol'])
                                if np.isfinite(total["lidar"])
                               else tr(". 라이다 비가 없는 성분이 있습니다 (비구형 표의 범위: {}).", kernels.limits())))

    def _apply(self):
        self.on_apply(Mixture(tuple(self.parts), self.name.get().strip() or "custom mixture"))
        self.destroy()


# ---- 내부 혼합 ----
class InternalMixing(Window):
    """여러 물질이 한 입자 안에 섞인 유효 굴절률을 내 물질로 저장한다. on_change(), on_apply(Material, 'mat')."""

    ROWS = 4

    def __init__(self, parent, materials: dict[str, Material], on_apply, on_change):
        super().__init__(parent, tr("내부 혼합 물질 (유효 굴절률)"), 760, 430)
        self.materials, self.on_apply, self.on_change = materials, on_apply, on_change
        self.names = [tk.StringVar() for _ in range(self.ROWS)]
        self.fractions = [tk.StringVar() for _ in range(self.ROWS)]
        self.rule, self.name = tk.StringVar(value="volume"), tk.StringVar(value="Internal mixture")
        for i, (n, f) in enumerate((("OPAC WASO water-soluble", "80"), ("OPAC SOOT soot", "20"))):
            self.names[i].set(n if n in materials else next(iter(materials)))
            self.fractions[i].set(f)
        self._build()
        for v in (*self.names, *self.fractions, self.rule, self.name):
            v.trace_add("write", lambda *_: self.later(self.check))
        self.check()

    def _build(self):
        box = ttk.Frame(self, padding=8)
        box.pack(fill="x")
        for j, t in enumerate((tr("성분 (첫 줄이 Maxwell-Garnett 의 바탕)"), tr("부피 [%]"))):
            ttk.Label(box, text=t).grid(row=0, column=j, sticky="w", padx=4)
        for i in range(self.ROWS):
            ttk.Combobox(box, textvariable=self.names[i], values=["", *self.materials], state="readonly", width=44).grid(
                row=i + 1, column=0, padx=4, pady=2)
            ttk.Entry(box, textvariable=self.fractions[i], width=9).grid(row=i + 1, column=1, padx=4)
        box = ttk.Frame(self, padding=8)
        box.pack(fill="x")
        for k, label in RULES.items():
            ttk.Radiobutton(box, text=tr(label), value=k, variable=self.rule).pack(side="left", padx=(0, 10))
        self.result = ttk.Label(self, font="TkFixedFont", justify="left", padding=8)
        self.result.pack(anchor="w")
        low = ttk.Frame(self, padding=8)
        low.pack(side="bottom", fill="x")
        ttk.Label(low, text=tr("이름")).pack(side="left")
        ttk.Entry(low, textvariable=self.name, width=28).pack(side="left", padx=4)
        ttk.Button(low, text=tr("닫기"), command=self.destroy).pack(side="right")
        self.apply_button = ttk.Button(low, text=tr("내 물질로 저장하고 쓰기"), command=self._apply)
        self.apply_button.pack(side="right", padx=4)

    def material(self, rule: str | None = None) -> Material:
        parts = [(self.materials[n.get()], number(f, tr("부피"))) for n, f in zip(self.names, self.fractions) if n.get()]
        return internal_mixture(parts, rule or self.rule.get(), self.name.get().strip())

    def check(self):
        try:
            m = self.material()
            lines = [tr("파장 0.55 µm 근처").ljust(20)]
            for k in RULES:
                r = self.material(k)
                mark = "▶" if k == self.rule.get() else " "
                lines.append(f"{mark} {k:<10} n = {r.n:.4f}   k = {r.k:.5f}")
            lines.append(tr("  밀도 {:.3f} g cm⁻³", m.density)
                         + (tr(",  파장 {:g}-{:g} µm", m.table[0][0], m.table[-1][0]) if m.table else tr(",  파장에 따라 바뀌지 않음")))
        except ValueError as e:
            self.result.config(text="")
            self.status.set(tr("확인 필요: {}", e))
            self.apply_button.config(state="disabled")
            return
        self.result.config(text="\n".join(lines))
        self.status.set(tr("부피 비율은 합이 100이 아니어도 비율로 맞춥니다. 중심 입자와 코팅층으로 나뉜 입자는 '코팅된 구'를 쓰십시오."))
        self.apply_button.config(state="normal")

    def _apply(self):
        try:
            m = self.material()
            old = self.materials.get(m.name)
            if old and old != m and not messagebox.askyesno(tr("바꾸기"), tr("'{}' 을(를) 새 값으로 바꿀까요?", m.name), parent=self):
                return
            save_user(m)
        except (ValueError, OSError) as e:
            return self.error(e)
        self.on_change()
        self.on_apply(m, "mat")
        self.destroy()


# ---- 실측 입경분포 ----
EXAMPLE = """# 예시: SMPS/OPC 의 dN/dlogD
0.02\t2500
0.05\t6200
0.1\t7400
0.2\t3100
0.5\t240
1\t12
2.5\t0.9
10\t0.01
"""


class SizeEditor(Window):
    """측정한 입경분포를 붙여 넣는다. on_apply(SizeTable)."""

    def __init__(self, parent, current: SizeTable | None, on_apply):
        super().__init__(parent, tr("실측 입경분포 입력"), 940, 560)
        self.on_apply = on_apply
        self.kind = tk.StringVar(value=tr(KINDS["dN/dlogD"][0]))
        self.unit, self.radius = tk.StringVar(value="µm"), tk.StringVar(value=tr("지름"))
        self.name = tk.StringVar(value="measured")
        self._build()
        if current:
            self.kind.set(tr(KINDS["dV/dlnD" if current.volume else "dN/dlnD"][0]))
            self.name.set(current.name)
            self.set_text("\n".join(f"{d:.6g}\t{v:.6g}" for d, v in zip(current.d, current.values)))
        self.column = bool(current and current.column)
        for v in (self.kind, self.unit, self.radius, self.name):
            v.trace_add("write", lambda *_: self.later(self.check))
        self.check()

    def _build(self):
        top = ttk.Frame(self, padding=6)
        top.pack(fill="x")
        ttk.Label(top, text=tr("값")).pack(side="left")
        ttk.Combobox(top, textvariable=self.kind, values=[tr(k[0]) for k in KINDS.values()], state="readonly",
                     width=32).pack(side="left", padx=(4, 12))
        for var, options in ((self.radius, (tr("지름"), tr("반지름"))), (self.unit, ("µm", "nm"))):
            for o in options:
                ttk.Radiobutton(top, text=o, value=o, variable=var).pack(side="left", padx=2)
            ttk.Label(top, text="  ").pack(side="left")
        ttk.Label(top, text=tr("이름 (영문)")).pack(side="left")
        ttk.Entry(top, textvariable=self.name, width=20).pack(side="left", padx=4)
        low = ttk.Frame(self, padding=6)
        low.pack(side="bottom", fill="x")
        ttk.Button(low, text=tr("파일 열기..."), command=self._open).pack(side="left")
        ttk.Button(low, text=tr("예시 넣기"), command=lambda: self.set_text(tr(EXAMPLE))).pack(side="left", padx=4)
        ttk.Button(low, text=tr("닫기"), command=self.destroy).pack(side="right")
        self.apply_button = ttk.Button(low, text=tr("주 화면에 쓰기"), command=self._apply)
        self.apply_button.pack(side="right", padx=4)
        left = ttk.Frame(self, padding=6)
        left.pack(side="left", fill="y")
        ttk.Label(left, justify="left", text=tr("한 줄에 지름과 값을 쓰십시오. 엑셀에서 두 열을\n복사해 붙여 넣을 수 있습니다.")).pack(anchor="w")
        self.text = tk.Text(left, width=30, height=8, undo=True, font="TkFixedFont")
        bar = ttk.Scrollbar(left, command=self.text.yview)
        self.text.config(yscrollcommand=bar.set)
        bar.pack(side="right", fill="y")
        self.text.pack(side="left", fill="both", expand=True)
        self.text.tag_config("bad", background="#ffd9d0")
        self.text.bind("<<Modified>>", self._modified)
        right = ttk.Frame(self)
        right.pack(side="left", fill="both", expand=True)
        self.figure(right)

    def _modified(self, _):
        if self.text.edit_modified():
            self.text.edit_modified(False)
            self.later(self.check)

    def set_text(self, text: str):
        self.text.delete("1.0", "end")
        self.text.insert("1.0", text)

    def table(self) -> SizeTable:
        kind = next(k for k, v in KINDS.items() if tr(v[0]) == self.kind.get())
        t = parse_size_table(self.text.get("1.0", "end").splitlines(), kind, 1e-3 if self.unit.get() == "nm" else 1.0,
                             self.radius.get() == tr("반지름"), self.name.get().strip() or "measured")
        return replace(t, column=self.column)

    def check(self):
        self.text.tag_remove("bad", "1.0", "end")
        self.fig.clear()
        try:
            t = self.table()
            d, n = t.bins(400)
        except ValueError as e:
            line = getattr(e, "line", None)
            if line:
                self.text.tag_add("bad", f"{line}.0", f"{line}.end+1c")
            empty = not self.text.get("1.0", "end").strip()
            self.status.set(tr("입경분포를 입력하십시오.") if empty else tr("확인 필요: {}", e))
            self.apply_button.config(state="disabled")
            self.canvas.draw_idle()
            return
        self.apply_button.config(state="normal")
        volume = float((n * np.pi / 6 * d**3).sum())
        self.status.set(tr("{}개 지름, {:.4g}-{:.4g} µm. 전체 수농도 {:.4g} cm⁻³, 부피 {:.4g} µm³ cm⁻³. 이 범위 밖의 입자는 없다고 봅니다.",
                           len(t.d), t.d[0], t.d[-1], t.number, volume))
        with rc_context(FONTS):
            axes = self.fig.subplots(2, 1, sharex=True)
            width = np.log(d[1] / d[0])
            for ax, y, label in zip(axes, (n, n * np.pi / 6 * d**3), ("dN/dlnD", "dV/dlnD")):
                y = y / width
                y[[0, -1]] *= 2  # 사다리꼴 적분의 끝점 가중치를 되돌린다
                ax.plot(d, y, color="#1f6fb4", lw=1.4)
                ax.set(xscale="log", ylabel=label)
                ax.spines[["top", "right"]].set_visible(False)
            axes[1].set_xlabel("Diameter [µm]")
            plain_log(axes[1].xaxis)
        self.canvas.draw_idle()

    def _open(self):
        path = filedialog.askopenfilename(parent=self, filetypes=[(tr("표"), "*.csv *.txt *.dat"), (tr("모든 파일"), "*.*")])
        if path:
            try:
                with open(path, encoding="utf-8-sig") as fh:
                    self.set_text(fh.read())
            except (OSError, ValueError) as e:
                self.error(e)

    def _apply(self):
        try:
            self.on_apply(self.table())
        except ValueError as e:
            return self.error(e)
        self.destroy()


# ---- AERONET ----
class AeronetWindow(Window):
    """역산 파일을 열어 자료마다, 또는 전체 기간을 계산값과 비교한다. on_apply(Retrieval, Particle)."""

    def __init__(self, parent, on_apply):
        super().__init__(parent, tr("AERONET 자료와 비교"), 1180, 700)
        self.on_apply = on_apply
        self.records: list[aeronet.Retrieval] = []
        self.shown: list[aeronet.Retrieval] = []
        self.results = self.done_records = None
        self.limit, self.aspect, self.mirror = tk.StringVar(), tk.StringVar(value="2.0"), tk.StringVar(value="20")
        self.channel = tk.StringVar()
        self.running, self.halt = False, threading.Event()
        self.progress = (0, 1)
        self._ticket = 0
        self._build()
        self.limit.trace_add("write", lambda *_: self.later(self.fill, 400))
        for v in (self.aspect, self.mirror):
            v.trace_add("write", lambda *_: self.later(self.show, 400))
        self.status.set(tr("AERONET 역산 내려받기에서 받은 파일(ALL)을 여십시오. Level 2.0 에는 구형 비율이 없으므로 같은 기간의 "
                           "Level 1.5 파일을 함께 고르면 채워집니다."))

    def _build(self):
        top = ttk.Frame(self, padding=6)
        top.pack(fill="x")
        ttk.Button(top, text=tr("파일 열기 (여러 개)..."), command=self._open).pack(side="left")
        ttk.Label(top, text=tr("옹스트롬 지수 ≤")).pack(side="left", padx=(14, 3))
        ttk.Entry(top, textvariable=self.limit, width=5).pack(side="left")
        ttk.Label(top, text=tr("(비우면 전체)")).pack(side="left", padx=(3, 0))
        ttk.Label(top, text=tr("비구형 종횡비")).pack(side="left", padx=(14, 3))
        ttk.Entry(top, textvariable=self.aspect, width=5).pack(side="left")
        ttk.Label(top, text=tr("역수 종횡비 [%]")).pack(side="left", padx=(8, 3))
        ttk.Entry(top, textvariable=self.mirror, width=5).pack(side="left")
        low = ttk.Frame(self, padding=6)
        low.pack(side="bottom", fill="x")
        self.use_button = ttk.Button(low, text=tr("고른 자료를 주 화면에 넣기"), command=self._apply, state="disabled")
        self.use_button.pack(side="left")
        self.all_button = ttk.Button(low, text=tr("목록 전체 계산"), command=self.run_all, state="disabled")
        self.all_button.pack(side="left", padx=(14, 4))
        self.bar = ttk.Progressbar(low, length=160)
        self.bar.pack(side="left")
        ttk.Label(low, text=tr("전체 결과의 파장 [nm]")).pack(side="left", padx=(14, 3))
        self.channel_combo = ttk.Combobox(low, textvariable=self.channel, state="disabled", width=6)
        self.channel_combo.pack(side="left")
        self.channel_combo.bind("<<ComboboxSelected>>", lambda _: self.show_all())
        self.save_button = ttk.Button(low, text=tr("전체 결과 저장 (CSV)..."), command=self._save, state="disabled")
        self.save_button.pack(side="left", padx=6)
        ttk.Button(low, text=tr("그림 저장..."), command=self._save_figure).pack(side="left")
        ttk.Button(low, text=tr("닫기"), command=self.destroy).pack(side="right")

        left = ttk.Frame(self, padding=(6, 0))
        left.pack(side="left", fill="y")
        columns = {"time": (tr("시각 (UTC)"), 150), "aod": ("AOD", 55), "ae": (tr("옹스트롬"), 60), "ssa": ("SSA", 50),
                   "sph": (tr("구형 %"), 50)}
        self.tree = ttk.Treeview(left, columns=list(columns), show="headings", selectmode="browse")
        for k, (label, width) in columns.items():
            self.tree.heading(k, text=label)
            self.tree.column(k, width=width, anchor="w" if k == "time" else "e", stretch=False)
        bar = ttk.Scrollbar(left, command=self.tree.yview)
        self.tree.config(yscrollcommand=bar.set)
        bar.pack(side="right", fill="y")
        self.tree.pack(side="left", fill="y", expand=True)
        self.tree.bind("<<TreeviewSelect>>", lambda _: self.later(self.show, 120))
        right = ttk.Frame(self)
        right.pack(side="left", fill="both", expand=True)
        self.numbers = ttk.Treeview(right, show="headings", height=5, selectmode="none")
        self.numbers.pack(side="bottom", fill="x", padx=6, pady=4)
        self.figure(right)

    def particle(self) -> Particle:
        return Particle("spheroid", aspect=number(self.aspect, tr("종횡비")), mirror=number(self.mirror, tr("역수 종횡비의 비율")))

    # ---- 목록 ----
    def _open(self):
        paths = filedialog.askopenfilenames(parent=self, filetypes=[(tr(name), kinds) for name, kinds in FILES])
        if paths:
            self.load(paths)

    def load(self, paths):
        try:
            records = aeronet.read_files(paths)
            if not records:
                raise ValueError(tr("입경분포와 굴절률이 모두 있는 역산이 없습니다."))
        except (OSError, ValueError, StopIteration) as e:
            return self.error(e if str(e) else tr("파일의 형식을 알 수 없습니다."))
        self.records = records
        self.halt.set()
        self.results = None
        self.fill()

    def fill(self):
        try:
            top = number(self.limit, tr("옹스트롬 지수")) if self.limit.get().strip() else np.inf
        except ValueError as e:
            return self.status.set(tr("확인 필요: {}", e))
        self.shown = [r for r in self.records if top == np.inf or r.angstrom <= top]
        self.tree.delete(*self.tree.get_children())
        for i, r in enumerate(self.shown):
            sph = f"{r.sphericity:.0f}" if np.isfinite(r.sphericity) else "-"
            self.tree.insert("", "end", iid=str(i), values=(f"{r.time:%Y-%m-%d %H:%M}", f"{r.values['bext'][0]:.2f}",
                                                           f"{r.angstrom:.2f}", f"{r.values['ssa'][0]:.3f}", sph))
        state = "normal" if self.shown else "disabled"
        self.use_button.config(state=state)
        if not self.running:
            self.all_button.config(state=state)
        known = sum(np.isfinite(r.sphericity) for r in self.shown)
        sites = ", ".join(sorted({r.site for r in self.shown}))
        self.status.set(tr("{} {}건", sites, len(self.shown)) + (
            "" if known == len(self.shown) else tr(" (구형 비율이 있는 자료 {}건. 없는 자료의 비구형 계산은 구를 섞지 않습니다)", known))
            if self.shown else tr("조건에 맞는 자료가 없습니다."))
        if self.shown:
            self.tree.selection_set("0")

    def selected(self) -> aeronet.Retrieval | None:
        s = self.tree.selection()
        return self.shown[int(s[0])] if s else None

    # ---- 자료 하나 ----
    def show(self):
        r = self.selected()
        if r is None:
            return
        try:
            part = self.particle()
        except ValueError as e:
            return self.status.set(tr("확인 필요: {}", e))
        self._ticket += 1
        ticket = self._ticket

        def done(result):
            if not self.alive() or ticket != self._ticket:
                return  # 그사이 다른 자료를 골랐다
            if isinstance(result, Exception):
                return self.status.set(tr("계산하지 못했습니다: {}", result))
            sphere, model = result
            draw_retrieval(self.fig, r, sphere, model)
            self.canvas.draw_idle()
            self._table(r, sphere, model)
            self.note(model["coverage"], part, r)
        in_background(self.root, lambda: (aeronet.calculate(r), aeronet.calculate(r, part)), done)

    def note(self, coverage, part, r):
        if not np.isfinite(coverage).all() or np.nanmin(coverage) == 0:
            self.status.set(tr("이 굴절률이나 종횡비는 T-행렬 표 밖이라 비구형 라이다 비와 편광소멸도를 구하지 못한 파장이 있습니다. 표의 범위: {}", kernels.limits()))
        else:
            self.status.set(tr("각 칸은 AERONET / 구 / 비구형+구형 비율 순서입니다. AERONET 과 같은 입력을 쓰므로 독립 검증이 아니라 계산 "
                               "방법의 비교입니다. 비구형의 직접 계산 비율 {:.0%} 이상.", np.min(coverage)))

    def _table(self, r, sphere, model):
        cols = [tr("물리량"), *(f"{w * 1000:.0f} nm" for w in r.wavelengths)]
        self.numbers.config(columns=cols)
        for i, c in enumerate(cols):
            self.numbers.heading(c, text=c)
            self.numbers.column(c, width=150 if i == 0 else 155, anchor="w" if i == 0 else "center")
        self.numbers.delete(*self.numbers.get_children())
        for q, (_, label, _) in aeronet.QUANTITIES.items():
            f = "{:.1f}" if q == "lidar" else "{:.3f}"
            cells = [" / ".join(f.format(v) if np.isfinite(v) else "-" for v in (r.values[q][i], sphere[q][i], model[q][i]))
                     for i in range(len(r.wavelengths))]
            self.numbers.insert("", "end", values=(tr(label), *cells))

    def _apply(self):
        r = self.selected()
        if r:
            try:
                self.on_apply(r, self.particle())
            except ValueError as e:
                self.status.set(tr("확인 필요: {}", e))

    # ---- 전체 ----
    def run_all(self):
        if self.running:
            return self.halt.set()
        try:
            part = self.particle()
        except ValueError as e:
            return self.status.set(tr("확인 필요: {}", e))
        records = list(self.shown)
        self.running, self.progress = True, (0, len(records))
        self.halt.clear()
        self.all_button.config(text=tr("계산 멈추기"))

        def report(i, n):
            self.progress = (i, n)

        def done(result):
            self.running = False
            if not self.alive():
                return
            self.all_button.config(text=tr("목록 전체 계산"), state="normal" if self.shown else "disabled")
            self.bar.config(value=0)
            if isinstance(result, Exception):
                return self.status.set(tr("계산하지 못했습니다: {}", result))
            count = len(result["sphere"]["bext"])
            if not count or records[0] not in self.records:
                return  # 멈췄거나 다른 파일을 열었다
            self.results, self.done_records = result, records
            names = [f"{w * 1000:.0f}" for w in records[0].wavelengths]
            self.channel_combo.config(values=names, state="readonly")
            self.channel.set(names[0])
            self.save_button.config(state="normal")
            self.show_all()
        in_background(self.root, lambda: aeronet.calculate_all(records, part, report, self.halt.is_set), done)
        self._tick()

    def _tick(self):
        if self.running and self.alive():
            i, n = self.progress
            self.bar.config(maximum=n, value=i)
            self.status.set(tr("계산 중: {}/{}", i, n))
            self.after(200, self._tick)

    def show_all(self):
        if not self.results:
            return
        self._ticket += 1  # 늦게 끝난 자료 하나의 그림이 덮어쓰지 않게 한다
        draw_statistics(self.fig, self.done_records, self.results, self.channel_combo["values"].index(self.channel.get()))
        self.canvas.draw_idle()
        self.status.set(tr("{}건의 결과. 목록에서 자료를 고르면 자료 하나의 비교로 돌아갑니다.", len(self.results['sphere']['bext'])))

    def _save(self):
        path = filedialog.asksaveasfilename(parent=self, defaultextension=".csv", filetypes=[("CSV", "*.csv")])
        if path:
            try:
                aeronet.save_results(path, self.done_records, self.results)
                self.status.set(tr("저장함: {}", path))
            except OSError as e:
                self.error(e)

    def _save_figure(self):
        save_figure(self)

    def destroy(self):
        self.halt.set()
        super().destroy()


def save_figure(window) -> None:
    path = filedialog.asksaveasfilename(parent=window, defaultextension=".png",
                                        filetypes=[("PNG", "*.png"), ("PDF", "*.pdf"), ("SVG", "*.svg")])
    if path:
        try:
            window.fig.savefig(path, dpi=300)
            window.status.set(tr("저장함: {}", path))
        except (OSError, ValueError) as e:
            window.error(e)


# ---- 불확실도 ----
class UncertaintyWindow(Window):
    """지금 주 화면의 조건에서 입력의 오차가 결과에 미치는 영향."""

    def __init__(self, parent, scene: Scene):
        super().__init__(parent, tr("불확실도 계산"), 1120, 620)
        s = scene
        self.scene, self.pop = s, s.population if s.use_population else monodisperse(s.d)
        self.names = relevant_inputs(self.pop, s.particle)
        self.values = {n: tk.StringVar(value=f"{INPUTS[n].default:g}") for n in self.names}
        self.count = tk.StringVar(value="300")
        self.running, self.halt, self.progress, self.result = False, threading.Event(), (0, 1), None
        self._build()
        m = complex(s.material.index(s.wavelength))
        note = tr(" 지금 k 가 0 이라 k 의 오차(%)는 결과를 바꾸지 않습니다.") if m.imag == 0 else ""
        if s.particle.shape == "spheroid" and outside_table(m, s.particle):
            note += tr(" 이 조건은 T-행렬 표 밖이라 라이다 비와 편광소멸도는 나오지 않습니다 (표의 범위: {}).", kernels.limits())
        self.status.set(tr("값은 표준편차(1σ)이며 0이면 고정합니다. 입력의 오차는 서로 독립이라고 봅니다.") + note)

    def _build(self):
        left = ttk.Frame(self, padding=8)
        left.pack(side="left", fill="y")
        s, m = self.scene, complex(self.scene.material.index(self.scene.wavelength))
        size = f"D = {s.d:.4g} µm" if not s.use_population else f"Dg = {self.pop.dg:.4g} µm, σg = {self.pop.sigma_g:.3g}"
        ttk.Label(left, justify="left", wraplength=250,
                  text=tr("{}\n파장 {:.4g} µm\nm = {:.4g} + {:.4g}i\n{}\n{}", s.material.name, s.wavelength,
                          m.real, m.imag, size, tr(SHAPES[s.particle.shape]))).pack(anchor="w", pady=(0, 8))
        for n in self.names:
            row = ttk.Frame(left)
            row.pack(fill="x", pady=2)
            ttk.Label(row, text=tr(INPUTS[n].label)).pack(side="left")
            ttk.Entry(row, textvariable=self.values[n], width=7).pack(side="right", padx=(8, 0))
        row = ttk.Frame(left)
        row.pack(fill="x", pady=(8, 2))
        ttk.Label(row, text=tr("표본 수")).pack(side="left")
        ttk.Combobox(row, textvariable=self.count, values=("100", "300", "1000"), state="readonly", width=6).pack(side="right")
        self.button = ttk.Button(left, text=tr("계산"), command=self.run)
        self.button.pack(fill="x", pady=(8, 2))
        self.bar = ttk.Progressbar(left)
        self.bar.pack(fill="x", pady=2)
        self.save_button = ttk.Button(left, text=tr("표본 저장 (CSV)..."), command=self._save, state="disabled")
        self.save_button.pack(fill="x", pady=2)
        ttk.Button(left, text=tr("그림 저장..."), command=lambda: save_figure(self)).pack(fill="x", pady=2)
        ttk.Button(left, text=tr("닫기"), command=self.destroy).pack(fill="x", pady=2)
        right = ttk.Frame(self)
        right.pack(side="left", fill="both", expand=True)
        self.figure(right)

    def run(self):
        if self.running:
            return self.halt.set()
        try:
            sigmas = {n: number(v, tr(INPUTS[n].label)) for n, v in self.values.items()}
        except ValueError as e:
            return self.status.set(tr("확인 필요: {}", e))
        s, count = self.scene, int(self.count.get())
        self.running = True
        self.halt.clear()
        self.button.config(text=tr("멈추기"))

        def report(i, n):
            self.progress = (i, n)

        def done(r):
            self.running = False
            if not self.alive():
                return
            self.button.config(text=tr("계산"))
            self.bar.config(value=0)
            if isinstance(r, Exception):
                return self.status.set(tr("확인 필요: {}", r))
            if r is None:
                return self.status.set(tr("멈췄습니다."))
            self.result = r
            self.save_button.config(state="normal")
            title = f"{s.material.name}, {s.wavelength:.3g} µm, {s.particle.shape}"
            draw_uncertainty(self.fig, r, title)
            self.canvas.draw_idle()
            self.status.set(tr("위: 90 % 범위. 아래: 그 입력만 흔들었을 때 결과의 표준편차로, 막대가 길수록 영향이 큽니다.")
                            + (tr(" 라이다 비는 표를 벗어난 표본 {}개를 빼고 구했습니다.", r.dropped) if r.dropped else ""))
        in_background(self.root, lambda: uncertainty(self.pop, s.wavelength, s.material, s.particle, sigmas, count,
                                                     progress=report, stop=self.halt.is_set), done)
        self._tick()

    def _tick(self):
        if self.running and self.alive():
            i, n = self.progress
            self.bar.config(maximum=n, value=i)
            self.after(200, self._tick)

    def _save(self):
        path = filedialog.asksaveasfilename(parent=self, defaultextension=".csv", filetypes=[("CSV", "*.csv")])
        if not path:
            return
        r = self.result
        try:
            with open(path, "w", newline="", encoding="utf-8-sig") as fh:
                w = csv.writer(fh)
                w.writerow([f"# standard deviations: {r.sigmas}"])
                w.writerow(["", *OUTPUTS])
                w.writerow(["base", *(f"{r.base[q]:.6g}" for q in OUTPUTS)])
                for i, label in enumerate(("median", "p05", "p95")):
                    w.writerow([label, *(f"{r.interval(q)[i]:.6g}" for q in OUTPUTS)])
                for n in r.sigmas:
                    w.writerow([f"std from {n} alone", *(f"{r.alone[q][n]:.6g}" for q in OUTPUTS)])
                for i in range(len(r.samples["ssa"])):
                    w.writerow([f"sample {i + 1}", *(f"{r.samples[q][i]:.6g}" for q in OUTPUTS)])
        except OSError as e:
            return self.error(e)
        self.status.set(tr("저장함: {}", path))

    def destroy(self):
        self.halt.set()
        super().destroy()
