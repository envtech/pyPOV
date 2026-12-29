# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/app.py
# 입력 (Input): 화면에서 넣은 값, 선택: 굴절률 CSV, 상태 JSON
# 출력 (Output): GUI 의 그림과 수치, 저장 파일(그림, CSV, GIF, JSON)
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""tkinter GUI. 실행: python -m pypov"""
from __future__ import annotations

import tkinter as tk
from dataclasses import replace
from tkinter import filedialog, messagebox, ttk

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from . import FULL_NAME, __version__, kernels
from .aerosol import (MIN_COVERAGE, SHAPES, Material, Mixture, Particle, Population, SizeTable, bulk, cautions,
                      load_index_table, load_state, save_phase, save_spectrum, save_state, single, spheroid_lidar)
from .editor import IndexEditor
from .i18n import LANGUAGES, language, save_language, tr, use
from .library import load_user
from .opac import COMPONENTS, MATERIALS, aerosol_type, split_name
from .plots import MAPS, SWEEPS, VIEWS, Scene, compute, draw, save_gif, sweep_values, wavelengths
from .windows import (AeronetWindow, InternalMixing, MixtureEditor, SizeEditor, UncertaintyWindow, in_background)

CMAPS = ("viridis", "cividis", "plasma", "inferno", "turbo", "gray")
CUSTOM = "직접 입력"
# 이름: (라벨, 최소, 최대, 로그 여부)
INPUTS = {"d": ("부피 등가 지름 D [µm]", 0.1, 100, True), "wavelength": ("파장 λ [µm]", 0.1, 20, True),
          "n": ("굴절률 실수부 n", 1.0, 3.0, False), "k": ("굴절률 허수부 k", 1e-5, 2, True),
          "density": ("밀도 [g cm⁻³]", 0.5, 5, False),
          "number": ("수농도 N [cm⁻³]", 1, 1e5, True), "dg": ("중앙 지름 Dg [µm]", 0.01, 20, True),
          "sigma_g": ("기하표준편차 σg", 1.0, 2.6, False),
          "d_min": ("최소 지름 [µm]", 0.001, 1, True), "d_max": ("최대 지름 [µm]", 1, 200, True),
          "coating_fraction": ("코팅 부피 분율", 0.01, 0.99, False),
          "coat_n": ("코팅 굴절률 n", 1.0, 3.0, False), "coat_k": ("코팅 굴절률 k", 1e-5, 2, True),
          "coat_density": ("코팅 밀도 [g cm⁻³]", 0.5, 5, False),
          "primary_d": ("1차 입자 지름 [µm]", 0.01, 0.06, False), "df": ("프랙탈 차원 Df", 1.5, 3.0, False),
          "kf": ("프랙탈 전인자 kf", 0.8, 2.5, False), "aspect": ("종횡비 (회전축/적도)", 0.4, 2.5, False),
          "mirror": ("역수 종횡비의 비율 [%]", 0, 100, False), "sphericity": ("구형 비율 [%] (sphericity)", 0, 100, False)}
POPULATION = ("number", "dg", "sigma_g", "d_min", "d_max")
SHAPE_INPUTS = {"sphere": (), "coated": ("coating_fraction", "coat_n", "coat_k", "coat_density"),
                "aggregate": ("primary_d", "df", "kf"), "spheroid": ("aspect", "mirror", "sphericity")}
KINDS = {"single": "단일 입자", "population": "입경분포 (로그정규)", "table": "실측 입경분포", "mixture": "혼합 (여러 성분)"}
SWEEP_LABEL = {n: INPUTS[n][0] for n in SWEEPS}


class App:
    def __init__(self, root: tk.Tk):
        self.root = root
        root.title(f"pyPOV {__version__}")
        self.vars = {n: tk.StringVar() for n in INPUTS}
        self.pos = {n: tk.DoubleVar() for n in INPUTS}  # 슬라이더 위치 (로그 축이면 log10)
        self.view, self.quantity = tk.StringVar(value="size"), tk.StringVar(value="qext")
        self.cmap, self.kind = tk.StringVar(value="viridis"), tk.StringVar(value="single")
        self.shape, self.coat_name = tk.StringVar(value=tr(SHAPES["sphere"])), tk.StringVar()
        self.rh = tk.StringVar(value="0")
        self.mat_name, self.sweep = tk.StringVar(), tk.StringVar(value=tr(SWEEP_LABEL["d"]))
        self.msg, self.lang = tk.StringVar(), tk.StringVar()
        self.lidar_key, self.lidar_text = None, ""  # 비구형 입경분포의 라이다 비: 계산한 조건과 결과
        self.lidar_busy = False
        self.size_table: SizeTable | None = None                # 실측 입경분포
        self.mixture: Mixture = aerosol_type("Continental average", 50)
        self.busy = self.again = False  # 배경에서 계산 중인지, 그사이 조건이 바뀌었는지
        self.table: tuple = ()        # 주 물질과 코팅의 굴절률 표
        self.coat_table: tuple = ()
        self.widgets: dict[str, ttk.Frame] = {}
        self._job = self._play_job = None
        self.user, problem = {}, ""      # 사용자가 저장한 물질
        try:
            self.user.update(load_user())
        except (ValueError, OSError) as e:
            problem = str(e)
        self._loading = False
        self._build()
        self.apply(Scene())
        if problem:
            root.after(500, lambda: messagebox.showwarning(tr("내 물질"), problem))
        for n, v in self.vars.items():
            v.trace_add("write", lambda *_, n=n: self._edited(n))
        for v in (self.view, self.quantity, self.cmap, self.kind, self.shape):
            v.trace_add("write", lambda *_: self.schedule())

    # ---- 화면 구성 ----
    def _build(self):
        self._menu()
        self.root.columnconfigure(1, weight=1)
        self.root.rowconfigure(0, weight=1)
        left, right = ttk.Frame(self.root, padding=6), ttk.Frame(self.root, padding=6)
        left.grid(row=0, column=0, sticky="ns")
        right.grid(row=0, column=2, sticky="ns")

        box = ttk.LabelFrame(left, text=tr("계산 대상"), padding=6)
        box.pack(fill="x")
        for v, label in KINDS.items():
            row = ttk.Frame(box)
            row.pack(fill="x")
            edit = {"table": self.edit_sizes, "mixture": self.edit_mixture}.get(v)
            # 실측 분포가 아직 없으면 고르자마자 입력 창을 연다
            first = (lambda: self.size_table or self.edit_sizes()) if v == "table" else ""
            ttk.Radiobutton(row, text=tr(label), value=v, variable=self.kind, command=first).pack(side="left")
            if edit:
                ttk.Button(row, text=tr("편집"), width=5, command=edit).pack(side="right")
        box = ttk.LabelFrame(left, text=tr("화면"), padding=6)
        box.pack(fill="x", pady=6)
        for v, label in VIEWS.items():
            ttk.Radiobutton(box, text=tr(label), value=v, variable=self.view).pack(anchor="w")
        box = ttk.LabelFrame(left, text=tr("현재 값"), padding=6)
        box.pack(fill="x")
        self.readout = ttk.Label(box, justify="left", font="TkFixedFont", width=24)
        self.readout.pack(anchor="w")
        self.lidar_button = ttk.Button(box, text=tr("계산 중..." if self.lidar_busy else "라이다 비 직접 확인"),
                                       state="disabled" if self.lidar_busy else "normal", command=self.compute_lidar)
        box = ttk.LabelFrame(left, text=tr("변수 훑기"), padding=6)
        box.pack(fill="x", pady=6)
        ttk.Combobox(box, textvariable=self.sweep, values=[tr(v) for v in SWEEP_LABEL.values()],
                     state="readonly", width=20).pack(fill="x")
        self.play_button = ttk.Button(box, text=tr("▶ 재생"), command=self.toggle_play)
        self.play_button.pack(fill="x", pady=3)
        ttk.Button(box, text=tr("GIF 저장..."), command=self.export_gif).pack(fill="x")

        self.fig = Figure(figsize=(7, 6), layout="constrained")
        self.canvas = FigureCanvasTkAgg(self.fig, self.root)
        self.canvas.get_tk_widget().grid(row=0, column=1, sticky="nsew")

        self.groups = []  # (묶음 틀, 변수 이름들): 지금 쓰이는 변수만 보여 준다
        for title, names in ((tr("입자와 빛"), ("d", "wavelength", *POPULATION)),
                             (tr("물질 (코팅된 구는 중심 입자)"), ("n", "k", "density")),
                             (tr("입자 모양"), sum(SHAPE_INPUTS.values(), ()))):
            box = ttk.LabelFrame(right, text=title, padding=5)
            box.pack(fill="x", pady=(0, 5))
            if title.startswith(tr("물질")):
                self.mat_combo = self._combo(box, self.mat_name, self._names(), lambda: self.pick_material("mat"))
                self.mat_combo.pack(fill="x")
                ttk.Button(box, text=tr("파장별 굴절률 입력..."), command=self.edit_index).pack(fill="x", pady=(4, 0))
                self.rh_row = ttk.Frame(box)
                ttk.Label(self.rh_row, text=tr("상대습도 [%]")).pack(side="left")
                self.rh_combo = self._combo(self.rh_row, self.rh, (), self.pick_humidity)
                self.rh_combo.config(width=6)
                self.rh_combo.pack(side="right")
            elif title == tr("입자 모양"):
                self._combo(box, self.shape, [tr(v) for v in SHAPES.values()]).pack(fill="x")
                self.coat_combo = self._combo(box, self.coat_name, self._names(),
                                              lambda: self.pick_material("coat"))
            for n in names:
                self._slider(box, n)
            self.groups.append((box, names))
        ttk.Label(self.root, textvariable=self.msg, relief="sunken", padding=3).grid(
            row=1, column=0, columnspan=3, sticky="ew")

    @property
    def materials(self) -> dict:
        return {**self.user, **MATERIALS}

    def _names(self) -> list[str]:
        return [*self.user, *MATERIALS, tr(CUSTOM)]

    @staticmethod
    def _combo(parent, var, values, on_pick=None):
        c = ttk.Combobox(parent, textvariable=var, state="readonly", values=values, width=32)
        if on_pick:
            c.bind("<<ComboboxSelected>>", lambda _: on_pick())
        return c

    def _slider(self, parent, name):
        label, lo, hi, log = INPUTS[name]
        f = np.log10 if log else float
        row = ttk.Frame(parent)
        ttk.Label(row, text=tr(label)).pack(anchor="w")
        fr = ttk.Frame(row)
        fr.pack(fill="x")
        scale = ttk.Scale(fr, variable=self.pos[name], from_=f(lo), to=f(hi), length=165,
                          command=lambda x: self.vars[name].set(f"{10 ** float(x) if log else float(x):.4g}"))
        scale.pack(side="left")
        entry = ttk.Entry(fr, textvariable=self.vars[name], width=9)
        entry.pack(side="left", padx=4)
        self.widgets[name] = row

    def _menu(self):
        bar = tk.Menu(self.root)
        m = tk.Menu(bar, tearoff=False)
        m.add_command(label=tr("파장별 굴절률 입력..."), command=self.edit_index)
        m.add_command(label=tr("굴절률 표 불러오기 (CSV)..."), command=lambda: self.open_table("mat"))
        m.add_command(label=tr("코팅 굴절률 표 불러오기 (CSV)..."), command=lambda: self.open_table("coat"))
        m.add_separator()
        m.add_command(label=tr("스펙트럼 저장 (CSV)..."), command=self.export_csv)
        m.add_command(label=tr("위상함수와 Legendre 계수 저장 (CSV)..."), command=self.export_phase)
        m.add_command(label=tr("그림 저장..."), command=self.save_image)
        m.add_command(label=tr("상태 저장 (JSON)..."), command=self.save)
        m.add_command(label=tr("상태 복원..."), command=self.restore)
        m.add_separator()
        m.add_command(label=tr("종료"), command=self.root.destroy)
        bar.add_cascade(label=tr("파일"), menu=m)
        m = tk.Menu(bar, tearoff=False)
        for label, fn in ((tr("AERONET 자료와 비교..."), self.open_aeronet), (tr("불확실도 계산..."), self.open_uncertainty),
                          (tr("실측 입경분포 입력..."), self.edit_sizes), (tr("혼합 편집 (OPAC 혼합 유형)..."), self.edit_mixture),
                          (tr("내부 혼합 물질 만들기..."), self.edit_internal)):
            m.add_command(label=label, command=fn)
        bar.add_cascade(label=tr("도구"), menu=m)
        m = tk.Menu(bar, tearoff=False)
        sub = tk.Menu(m, tearoff=False)
        for q, label in zip(MAPS, (tr("Q_ext (소산)"), tr("Q_sca (산란)"), tr("Q_abs (흡수)"), "SSA", "g", tr("라이다 비"))):
            sub.add_radiobutton(label=label, value=q, variable=self.quantity)
        m.add_cascade(label=tr("지도와 곡면의 물리량"), menu=sub)
        sub = tk.Menu(m, tearoff=False)
        for c in CMAPS:
            sub.add_radiobutton(label=c, value=c, variable=self.cmap)
        m.add_cascade(label=tr("색상표"), menu=sub)
        m.add_command(label=tr("초기 설정"), command=lambda: self.apply(Scene()))
        bar.add_cascade(label=tr("옵션"), menu=m)
        m = tk.Menu(bar, tearoff=False)
        m.add_command(label=tr("프로그램 정보..."), command=self.about)
        bar.add_cascade(label=tr("도움말"), menu=m)
        m = tk.Menu(bar, tearoff=False)
        self.lang.set(language())
        for name, label in LANGUAGES.items():
            m.add_radiobutton(label=label, value=name, variable=self.lang, command=lambda n=name: self.set_language(n))
        bar.add_cascade(label="언어/Language", menu=m)
        self.root.config(menu=bar)

    def set_language(self, name: str):
        """글이 모두 바뀌도록 주 화면을 다시 만든다. 입력한 값은 그대로 둔다."""
        if name == language():
            return
        if any(isinstance(w, tk.Toplevel) for w in self.root.winfo_children()):
            self.lang.set(language())
            return self.msg.set(tr("언어를 바꾸려면 열린 창을 먼저 닫으십시오."))
        self.stop()
        shape, sweep = self._shape(), next(n for n, v in SWEEP_LABEL.items() if tr(v) == self.sweep.get())
        custom = [v for v in (self.mat_name, self.coat_name) if v.get() == tr(CUSTOM)]
        use(name)
        self._loading = True
        self.shape.set(tr(SHAPES[shape]))
        self.sweep.set(tr(SWEEP_LABEL[sweep]))
        for v in custom:
            v.set(tr(CUSTOM))
        self._loading = False
        self.lidar_key, self.lidar_text = None, ""
        for w in self.root.winfo_children():
            w.destroy()
        self._shown = None
        self._build()
        self.refresh()
        try:
            save_language(name)
        except OSError as e:
            messagebox.showwarning(LANGUAGES[name], tr("언어 설정을 저장하지 못했습니다: {}", e))

    def about(self):
        messagebox.showinfo(tr("프로그램 정보"), tr("pyPOV {}\n{}\n\n대기 입자의 광학특성 계산과 시각화\n\n"
                                                       "OPAC 4.0 자료(Koepke et al., 2015; Hess et al., 1998)는 비상업적 용도로만 쓸 수 있습니다.",
                                                       __version__, FULL_NAME), parent=self.root)

    # ---- 상태 ----
    def scene(self) -> Scene:
        try:
            v = {n: float(x.get()) for n, x in self.vars.items()}
        except ValueError:
            raise ValueError(tr("숫자가 아닌 입력이 있습니다.")) from None
        if not np.isfinite(list(v.values())).all():
            raise ValueError(tr("유한한 수를 입력하십시오."))
        if not (v["d"] > 0 and v["wavelength"] > 0):
            raise ValueError(tr("지름과 파장은 0보다 커야 합니다."))
        def material(name, n, k, density, table):
            # 그림 글꼴에 한글이 없을 수 있어 그림에는 영어 이름을 쓴다
            return Material("custom" if name == tr(CUSTOM) else name, n, k, density, table)
        humidity = f", RH {self.rh.get()}%" if self._humid() and self.rh.get() != "0" else ""
        mat = material(self.mat_name.get() + humidity, v["n"], v["k"], v["density"], self.table)
        coat = material(self.coat_name.get(), v["coat_n"], v["coat_k"], v["coat_density"], self.coat_table)
        part = Particle(self._shape(), coat, v["coating_fraction"], v["primary_d"], v["df"], v["kf"], v["aspect"],
                        v["mirror"], v["sphericity"])
        kind = self.kind.get()
        if kind == "table" and self.size_table is None:
            raise ValueError(tr("실측 입경분포를 먼저 입력하십시오 ('편집')."))
        pop = {"table": self.size_table, "mixture": self.mixture}.get(kind) or Population(*(v[n] for n in POPULATION))
        return Scene(v["d"], v["wavelength"], mat, pop, kind != "single", part)

    def _humid(self) -> bool:
        """지금 고른 물질에 상대습도별 자료가 있는지."""
        c = COMPONENTS.get(self.mat_name.get())
        return c is not None and len(c.humidities) > 1

    def _shape(self) -> str:
        return next(k for k, label in SHAPES.items() if tr(label) == self.shape.get())

    def apply(self, s: Scene, view: dict | None = None):
        self._loading = True
        try:
            pop = s.population
            if isinstance(pop, SizeTable):
                self.size_table = pop
            elif isinstance(pop, Mixture):
                self.mixture = pop
            lognormal = pop if isinstance(pop, Population) else Population()
            values = {"d": s.d, "wavelength": s.wavelength, "n": s.material.n, "k": s.material.k,
                      "density": s.material.density, **{n: getattr(lognormal, n) for n in POPULATION},
                      "coat_n": s.particle.coating.n, "coat_k": s.particle.coating.k,
                      "coat_density": s.particle.coating.density,
                      **{n: getattr(s.particle, n) for n in ("coating_fraction", "primary_d", "df", "kf", "aspect", "mirror", "sphericity")}}
            for n, x in values.items():
                self._set(n, x)
            for m, var in ((s.material, self.mat_name), (s.particle.coating, self.coat_name)):
                name, rh = split_name(m.name)
                var.set(tr(CUSTOM) if name == "custom" else name)
                if var is self.mat_name:
                    self.rh.set(str(rh))
            self.table, self.coat_table = s.material.table, s.particle.coating.table
            self.shape.set(tr(SHAPES[s.particle.shape]))
            self.kind.set("single" if not s.use_population else "table" if isinstance(pop, SizeTable)
                          else "mixture" if isinstance(pop, Mixture) else "population")
            for n, allowed in (("view", VIEWS), ("quantity", MAPS), ("cmap", CMAPS)):
                if view and view.get(n) in allowed:
                    getattr(self, n).set(view[n])
        finally:
            self._loading = False
        self.schedule()

    def _set(self, name, value):
        self.vars[name].set(f"{value:.6g}")
        self._sync(name)

    def _sync(self, name):
        """입력 칸의 값을 슬라이더 위치에 반영한다."""
        _, lo, hi, log = INPUTS[name]
        try:
            v = min(max(float(self.vars[name].get()), lo), hi)
        except ValueError:
            return
        self.pos[name].set(np.log10(v) if log else v)

    def _edited(self, name):
        if self._loading:
            return
        self._sync(name)
        for names, var in ((("n", "k", "density"), self.mat_name),
                           (("coat_n", "coat_k", "coat_density"), self.coat_name)):
            if name in names and var.get() in self.materials:
                var.set(tr(CUSTOM))
        self.schedule()

    def pick_material(self, which):
        var, prefix = (self.mat_name, "") if which == "mat" else (self.coat_name, "coat_")
        if which == "mat" and var.get() in COMPONENTS:
            self._use_component(COMPONENTS[var.get()], 0)
            return self.schedule()
        m = self.materials.get(var.get())
        self._set_table(which, m.table if m else ())
        if m:
            self._loading = True
            for n in ("n", "k", "density"):
                self._set(prefix + n, getattr(m, n))
            self._loading = False
        self.schedule()

    def pick_humidity(self):
        c = COMPONENTS[self.mat_name.get()]
        self._use_component(c, int(self.rh.get()))
        self.schedule()

    def _use_component(self, c, rh: int):
        """OPAC 성분의 굴절률, 밀도, 입경분포를 함께 넣는다. 수농도는 그대로 둔다."""
        self._loading = True
        self.rh.set(str(rh))
        self._set_table("mat", c.materials[rh].table)
        for n in ("n", "k", "density"):
            self._set(n, getattr(c.materials[rh], n))
        for n in POPULATION[1:]:
            self._set(n, getattr(c.populations[rh], n))
        self._loading = False

    def _set_table(self, which, table):
        if which == "mat":
            self.table = table
        else:
            self.coat_table = table

    # ---- 갱신 ----
    def schedule(self):
        if self._loading:
            return
        if self._job:
            self.root.after_cancel(self._job)
        self._job = self.root.after(40, self.refresh)

    def _layout(self):
        kind, view, shape = self.kind.get(), self.view.get(), self._shape()
        # 혼합은 성분마다 물질과 모양이 있다. 단일 입자 화면과 모양별 비교에서만 오른쪽의 값을 쓴다
        single_view = view in ("map", "surface")
        use_material, use_shape = kind != "mixture" or single_view, kind != "mixture" or single_view or view == "shapes"
        show = {"wavelength", *(POPULATION if kind == "population" else ("d",) if kind == "single" else ())}
        if use_material:
            show |= {"density"} if self.table else {"n", "k", "density"}
        if use_shape:
            show |= set(SHAPE_INPUTS[shape]) - ({"coat_n", "coat_k"} if self.coat_table else set())
        humid = use_material and self._humid()
        state = show, humid, use_material, use_shape
        if state == getattr(self, "_shown", None):
            return
        self._shown = state
        self.rh_row.pack_forget()
        if humid:
            self.rh_combo.config(values=COMPONENTS[self.mat_name.get()].humidities)
            self.rh_row.pack(fill="x", pady=(4, 0))
        self.coat_combo.pack_forget()
        if use_shape and shape == "coated":
            self.coat_combo.pack(fill="x", pady=(4, 0))
        for box, _ in self.groups:
            box.pack_forget()
        for (box, names), on in zip(self.groups, (True, use_material, use_shape)):
            if on:
                box.pack(fill="x", pady=(0, 5))
            for n in names:
                self.widgets[n].pack_forget()
                if n in show:
                    self.widgets[n].pack(fill="x")

    def refresh(self) -> bool:
        """조건을 읽어 다시 그린다. 오래 걸리는 화면은 배경에서 계산해 창이 멈추지 않게 한다."""
        self._job = None
        if self.busy:
            self.again = True
            return True
        kind, view, quantity = self.kind.get(), self.view.get(), self.quantity.get()
        # 계산 대상이 바뀌면 쓰이지 않는 지름 대신 맞는 변수를 훑도록 바꾼다
        size = {"single": "d", "population": "dg"}.get(kind, "wavelength")
        if self.sweep.get() in {tr(SWEEP_LABEL[n]) for n in ("d", "dg") if n != size}:
            self.sweep.set(tr(SWEEP_LABEL[size]))
        self._layout()
        try:
            s = self.scene()
        except ValueError as e:
            self.msg.set(tr("입력 오류: {}", e))
            return False

        def work():
            return compute(view, s, quantity), self._numbers(s)
        if view != "shapes" and kind == "single":
            try:
                return self._show(s, view, quantity, work())
            except ValueError as e:
                self.msg.set(tr("입력 오류: {}", e))
                return False
        self.busy = True
        waiting = self.root.after(400, lambda: self.msg.set(tr("계산 중...")))

        def done(result):
            self.busy = False
            self.root.after_cancel(waiting)
            if isinstance(result, ValueError):
                self.msg.set(tr("입력 오류: {}", result))
            elif isinstance(result, Exception):
                self.msg.set(tr("계산하지 못했습니다: {!r}", result))
            else:
                self._show(s, view, quantity, result)
            if self.again:
                self.again = False
                self.refresh()
        in_background(self.root, work, done)
        return True

    def _show(self, s: Scene, view: str, quantity: str, result) -> bool:
        data, (text, coverage) = result
        draw(self.fig, view, s, quantity=quantity, cmap=self.cmap.get(), data=data)
        self.readout.config(text=text + self._lidar_result(s))
        self.canvas.draw_idle()
        notes = cautions(s.population if s.use_population else s.d, s.wavelength, s.material, s.particle)
        if coverage < MIN_COVERAGE:
            notes.append(tr("소산의 {:.0%} 는 T-행렬 표보다 큰 비구형 입자라 라이다 비와 편광소멸도를 외삽했습니다.", 1 - coverage)
                         if coverage > 0 else tr("T-행렬 표 밖의 비구형 입자라 등가 구로 근사했고 라이다 비가 없습니다 (표의 범위: {}).", kernels.limits()))
        if s.use_population and view in ("map", "surface"):
            notes.append(tr("지도와 곡면은 단일 입자 기준입니다."))
        label = s.population.name if isinstance(s.population, Mixture) and s.use_population else tr(SHAPES[s.particle.shape])
        self.msg.set(tr("주의: ") + " ".join(notes) if notes else label)
        return True

    # ---- 비구형 입경분포의 라이다 비를 표 대신 T-행렬로 바로 구해 확인 (수 초 이상 걸려 단추를 눌렀을 때만 계산) ----
    def _lidar_result(self, s: Scene) -> str:
        needed = (s.use_population and not isinstance(s.population, Mixture)
                  and set(s.particle.aspects) != {1.0})
        if needed:
            self.lidar_button.pack(fill="x", pady=(4, 0))
        else:
            self.lidar_button.pack_forget()
        return self.lidar_text if needed and s == self.lidar_key else ""

    def compute_lidar(self):
        if self.lidar_busy:
            return
        try:
            s = self.scene()
            m = complex(s.material.index(s.wavelength))
            d, n = s.population.bins(1920)
        except ValueError as e:
            self.msg.set(tr("입력 오류: {}", e))
            return
        self.lidar_busy = True
        self.lidar_button.config(text=tr("계산 중..."), state="disabled")

        def done(r):
            self.lidar_busy = False
            self.lidar_button.config(text=tr("라이다 비 직접 확인"), state="normal")
            if isinstance(r, Exception):
                self.msg.set(tr("라이다 비를 구하지 못했습니다: {}", r))
                return
            self.lidar_key = s
            self.lidar_text = (tr("\n직접 S   {:>9.4g}\n직접 δ   {:>9.4g}\n계산에 든 소산 {:.0%}\n(D ≤ {:.3g} µm)",
                                  r['lidar'], r['depol'], r['coverage'], r['d_limit']))
            self.refresh()
            if r["coverage"] < MIN_COVERAGE:
                self.msg.set(tr("주의: 큰 입자가 빠져 전체 소산의 {:.0%} 만 계산했습니다. 이 라이다 비는 참고만 하십시오.", r['coverage']))
        in_background(self.root, lambda: spheroid_lidar(d, n, s.wavelength, m, s.particle.aspects), done)

    @staticmethod
    def _numbers(s: Scene) -> tuple[str, float]:
        """현재 값의 글과 직접 계산한 소산의 비율."""
        coverage = 1.0
        if s.use_population:
            r = bulk(s.population, s.wavelength, s.material, s.particle)
            coverage = r["coverage"]
            b = "τ" if getattr(s.population, "column", False) else "b"
            rows = [(tr("소산 {}", b), r["bext"]), (tr("산란 {}", b), r["bsca"]), (tr("흡수 {}", b), r["babs"]),
                    ("SSA   ", r["ssa"]), ("g     ", r["g"]), ("MEE   ", r["mext"]), ("MAE   ", r["mabs"]),
                    ("β     ", r["beta"]), ("S     ", r["lidar"]), ("δ     ", r["depol"])]
            tail = (tr("τ: 광학두께") if b == "τ" else "b: Mm⁻¹, ME: m² g⁻¹\nβ: Mm⁻¹ sr⁻¹ (180°)") + tr("\nS: 라이다 비 [sr]\nδ: 편광소멸도")
            if b == "τ":  # 기둥 적분값에서는 질량 효율과 β 의 단위가 달라진다
                rows = [x for x in rows if x[0].strip() not in ("MEE", "MAE", "β")]
        else:
            r = single(s.d, s.wavelength, s.material, s.particle)
            rows = [(tr("Q 소산"), r["qext"]), (tr("Q 산란"), r["qsca"]), (tr("Q 흡수"), r["qabs"]),
                    ("SSA   ", r["ssa"]), ("g     ", r["g"]), ("S     ", r["lidar"]), ("δ     ", r["depol"])]
            tail = tr("S: 라이다 비 [sr]\nδ: 편광소멸도\nx = {:.4g}", np.pi * s.d / s.wavelength)
        return "\n".join(f"{a} {float(v):>11.5g}" for a, v in rows if np.isfinite(v)) + "\n" + tail, coverage

    # ---- 재생 ----
    def _sweep_name(self) -> str:
        """선택한 변수. 지금 계산에 쓰이지 않는 변수면 ValueError."""
        name = next(n for n, label in SWEEP_LABEL.items() if tr(label) == self.sweep.get())
        kind = self.kind.get()
        if kind == "mixture" and name != "wavelength":
            raise ValueError(tr("혼합에서는 파장만 훑을 수 있습니다."))
        if (name == "d" and kind != "single") or (name in ("dg", "sigma_g") and kind != "population"):
            raise ValueError(tr("이 변수는 현재 계산 대상에서 쓰이지 않습니다. 계산 대상을 바꾸십시오."))
        shape = self._shape()
        if any(name in v for k, v in SHAPE_INPUTS.items() if k != shape):
            raise ValueError(tr("이 변수는 현재 입자 모양에서 쓰이지 않습니다."))
        if name in ("n", "k") and self.table:
            raise ValueError(tr("굴절률 표를 쓰는 동안에는 n, k 를 훑을 수 없습니다."))
        return name

    def toggle_play(self):
        if self._play_job:
            return self.stop()
        try:
            name = self._sweep_name()
        except ValueError as e:
            self.msg.set(str(e))
            return
        self.play_button.config(text=tr("■ 정지"))
        self._step(name, self.vars[name].get(), list(sweep_values(name, 60, self.scene())))

    def _step(self, name, original, left):
        if not left:
            self.vars[name].set(original)  # 끝나면 원래 값으로 되돌린다
            return self.stop()
        if self.busy:  # 앞 장면을 계산하는 동안 기다린다
            self._play_job = self.root.after(30, self._step, name, original, left)
            return
        self.vars[name].set(f"{left[0]:.4g}")
        self._play_job = self.root.after(120, self._step, name, original, left[1:])

    def stop(self):
        if self._play_job:
            self.root.after_cancel(self._play_job)
        self._play_job = None
        self.play_button.config(text=tr("▶ 재생"))

    # ---- 파일 ----
    def _guard(self, fn, path, ok):
        if not path:
            return
        try:
            fn(path)
        except (OSError, ValueError, TypeError, KeyError) as e:
            messagebox.showerror(tr("오류"), str(e))
        else:
            self.msg.set(f"{ok}: {path}")

    def edit_index(self):
        try:
            current = self.scene().material
        except ValueError:
            current = Scene().material
        self.editor = IndexEditor(self.root, current, self.user, self._use_edited, self._reload_user)

    # ---- 딸린 창 ----
    def _scene_or_default(self) -> Scene:
        try:
            return self.scene()
        except ValueError:
            return Scene()

    def edit_sizes(self):
        self.window = SizeEditor(self.root, self.size_table, self._use_sizes)

    def _use_sizes(self, table: SizeTable):
        self.size_table = table
        self.kind.set("table")
        self.schedule()

    def edit_mixture(self):
        s = self._scene_or_default()
        if self.kind.get() == "mixture":  # '주 화면의 입자' 로는 혼합 대신 오른쪽에 남아 있는 입자를 쓴다
            s = replace(s, population=Population(*(float(self.vars[n].get()) for n in POPULATION)))
        self.window = MixtureEditor(self.root, s, self.mixture, self.materials, self._use_mixture)

    def _use_mixture(self, mix: Mixture):
        self.mixture = mix
        self.kind.set("mixture")
        self.schedule()

    def edit_internal(self):
        self.window = InternalMixing(self.root, self.materials, self._use_edited, self._reload_user)

    def open_aeronet(self):
        self.window = AeronetWindow(self.root, self._use_retrieval)

    def _use_retrieval(self, r, part: Particle):
        part = replace(part, sphericity=float(np.clip(r.sphericity, 0, 100)) if np.isfinite(r.sphericity) else 0.0)
        s = self._scene_or_default()
        lo, hi = r.wavelengths[0], r.wavelengths[-1]
        self.apply(Scene(s.d, s.wavelength if lo <= s.wavelength <= hi else lo, r.material(), r.population(), True, part))

    def open_uncertainty(self):
        try:
            s = self.scene()
            if s.use_population and isinstance(s.population, Mixture):
                raise ValueError(tr("불확실도는 단일 입자나 한 성분의 입경분포에서만 계산합니다."))
            s.material.index(s.wavelength)
        except ValueError as e:
            self.msg.set(str(e))
            return
        self.window = UncertaintyWindow(self.root, s)

    def _reload_user(self):
        items = load_user()
        self.user.clear()
        self.user.update(items)
        for combo in (self.mat_combo, self.coat_combo):
            combo.config(values=self._names())

    def _use_edited(self, mat: Material, which: str):
        if which == "coat":
            self.shape.set(tr(SHAPES["coated"]))
        (self.mat_name if which == "mat" else self.coat_name).set(mat.name)
        self.pick_material(which)

    def open_table(self, which):
        path = filedialog.askopenfilename(filetypes=[("CSV", "*.csv"), (tr("모든 파일"), "*.*")])

        def load(p):
            self._set_table(which, load_index_table(p))
            (self.mat_name if which == "mat" else self.coat_name).set("Index table")
            self.schedule()
        self._guard(load, path, tr("굴절률 표를 읽음"))

    def export_csv(self):
        self._export(tr("스펙트럼을 계산하는 중..."), lambda path, s: save_spectrum(
            path, s.d, s.population, s.material, wavelengths(s, 91), s.particle))

    def export_phase(self):
        self._export(tr("위상함수를 계산하는 중..."), lambda path, s: save_phase(
            path, s.population if s.use_population else s.d, s.wavelength, s.material, s.particle))

    def _export(self, message, write):
        """지금 조건의 계산 결과를 뒤에서 구해 CSV 로 저장한다."""
        path = filedialog.asksaveasfilename(defaultextension=".csv", filetypes=[("CSV", "*.csv")])
        if not path:
            return
        try:
            s = self.scene()
        except ValueError as e:
            return messagebox.showerror(tr("오류"), str(e))
        self.msg.set(message)

        def done(e):
            if e:
                messagebox.showerror(tr("오류"), str(e))
            else:
                self.msg.set(tr("저장함: {}", path))
        in_background(self.root, lambda: write(path, s), done)

    def save_image(self):
        path = filedialog.asksaveasfilename(defaultextension=".png", filetypes=[
            ("PNG", "*.png"), ("PDF", "*.pdf"), ("SVG", "*.svg"), ("TIFF", "*.tif")])
        self._guard(lambda p: self.fig.savefig(p, dpi=300), path, tr("저장함"))

    def export_gif(self):
        try:
            name = self._sweep_name()
        except ValueError as e:
            self.msg.set(str(e))
            return
        path = filedialog.asksaveasfilename(defaultextension=".gif", filetypes=[("GIF", "*.gif")])
        self._guard(lambda p: save_gif(p, self.view.get(), self.scene(), name, quantity=self.quantity.get(),
                                       cmap=self.cmap.get()), path, tr("저장함"))

    def save(self):
        path = filedialog.asksaveasfilename(defaultextension=".json", filetypes=[("JSON", "*.json")])

        def write(p):
            s = self.scene()
            save_state(p, s.d, s.wavelength, s.population, s.material,
                       {"view": self.view.get(), "quantity": self.quantity.get(), "cmap": self.cmap.get(),
                        "use_population": s.use_population}, s.particle)
        self._guard(write, path, tr("저장함"))

    def restore(self):
        path = filedialog.askopenfilename(filetypes=[("JSON", "*.json")])

        def read(p):
            d, wl, pop, mat, view, part = load_state(p)
            self.apply(Scene(d, wl, mat, pop, bool(view.get("use_population")), part), view)
        self._guard(read, path, tr("복원함"))


def run():
    root = tk.Tk()
    App(root)
    root.mainloop()
