# ------------------------------------------------------------------------------
# 코드명 (Name): pyPOV / particleoptics/editor.py
# 입력 (Input): 화면에 쓰거나 붙여 넣은 표 또는 CSV: 파장 [um 또는 nm], n, k
# 출력 (Output): 사용자 물질(Material), 굴절률 CSV
# 버전 (Version): 1.0
# 작성일 (Created): 2026-12-30
# 배포일 (Released): 2026-12-30
# 작성자 (Author): 이권호 (Kwon-Ho Lee)
# 라이선스 (License): MIT License (LICENSE). 내장 OPAC 자료는 제외 (THIRD_PARTY_NOTICES.md)
# Copyright (c) 2026 Kwon-Ho Lee
# ------------------------------------------------------------------------------
"""파장별 굴절률을 직접 입력하는 창."""
from __future__ import annotations

import tkinter as tk
from tkinter import filedialog, messagebox, ttk

from matplotlib import rc_context
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from .aerosol import Material, parse_index_table
from .i18n import tr
from .library import delete_user, save_user
from .plots import FONTS, WL_RANGE, plain_log

UNITS = {"µm": 1.0, "nm": 1e-3}


def table_text(mat: Material) -> str:
    """물질의 굴절률을 입력란 형식으로 바꾼다. 한 값뿐이면 전체 범위의 두 줄로 쓴다."""
    rows = mat.table or [(w, mat.n, mat.k) for w in WL_RANGE]
    return "\n".join("\t".join(f"{v:.8g}" for v in r) for r in rows) + "\n"


class IndexEditor(tk.Toplevel):
    """on_apply(Material, 'mat' 또는 'coat'), on_change() 를 호출한다."""

    def __init__(self, parent, current: Material, user: dict[str, Material], on_apply, on_change):
        super().__init__(parent)
        self.title(tr("파장별 굴절률 입력"))
        self.transient(parent)
        self.geometry(f"{min(960, self.winfo_screenwidth() - 40)}x{min(600, self.winfo_screenheight() - 100)}")
        self.minsize(760, 420)
        self.current, self.user = current, user
        self.on_apply, self.on_change = on_apply, on_change
        self.name, self.density = tk.StringVar(value="My material"), tk.StringVar(value="1.5")
        self.unit, self.target = tk.StringVar(value="µm"), tk.StringVar(value="mat")
        self.status = tk.StringVar()
        self._job = None
        self._build()
        for v in (self.unit, self.density, self.name):
            v.trace_add("write", lambda *_: self._later())
        self._later()

    def _build(self):
        self.columnconfigure(1, weight=1)
        self.rowconfigure(1, weight=1)
        top = ttk.Frame(self, padding=6)
        top.grid(row=0, column=0, columnspan=2, sticky="ew")
        ttk.Label(top, text=tr("이름")).pack(side="left")
        ttk.Entry(top, textvariable=self.name, width=22).pack(side="left", padx=(4, 12))
        ttk.Label(top, text=tr("밀도 [g cm⁻³]")).pack(side="left")
        ttk.Entry(top, textvariable=self.density, width=7).pack(side="left", padx=(4, 12))
        ttk.Label(top, text=tr("파장 단위")).pack(side="left")
        for u in UNITS:
            ttk.Radiobutton(top, text=u, value=u, variable=self.unit).pack(side="left", padx=2)
        ttk.Label(top, text=tr("내 물질")).pack(side="left", padx=(12, 4))
        self.picker = ttk.Combobox(top, state="readonly", width=20, values=list(self.user))
        self.picker.pack(side="left")
        self.picker.bind("<<ComboboxSelected>>", lambda _: self._fill(self.user[self.picker.get()]))

        left = ttk.Frame(self, padding=6)
        left.grid(row=1, column=0, sticky="ns")
        ttk.Label(left, justify="left", text=tr("한 줄에 파장, n, k 를 쓰십시오 (m = n + ik, k ≥ 0).\n쉼표, 탭, 빈칸으로 나누며 엑셀에서 "
                                           "복사해\n붙여 넣을 수 있습니다.")).pack(anchor="w")
        box = ttk.Frame(left)
        box.pack(fill="both", expand=True, pady=4)
        self.text = tk.Text(box, width=36, height=8, undo=True, font="TkFixedFont")
        bar = ttk.Scrollbar(box, command=self.text.yview)
        self.text.config(yscrollcommand=bar.set)
        self.text.pack(side="left", fill="both", expand=True)
        bar.pack(side="right", fill="y")
        self.text.tag_config("bad", background="#ffd9d0")
        self.text.bind("<<Modified>>", self._modified)

        self.fig = Figure(figsize=(3, 2), layout="constrained")
        self.canvas = FigureCanvasTkAgg(self.fig, self)
        self.canvas.get_tk_widget().grid(row=1, column=1, sticky="nsew")
        ttk.Label(self, textvariable=self.status, relief="sunken", padding=3).grid(
            row=2, column=0, columnspan=2, sticky="ew")

        low = ttk.Frame(self, padding=6)
        low.grid(row=3, column=0, columnspan=2, sticky="ew")
        for label, fn in ((tr("현재 물질 가져오기"), lambda: self._fill(self.current)),
                          (tr("CSV 열기..."), self._open), (tr("CSV 저장..."), self._export),
                          (tr("내 물질에서 삭제"), self._delete)):
            ttk.Button(low, text=label, command=fn).pack(side="left", padx=2)
        self.apply_button = ttk.Button(low, text=tr("저장하고 적용"), command=self._apply)
        self.apply_button.pack(side="right", padx=2)
        for v, label in (("coat", tr("코팅에")), ("mat", tr("주 물질에"))):
            ttk.Radiobutton(low, text=label, value=v, variable=self.target).pack(side="right", padx=2)

    # ---- 입력 ----
    def material(self) -> Material:
        """입력란의 내용. 잘못되었으면 ValueError."""
        table = parse_index_table(self.text.get("1.0", "end").splitlines(), UNITS[self.unit.get()])
        try:
            density = float(self.density.get())
        except ValueError:
            raise ValueError(tr("밀도가 숫자가 아닙니다.")) from None
        _, n, k = min(table, key=lambda t: abs(t[0] - 0.55))
        return Material(self.name.get().strip(), n, k, density, table)

    def _set_text(self, text):
        self.text.delete("1.0", "end")
        self.text.insert("1.0", text)

    def _fill(self, mat: Material):
        self.unit.set("µm")
        self.density.set(f"{mat.density:g}")
        # 기본 물질은 덮어쓸 수 없으므로 복사본의 이름을 제안한다
        self.name.set(mat.name if mat.name in self.user else f"{mat.name} (copy)")
        self._set_text(table_text(mat))

    def _modified(self, _):
        if self.text.edit_modified():
            self.text.edit_modified(False)
            self._later()

    def _later(self):
        if self._job:
            self.after_cancel(self._job)
        self._job = self.after(200, self.check)

    def check(self):
        """입력을 검사하고 미리보기를 그린다."""
        self._job = None
        self.text.tag_remove("bad", "1.0", "end")
        try:
            mat = self.material()
        except ValueError as e:
            line = getattr(e, "line", None)
            if line:
                self.text.tag_add("bad", f"{line}.0", f"{line}.end+1c")
            empty = not self.text.get("1.0", "end").strip()
            self.status.set(tr("표를 입력하십시오.") if empty else tr("확인 필요: {}", e))
            self.apply_button.config(state="disabled")
            self.fig.clear()  # 잘못된 입력 옆에 이전 그림을 남기지 않는다
            self.canvas.draw_idle()
            return
        self.apply_button.config(state="normal")
        lo, hi = mat.table[0][0], mat.table[-1][0]
        self.status.set(tr("{}개 파장, {:g}-{:g} µm. 이 범위 밖은 계산하지 않고, 사이는 선형 보간합니다.", len(mat.table), lo, hi))
        self.fig.clear()
        with rc_context(FONTS):
            axes = self.fig.subplots(2, 1, sharex=True)
            for i, (ax, label, color) in enumerate(zip(axes, ("n", "k"), ("#1f6fb4", "#d1600a")), 1):
                ax.plot([r[0] for r in mat.table], [r[i] for r in mat.table], "o-", ms=3, lw=1.3, color=color)
                ax.set(ylabel=label, xscale="log")
                ax.spines[["top", "right"]].set_visible(False)
            axes[1].set_xlabel("Wavelength [µm]")
            plain_log(axes[1].xaxis)
        self.canvas.draw_idle()

    # ---- 단추 ----
    def _apply(self):
        try:
            mat = self.material()
            if mat.name in self.user and self.user[mat.name] != mat and not messagebox.askyesno(
                    tr("바꾸기"), tr("'{}' 을(를) 새 값으로 바꿀까요?", mat.name), parent=self):
                return
            save_user(mat)
        except (ValueError, OSError) as e:
            messagebox.showerror(tr("오류"), str(e), parent=self)
            return
        self.on_change()
        self.on_apply(mat, self.target.get())
        self.destroy()

    def _delete(self):
        name = self.picker.get()
        if name not in self.user:
            self.status.set(tr("삭제할 물질을 '내 물질' 목록에서 고르십시오."))
            return
        if not messagebox.askyesno(tr("삭제"), tr("'{}' 을(를) 내 물질에서 삭제할까요?", name), parent=self):
            return
        try:
            delete_user(name)
        except (ValueError, OSError) as e:
            messagebox.showerror(tr("오류"), str(e), parent=self)
            return
        self.on_change()
        self.picker.set("")
        self.picker.config(values=list(self.user))

    def _open(self):
        path = filedialog.askopenfilename(parent=self, filetypes=[(tr("표"), "*.csv *.txt *.dat"), (tr("모든 파일"), "*.*")])
        if path:
            try:
                with open(path, encoding="utf-8-sig") as fh:
                    self._set_text(fh.read())
            except (OSError, ValueError) as e:
                messagebox.showerror(tr("오류"), str(e), parent=self)

    def _export(self):
        try:
            mat = self.material()
        except ValueError as e:
            self.status.set(tr("확인 필요: {}", e))
            return
        path = filedialog.asksaveasfilename(parent=self, defaultextension=".csv", filetypes=[("CSV", "*.csv")])
        if path:
            try:
                with open(path, "w", encoding="utf-8") as fh:
                    fh.write("wavelength_um,n,k\n" + table_text(mat).replace("\t", ","))
            except OSError as e:
                messagebox.showerror(tr("오류"), str(e), parent=self)

    def destroy(self):
        if self._job:
            self.after_cancel(self._job)
            self._job = None
        super().destroy()
