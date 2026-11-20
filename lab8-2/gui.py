"""Lab 8-2 GUI: sliding-window (C+G)% and information content, with pattern charts.

Run with:  python gui.py      (standard library only: tkinter)
The algorithms live in pattern.py; this file only handles the window and drawing.
"""

import math
import os
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import pattern as core

HERE = os.path.dirname(os.path.abspath(__file__))

COLOUR_GC = "#2b6cb0"
COLOUR_AT = "#a0aec0"
COLOUR_CENTRE = "#c53030"
COLOUR_WINDOW = "#fbd38d"
COLOUR_AXIS = "#4a5568"
COLOUR_TEXT = "#2d3748"


def nice_ticks(lo, hi, count=6):
    """Round tick values between lo and hi, in steps of 1, 2 or 5 times a power of ten."""
    span = hi - lo
    if span <= 0:
        return [lo]
    raw = span / count
    magnitude = 10 ** math.floor(math.log10(raw))
    step = next(m * magnitude for m in (1, 2, 5, 10) if m * magnitude >= raw)
    value = math.ceil(lo / step) * step
    ticks = []
    while value <= hi + 1e-9:
        ticks.append(value)
        value += step
    return ticks


class PlotArea:
    """Maps data coordinates to canvas pixels and draws the frame, ticks and labels."""

    def __init__(self, width, height, xmin, xmax, ymin, ymax):
        self.left, self.right = 62, width - 20
        self.top, self.bottom = 30, height - 46
        self.xmin, self.xmax = xmin, xmax
        self.ymin, self.ymax = ymin, ymax

    def x(self, value):
        return self.left + (value - self.xmin) / ((self.xmax - self.xmin) or 1) * (self.right - self.left)

    def y(self, value):
        return self.bottom - (value - self.ymin) / ((self.ymax - self.ymin) or 1) * (self.bottom - self.top)

    def frame(self, canvas, title, xticks, xlabel, yticks, ylabels):
        canvas.create_text(self.left, 6, text=title, anchor="nw", fill=COLOUR_TEXT, font=("Segoe UI", 10, "bold"))
        canvas.create_rectangle(self.left, self.top, self.right, self.bottom, outline=COLOUR_AXIS)
        for value in xticks:
            px = self.x(value)
            canvas.create_line(px, self.bottom, px, self.bottom + 5, fill=COLOUR_AXIS)
            canvas.create_text(px, self.bottom + 14, text=f"{value:g}", fill=COLOUR_AXIS)
        for value, label in zip(yticks, ylabels):
            py = self.y(value)
            canvas.create_line(self.left - 5, py, self.left, py, fill=COLOUR_AXIS)
            canvas.create_text(self.left - 8, py, text=label, anchor="e", fill=COLOUR_AXIS)
        canvas.create_text((self.left + self.right) / 2, self.bottom + 32, text=xlabel, fill=COLOUR_TEXT)


def draw_pattern(canvas, width, height, sequence, centre, highlight):
    """Chart 1: the pattern of S. Each G or C base is a bar of height 1; A and T are a flat line.

    highlight is (start, end), 1-based, of the selected window, or None.
    The red line marks the centre of weight of S.
    """
    n = len(sequence)
    area = PlotArea(width, height, 0.5, n + 0.5, 0, 1.15)
    if highlight:
        a, b = highlight
        canvas.create_rectangle(area.x(a - 0.5), area.top, area.x(b + 0.5), area.bottom,
                                fill=COLOUR_WINDOW, outline="")
    area.frame(
        canvas,
        "Pattern of S (bar = G or C)",
        nice_ticks(1, n), "position in S (1-based)",
        [0, 1], ["A/T", "G/C"],
    )
    for position, base in enumerate(sequence, start=1):
        if base in "GC":
            canvas.create_rectangle(area.x(position - 0.4), area.y(1), area.x(position + 0.4), area.y(0),
                                    fill=COLOUR_GC, outline="")
        else:
            canvas.create_line(area.x(position - 0.4), area.y(0), area.x(position + 0.4), area.y(0),
                               fill=COLOUR_AT, width=2)
    if centre is not None:
        px = area.x(centre)
        canvas.create_line(px, area.top, px, area.bottom, fill=COLOUR_CENTRE, dash=(4, 3), width=2)
        canvas.create_text(px + 4, area.top + 4, text=f"centre of weight = {centre:.2f}",
                           anchor="nw", fill=COLOUR_CENTRE)


def draw_centres(canvas, width, height, results, n, centre, selected):
    """Chart 2: the centre of weight of every window, against the window's start position."""
    first, last = results[0].start, results[-1].start
    area = PlotArea(width, height, first - 0.5, last + 0.5, 0.5, n + 0.5)
    area.frame(
        canvas,
        "Centre of weight of each window",
        nice_ticks(first, last), "window start (1-based)",
        nice_ticks(1, n), [f"{v:g}" for v in nice_ticks(1, n)],
    )
    if centre is not None:
        py = area.y(centre)
        canvas.create_line(area.left, py, area.right, py, fill=COLOUR_CENTRE, dash=(4, 3))
        canvas.create_text(area.right - 4, py - 4, text=f"centre of S = {centre:.2f}",
                           anchor="se", fill=COLOUR_CENTRE)
    for index, r in enumerate(results):
        if r.centre is None:
            continue
        px, py = area.x(r.start), area.y(r.centre)
        if index == selected:
            canvas.create_oval(px - 5, py - 5, px + 5, py + 5, fill=COLOUR_CENTRE, outline="")
        else:
            canvas.create_oval(px - 2.5, py - 2.5, px + 2.5, py + 2.5, fill=COLOUR_GC, outline="")


def draw_ods(canvas, width, height, points, centre, selected):
    """Chart 3: the PromKappa-style pattern. One point per window: x = (C+G)%, y = Kappa IC.

    centre is (mean C+G, mean Kappa IC), drawn as a red cross. selected is the index of the highlighted window.
    """
    area = PlotArea(width, height, 0, 100, 0, 100)
    area.frame(
        canvas,
        "Pattern: one point per window (Kappa IC = 100 − σ)",
        nice_ticks(0, 100), "(C+G)% of the window",
        nice_ticks(0, 100), [f"{v:g}" for v in nice_ticks(0, 100)],
    )
    for index, p in enumerate(points):
        px, py = area.x(p.cg), area.y(p.kic)
        if index == selected:
            canvas.create_oval(px - 5, py - 5, px + 5, py + 5, fill=COLOUR_CENTRE, outline="")
        else:
            canvas.create_oval(px - 2.5, py - 2.5, px + 2.5, py + 2.5, fill=COLOUR_GC, outline="")
    cg_mean, kic_mean = centre
    cx, cy = area.x(cg_mean), area.y(kic_mean)
    canvas.create_line(cx - 8, cy, cx + 8, cy, fill=COLOUR_CENTRE, width=2)
    canvas.create_line(cx, cy - 8, cx, cy + 8, fill=COLOUR_CENTRE, width=2)
    canvas.create_text(area.left + 8, area.top + 8, anchor="nw", fill=COLOUR_CENTRE,
                       text=f"+ centre: mean C+G {cg_mean:.2f}, mean Kappa IC {kic_mean:.2f}")


class Chart(tk.Canvas):
    """A canvas that redraws itself whenever it is resized."""

    def __init__(self, master):
        super().__init__(master, background="white", highlightthickness=0, height=430)
        self.draw_fn = None
        self.bind("<Configure>", lambda _event: self.render())

    def set_draw(self, draw_fn):
        self.draw_fn = draw_fn
        self.render()

    def render(self):
        self.delete("all")
        if self.draw_fn and self.winfo_width() > 100 and self.winfo_height() > 100:
            self.draw_fn(self, self.winfo_width(), self.winfo_height())


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Lab 8-2 · Sliding-window (C+G)% and information content")
        self.geometry("1040x760")
        self.minsize(820, 600)

        self.sequence = ""
        self.width = core.WINDOW_DEFAULT
        self.results = []
        self.centre_s = None
        self.selected = None
        self.points = []          # PromKappa-style (C+G%, Kappa IC) point per window
        self.centre_ods = None    # (mean C+G, mean Kappa IC)
        self.records = []         # (header, sequence) pairs from an opened FASTA file

        self._build()
        self.load_task_sequence()

    # ----- layout -----------------------------------------------------------------

    def _build(self):
        pad = {"padx": 10, "pady": 4}

        input_frame = ttk.LabelFrame(self, text="Sequence S (A, C, G, T; [A(27)] means 27 A's; FASTA headers are ignored)")
        input_frame.pack(fill="x", **pad)
        self.text = tk.Text(input_frame, height=4, wrap="char", font=("Consolas", 10))
        self.text.pack(fill="x", padx=6, pady=6)

        controls = ttk.Frame(self)
        controls.pack(fill="x", **pad)
        ttk.Label(controls, text="Window length:").pack(side="left")
        self.width_var = tk.StringVar(value=str(core.WINDOW_DEFAULT))
        ttk.Entry(controls, textvariable=self.width_var, width=6).pack(side="left", padx=(4, 16))
        ttk.Button(controls, text="Analyse", command=self.analyse).pack(side="left")
        ttk.Button(controls, text="Task sequence", command=self.load_task_sequence).pack(side="left", padx=6)
        ttk.Button(controls, text="Open FASTA…", command=self.open_fasta).pack(side="left")
        ttk.Label(controls, text="Record:").pack(side="left", padx=(16, 4))
        self.record_box = ttk.Combobox(controls, state="disabled", width=44)
        self.record_box.pack(side="left", fill="x", expand=True)
        self.record_box.bind("<<ComboboxSelected>>", self.on_record_chosen)

        summary = ttk.LabelFrame(self, text="Results for S")
        summary.pack(fill="x", **pad)
        self.summary_var = tk.StringVar(value="")
        ttk.Label(summary, textvariable=self.summary_var, justify="left", font=("Consolas", 10)).pack(
            anchor="w", padx=6, pady=6)

        notebook = ttk.Notebook(self)
        notebook.pack(fill="both", expand=True, **pad)

        table_tab = ttk.Frame(notebook)
        notebook.add(table_tab, text="Windows")
        columns = ("n", "start", "end", "window", "cg", "ic", "centre")
        headings = ("#", "Start", "End", "Window", "(C+G)%", "IC", "Centre")
        widths = (50, 60, 60, 260, 80, 80, 80)
        self.tree = ttk.Treeview(table_tab, columns=columns, show="headings", selectmode="browse")
        for column, heading, col_width in zip(columns, headings, widths):
            self.tree.heading(column, text=heading)
            self.tree.column(column, width=col_width, anchor="w" if column == "window" else "e",
                             stretch=column == "window")
        scroll = ttk.Scrollbar(table_tab, orient="vertical", command=self.tree.yview)
        self.tree.configure(yscrollcommand=scroll.set)
        self.tree.pack(side="left", fill="both", expand=True)
        scroll.pack(side="right", fill="y")
        self.tree.bind("<<TreeviewSelect>>", self.on_select)

        self.pattern_chart = Chart(notebook)
        notebook.add(self.pattern_chart, text="Chart 1: pattern")
        self.centres_chart = Chart(notebook)
        notebook.add(self.centres_chart, text="Chart 2: centres")
        self.ods_chart = Chart(notebook)
        notebook.add(self.ods_chart, text="Chart 3: PromKappa pattern")

    # ----- actions ----------------------------------------------------------------

    def load_task_sequence(self):
        self.set_text(core.TASK_SEQUENCE)
        self.width_var.set(str(core.WINDOW_DEFAULT))
        self.analyse()

    def open_fasta(self):
        path = filedialog.askopenfilename(
            initialdir=HERE,
            filetypes=[("FASTA or text", "*.fasta *.fa *.fna *.txt"), ("All files", "*.*")],
        )
        if not path:
            return
        with open(path, encoding="utf-8", errors="replace") as handle:
            text = handle.read()
        self.records = core.parse_fasta(text)
        if len(self.records) > 1:
            # several records: let the user pick a promoter from the list
            self.record_box.configure(state="readonly",
                                      values=[f"{i}: {h}" for i, (h, _) in enumerate(self.records, start=1)])
            self.record_box.current(0)
            self.load_record(0)
        else:
            self.record_box.configure(state="disabled", values=[])
            self.set_text(text)
            self.analyse()

    def on_record_chosen(self, _event):
        self.load_record(self.record_box.current())

    def load_record(self, index):
        header, sequence = self.records[index]
        self.set_text(sequence)
        self.analyse()

    def set_text(self, value):
        self.text.delete("1.0", "end")
        self.text.insert("1.0", value)

    def analyse(self):
        try:
            sequence = core.clean_sequence(self.text.get("1.0", "end"))
            try:
                width = int(self.width_var.get())
            except ValueError:
                raise core.SequenceError("Window length must be a whole number.") from None
            results = core.analyse(sequence, width)
        except core.SequenceError as exc:
            messagebox.showerror("Cannot analyse", str(exc))
            return

        self.sequence, self.width, self.results = sequence, width, results
        self.centre_s = core.centre_of_weight(sequence)
        # PromKappa pattern: Kappa IC = 100 − σ, so reuse the computed σ rather than recomputing it
        self.points = [core.PatternPoint(r.start, r.cg, 100.0 - r.ic) for r in results]
        self.centre_ods = core.pattern_centre(self.points)
        self.selected = None
        self.fill_table()
        self.fill_summary()
        self.render_charts()

    def fill_table(self):
        self.tree.delete(*self.tree.get_children())
        for index, r in enumerate(self.results, start=1):
            self.tree.insert("", "end", values=(
                index, r.start, r.end, r.seq, f"{r.cg:.2f}", f"{r.ic:.2f}",
                "–" if r.centre is None else f"{r.centre:.2f}",
            ))

    def fill_summary(self):
        s = self.sequence
        lines = [
            f"Length of S: {len(s)} bases     Windows: {len(self.results)} (length {self.width})",
            f"(C+G)% of S: {core.cg_content(s):.2f}        IC of S: {core.information_content(s):.2f}"
            if len(s) >= 2 else f"(C+G)% of S: {core.cg_content(s):.2f}",
            "Centre of weight of S: " + ("–" if self.centre_s is None else f"{self.centre_s:.2f}"),
        ]
        if self.centre_ods:
            cg_mean, kic_mean = self.centre_ods
            lines.append(f"Pattern centre (PromKappa): mean C+G {cg_mean:.2f}, mean Kappa IC {kic_mean:.2f}")
        if self.results:
            by_cg = min(self.results, key=lambda r: abs(r.cg - core.TASK_CG))
            by_ic = min(self.results, key=lambda r: abs(r.ic - core.TASK_IC))
            lines.append(
                f"Task check  CG target {core.TASK_CG}: closest window {by_cg.start}–{by_cg.end} = {by_cg.cg:.2f}"
            )
            lines.append(
                f"            IC target {core.TASK_IC:g}: closest window {by_ic.start}–{by_ic.end} = {by_ic.ic:.2f}"
            )
        self.summary_var.set("\n".join(lines))

    def on_select(self, _event):
        selection = self.tree.selection()
        if selection:
            self.selected = self.tree.index(selection[0])
            self.render_charts()

    def render_charts(self):
        if not self.results:
            return
        selected = self.results[self.selected] if self.selected is not None else None
        highlight = (selected.start, selected.end) if selected else None
        sequence, centre_s = self.sequence, self.centre_s
        self.pattern_chart.set_draw(
            lambda c, w, h: draw_pattern(c, w, h, sequence, centre_s, highlight))
        self.centres_chart.set_draw(
            lambda c, w, h: draw_centres(c, w, h, self.results, len(sequence), centre_s, self.selected))
        points, centre_ods, selected_index = self.points, self.centre_ods, self.selected
        self.ods_chart.set_draw(
            lambda c, w, h: draw_ods(c, w, h, points, centre_ods, selected_index))


def main():
    App().mainloop()


if __name__ == "__main__":
    main()
