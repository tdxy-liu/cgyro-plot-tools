"""Shared, offline-only Tk presentation helpers. No simulation data lives here."""

import os
from pathlib import Path
import re
import tkinter as tk
from tkinter import font as tkfont, ttk

try:
    from cgyro_ui_language import get_language
    from cgyro_fonts import GUI_FONT_SIZE, gui_font_family, configure_plot_fonts
except ImportError:
    from .cgyro_ui_language import get_language
    from .cgyro_fonts import GUI_FONT_SIZE, gui_font_family, configure_plot_fonts


# Harmonized scientific desktop palettes.
# Surfaces that host arbitrary child ttk widgets intentionally share `bg` so
# dynamically created labels/checkbuttons never show mismatched background boxes.
THEMES = {
    "light": {
        "bg": "#f5f7fb",
        "surface": "#ffffff",
        "surface_alt": "#eef2f8",
        "surface_hover": "#e7eef8",
        "surface_active": "#dbe6f5",
        "fg": "#1a2433",
        "fg_secondary": "#334155",
        "muted": "#5c6b80",
        "placeholder": "#7a899e",
        "border": "#d5deec",
        "border_subtle": "#e2e8f2",
        "border_strong": "#bcc8db",
        "accent": "#1d5bbf",
        "accent_hover": "#164899",
        "accent_pressed": "#11397a",
        "accent_dark": "#163f80",
        "accent_soft": "#e8f0fe",
        "select_bg": "#1d5bbf",
        "select_fg": "#ffffff",
        "tree_select_bg": "#dbeafe",
        "tree_select_fg": "#163f80",
        "disabled_bg": "#edf1f7",
        "disabled_fg": "#94a3b8",
        "trough": "#e9eef6",
        "scroll_thumb": "#c4cfdf",
        "scroll_hover": "#9aaac2",
        "scroll_pressed": "#6f83a0",
        "disclosure_bg": "#ecf1f8",
        "disclosure_hover": "#e1eaf6",
        "code_bg": "#edf2f8",
        "code_fg": "#1e3a6d",
    },
    "dark": {
        "bg": "#141922",
        "surface": "#1c2330",
        "surface_alt": "#232c3c",
        "surface_hover": "#2a3548",
        "surface_active": "#324057",
        "fg": "#e6edf6",
        "fg_secondary": "#c3cfe0",
        "muted": "#8e9eb5",
        "placeholder": "#6e7f99",
        "border": "#2e3a4e",
        "border_subtle": "#253042",
        "border_strong": "#3e4e68",
        "accent": "#4c8df6",
        "accent_hover": "#6aa1fa",
        "accent_pressed": "#3574db",
        "accent_dark": "#8cb8ff",
        "accent_soft": "#1f304d",
        "select_bg": "#3b7be6",
        "select_fg": "#ffffff",
        "tree_select_bg": "#243b61",
        "tree_select_fg": "#e6edf6",
        "disabled_bg": "#1a202c",
        "disabled_fg": "#5c6c84",
        "trough": "#19202c",
        "scroll_thumb": "#39475e",
        "scroll_hover": "#4d5f7d",
        "scroll_pressed": "#647a9e",
        "disclosure_bg": "#1e2635",
        "disclosure_hover": "#273247",
        "code_bg": "#232d3f",
        "code_fg": "#a9c7ff",
    },
}


def _resolve_theme_mode(mode=None):
    candidate = mode or os.environ.get("CGYRO_UI_THEME", "light")
    key = str(candidate).strip().lower()
    return key if key in THEMES else "light"


def _apply_palette(root, style, fonts, palette):
    p = palette
    bg = p["bg"]
    surface = p["surface"]
    fg = p["fg"]
    fg_secondary = p["fg_secondary"]
    muted = p["muted"]
    border = p["border"]
    border_subtle = p["border_subtle"]
    border_strong = p["border_strong"]
    accent = p["accent"]

    root.configure(background=bg)
    root.option_add("*Font", "TkDefaultFont")

    # Classic Tk widgets (Listbox, Text, Menu, Combobox popdown)
    root.option_add("*Listbox.background", surface)
    root.option_add("*Listbox.foreground", fg)
    root.option_add("*Listbox.selectBackground", p["select_bg"])
    root.option_add("*Listbox.selectForeground", p["select_fg"])
    root.option_add("*Listbox.highlightBackground", border)
    root.option_add("*Listbox.highlightColor", accent)
    root.option_add("*Listbox.highlightThickness", 1)
    root.option_add("*Listbox.borderWidth", 0)
    root.option_add("*Listbox.relief", "flat")
    root.option_add("*Listbox.activestyle", "none")

    root.option_add("*Text.background", surface)
    root.option_add("*Text.foreground", fg)
    root.option_add("*Text.insertBackground", fg)
    root.option_add("*Text.selectBackground", p["select_bg"])
    root.option_add("*Text.selectForeground", p["select_fg"])
    root.option_add("*Text.highlightBackground", border)
    root.option_add("*Text.highlightColor", accent)
    root.option_add("*Text.highlightThickness", 1)
    root.option_add("*Text.borderWidth", 0)
    root.option_add("*Text.relief", "flat")

    root.option_add("*TCombobox*Listbox.background", surface)
    root.option_add("*TCombobox*Listbox.foreground", fg)
    root.option_add("*TCombobox*Listbox.selectBackground", p["select_bg"])
    root.option_add("*TCombobox*Listbox.selectForeground", p["select_fg"])
    root.option_add("*TCombobox*Listbox.borderWidth", 0)
    root.option_add("*TCombobox*Listbox.relief", "flat")

    root.option_add("*Menu.background", surface)
    root.option_add("*Menu.foreground", fg)
    root.option_add("*Menu.activeBackground", p["accent_soft"])
    root.option_add("*Menu.activeForeground", p["accent_dark"])
    root.option_add("*Menu.relief", "flat")
    root.option_add("*Menu.borderWidth", 1)

    # Global ttk defaults
    style.configure(
        ".",
        font=fonts["body"],
        background=bg,
        foreground=fg,
        bordercolor=border,
        lightcolor=bg,
        darkcolor=border,
        troughcolor=p["trough"],
        focuscolor=p["accent_soft"],
        selectbackground=p["select_bg"],
        selectforeground=p["select_fg"],
        fieldbackground=surface,
        insertcolor=fg,
    )

    style.configure("TFrame", background=bg)
    style.configure("TLabel", background=bg, foreground=fg)

    # Input controls: crisp white/surface fields with accent focus border
    style.configure(
        "TEntry",
        padding=(8, 5),
        fieldbackground=surface,
        foreground=fg,
        bordercolor=border_strong,
        lightcolor=surface,
        darkcolor=border_strong,
        insertcolor=fg,
        selectbackground=p["select_bg"],
        selectforeground=p["select_fg"],
    )
    style.map(
        "TEntry",
        fieldbackground=[("disabled", p["disabled_bg"]), ("readonly", p["surface_alt"])],
        foreground=[("disabled", p["disabled_fg"])],
        bordercolor=[("disabled", border_subtle), ("focus", accent), ("hover", accent)],
        lightcolor=[("focus", accent)],
    )
    style.configure("Placeholder.TEntry", foreground=p["placeholder"])

    style.configure(
        "TCombobox",
        padding=(8, 5),
        fieldbackground=surface,
        foreground=fg,
        background=p["surface_alt"],
        bordercolor=border_strong,
        lightcolor=surface,
        darkcolor=border_strong,
        arrowsize=14,
        arrowcolor=fg_secondary,
    )
    style.map(
        "TCombobox",
        fieldbackground=[
            ("disabled", p["disabled_bg"]),
            ("readonly", "focus", surface),
            ("readonly", surface),
        ],
        foreground=[("disabled", p["disabled_fg"]), ("readonly", fg)],
        background=[("active", p["surface_hover"]), ("disabled", p["disabled_bg"])],
        bordercolor=[("disabled", border_subtle), ("focus", accent), ("active", accent)],
        arrowcolor=[("disabled", p["disabled_fg"]), ("active", accent)],
    )

    style.configure(
        "TSpinbox",
        padding=(8, 4),
        fieldbackground=surface,
        foreground=fg,
        background=p["surface_alt"],
        bordercolor=border_strong,
        lightcolor=surface,
        darkcolor=border_strong,
        arrowsize=13,
        arrowcolor=fg_secondary,
    )
    style.map(
        "TSpinbox",
        fieldbackground=[("disabled", p["disabled_bg"])],
        foreground=[("disabled", p["disabled_fg"])],
        bordercolor=[("disabled", border_subtle), ("focus", accent)],
        arrowcolor=[("disabled", p["disabled_fg"]), ("active", accent)],
    )

    # Buttons: clean modern flat-bordered surfaces with crisp hover/pressed states
    style.configure(
        "TButton",
        font=fonts["body"],
        background=surface,
        foreground=fg,
        bordercolor=border_strong,
        lightcolor=surface,
        darkcolor=border_strong,
        borderwidth=1,
        relief="solid",
        padding=(12, 6),
        focuscolor=p["accent_soft"],
    )
    style.map(
        "TButton",
        background=[
            ("disabled", p["disabled_bg"]),
            ("pressed", "!disabled", p["surface_active"]),
            ("active", "!disabled", p["surface_hover"]),
        ],
        foreground=[
            ("disabled", p["disabled_fg"]),
            ("active", "!disabled", p["accent_dark"]),
        ],
        bordercolor=[
            ("disabled", border_subtle),
            ("pressed", "!disabled", accent),
            ("active", "!disabled", accent),
            ("focus", "!disabled", accent),
        ],
    )

    style.configure(
        "Compact.TButton",
        font=fonts["small"],
        background=surface,
        foreground=fg,
        bordercolor=border_strong,
        lightcolor=surface,
        darkcolor=border_strong,
        borderwidth=1,
        relief="solid",
        padding=(9, 4),
    )
    style.map(
        "Compact.TButton",
        background=[
            ("disabled", p["disabled_bg"]),
            ("pressed", "!disabled", p["surface_active"]),
            ("active", "!disabled", p["surface_hover"]),
        ],
        foreground=[
            ("disabled", p["disabled_fg"]),
            ("active", "!disabled", p["accent_dark"]),
        ],
        bordercolor=[
            ("disabled", border_subtle),
            ("active", "!disabled", accent),
            ("focus", "!disabled", accent),
        ],
    )

    style.configure(
        "Accent.TButton",
        font=fonts["section"],
        background=accent,
        foreground="#ffffff",
        bordercolor=accent,
        lightcolor=accent,
        darkcolor=p["accent_hover"],
        borderwidth=1,
        relief="flat",
        padding=(14, 7),
        focuscolor=p["accent_hover"],
    )
    style.map(
        "Accent.TButton",
        background=[
            ("disabled", p["disabled_bg"]),
            ("pressed", "!disabled", p["accent_pressed"]),
            ("active", "!disabled", p["accent_hover"]),
        ],
        foreground=[
            ("disabled", p["disabled_fg"]),
            ("!disabled", "#ffffff"),
        ],
        bordercolor=[
            ("disabled", border_subtle),
            ("pressed", "!disabled", p["accent_pressed"]),
            ("active", "!disabled", p["accent_hover"]),
        ],
    )

    # Checkbuttons & Radiobuttons
    style.configure(
        "TCheckbutton",
        background=bg,
        foreground=fg,
        padding=(2, 3),
        indicatorcolor=surface,
        focuscolor=p["accent_soft"],
    )
    style.map(
        "TCheckbutton",
        background=[("active", bg)],
        foreground=[("disabled", p["disabled_fg"]), ("active", p["accent_dark"])],
        indicatorcolor=[
            ("disabled", p["disabled_bg"]),
            ("selected", accent),
            ("active", p["accent_soft"]),
        ],
    )

    style.configure(
        "TRadiobutton",
        background=bg,
        foreground=fg,
        padding=(2, 3),
        indicatorcolor=surface,
        focuscolor=p["accent_soft"],
    )
    style.map(
        "TRadiobutton",
        background=[("active", bg)],
        foreground=[("disabled", p["disabled_fg"]), ("active", p["accent_dark"])],
        indicatorcolor=[
            ("disabled", p["disabled_bg"]),
            ("selected", accent),
            ("active", p["accent_soft"]),
        ],
    )

    # Notebook & Tabs: elevated active tab with soft inactive strip
    style.configure(
        "TNotebook",
        background=bg,
        bordercolor=border,
        lightcolor=bg,
        darkcolor=border,
        tabmargins=(2, 4, 2, 0),
        borderwidth=1,
    )
    style.configure(
        "TNotebook.Tab",
        font=fonts["body"],
        background=p["surface_alt"],
        foreground=muted,
        bordercolor=border,
        lightcolor=p["surface_alt"],
        darkcolor=border,
        padding=(14, 7),
        focuscolor=p["accent_soft"],
    )
    style.map(
        "TNotebook.Tab",
        background=[
            ("selected", surface),
            ("active", "!selected", p["surface_hover"]),
        ],
        foreground=[
            ("selected", accent),
            ("active", "!selected", fg),
        ],
        lightcolor=[("selected", surface)],
        bordercolor=[("selected", border_strong)],
    )

    # Treeview & Headings
    row_height = max(24, fonts["body"].metrics("linespace") + 11)
    style.configure(
        "Treeview",
        rowheight=row_height,
        fieldbackground=surface,
        background=surface,
        foreground=fg,
        bordercolor=border,
        lightcolor=surface,
        darkcolor=border,
        borderwidth=1,
        relief="solid",
    )
    style.map(
        "Treeview",
        background=[("selected", p["tree_select_bg"])],
        foreground=[("selected", p["tree_select_fg"])],
    )
    style.configure(
        "Treeview.Heading",
        font=fonts["section_sm"],
        background=p["surface_alt"],
        foreground=fg_secondary,
        bordercolor=border,
        lightcolor=p["surface_alt"],
        darkcolor=border,
        padding=(9, 6),
        relief="flat",
    )
    style.map(
        "Treeview.Heading",
        background=[
            ("pressed", p["surface_active"]),
            ("active", p["surface_hover"]),
        ],
        foreground=[("active", fg)],
    )

    # Typography labels
    style.configure("AppTitle.TLabel", font=fonts["title"], foreground=fg, background=bg)
    style.configure("SidebarTitle.TLabel", font=fonts["title"], foreground=p["accent_dark"], background=bg)
    style.configure("SectionLabel.TLabel", font=fonts["section"], foreground=fg_secondary, background=bg)
    for name in ("Muted.TLabel", "Hint.TLabel", "Status.TLabel"):
        style.configure(name, font=fonts["small"], foreground=muted, background=bg)
    style.configure("Status.TLabel", padding=(4, 2))

    # Cards & Nested Labelframes: clear hierarchy between primary and nested sections
    style.configure(
        "Card.TLabelframe",
        background=bg,
        bordercolor=border,
        lightcolor=border,
        darkcolor=border,
        borderwidth=1,
        relief="solid",
        padding=(11, 9, 11, 11),
    )
    style.configure(
        "Card.TLabelframe.Label",
        font=fonts["section"],
        background=bg,
        foreground=p["accent_dark"],
        padding=(6, 0),
    )

    style.configure(
        "Inner.TLabelframe",
        background=bg,
        bordercolor=border_subtle,
        lightcolor=border_subtle,
        darkcolor=border_subtle,
        borderwidth=1,
        relief="solid",
        padding=(9, 7, 9, 9),
    )
    style.configure(
        "Inner.TLabelframe.Label",
        font=fonts["section_sm"],
        background=bg,
        foreground=fg_secondary,
        padding=(4, 0),
    )

    # Disclosure / Collapsible section header button
    style.configure(
        "Disclosure.TButton",
        anchor="w",
        padding=(10, 6),
        relief="flat",
        borderwidth=0,
        background=p["disclosure_bg"],
        foreground=fg_secondary,
        font=fonts["section_sm"],
        focuscolor=p["accent_soft"],
    )
    style.map(
        "Disclosure.TButton",
        background=[
            ("disabled", p["disabled_bg"]),
            ("pressed", "!disabled", p["surface_active"]),
            ("active", "!disabled", p["disclosure_hover"]),
        ],
        foreground=[
            ("disabled", p["disabled_fg"]),
            ("active", "!disabled", accent),
        ],
    )

    # Scrollbars: slim, flat, subtle thumb
    for orientation in ("Vertical.TScrollbar", "Horizontal.TScrollbar"):
        style.configure(
            orientation,
            background=p["scroll_thumb"],
            troughcolor=p["trough"],
            bordercolor=p["trough"],
            lightcolor=p["scroll_thumb"],
            darkcolor=p["scroll_thumb"],
            arrowcolor=muted,
            gripcount=0,
            relief="flat",
            borderwidth=0,
            width=11,
        )
        style.map(
            orientation,
            background=[
                ("disabled", p["trough"]),
                ("pressed", p["scroll_pressed"]),
                ("active", p["scroll_hover"]),
            ],
            arrowcolor=[
                ("disabled", p["trough"]),
                ("active", fg),
            ],
        )

    # Separators, Panedwindow, Progressbar, Scale
    style.configure("TSeparator", background=border_subtle)
    style.configure("TPanedwindow", background=bg)
    style.configure("Sash", sashthickness=6, gripcount=0, background=border_subtle)

    for orientation in ("Horizontal.TProgressbar", "Vertical.TProgressbar"):
        style.configure(
            orientation,
            background=accent,
            troughcolor=p["trough"],
            bordercolor=border_subtle,
            lightcolor=accent,
            darkcolor=accent,
            thickness=8,
        )

    style.configure(
        "TScale",
        background=accent,
        troughcolor=p["trough"],
        bordercolor=border_strong,
        lightcolor=accent,
        darkcolor=accent,
        gripcount=0,
    )


def configure_theme(root, mode=None):
    """Resolve installed fonts once per interpreter; never download at startup."""
    if hasattr(root, "_cgyro_theme") and mode is None:
        return root._cgyro_theme
    active_mode = _resolve_theme_mode(mode)
    if hasattr(root, "_cgyro_theme"):
        theme = root._cgyro_theme
        palette = THEMES[active_mode]
        _apply_palette(root, theme["style"], theme["fonts"], palette)
        theme["background"] = palette["bg"]
        theme["palette"] = palette
        theme["mode"] = active_mode
        return theme

    family, cjk = gui_font_family(root)
    configure_plot_fonts()
    fonts = {}
    font_specs = (
        ("body", GUI_FONT_SIZE, "normal"),
        ("small", max(8, GUI_FONT_SIZE - 1), "normal"),
        ("section_sm", max(9, GUI_FONT_SIZE - 1), "bold"),
        ("section", GUI_FONT_SIZE, "bold"),
        ("title", GUI_FONT_SIZE + 2, "bold"),
        ("guide_h1", GUI_FONT_SIZE + 5, "bold"),
        ("guide_h2", GUI_FONT_SIZE + 2, "bold"),
        ("guide_h3", GUI_FONT_SIZE + 1, "bold"),
        ("mono", max(9, GUI_FONT_SIZE - 1), "normal"),
    )
    for name, size, weight in font_specs:
        font_family = "TkFixedFont" if name == "mono" else family
        if name == "mono":
            base_mono = tkfont.Font(root=root, name="TkFixedFont", exists=True).actual("family")
            fonts[name] = tkfont.Font(root=root, family=base_mono, size=size, weight=weight)
        else:
            fonts[name] = tkfont.Font(root=root, family=font_family, size=size, weight=weight)

    for name in ("TkDefaultFont", "TkTextFont", "TkMenuFont", "TkHeadingFont", "TkTooltipFont",
                 "TkCaptionFont", "TkSmallCaptionFont", "TkIconFont"):
        # nametofont(root=...) is not available in Python 3.9.
        tkfont.Font(root=root, name=name, exists=True).configure(family=family, size=GUI_FONT_SIZE)
    tkfont.Font(root=root, name="TkFixedFont", exists=True).configure(size=GUI_FONT_SIZE)

    style = ttk.Style(root)
    if "clam" in style.theme_names():
        style.theme_use("clam")

    palette = THEMES[active_mode]
    _apply_palette(root, style, fonts, palette)
    root._cgyro_theme = {
        "style": style,
        "fonts": fonts,
        "cjk": cjk,
        "background": palette["bg"],
        "palette": palette,
        "mode": active_mode,
    }
    return root._cgyro_theme


def apply_theme(root, mode="light"):
    """Switch the active UI palette ('light' or 'dark') on an initialized root."""
    return configure_theme(root, mode=mode)


def ui_text(root, chinese, english):
    """Translate interface text using the user's selected language."""
    configure_theme(root)
    return get_language(root).pair(chinese, english)


def wrapped_text(text, font, width):
    lines = []
    for paragraph in text.split("\n"):
        line = ""
        # Break Latin text at words, CJK text at characters.
        words = paragraph.split(" ") if " " in paragraph else list(paragraph)
        separator = " " if " " in paragraph else ""
        for word in words:
            candidate = line + (separator if line else "") + word
            if line and font.measure(candidate) > width:
                lines.append(line)
                line = word
            else:
                line = candidate
        lines.append(line)
    return "\n".join(lines)


class FormLayout:
    """Lay out complete fields together; reflow without replacing widgets/state."""
    def __init__(self, parent):
        self.parent, self.rows, self._pending, self._key = parent, [], None, None
        parent._cgyro_form = self
        parent.bind("<Configure>", self.schedule, add="+")

    def set_rows(self, rows):
        self.rows = [tuple(row) if isinstance(row, (list, tuple)) else (row,) for row in rows]
        self._key = None
        self.schedule()

    def adopt_grid(self):
        """Adapt legacy forms, preserving row order and label/control ownership."""
        widgets = sorted(
            self.parent.grid_slaves(),
            key=lambda w: (int(w.grid_info()["row"]), int(w.grid_info()["column"])),
        )
        rows, i = [], 0
        while i < len(widgets):
            widget = widgets[i]
            if (widget.winfo_class() == "TLabel" and i + 1 < len(widgets)
                    and widgets[i + 1].winfo_class() in ("TEntry", "TCombobox", "TSpinbox")):
                rows.append((widget, widgets[i + 1]))
                i += 2
            else:
                rows.append(widget)
                i += 1
        self.set_rows(rows)

    def schedule(self, _event=None):
        if self._pending is None:
            self._pending = self.parent._root().after_idle(self._layout)

    def _layout(self):
        self._pending = None
        if not self.parent.winfo_exists():
            return
        width = max(80, self.parent.winfo_width() - 24)
        font = tkfont.Font(root=self.parent, name="TkDefaultFont", exists=True)
        key = (width, tuple(tuple(str(w) for w in row) for row in self.rows),
               tuple(font.actual().items()))
        if key == self._key:
            return
        self._key = key
        pairs = [row for row in self.rows if len(row) > 1]
        label_width = max([font.measure(str(row[0].cget("text"))) for row in pairs] or [0])
        stacked = width < min(label_width, font.measure("M") * 14) + font.measure("0") * 17 + 30
        for col in range(max(4, self.parent.grid_size()[0])):
            self.parent.columnconfigure(col, weight=0, minsize=0, uniform="")
        self.parent.columnconfigure(0 if stacked else 1, weight=1)
        if not stacked:
            self.parent.columnconfigure(0, minsize=min(label_width + 12, int(width * .44)))
        y = 0
        for row in self.rows:
            if len(row) == 1:
                widget = row[0]
                if widget.winfo_class() in ("TCheckbutton", "TRadiobutton"):
                    if not hasattr(widget, "_form_text"):
                        widget._form_text = str(widget.cget("text"))
                    style_font = ttk.Style(widget).lookup(widget.cget("style") or "TCheckbutton", "font")
                    check_font = tkfont.Font(root=widget, font=style_font) if style_font else font
                    widget.configure(text=wrapped_text(widget._form_text, check_font, width - 32))
                elif widget.winfo_class() == "TLabel":
                    widget.configure(wraplength=width)
                widget.grid(row=y, column=0, columnspan=2, rowspan=1, sticky="ew", padx=0, pady=4)
                y += 1
            else:
                label, control = row[:2]
                label.configure(wraplength=width if stacked else max(70, int(width * .42)))
                label.grid(
                    row=y,
                    column=0,
                    columnspan=2 if stacked else 1,
                    rowspan=1,
                    sticky="w",
                    padx=(0, 10),
                    pady=(7, 2) if stacked else 4,
                )
                control.grid(
                    row=y + 1 if stacked else y,
                    column=0 if stacked else 1,
                    columnspan=2 if stacked else 1,
                    rowspan=1,
                    sticky="ew",
                    padx=0,
                    pady=4,
                )
                y += 2 if stacked else 1


class CollapsibleSection(ttk.Frame):
    def __init__(self, parent, title, *, expanded=False):
        super().__init__(parent)
        self.title, self.expanded, self.on_open = title, expanded, None
        self.columnconfigure(0, weight=1)
        self.button = ttk.Button(self, style="Disclosure.TButton", command=self.toggle)
        self.button.grid(row=0, column=0, sticky="ew")
        self._divider = ttk.Separator(self, orient="horizontal")
        self.body = ttk.Frame(self, padding=(8, 6, 4, 6))
        self._sync()

    def _sync(self):
        self.button.configure(text=("▾  " if self.expanded else "▸  ") + self.title)
        if self.expanded:
            self._divider.grid(row=1, column=0, sticky="ew", pady=(0, 2))
            self.body.grid(row=2, column=0, sticky="ew")
            if self.on_open:
                self.on_open()
        else:
            self._divider.grid_remove()
            self.body.grid_remove()

    def toggle(self):
        self.expanded = not self.expanded
        self._sync()


def bind_local_scroll(widget, canvas):
    """Consume wheel events locally, including comboboxes; never bind_all."""
    def scroll(event):
        if canvas.yview() != (0., 1.):
            up = getattr(event, "num", None) == 4 or getattr(event, "delta", 0) > 0
            canvas.yview_scroll(-2 if up else 2, "units")
        return "break"
    for sequence in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
        widget.bind(sequence, scroll)
    for child in widget.winfo_children():
        # Formula viewports own their scrolling, rather than moving the form.
        target = child if isinstance(child, tk.Canvas) and hasattr(child, "_formula_window_id") else canvas
        bind_local_scroll(child, target)


_INLINE_MD_RE = re.compile(r"(`[^`]+`|\*\*[^*]+\*\*)")


def _insert_markdown_inline(view, text, base_tags=()):
    pos = 0
    for match in _INLINE_MD_RE.finditer(text):
        if match.start() > pos:
            view.insert("end", text[pos:match.start()], base_tags)
        token = match.group(0)
        if token.startswith("`") and token.endswith("`"):
            view.insert("end", " " + token[1:-1] + " ", base_tags + ("code",))
        elif token.startswith("**") and token.endswith("**"):
            view.insert("end", token[2:-2], base_tags + ("bold",))
        pos = match.end()
    if pos < len(text):
        view.insert("end", text[pos:], base_tags)


def _render_guide_markdown(view, content):
    in_code_block = False
    for raw_line in content.splitlines():
        stripped = raw_line.strip()
        if stripped.startswith("```"):
            in_code_block = not in_code_block
            continue
        if in_code_block:
            view.insert("end", raw_line + "\n", ("codeblock",))
            continue
        if stripped.startswith("### "):
            view.insert("end", stripped[4:] + "\n", ("h3",))
        elif stripped.startswith("## "):
            view.insert("end", stripped[3:] + "\n", ("h2",))
        elif stripped.startswith("# "):
            view.insert("end", stripped[2:] + "\n", ("h1",))
        elif stripped.startswith(("- ", "* ")):
            view.insert("end", "• ", ("bullet",))
            _insert_markdown_inline(view, stripped[2:], ("bullet",))
            view.insert("end", "\n", ("bullet",))
        elif not stripped:
            view.insert("end", "\n", ("spacer",))
        else:
            _insert_markdown_inline(view, raw_line, ("body",))
            view.insert("end", "\n", ("body",))


def show_interface_guide(root):
    """Open the current UI guide without launching a browser."""
    theme = configure_theme(root)
    p = theme["palette"]
    fonts = theme["fonts"]

    window = tk.Toplevel(root)
    title_text = ui_text(root, "界面与语言说明", "Interface and language guide")
    window.title(title_text)
    window.geometry("860x640")
    window.minsize(560, 400)
    window.configure(background=p["bg"])
    window.rowconfigure(1, weight=1)
    window.columnconfigure(0, weight=1)

    header = ttk.Frame(window, padding=(20, 14, 20, 10))
    header.grid(row=0, column=0, sticky="ew")
    header.columnconfigure(0, weight=1)
    ttk.Label(header, text=title_text, style="AppTitle.TLabel").grid(row=0, column=0, sticky="w")
    ttk.Separator(header, orient="horizontal").grid(row=1, column=0, sticky="ew", pady=(10, 0))

    body = ttk.Frame(window, padding=(20, 4, 20, 10))
    body.grid(row=1, column=0, sticky="nsew")
    body.rowconfigure(0, weight=1)
    body.columnconfigure(0, weight=1)

    view = tk.Text(
        body,
        wrap="word",
        padx=20,
        pady=16,
        relief="flat",
        background=p["surface"],
        foreground=p["fg"],
        highlightthickness=1,
        highlightbackground=p["border"],
        highlightcolor=p["border"],
        spacing2=3,
    )
    view.grid(row=0, column=0, sticky="nsew")
    scroll = ttk.Scrollbar(body, orient="vertical", command=view.yview)
    scroll.grid(row=0, column=1, sticky="ns", padx=(4, 0))
    view.configure(yscrollcommand=scroll.set)

    view.tag_configure("h1", font=fonts["guide_h1"], foreground=p["accent_dark"], spacing1=6, spacing3=8)
    view.tag_configure("h2", font=fonts["guide_h2"], foreground=p["fg"], spacing1=14, spacing3=5)
    view.tag_configure("h3", font=fonts["guide_h3"], foreground=p["fg_secondary"], spacing1=10, spacing3=4)
    view.tag_configure("body", font=fonts["body"], foreground=p["fg"], spacing3=4)
    view.tag_configure("bold", font=fonts["section"], foreground=p["fg"])
    view.tag_configure("bullet", font=fonts["body"], foreground=p["fg"], lmargin1=14, lmargin2=26, spacing3=3)
    view.tag_configure("code", font=fonts["mono"], background=p["code_bg"], foreground=p["code_fg"])
    view.tag_configure(
        "codeblock",
        font=fonts["mono"],
        background=p["code_bg"],
        foreground=p["code_fg"],
        lmargin1=16,
        lmargin2=16,
        rmargin=16,
        spacing1=2,
        spacing3=2,
    )
    view.tag_configure("spacer", spacing3=4)

    try:
        filename = "GUI_GUIDE.md" if get_language(root).chinese else "GUI_GUIDE_EN.md"
        content = (Path(__file__).resolve().parent / filename).read_text(encoding="utf-8")
    except OSError as exc:
        content = str(exc)

    _render_guide_markdown(view, content)
    view.configure(state="disabled")

    footer = ttk.Frame(window, padding=(20, 6, 20, 14))
    footer.grid(row=2, column=0, sticky="ew")
    footer.columnconfigure(0, weight=1)
    close_btn = ttk.Button(
        footer,
        text=ui_text(root, "关闭", "Close"),
        style="Accent.TButton",
        command=window.destroy,
    )
    close_btn.grid(row=0, column=1, sticky="e")
    window.bind("<Escape>", lambda _e: window.destroy())
