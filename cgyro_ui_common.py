"""Shared, offline-only Tk presentation helpers. No simulation data lives here.

Fixes (v0.3.8 review):
- FormLayout: detect external text updates (e.g. language switching) instead of
  freezing stale `_form_text`; cache style Font objects to eliminate Tk font
  handle leaks during resize; properly lay out rows with >2 widgets (e.g. label
  + entry + action button) without dropping trailing controls; resolve style
  fonts using `widget.winfo_class()` for both TCheckbutton and TRadiobutton.
- bind_local_scroll: skip native scrollable children (Listbox, Treeview, Text),
  use `add="+"` without clobbering existing bindings, normalize Windows/macOS
  mousewheel delta, and avoid swallowing wheel events when canvas cannot scroll.
- set_tooltip: clamp tooltip coordinates inside virtual screen bounds, guard
  against duplicate bindings on the same widget and TclError on teardown, and
  add a subtle border for contrast against light surfaces.
- enforce_paned_minimums: shared DRY helper for Comparison & Transfer Explorer
  PanedWindow sash clamping.
"""

import os
from pathlib import Path
import re
import tkinter as tk
from tkinter import font as tkfont, ttk

try:
    from cgyro_ui_language import get_language
    from cgyro_fonts import gui_font_family, configure_plot_fonts
    from cgyro_ui_paper import paper_palette, install_surfaces
    from cgyro_ui_dropdown import install_popup_style, attach_action_menu, compute_popup_position
except ImportError:
    from .cgyro_ui_language import get_language
    from .cgyro_fonts import gui_font_family, configure_plot_fonts
    from .cgyro_ui_paper import paper_palette, install_surfaces
    from .cgyro_ui_dropdown import install_popup_style, attach_action_menu, compute_popup_position


# Radix steps: 1/2 surfaces, 3/4/5 controls, 6/7/8 borders, 9/10 accent,
# 11 secondary text, 12 primary text. Scientific colormaps are separate.
try:
    from cgyro_ui_palette import RADIX
except ImportError:
    from .cgyro_ui_palette import RADIX


def _palette(mode):
    scales = RADIX[mode]
    n = lambda step: scales["slate"][step - 1]
    b = lambda step: scales["blue"][step - 1]
    return dict(bg=n(1), surface=n(2), surface_alt=n(3), surface_hover=n(4),
                surface_active=n(5), fg=n(12), fg_secondary=n(12), muted=n(11),
                placeholder=n(11), border=n(7), border_subtle=n(6), border_strong=n(8),
                accent=b(9), accent_hover=b(10), accent_pressed=b(10), accent_dark=b(11),
                accent_soft=b(3), select_bg=b(5), select_fg=b(12),
                tree_select_bg=b(5), tree_select_fg=b(12), disabled_bg=n(3), disabled_fg=n(11),
                trough=n(3), scroll_thumb=n(7), scroll_hover=n(8), scroll_pressed=n(9),
                disclosure_bg=n(1), disclosure_hover=n(3), code_bg=n(3), code_fg=n(12),
                warning_bg=scales["amber"][2], warning_fg=scales["amber"][10],
                error=scales["red"][10], on_accent="#ffffff")


THEMES = {"light": paper_palette(), "dark": _palette("dark")}


def _resolve_theme_mode(mode=None):
    key = str(mode or os.environ.get("CGYRO_UI_THEME", "light")).strip().lower()
    return key if key in THEMES else "light"


def _apply_palette(root, style, fonts, p):
    bg, fg = p["bg"], p["fg"]
    root.configure(background=bg)
    # Named fonts retain explicit section weights; no wildcard Font override.
    for kind in ("Listbox", "Text", "Menu", "TCombobox*Listbox"):
        for key, value in dict(background=p["surface"], foreground=fg,
                               selectBackground=p["select_bg"], selectForeground=p["select_fg"],
                               highlightBackground=p["border"], highlightColor=p["fg"],
                               borderWidth=0, relief="flat").items():
            root.option_add("*" + kind + "." + key, value)
    root.option_add("*Listbox.activestyle", "none")
    root.option_add("*Text.insertBackground", fg)
    root.option_add("*Menu.activeBackground", p["surface_hover"])
    root.option_add("*Menu.activeForeground", fg)
    style.configure(".", font=fonts["body"], background=bg, foreground=fg,
                    bordercolor=p["border"], lightcolor=p["border"], darkcolor=p["border"],
                    fieldbackground=p["surface"], troughcolor=p["trough"],
                    selectbackground=p["select_bg"], selectforeground=p["select_fg"],
                    focuscolor=fg, borderwidth=0)
    style.configure("TFrame", background=bg)
    style.configure("TLabel", background=bg, foreground=fg)
    style.configure("Popover.TLabel", background=p.get('page', p['surface']), foreground=fg)
    for name in ("TEntry", "TCombobox", "TSpinbox"):
        style.configure(name, padding=(8, 4), borderwidth=0, relief="flat",
                        fieldbackground=p["surface"], background=bg, lightcolor=bg, darkcolor=bg,
                        arrowsize=12, arrowcolor=p["muted"], insertcolor=fg)
        style.map(name, foreground=[("disabled", p["disabled_fg"]), ("!disabled", fg)],
                  fieldbackground=[("disabled", p["disabled_bg"]), ("readonly", p["surface"])],
                  bordercolor=[("focus", p["border"])],
                  lightcolor=[("focus", bg)], darkcolor=[("focus", bg)])
    style.configure("Placeholder.TEntry", foreground=p["placeholder"])
    for name in ("TButton", "TMenubutton", "Compact.TButton", "Accent.TButton", "Disclosure.TButton"):
        primary = name == "Accent.TButton"
        disclosure = name == "Disclosure.TButton"
        style.configure(name, font=fonts["section"] if primary else fonts["body"],
                        background=p["surface_alt"] if primary else bg,
                        foreground=fg, borderwidth=0, relief="flat",
                        padding=(0, 4) if disclosure else (8, 4),
                        anchor="w" if disclosure else "center", arrowcolor=fg, focusthickness=1,
                        focuscolor=fg)
        style.map(name, background=[("disabled", p["disabled_bg"]),
                                    ("pressed", p["surface_active"]), ("active", p["surface_hover"])],
                  foreground=[("disabled", p["disabled_fg"]),
                              ("!disabled", fg)])
    for name in ("TCheckbutton", "TRadiobutton"):
        style.configure(name, padding=(0, 3), indicatorbackground=p["surface"],
                        indicatorforeground=fg, upperbordercolor=p["border"],
                        lowerbordercolor=p["border"], background=bg)
        style.map(name, foreground=[("disabled", p["disabled_fg"])],
                  background=[("active", bg)], indicatorbackground=[("disabled", p["disabled_bg"]),
                                                                    ("selected", p["surface_active"]), ("active", p["surface_hover"])],
                  indicatorforeground=[("disabled", p["disabled_fg"]), ("selected", fg)])
    style.configure("TNotebook", borderwidth=0, tabmargins=0)
    style.configure("TNotebook.Tab", padding=(8, 4), background=bg, borderwidth=0)
    style.map("TNotebook.Tab", background=[("selected", p["accent_soft"]), ("active", p["surface_hover"])],
              foreground=[("selected", fg), ("!selected", p["muted"])])
    style.configure("Treeview", rowheight=fonts["body"].metrics("linespace") + 8,
                    background=p["surface"], fieldbackground=p["surface"], borderwidth=0)
    style.map("Treeview", background=[("selected", p["tree_select_bg"])],
                 foreground=[("selected", p["tree_select_fg"])])
    style.configure("Treeview.Heading", font=fonts["section"], padding=(6, 5),
                    background=p["surface_alt"], borderwidth=0, relief="flat")
    style.map("Treeview.Heading", background=[("active", p["surface_hover"])])
    for name in ("AppTitle.TLabel", "SidebarTitle.TLabel"):
        style.configure(name, font=fonts["title"], foreground=fg)
    style.configure("SectionLabel.TLabel", font=fonts["section"], foreground=fg)
    for name in ("Muted.TLabel", "Hint.TLabel", "Status.TLabel"):
        style.configure(name, font=fonts["small"], foreground=p["muted"])
    for name in ("TLabelframe", "Card.TLabelframe", "Inner.TLabelframe"):
        style.configure(name, borderwidth=0, relief="flat", padding=(0, 8, 0, 8))
        style.configure(name + ".Label", font=fonts["section"], foreground=fg, padding=0)
    for name in ("Vertical.TScrollbar", "Horizontal.TScrollbar"):
        style.configure(name, background=p["scroll_thumb"], troughcolor=p["trough"],
                        bordercolor=p["trough"], lightcolor=p["scroll_thumb"], darkcolor=p["scroll_thumb"],
                        arrowcolor=p["muted"], gripcount=0, relief="flat", borderwidth=0, width=11)
        style.map(name, background=[("active", p["scroll_hover"]), ("pressed", p["scroll_pressed"])])
    style.configure("TSeparator", background=p["border_subtle"])
    style.configure("TPanedwindow", background=bg)
    style.configure("Sash", sashthickness=6, gripcount=0, background=bg)
    for name in ("Horizontal.TProgressbar", "Vertical.TProgressbar", "TScale"):
        style.configure(name, background=p["muted"], troughcolor=p["trough"],
                        borderwidth=0, lightcolor=p["muted"], darkcolor=p["muted"])
    install_surfaces(root, style, p)
    install_popup_style(root, style, fonts, p)


def style_toolbar(toolbar):
    """Style Matplotlib's native Tk chrome without touching its figure."""
    p = configure_theme(toolbar._root())["palette"]
    def visit(widget):
        options = widget.keys()
        values = {
            key: value for key, value in dict(
                background=p["bg"], foreground=p["fg"],
                activebackground=p["surface_hover"], activeforeground=p["fg"],
                selectcolor=p["surface_active"], relief="flat", borderwidth=0,
            ).items() if key in options
        }
        if values:
            widget.configure(**values)
        for child in widget.winfo_children():
            visit(child)
        if getattr(widget, "_image_file", None):
            toolbar._set_image_for_button(widget)
    visit(toolbar)


def set_tooltip(widget, chinese, english):
    """Offer optional field help on hover or keyboard focus, clamped to screen bounds."""
    existing = getattr(widget, "_cgyro_tooltip_state", None)
    if existing is not None:
        existing["chinese"] = chinese
        existing["english"] = english
        return

    state = {"after": None, "window": None, "chinese": chinese, "english": english}
    widget._cgyro_tooltip_state = state

    def hide(_event=None):
        if state["after"]:
            try:
                widget.after_cancel(state["after"])
            except tk.TclError:
                pass
            state["after"] = None
        if state["window"]:
            try:
                state["window"].destroy()
            except tk.TclError:
                pass
            state["window"] = None

    def show():
        state["after"] = None
        if not widget.winfo_exists():
            return
        palette = configure_theme(widget._root())["palette"]
        window = state["window"] = tk.Toplevel(widget)
        window.wm_overrideredirect(True)
        window.configure(background=palette["border"], highlightthickness=0)
        label = ttk.Label(
            window, text=ui_text(widget._root(), state["chinese"], state["english"]),
            padding=(12, 8), wraplength=320, style="Popover.TLabel",
        )
        label.pack(padx=1, pady=1)
        window.update_idletasks()
        tip_w = max(1, window.winfo_reqwidth())
        tip_h = max(1, window.winfo_reqheight())
        x, y = compute_popup_position(
            widget.winfo_rootx(), widget.winfo_rooty(), widget.winfo_height() + 4,
            tip_w, tip_h,
            max(window.winfo_vrootwidth(), window.winfo_screenwidth()),
            max(window.winfo_vrootheight(), window.winfo_screenheight()),
            vroot_x=window.winfo_vrootx(), vroot_y=window.winfo_vrooty(),
        )
        window.geometry(f"+{x}+{y}")

    def schedule(_event=None):
        hide()
        state["after"] = widget.after(600, show)

    for event in ("<Enter>", "<FocusIn>"):
        widget.bind(event, schedule, add="+")
    for event in ("<Leave>", "<FocusOut>", "<ButtonPress>", "<Destroy>"):
        widget.bind(event, hide, add="+")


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
    platform = root.tk.call('tk', 'windowingsystem')
    preferred = {'win32': ('Segoe UI',), 'aqua': ('PingFang SC', 'Helvetica Neue')}.get(platform, ())
    if preferred:
        available = {name.casefold(): name for name in tkfont.families(root)}
        family = next((available[name.casefold()] for name in preferred if name.casefold() in available), family)
    configure_plot_fonts()
    fonts = {}
    factor = max(1., float(root.tk.call('tk', 'scaling')) / (4 / 3))
    small, body, title = (-round(size * factor) for size in (12, 14, 16))
    font_specs = (
        ("body", body, "normal"), ("small", small, "normal"),
        ("section_sm", body, "bold"), ("section", body, "bold"),
        ("title", title, "bold"), ("guide_h1", title, "bold"),
        ("guide_h2", body, "bold"), ("guide_h3", body, "bold"),
        ("mono", body, "normal"),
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
        tkfont.Font(root=root, name=name, exists=True).configure(family=family, size=body)
    tkfont.Font(root=root, name="TkFixedFont", exists=True).configure(size=body)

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


def enforce_paned_minimums(paned, left_min=320, right_min=380):
    """Clamp horizontal PanedWindow sash so neither pane collapses or clips controls."""
    if not paned.winfo_exists():
        return
    width = paned.winfo_width()
    if width <= 1 or len(paned.panes()) < 2:
        return
    max_left = max(left_min, width - right_min)
    try:
        current = paned.sashpos(0)
    except tk.TclError:
        return
    wanted = min(max(left_min, current), max_left)
    if current != wanted:
        try:
            paned.sashpos(0, wanted)
        except tk.TclError:
            pass


def wrapped_text(text, font, width):
    """Wrap both space-delimited Latin text and CJK characters to fit `width` px."""
    max_width = max(40, int(width))
    lines = []
    for paragraph in str(text).split("\n"):
        line = ""
        for token in re.findall(r"[\u3400-\u9fff]|[^\s\u3400-\u9fff]+|\s+", paragraph):
            candidate = line + token
            if font.measure(candidate) > max_width and line.strip():
                lines.append(line.rstrip())
                line = token.lstrip()
            else:
                line = candidate
        lines.append(line.rstrip())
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

    def refresh_texts(self):
        """Force re-measurement after an in-place language or font change."""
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
                    and widgets[i + 1].winfo_class() in ("TEntry", "TCombobox", "TMenubutton", "TSpinbox")
                    and int(widget.grid_info()["row"]) == int(widgets[i + 1].grid_info()["row"])):
                base_row = int(widget.grid_info()["row"])
                group = [widget, widgets[i + 1]]
                j = i + 2
                while j < len(widgets) and int(widgets[j].grid_info()["row"]) == base_row:
                    # A second label starts a separate field (kx/ky, species,
                    # etc.), not an action belonging to the preceding entry.
                    if widgets[j].winfo_class() == "TLabel":
                        break
                    group.append(widgets[j])
                    j += 1
                rows.append(tuple(group))
                i = j
            else:
                rows.append(widget)
                i += 1
        self.set_rows(rows)

    def schedule(self, _event=None):
        if self._pending is None and self.parent.winfo_exists():
            self._pending = self.parent._root().after_idle(self._layout)

    def _cached_font(self, widget, default_font):
        style_font = ttk.Style(widget).lookup(widget.cget("style") or widget.winfo_class(), "font")
        if not style_font:
            return default_font
        root = widget._root()
        cache = getattr(root, "_cgyro_form_font_cache", None)
        if cache is None:
            cache = {}
            root._cgyro_form_font_cache = cache
        key = str(style_font)
        if key not in cache:
            try:
                cache[key] = tkfont.Font(root=root, name=key, exists=True)
            except tk.TclError:
                cache[key] = tkfont.Font(root=root, font=style_font)
        return cache[key]

    def _resolve_source_text(self, widget):
        """Sync `_form_text` if the caller updated widget text (e.g., on language switch)."""
        current = str(widget.cget("text"))
        last_wrapped = getattr(widget, "_form_last_wrapped", None)
        if not hasattr(widget, "_form_text") or (last_wrapped is not None and current != last_wrapped):
            widget._form_text = current
        return widget._form_text

    def _layout(self):
        self._pending = None
        if not self.parent.winfo_exists():
            return
        width = max(80, self.parent.winfo_width() - 24)
        font = tkfont.Font(root=self.parent, name="TkDefaultFont", exists=True)
        text_sig = tuple(
            tuple(str(w.cget("text")) if w.winfo_class() in ("TCheckbutton", "TRadiobutton", "TLabel") else "" for w in row)
            for row in self.rows
        )
        key = (
            width,
            tuple(tuple(str(w) for w in row) for row in self.rows),
            text_sig,
            tuple(font.actual().items()),
        )
        if key == self._key:
            return
        self._key = key

        pairs = [row for row in self.rows if len(row) > 1]
        label_width = max([font.measure(str(row[0].cget("text"))) for row in pairs] or [0])
        stacked = width < min(label_width, font.measure("M") * 14) + font.measure("0") * 17 + 30
        max_cols = max([2] + [len(row) for row in self.rows])

        for col in range(max(4, max_cols, self.parent.grid_size()[0])):
            self.parent.columnconfigure(col, weight=0, minsize=0, uniform="")
        self.parent.columnconfigure(0 if stacked else 1, weight=1)
        if not stacked:
            self.parent.columnconfigure(0, minsize=int(width * 0.32))

        y = 0
        for row in self.rows:
            if len(row) == 1:
                widget = row[0]
                if widget.winfo_class() in ("TCheckbutton", "TRadiobutton"):
                    src = self._resolve_source_text(widget)
                    check_font = self._cached_font(widget, font)
                    wrapped = wrapped_text(src, check_font, width - 32)
                    widget._form_last_wrapped = wrapped
                    widget.configure(text=wrapped)
                elif widget.winfo_class() == "TLabel":
                    widget.configure(wraplength=width)
                widget.grid(row=y, column=0, columnspan=max_cols, rowspan=1, sticky="ew", padx=0, pady=4)
                y += 1
            else:
                label, control = row[0], row[1]
                extras = row[2:]
                label.configure(wraplength=width if stacked else max(50, int(width * 0.32) - 10))
                if stacked:
                    label.grid(
                        row=y, column=0, columnspan=max_cols, rowspan=1,
                        sticky="w", padx=0, pady=(7, 2),
                    )
                    control.grid(
                        row=y + 1, column=0, columnspan=max(1, max_cols - len(extras)),
                        rowspan=1, sticky="ew", padx=0, pady=4,
                    )
                    for idx, extra in enumerate(extras):
                        extra.grid(
                            row=y + 1, column=max(1, max_cols - len(extras)) + idx,
                            columnspan=1, rowspan=1, sticky="e", padx=(6, 0), pady=4,
                        )
                    y += 2
                else:
                    label.grid(
                        row=y, column=0, columnspan=1, rowspan=1,
                        sticky="w", padx=(0, 10), pady=4,
                    )
                    ctrl_span = max(1, max_cols - 1 - len(extras))
                    control.grid(
                        row=y, column=1, columnspan=ctrl_span, rowspan=1,
                        sticky="ew", padx=0, pady=4,
                    )
                    for idx, extra in enumerate(extras):
                        extra.grid(
                            row=y, column=1 + ctrl_span + idx,
                            columnspan=1, rowspan=1, sticky="e", padx=(6, 0), pady=4,
                        )
                    y += 1


class CollapsibleSection(ttk.Frame):
    def __init__(self, parent, title, *, expanded=False):
        super().__init__(parent)
        self.title, self.expanded, self.on_open = title, expanded, None
        self.columnconfigure(0, weight=1)
        self.button = ttk.Button(self, style="Disclosure.TButton", command=self.toggle)
        self.button.grid(row=0, column=0, sticky="ew")
        self._divider = ttk.Separator(self, orient="horizontal")
        self.body = ttk.Frame(self, padding=(0, 6, 0, 6))
        self._sync()

    def _sync(self):
        self.button.configure(text=("▾ " if self.expanded else "▸ ") + self.title)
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


_NATIVE_SCROLL_CLASSES = frozenset({"Listbox", "Text", "Treeview"})


def _wheel_steps(event):
    """Convert platform mousewheel events into normalized canvas scroll units."""
    num = getattr(event, "num", None)
    if num == 4:
        return -2
    if num == 5:
        return 2
    delta = getattr(event, "delta", 0)
    if not delta:
        return 0
    if abs(delta) >= 120:
        return -int(round(delta / 60.0))
    return -1 if delta > 0 else 1


def bind_local_scroll(widget, canvas):
    """Consume wheel events locally without hijacking nested scrollable widgets."""
    def scroll(event):
        if not canvas.winfo_exists() or canvas.yview() == (0.0, 1.0):
            return None
        steps = _wheel_steps(event)
        if steps:
            canvas.yview_scroll(steps, "units")
            return "break"
        return None

    # Reflow can add labels after the first pass; update their bindings without
    # accumulating callbacks on controls that already use this canvas.
    if getattr(widget, "_cgyro_scroll_canvas", None) is not canvas:
        for sequence, binding in getattr(widget, "_cgyro_scroll_bindings", {}).items():
            widget.unbind(sequence, binding)
        widget._cgyro_scroll_canvas = canvas
        widget._cgyro_scroll_bindings = {
            sequence: widget.bind(sequence, scroll, add="+")
            for sequence in ("<MouseWheel>", "<Button-4>", "<Button-5>")
        }
    for child in widget.winfo_children():
        if child.winfo_class() in _NATIVE_SCROLL_CLASSES:
            continue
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

    header = ttk.Frame(window, padding=(24, 16, 24, 12))
    header.grid(row=0, column=0, sticky="ew")
    header.columnconfigure(0, weight=1)
    ttk.Label(header, text=title_text, style="AppTitle.TLabel").grid(row=0, column=0, sticky="w")
    ttk.Separator(header, orient="horizontal").grid(row=1, column=0, sticky="ew", pady=(10, 0))

    body = ttk.Frame(window, padding=(24, 4, 24, 12))
    body.grid(row=1, column=0, sticky="nsew")
    body.rowconfigure(0, weight=1)
    body.columnconfigure(0, weight=1)

    view = tk.Text(
        body,
        wrap="word",
        padx=24,
        pady=16,
        relief="flat",
        background=p.get('page', p['surface']),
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

    view.tag_configure("h1", font=fonts["guide_h1"], foreground=p["fg"], spacing1=8, spacing3=8)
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
