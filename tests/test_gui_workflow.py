"""Opt-in native Tk workflow and language regression checks."""

from contextlib import contextmanager
from pathlib import Path
import json
import os
import tempfile
import unittest
from unittest.mock import patch


@unittest.skipUnless(os.environ.get("CGYRO_TEST_TK_LAYOUT") == "1", "optional Tk workflow integration")
class GuiWorkflowTests(unittest.TestCase):
    def test_case_selection_survives_plot_choices_only_when_locked(self):
        with self.app() as app:
            root = app.root
            app.case_listbox.insert('end', 'case A', 'case B')
            self.assertFalse(app.lock_case_selection_var.get())
            for locked in (False, True, False):
                if app.lock_case_selection_var.get() != locked:
                    app.lock_case_selection_check.invoke()
                for name, choice in (('plot_type_combo', 2), ('flux_type_combo', 1),
                                     ('flux_xaxis_combo', 1), ('time_mode_combo', 3)):
                    with self.subTest(locked=locked, selector=name):
                        app.case_listbox.selection_clear(0, 'end')
                        app.case_listbox.selection_set(0)
                        app.case_listbox.event_generate('<<ListboxSelect>>')
                        root.update()
                        getattr(app, name).choice_menu.invoke(choice)
                        root.update()
                        self.assertEqual(app.case_listbox.curselection(), (0,) if locked else ())
                        self.assertEqual(app._get_selected_case_names(),
                                         ['case A'] if locked else ['case A', 'case B'])
            self.assertEqual(app._locked_case_names, [])

    def test_case_selection_stays_for_actions_refresh_and_cancelled_choices(self):
        from cgyro_ui_language import get_language
        with self.app() as app:
            root = app.root
            app.case_listbox.insert('end', 'case A', 'case B')
            app.case_listbox.selection_set(1)
            app.plot_type_combo.current(1)
            app.update_options()
            get_language(root).variable.set('zh')
            get_language(root).apply()
            root.update()
            self.assertFalse(app.lock_case_selection_var.get())
            self.assertEqual(app.case_listbox.curselection(), (1,))
            if root.tk.call('tk', 'windowingsystem') == 'x11':
                app.plot_type_combo.focus_force()
                app.plot_type_combo.event_generate('<Down>')
                root.update()
                app.plot_type_combo.choice_menu.event_generate('<Escape>')
                root.update()
                self.assertFalse(app.plot_type_combo.choice_menu.winfo_ismapped())
                self.assertEqual(app.case_listbox.curselection(), (1,))
            calls = []
            app.plot_button.configure(command=lambda: calls.append(app._get_selected_case_names()))
            app.case_more_menu.entryconfigure(3, command=lambda: calls.append(app._get_selected_case_names()))
            app.plot_button.invoke()
            app.case_more_menu.invoke(3)
            self.assertEqual(calls, [['case B'], ['case B']])
            self.assertEqual(app.case_listbox.curselection(), (1,))

    def test_menu_colors_follow_theme_when_remapped(self):
        from cgyro_ui_common import apply_theme
        with self.app() as app:
            if app.root.tk.call('tk', 'windowingsystem') != 'x11':
                self.skipTest('Native menu Map handling requires the X11 popup loop')
            for mode in ('dark', 'light'):
                apply_theme(app.root, mode)
                palette = app.root._cgyro_theme['palette']
                for menu in (app.case_more_menu, app.time_mode_combo.choice_menu):
                    # Exercise the real Menu Map handler without a native modal popup.
                    menu.event_generate('<Map>')
                    app.root.update_idletasks()
                    for option, expected in (
                        ('background', palette.get('page', palette['surface'])),
                        ('activebackground', palette['surface_hover']),
                        ('activeforeground', palette['fg']),
                        ('disabledforeground', palette['disabled_fg']),
                    ):
                        self.assertEqual(str(menu.cget(option)), expected, (mode, option))

    def test_reflow_binds_new_labels_without_accumulating_scroll_callbacks(self):
        with self.app() as app:
            app.plot_type_var.set('Flux')
            app.update_options()
            app.root.update_idletasks()
            label = app._diagnostic_field_labels[app.flux_type_combo]
            bindings = {event: label.bind(event) for event in ('<MouseWheel>', '<Button-4>', '<Button-5>')}
            self.assertTrue(all(bindings.values()))
            for _ in range(10):
                app._reflow_diagnostic_forms()
                app.root.update_idletasks()
            self.assertEqual({event: label.bind(event) for event in bindings}, bindings)

    def test_more_action_menu_keeps_actions_and_cancel_behavior(self):
        from cgyro_ui_common import apply_theme
        from cgyro_ui_language import get_language
        with self.app() as app:
            root = app.root
            button, menu = app.case_more_button, app.case_more_menu
            self.assertEqual(menu.index('end'), 5)
            original = app._get_workspace_state()
            calls = []
            menu.entryconfigure(0, command=lambda: calls.append('add-multiple'))
            if root.tk.call('tk', 'windowingsystem') != 'x11':
                # OS-owned menus enter a modal event loop when posted. Exercise
                # command wiring here; real popup navigation is covered on X11.
                menu.invoke(0)
                self.assertEqual(calls, ['add-multiple'])
                self.assertEqual(app._get_workspace_state(), original)
                return
            language = get_language(root)
            for mode, code in (('light', 'zh'), ('dark', 'en'), ('light', 'en')):
                apply_theme(root, mode)
                language.variable.set(code)
                language.refresh()
                root.update()
                button.event_generate('<ButtonPress-1>', x=10, y=10)
                button.event_generate('<ButtonRelease-1>', x=10, y=10)
                root.update()
                self.assertEqual(str(menu.cget('background')),
                                 root._cgyro_theme['palette'].get('page', root._cgyro_theme['palette']['surface']))
                if root.tk.call('tk', 'windowingsystem') == 'x11':
                    self.assertEqual(menu.winfo_width(), menu.winfo_reqwidth())
                    self.assertEqual(menu.winfo_rootx(), button.winfo_rootx())
                menu.event_generate('<Escape>')
                root.update()
                self.assertFalse(menu.winfo_ismapped())
                self.assertEqual(calls, [])
                self.assertEqual(app._get_workspace_state(), original)
            menu.invoke(0)
            self.assertEqual(calls, ['add-multiple'])

    def test_value_popup_keyboard_selection_preserves_model_tokens(self):
        from cgyro_ui_common import apply_theme
        from cgyro_ui_language import get_language
        with self.app() as app:
            root = app.root
            combo = app.time_mode_combo
            menu = combo.choice_menu
            original = app.time_mode_var.get()
            if root.tk.call('tk', 'windowingsystem') != 'x11':
                menu.invoke(1)
                root.update()
                self.assertEqual(app.time_mode_var.get(), combo._values[1])
                return  # Windows owns the modal popup loop; navigation is tested on X11.
            for mode, code in (('light', 'zh'), ('dark', 'en')):
                apply_theme(root, mode)
                language = get_language(root)
                language.variable.set(code)
                language.refresh()
                root.update()
                combo.focus_force()
                combo.event_generate('<Down>')
                root.update()
                self.assertTrue(menu.winfo_ismapped())
                self.assertEqual(str(menu.cget('background')),
                                 root._cgyro_theme['palette'].get('page', root._cgyro_theme['palette']['surface']))
                self.assertEqual(menu.winfo_width(), menu.winfo_reqwidth())
                self.assertEqual(menu.index('active'), combo.current())
                menu.event_generate('<Escape>')
                root.update()
                self.assertEqual(app.time_mode_var.get(), original)
                self.assertFalse(menu.winfo_ismapped())
                self.assertIsNone(root.grab_current())
                self.assertIs(root.focus_get(), combo)
            combo.event_generate('<space>')
            root.update()
            menu.event_generate('<Down>')
            menu.event_generate('<Return>')
            root.update()
            self.assertEqual(app.time_mode_var.get(), combo._values[1])
            self.assertFalse(menu.winfo_ismapped())
            combo.state(['disabled'])
            combo.event_generate('<Down>')
            root.update()
            self.assertFalse(menu.winfo_ismapped())
            combo.state(['!disabled'])
            combo.event_generate('<ButtonPress-1>', x=10, y=10)
            combo.event_generate('<ButtonRelease-1>', x=10, y=10)
            root.update()
            last = menu.index('end')
            y = menu.yposition(last) + 5
            menu.event_generate('<Motion>', x=20, y=y)
            menu.event_generate('<ButtonRelease-1>', x=20, y=y)
            root.update()
            self.assertEqual(app.time_mode_var.get(), combo._values[-1])
            self.assertFalse(menu.winfo_ismapped())
            self.assertIsNone(root.grab_current())

    def test_all_selectors_use_action_menus_and_keep_value_events(self):
        from tkinter import ttk
        from cgyro_ui_language import LocalizedCombobox, get_language

        def selectors(parent):
            for child in parent.winfo_children():
                self.assertNotIsInstance(child, ttk.Combobox)
                if isinstance(child, LocalizedCombobox):
                    yield child
                yield from selectors(child)

        for kind in ('main', 'trace'):
            with self.subTest(kind=kind), self.app(kind) as app:
                widgets = list(selectors(app.root))
                self.assertGreater(len(widgets), 5)
                for widget in widgets:
                    self.assertIsInstance(widget, ttk.Menubutton)
                    self.assertEqual(str(widget.cget('menu')), str(widget.choice_menu))
                    self.assertEqual(widget.choice_menu.index('end'),
                                     len(widget._values) - 1 if widget._values else None)
                widget = widgets[0]
                events = []
                widget.bind('<<ComboboxSelected>>', lambda _e: events.append(widget.model.get()))
                get_language(app.root).variable.set('zh')
                get_language(app.root).refresh()
                widget['values'] = ['Frequency', 'Growth Rate', 'Flux']
                widget.set('Frequency')
                widget.choice_menu.invoke(2)
                app.root.update()
                self.assertEqual(widget.model.get(), 'Flux')
                self.assertEqual(widget.get(), get_language(app.root).text('Flux'))
                self.assertEqual(events, ['Flux'])
                widget.state(['disabled'])
                widget.choice_menu.invoke(0)
                app.root.update()
                self.assertEqual(events, ['Flux'])
                widget.configure(state='readonly', values=[])
                widget.focus_force()
                widget.event_generate('<Down>')
                app.root.update()
                self.assertFalse(widget.choice_menu.winfo_ismapped())
                self.assertEqual(widget.current(), -1)
                widget.configure(values=['Frequency', 'Flux'])
                self.assertEqual(widget.current(), 1)
                self.assertEqual(widget.choice_menu.index('end'), 1)

    def test_default_button_fits_translated_text_and_narrow_row(self):
        from tkinter import ttk
        from cgyro_ui_language import get_language
        for scaling in (1., 1.5, 2., 8 / 3):
            with self.subTest(scaling=scaling), self.app(scaling=scaling) as app:
                language = get_language(app.root)
                for code in ('en', 'zh', 'en'):
                    language.variable.set(code)
                    language.apply()
                    for width in (320, 410, 540, 320):
                        app.main_pane.sashpos(0, width)
                        app.root.update_idletasks()
                        button = app.clear_time_button
                        reference = ttk.Button(app.root, text=button.cget('text'),
                                               style=button.cget('style'), width=0)
                        app.root.update_idletasks()
                        required = reference.winfo_reqwidth()
                        reference.destroy()
                        self.assertGreaterEqual(button.winfo_width(), required,
                                                (code, width, button.cget('text')))
                        frame = app.log_options_frame
                        boxes = []
                        for widget in (app.log_x_check, app.log_y_check, button):
                            x, y = widget.winfo_x(), widget.winfo_y()
                            right, bottom = x + widget.winfo_width(), y + widget.winfo_height()
                            self.assertGreaterEqual(x, 0)
                            self.assertLessEqual(right, frame.winfo_width())
                            self.assertLessEqual(bottom, frame.winfo_height())
                            for other in boxes:
                                self.assertFalse(min(right, other[2]) > max(x, other[0]) and
                                                 min(bottom, other[3]) > max(y, other[1]))
                            boxes.append((x, y, right, bottom))

    def test_ui_palette_and_language_keep_scientific_figure_and_options(self):
        from cgyro_ui_common import apply_theme
        from cgyro_ui_language import get_language
        with self.app() as app:
            app.plot_type_var.set('Flux')
            app.flux_xaxis_var.set('v.s ky')
            app.update_options()
            app.ax.clear()
            line, = app.ax.plot([0, 1], [1, 3], color='red', linewidth=2)
            original = app._get_workspace_state()
            figure_state = (line.get_color(), line.get_linewidth(), app.fig.get_facecolor(),
                            app.ax.get_xlim(), app.ax.get_ylim())
            language = get_language(app.root)
            for theme in ('dark', 'light'):
                apply_theme(app.root, theme)
                for code in ('zh', 'en'):
                    language.variable.set(code)
                    language.apply()
                    self.assertEqual(app._get_workspace_state(), original)
                    self.assertEqual((line.get_color(), line.get_linewidth(), app.fig.get_facecolor(),
                                      app.ax.get_xlim(), app.ax.get_ylim()), figure_state)
            self.assertEqual(app.flux_xaxis_combo.display.get(), 'vs ky')
            app.flux_xaxis_combo.display.set('vs time')
            self.assertEqual(app.flux_xaxis_var.get(), 'v.s Time')

    def test_ui_type_scale_is_bounded_at_multiple_dpi_settings(self):
        for scaling in (1., 1.5, 2.):
            with self.app(scaling=scaling) as app:
                scale = float(app.root.tk.call('tk', 'scaling'))
                sizes = {font.cget('size') for font in app.root._cgyro_theme['fonts'].values()}
                self.assertLessEqual(len(sizes), 3)
                pixels = {-size if size < 0 else size * scale for size in sizes}
                self.assertGreaterEqual(min(pixels), 12)

    def test_fullt_plot_button_keeps_grid_on_saved_modes_after_zoom(self):
        from matplotlib.collections import LineCollection
        from cgyro_fullt_style import FulltModeMarker
        import numpy as np
        from test_ky_plot_convention import fullt_case

        with self.app() as app:
            data = fullt_case()
            app.cases = {"fixture": data}
            app.case_listbox.insert("end", "fixture")
            app.plot_type_var.set("Energy balance")
            app.energy_balance_mode_var.set("FULLT transfer map")
            app.energy_balance_transfer_ky_var.set("0.2")
            app.update_options()
            self.assertEqual(app.energy_balance_transfer_color_scale_combo.get(), "Weak signals (asinh)")
            self.assertFalse(app.log_y_check.winfo_manager())
            with patch.object(app, "_load_fullt_if_needed", return_value=True), \
                    patch("cgyro_comparison_plotting.messagebox.showwarning") as warning:
                app.plot_button.invoke()
                warning.assert_not_called()
            app.canvas.draw()
            marker = next(p for p in app.ax.patches if isinstance(p, FulltModeMarker))
            full_width = marker.get_window_extent().width
            x0, x1 = app.ax.get_xlim()
            y0, y1 = app.ax.get_ylim()
            app.toolbar.update()
            app.toolbar.push_current()
            vertical, horizontal = [c for c in app.ax.collections if isinstance(c, LineCollection)]
            dotted = LineCollection([], linestyles=':', linewidth=0.48).get_linestyles()
            for grid in (vertical, horizontal):
                self.assertGreater(grid.get_zorder(), app.ax.collections[0].get_zorder())
                self.assertEqual(grid.get_linestyles(), dotted)
            for zoom in (False, True):
                if zoom:
                    app.ax.set_xlim(-(x1 - x0) / 8, (x1 - x0) / 8)
                    app.ax.set_ylim(.2 - (y1 - y0) / 8, .2 + (y1 - y0) / 8)
                    app.canvas.draw()
                    self.assertAlmostEqual(marker.get_window_extent().width, 4 * full_width)
                    app.toolbar.push_current()
                np.testing.assert_allclose(np.asarray(vertical.get_segments())[:, :, 0].T,
                                           [data.p * .1, data.p * .1])
                ky = np.arange(-2, 3) * .1
                np.testing.assert_allclose(np.asarray(horizontal.get_segments())[:, :, 1].T, [ky, ky])
                self.assertFalse(any(line.get_visible() for line in app.ax.get_xgridlines()))
                self.assertFalse(any(line.get_visible() for line in app.ax.get_ygridlines()))
            app.toolbar.home()
            app.canvas.draw()
            self.assertAlmostEqual(marker.get_window_extent().width, full_width)
            np.testing.assert_allclose(marker.get_window_extent().get_points().mean(axis=0),
                                       app.ax.transData.transform((0., .2)))
            app._restore_workspace_state({"log_y_var": True})
            self.assertEqual(app.energy_balance_transfer_color_scale_var.get(), "Symmetric log")
            app._restore_workspace_state({"log_y_var": False})
            self.assertEqual(app.energy_balance_transfer_color_scale_var.get(), "Linear")
            app.plot_type_var.set("Frequency")
            app.update_options()
            self.assertEqual(app.log_y_check.winfo_manager(), "grid")

    def test_frequency_action_plots_fast_case_and_shows_missing_case_warning(self):
        from types import SimpleNamespace
        from unittest.mock import Mock
        import numpy as np
        with self.app() as app:
            data = SimpleNamespace(ky=np.array([0., -.1]), t=np.arange(4.),
                                   extract=Mock(return_value=('', 'out', np.arange(16.))))
            missing = SimpleNamespace(ky=np.array([0., -.1]), t=np.arange(4.), dir='/missing/',
                                      extract=Mock(return_value=('', 'null', [])))
            app.cases = {'good': data, 'missing': missing}
            for name in app.cases:
                app.case_listbox.insert('end', name)
            app.plot_type_var.set('Frequency')
            with patch('cgyro_comparison_plotting.messagebox.showwarning') as warning:
                app.plot_comparison()
                self.assertEqual(len(app.ax.lines), 1)
                warning.assert_called_once()
                self.assertIn('missing: Missing out.cgyro.freq', warning.call_args.args[1])
                self.assertNotIn('good:', warning.call_args.args[1])
            self.assertEqual(app.plot_button.cget('text'), 'Plot')
            app.case_listbox.selection_set(0)
            with patch('cgyro_comparison_plotting.messagebox.showwarning') as warning:
                app.plot_comparison()
                warning.assert_not_called()
            data.extract.assert_called_once()

    @contextmanager
    def app(self, kind="main", scaling=1.5):
        import tkinter as tk
        from cgyro_comparison import CGYRO_Comparison
        from cgyro_fullt_trace_ui import FullTTraceApp
        with tempfile.TemporaryDirectory() as directory, patch.dict(os.environ, {
                "CGYRO_UI_LANGUAGE": "en", "CGYRO_AUTO_WORKSPACE": "",
                "CGYRO_UI_CONFIG": str(Path(directory) / "ui.json")}), \
                patch.object(CGYRO_Comparison, "_check_for_updates_silently", lambda self: None):
            root = tk.Tk()
            root.attributes("-alpha", 0)
            root.tk.call("tk", "scaling", scaling)
            try:
                app = CGYRO_Comparison(root) if kind == "main" else FullTTraceApp(root)
                root.geometry("1280x900")
                root.update_idletasks()
                yield app
            finally:
                # Finish Matplotlib's widget-owned idle draw before cancelling root timers.
                root.update_idletasks()
                for timer in root.tk.call("after", "info"):
                    root.after_cancel(timer)
                root.destroy()

    def assert_form_fits(self, form):
        parent = form.parent
        if not parent.winfo_ismapped():
            return
        boxes = []
        for row in form.rows:
            for widget in row:
                if not widget.winfo_ismapped():
                    continue
                x, y = widget.winfo_x(), widget.winfo_y()
                right, bottom = x + widget.winfo_width(), y + widget.winfo_height()
                self.assertGreaterEqual(x, 0, str(widget))
                self.assertLessEqual(right, parent.winfo_width(), str(widget))
                if widget.winfo_class() in ("TEntry", "TCombobox", "TMenubutton"):
                    self.assertGreater(widget.winfo_width(), 45, str(widget))
                elif widget.winfo_class() == "TLabel":
                    self.assertGreaterEqual(widget.winfo_width(), widget.winfo_reqwidth(), str(widget))
                box = (x, y, right, bottom)
                for previous in boxes:
                    self.assertFalse(min(right, previous[2]) > max(x, previous[0]) and
                                     min(bottom, previous[3]) > max(y, previous[1]), (widget, box, previous))
                boxes.append(box)

    def test_all_diagnostics_reflow_without_overlap_at_normal_and_narrow_sizes(self):
        for scaling in (1., 1.5, 2.):
            with self.subTest(scaling=scaling), self.app(scaling=scaling) as app:
                modes = [(name, None) for name in app.plot_type_combo._values]
                modes += [("Energy balance", name) for name in app._ENERGY_BALANCE_MODE_OPTIONS]
                modes += [("Fluctuation 1D", name) for name in app._FLUC_XAXIS_OPTIONS]
                for geometry, width in (("920x640", 320), ("1280x900", 410), ("1600x1000", 540)):
                    app.root.geometry(geometry)
                    app.root.update_idletasks()
                    app.main_pane.sashpos(0, width)
                    for mode, detail in modes:
                        app.plot_type_var.set(mode)
                        if detail:
                            (app.energy_balance_mode_var if mode == "Energy balance" else app.fluc_xaxis_var).set(detail)
                        app.update_options()
                        app.root.update_idletasks()
                        for form in app._option_forms.values():
                            self.assert_form_fits(form)
                        self.assert_form_fits(app._time_form)
                        self.assertLess(app.plot_button.winfo_rooty() + app.plot_button.winfo_height(), app.root.winfo_rooty() + app.root.winfo_height())

    def test_language_switch_keeps_model_values_selection_and_plot(self):
        from tkinter import font as tkfont
        from cgyro_ui_language import get_language
        for kind in ("main", "trace"):
            with self.subTest(kind=kind), self.app(kind) as app:
                lang = get_language(app.root)
                self.assertEqual(tkfont.Font(root=app.root, name="TkDefaultFont", exists=True).cget("size"),
                                 app.root._cgyro_theme['fonts']['body'].cget('size'))
                if kind == "main":
                    app.plot_type_var.set("Fluctuation 1D")
                    app.energy_balance_transfer_color_max_var.set("0.002")
                    app.fluc_xaxis_var.set("v.s theta")
                    app.t_start_var.set("300")
                    app.t_end_var.set("600")
                    app.lock_case_selection_var.set(True)
                    app.update_options()
                    original = app._get_workspace_state()
                    figure = app.fig
                else:
                    app.vars["panel_multipliers"].set("1, 1, 5")
                    app._add_path("case with spaces")
                    original = app._options()
                with patch.object(tkfont, "families", side_effect=AssertionError("font inventory must be cached")):
                    for code in ("zh", "en", "zh", "en"):
                        lang.variable.set(code)
                        lang.apply()
                        app.root.update_idletasks()
                        if kind == "main":
                            self.assertEqual(app._get_workspace_state(), original)
                            self.assertIs(app.fig, figure)
                            self.assertEqual(app.plot_type_combo.get(), lang.text("Fluctuation 1D"))
                            for artist, chinese, english in app._empty_plot_labels:
                                self.assertEqual(artist.get_text(), chinese if lang.chinese else english)
                        else:
                            self.assertEqual(app._options(), original)
                            self.assertEqual(app.case_list.curselection(), (0,))
                            self.assertEqual(app.vars["panel_scaling"].get(), "Custom multipliers")
                            self.assertIn(lang.text("CGYRO Transfer Explorer"), app.root.title())
                            self.assertEqual(app.option_tabs.tab(0, "text"), lang.text("Trace settings"))
                            self.assertEqual(app.option_tabs.tab(1, "text"), lang.text("Figure style"))
                            views = app.table.master.master
                            self.assertEqual(views.tab(0, "text"), lang.text("Preview"))
                            self.assertEqual(views.tab(1, "text"), lang.text("Trace data"))
                self.assertEqual(json.loads(lang.path.read_text())["language"], "en")

    def test_chinese_switch_and_saved_preference_do_not_depend_on_font_detection(self):
        from cgyro_ui_language import get_language, UiLanguage
        for kind in ("main", "trace"):
            with self.subTest(kind=kind), self.app(kind) as app:
                # Reproduce a missed CJK font even on machines with Noto installed.
                app.root._cgyro_theme["cjk"] = False
                lang = get_language(app.root)
                lang.variable.set("zh")
                lang.apply()
                app.root.update_idletasks()
                self.assertTrue(lang.chinese)
                if kind == "main":
                    self.assertEqual(app.plot_button.cget("text"), "绘制")
                    self.assertEqual(app.plot_type_combo.get(), "频率")
                else:
                    self.assertEqual(app.option_tabs.tab(0, "text"), "追踪设置")
                    self.assertIn("CGYRO 转移分析", app.root.title())
                self.assertEqual(json.loads(lang.path.read_text())["language"], "zh")
                with patch.dict(os.environ):
                    os.environ.pop("CGYRO_UI_LANGUAGE", None)
                    restored = UiLanguage(app.root)
                    self.assertTrue(restored.chinese)
                    self.assertEqual(restored.text("File"), "文件")
                lang.variable.set("en")
                lang.apply()
                self.assertFalse(lang.chinese)

    def test_language_switch_preserves_rendered_trace_and_selected_result(self):
        from dataclasses import replace
        from cgyro_fullt_trace_core import TraceSettings, trace_case
        from cgyro_ui_language import get_language
        from test_fullt_trace import make_case
        with self.app("trace") as app:
            lang = get_language(app.root)
            case = make_case(lang.path.parent / "synthetic", compressed=False)
            result = trace_case(case, TraceSettings(ky=.1, steps=2, t_start=100., t_end=300.))
            app.results = [result, replace(result, case="second case")]
            app._refresh_result_choices()
            app.result_combo.current(1)
            app.redraw()
            canvas = app.canvas
            figure = canvas.figure
            with patch("cgyro_fullt_trace_ui.build_figure", side_effect=AssertionError("language must not redraw")), \
                    patch("cgyro_fullt_trace_ui.trace_case", side_effect=AssertionError("language must not reread data")):
                for code in ("zh", "en"):
                    lang.variable.set(code)
                    lang.refresh()
                    app.root.update_idletasks()
                    self.assertEqual(app.result_combo.current(), 1)
                    self.assertIn("second case", app.result_var.get())
                    self.assertIn("个面板" if lang.chinese else "panels", app.result_var.get())
                    self.assertIs(app.canvas, canvas)
                    self.assertIs(app.canvas.figure, figure)
                    row = app.table.item(app.table.get_children()[0], "values")
                    self.assertEqual(row[1:6], ("0", "0.1", "0.1", "0.1", "20"))
                    self.assertEqual(row[-1], "否" if lang.chinese else "No")
                    status = app._result_status(result, figure._fullt_trace_scale)
                    self.assertIn("倍率" if lang.chinese else "multipliers", status)

    def test_translated_combo_choices_update_model_and_dynamic_choices(self):
        from cgyro_ui_language import get_language
        with self.app() as app:
            lang = get_language(app.root)
            lang.variable.set("zh")
            lang.apply()
            app.plot_type_combo.current(2)
            self.assertEqual(app.plot_type_var.get(), "Flux")
            app.species_combo["values"] = ["Main Ion (Z=1, M=2)", "Electron"]
            app.species_combo.current(1)
            self.assertEqual(app.species_var.get(), "Electron")
            app.plot_type_var.set("Growth Rate")
            self.assertEqual(app.plot_type_combo.get(), lang.text("Growth Rate"))

    def test_formula_notes_stay_lazy_until_opened(self):
        with self.app() as app:
            app.plot_type_var.set("Fluctuation 1D")
            app.fluc_xaxis_var.set("v.s theta")
            app.update_options()
            app.root.update_idletasks()
            self.assertFalse(app.fluc_formula_frame.expanded)
            self.assertFalse(hasattr(app.fluc_formula_canvas, "_formula_render_key"))
            app.fluc_formula_frame.toggle()
            app.root.update_idletasks()
            self.assertTrue(hasattr(app.fluc_formula_canvas, "_formula_render_key"))

    def test_time_mode_uses_active_controls_and_preserves_manual_input(self):
        import numpy as np
        from cgyro_ui_language import get_language
        with self.app() as app:
            app.t_start_var.set("300")
            app.t_end_var.set("600")
            time = np.arange(1001.)
            # Menu actions must preserve the same inputs as sidebar changes.
            with patch("cgyro_comparison_ui.simpledialog.askfloat", return_value=20.):
                app._set_time_last_percent()
            with patch("cgyro_comparison_ui.simpledialog.askfloat", return_value=150.):
                app._set_time_last_duration()
            manual_fields = (app.t_start_label, app.t_start_entry, app.t_end_label, app.t_end_entry)
            language = get_language(app.root)
            for code in ("en", "zh"):
                language.variable.set(code)
                language.refresh()
                for mode, bounds, manual, span in (
                        ("Manual Start/End", (300., 600.), True, False),
                        ("Last percent", (800., 1000.), False, True),
                        ("Last duration", (850., 1000.), False, True),
                        ("Full range", (0., 1000.), False, False),
                        ("Manual Start/End", (300., 600.), True, False)):
                    with self.subTest(language=code, mode=mode):
                        app.time_mode_combo.current(app.time_mode_combo._values.index(mode))
                        app.root.update_idletasks()
                        self.assertEqual(app._get_time_indices(time)[1:], bounds)
                        for widget in manual_fields:
                            self.assertEqual(bool(widget.winfo_ismapped()), manual)
                        for widget in (app.time_span_label, app.time_span_entry):
                            self.assertEqual(bool(widget.winfo_ismapped()), span)
                        if span:
                            self.assertEqual(app.time_span_entry.get(), "20" if mode == "Last percent" else "150")
                        self.assertTrue(app.log_options_frame.winfo_ismapped())
                        self.assert_form_fits(app._time_form)
                        height = app.time_options_frame.winfo_reqheight()
                        if manual:
                            manual_height = height
                        else:
                            self.assertLess(height, manual_height)
                        self.assertEqual((app.t_start_var.get(), app.t_end_var.get()), ("300", "600"))

    def test_transfer_forms_fit_and_language_keeps_scroll_and_inputs(self):
        from cgyro_ui_language import get_language
        for scaling in (1., 2.):
            with self.app("trace", scaling=scaling) as app:
                app.root.geometry("920x640")
                app.root.update_idletasks()
                app.main_pane.sashpos(0, 320)
                for tab in (0, 1):
                    app.option_tabs.select(tab)
                    for code in ("en", "zh"):
                        lang = get_language(app.root)
                        lang.variable.set(code)
                        lang.refresh()
                        app.root.update_idletasks()
                        for form in app._forms:
                            self.assert_form_fits(form)
                self.assertFalse(app.export_button.instate(["!disabled"]))


if __name__ == "__main__":
    unittest.main()
